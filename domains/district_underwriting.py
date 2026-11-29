"""
domains.district_underwriting

District-scale (5-50 km) environmental compliance underwriter. Detects cold
methane venting and active fires/flares in the same pass, handles open-water
sun-glint geometry, and runs a variance test across passes to distinguish
real temporal change from sensor noise.

Independent of any downstream application. Uses `geo_probe` for
`GeoCoordinate`, STAC helpers, and `INVALID_SCL_CLASSES`. All raster reads
are local because the district analysis needs (a) a 512x512 grid, (b) raw
reflectance with processing-baseline DN-offset correction, (c) B08A for the
thermal anomaly index, and (d) NDWI for sun-glint handling — none of which
the core's index path exposes.

Schema: geo-probe.district-underwriting / 1.0.0

CIVILIAN USE ONLY
-----------------
Per EU Regulation 2021/821, this module is restricted to civilian
environmental monitoring. It does not geolocate defence assets, does not
classify conflict-related activity, and emits no targeting-relevant
inference. The `civilian_use_only` and `use_restriction` fields are
attached to every record and every aggregate.

Usage (CLI):
    python -m domains.district_underwriting record \\
        --lat -0.4167 --lon 36.9500 --radius-m 5000 --commodity rice \\
        --output passes.jsonl
    python -m domains.district_underwriting underwrite \\
        --input passes.jsonl --commodity rice
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import urllib.error
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from geo_probe import (
    ELEMENT84_STAC_SEARCH_URL,
    INVALID_SCL_CLASSES,
    GeoCoordinate,
    _dynamic_datetime_range,
    _post_json,
)

SCHEMA_NAME = "geo-probe.district-underwriting"
SCHEMA_VERSION = "1.0.0"
SOFTWARE_NAME = "geo-probe-district-underwriting"
SOFTWARE_VERSION = "1.0.0"

# Physical constants
S2_PIXEL_M = 20.0
PIXEL_AREA_M2 = S2_PIXEL_M * S2_PIXEL_M
DEFAULT_METHANE_THRESHOLD_KG_H = 2000.0
DEFAULT_THERMAL_TAI_THRESHOLD = 0.15
DEFAULT_THERMAL_B12_MIN = 0.15
IME_FLUX_COEFF = 0.133
DEFAULT_WIND_SPEED_MS = 3.0
MIN_PLUME_PIXELS = 4
DEFAULT_OUT_SIDE = 512

# Civilian-use restriction
CIVILIAN_USE_ONLY = True
USE_RESTRICTION = (
    "Civilian environmental monitoring only. Not for military, intelligence, "
    "or law-enforcement targeting. No geolocation of defence assets is emitted."
)

# District sizing profiles
DISTRICT_PROFILES: dict[str, dict[str, Any]] = {
    "rice": {
        "min_district_ha": 8000,
        "recommended_district_ha": 16000,
        "expected_methane_density_kg_ha_h": 0.125,
        "observables": ["crop_area", "rice_likelihood", "methane_anomaly"],
    },
    "maize": {
        "min_district_ha": 500,
        "recommended_district_ha": 5000,
        "observables": ["crop_area", "yield_proxy"],
    },
    "wheat": {
        "min_district_ha": 500,
        "recommended_district_ha": 5000,
        "observables": ["crop_area", "yield_proxy"],
    },
    "soy": {
        "min_district_ha": 500,
        "recommended_district_ha": 5000,
        "observables": ["crop_area", "yield_proxy"],
    },
    "coffee": {
        "min_district_ha": 2000,
        "recommended_district_ha": 10000,
        "observables": ["crop_area", "shade_canopy"],
    },
    "cocoa": {
        "min_district_ha": 2000,
        "recommended_district_ha": 10000,
        "observables": ["crop_area", "shade_canopy"],
    },
}


# ---------------------------------------------------------------------------
# District AOI
# ---------------------------------------------------------------------------


@dataclass
class DistrictAOI:
    """District-scale AOI: center + radius, or polygon of (lon, lat) vertices."""

    center: GeoCoordinate
    polygon: list[tuple[float, float]] | None = None

    @property
    def area_ha(self) -> float:
        if self.polygon is not None:
            return _polygon_area_ha(self.polygon)
        return math.pi * (self.center.radius_m ** 2) / 10_000.0

    @property
    def bbox(self) -> tuple[float, float, float, float]:
        if self.polygon is not None:
            lons = [p[0] for p in self.polygon]
            lats = [p[1] for p in self.polygon]
            return (min(lons), min(lats), max(lons), max(lats))
        return self.center.to_bbox()


def _polygon_area_ha(vertices: list[tuple[float, float]]) -> float:
    if len(vertices) < 3:
        return 0.0
    n = len(vertices)
    area_deg2 = 0.0
    for i in range(n):
        x1, y1 = vertices[i]
        x2, y2 = vertices[(i + 1) % n]
        area_deg2 += x1 * y2 - x2 * y1
    area_deg2 = abs(area_deg2) / 2.0
    mean_lat = sum(p[1] for p in vertices) / n
    m2_per_deg2 = 111_320.0 ** 2 * math.cos(math.radians(mean_lat))
    return area_deg2 * m2_per_deg2 / 10_000.0


# ---------------------------------------------------------------------------
# District-scale band read with DN-offset correction
# ---------------------------------------------------------------------------


def _read_district_bands(
    scene_feature: dict[str, Any],
    bbox_4326: tuple[float, float, float, float],
    out_side: int = DEFAULT_OUT_SIDE,
) -> dict[str, Any] | None:
    """Read aligned district-scale windows for SWIR/NIR/RED/RE1/NIR08/SCL."""
    import numpy as np
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.warp import transform_bounds
    from rasterio.windows import from_bounds

    assets = scene_feature.get("assets", {})
    needed = (
        "swir16", "swir22", "nir", "nir08", "red", "rededge1", "scl",
    )
    if not all(k in assets and "href" in assets[k] for k in needed):
        return None

    # ESA processing baseline >= 04.00 adds a +1000 DN radiometric offset.
    props = scene_feature.get("properties", {})
    try:
        baseline = float(props.get("s2:processing_baseline", "04.00"))
    except (ValueError, TypeError):
        baseline = 4.0
    dn_offset = 1000.0 if baseline >= 4.0 else 0.0

    side = max(64, min(1024, out_side))
    try:
        with rasterio.Env(
            GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
            CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
        ):
            def _band(key: str, is_mask: bool = False) -> Any:
                with rasterio.open(assets[key]["href"]) as ds:
                    b = transform_bounds("EPSG:4326", ds.crs, *bbox_4326)
                    w = (
                        from_bounds(*b, transform=ds.transform)
                        .round_offsets()
                        .round_lengths()
                    )
                    resamp = (
                        Resampling.nearest if is_mask
                        else Resampling.bilinear
                    )
                    arr = ds.read(
                        1, window=w, out_shape=(side, side),
                        resampling=resamp,
                    )
                if is_mask:
                    return arr.astype(np.int32)
                refl = (arr.astype(np.float32) - dn_offset) / 10_000.0
                return np.clip(refl, 0.0, None)

            return {
                "swir16": _band("swir16"),
                "swir22": _band("swir22"),
                "nir": _band("nir"),
                "nir08": _band("nir08"),
                "red": _band("red"),
                "rededge1": _band("rededge1"),
                "scl": _band("scl", is_mask=True),
                "side": side,
            }
    except Exception:
        return None


# ---------------------------------------------------------------------------
# Per-pass analysis
# ---------------------------------------------------------------------------


def analyze_district_bands(
    bands: dict[str, Any],
    wind_speed_ms: float = DEFAULT_WIND_SPEED_MS,
    methane_threshold_kg_h: float = DEFAULT_METHANE_THRESHOLD_KG_H,
    thermal_tai_threshold: float = DEFAULT_THERMAL_TAI_THRESHOLD,
) -> dict[str, Any]:
    """
    Compute cold methane anomaly (negative dR tail), thermal anomaly
    (positive dR tail via TAI), crop proxies, and sun-glint flags.
    """
    import numpy as np

    b11 = bands["swir16"]
    b12 = bands["swir22"]
    b08 = bands["nir"]
    b08a = bands["nir08"]
    red = bands["red"]
    re1 = bands["rededge1"]
    scl = bands["scl"]
    eps = 1e-6

    clear = ~np.isin(scl, INVALID_SCL_CLASSES)
    ndwi = (b08 - b11) / (b08 + b11 + eps)
    water = clear & (ndwi > 0.3)

    land_valid = (
        clear & ~water & (b11 > 0.05) & (b12 > 0.02) & (b08 > 0.05)
    )
    glint_water = water & (b11 > 0.05) & (b12 > 0.02) & (b08 > 0.05)
    valid = land_valid | glint_water
    n_valid = int(np.sum(valid))
    if n_valid < 100:
        return {"status": "insufficient_valid_pixels", "n_valid": n_valid}

    # Cold methane anomaly: negative tail of dR = B12/B11 - median
    ratio = b12 / (b11 + eps)
    valid_ratio = ratio[valid]
    background = float(np.median(valid_ratio))
    mad = float(np.median(np.abs(valid_ratio - background))) + 1e-9
    dr = ratio - background

    methane_mask = valid & (dr < -max(0.01, 4.0 * mad))
    n_methane = int(np.sum(methane_mask))
    methane_q = None
    if n_methane >= MIN_PLUME_PIXELS:
        mean_dr_m = float(np.mean(dr[methane_mask]))
        area_m2 = n_methane * PIXEL_AREA_M2
        methane_q = (
            IME_FLUX_COEFF * abs(mean_dr_m) * area_m2 * wind_speed_ms
        )

    # Thermal anomaly: TAI = (B12 - B11) / B08A
    tai = (b12 - b11) / (b08a + eps)
    thermal_mask = valid & (tai > thermal_tai_threshold)
    n_thermal = int(np.sum(thermal_mask))

    # District-mean methane anomaly
    district_mean_dr = float(np.mean(dr[valid]))
    district_std_dr = float(np.std(dr[valid]))
    district_area_ha = n_valid * PIXEL_AREA_M2 / 10_000.0
    district_total_q = (
        IME_FLUX_COEFF
        * district_mean_dr
        * n_valid
        * PIXEL_AREA_M2
        * wind_speed_ms
    )

    # Crop proxies
    ndvi = (b08 - red) / (b08 + red + eps)
    ndre = (b08 - re1) / (b08 + re1 + eps)
    cropland = land_valid & (ndvi > 0.3) & (ndvi < 0.85)
    rice_like = cropland & (
        (ndwi > 0.1) | ((ndvi > 0.5) & (b11 > 0.15))
    )
    shade = land_valid & (ndvi >= 0.65) & (ndre >= 0.32)

    return {
        "status": "ok",
        "n_valid_pixels": n_valid,
        "n_water_pixels": int(np.sum(water)),
        "n_glint_water_pixels": int(np.sum(glint_water)),
        "sun_glint_suspected": int(np.sum(glint_water)) >= MIN_PLUME_PIXELS,
        "district_area_ha": round(district_area_ha, 1),
        "district_mean_dr": round(district_mean_dr, 6),
        "district_std_dr": round(district_std_dr, 6),
        "district_total_q_kg_h": round(district_total_q, 1),
        "methane_detected": n_methane >= MIN_PLUME_PIXELS,
        "methane_pixels": n_methane,
        "methane_q_kg_h": (
            round(methane_q, 1) if methane_q is not None else None
        ),
        "methane_above_threshold": (
            methane_q is not None and methane_q >= methane_threshold_kg_h
        ),
        "thermal_anomaly_detected": n_thermal >= MIN_PLUME_PIXELS,
        "thermal_pixels": n_thermal,
        "thermal_tai_mean": round(
            float(np.mean(tai[thermal_mask])) if n_thermal else 0.0, 4
        ),
        "cropland_ha": round(
            int(np.sum(cropland)) * PIXEL_AREA_M2 / 10_000.0, 1
        ),
        "rice_likelihood_ha": round(
            int(np.sum(rice_like)) * PIXEL_AREA_M2 / 10_000.0, 1
        ),
        "shade_canopy_ha": round(
            int(np.sum(shade)) * PIXEL_AREA_M2 / 10_000.0, 1
        ),
        "ndvi_mean": round(float(np.mean(ndvi[valid])), 4),
    }


# ---------------------------------------------------------------------------
# Pass recording
# ---------------------------------------------------------------------------


def _coverage_fraction(
    feature_bbox: tuple[float, float, float, float],
    district_bbox: tuple[float, float, float, float],
) -> float:
    lo = max(feature_bbox[0], district_bbox[0])
    la = max(feature_bbox[1], district_bbox[1])
    hi = min(feature_bbox[2], district_bbox[2])
    ha = min(feature_bbox[3], district_bbox[3])
    if hi <= lo or ha <= la:
        return 0.0
    inter = (hi - lo) * (ha - la)
    dist = (
        (district_bbox[2] - district_bbox[0])
        * (district_bbox[3] - district_bbox[1])
    )
    return inter / dist if dist > 0 else 0.0


def _feature_bbox(
    feature: dict[str, Any],
) -> tuple[float, float, float, float] | None:
    b = feature.get("bbox")
    if b and len(b) >= 4:
        return (b[0], b[1], b[2], b[3])
    geom = feature.get("geometry", {})
    coords = geom.get("coordinates")
    if not coords:
        return None
    try:
        if geom.get("type") == "Polygon":
            flat = [pt for ring in coords for pt in ring]
        else:
            flat = [pt for poly in coords for ring in poly for pt in ring]
        lons = [p[0] for p in flat]
        lats = [p[1] for p in flat]
        return (min(lons), min(lats), max(lons), max(lats))
    except (IndexError, TypeError):
        return None


def record_district_passes(
    district: DistrictAOI,
    commodity: str = "rice",
    lookback_days: int = 90,
    max_cloud_cover: float = 30.0,
    min_coverage: float = 0.5,
    wind_speed_ms: float = DEFAULT_WIND_SPEED_MS,
    methane_threshold_kg_h: float = DEFAULT_METHANE_THRESHOLD_KG_H,
    thermal_tai_threshold: float = DEFAULT_THERMAL_TAI_THRESHOLD,
    out_side: int = DEFAULT_OUT_SIDE,
) -> list[dict[str, Any]]:
    """Query all district-covering Sentinel-2 passes and record one per pass."""
    dt_range = _dynamic_datetime_range(lookback_days=lookback_days)
    district_bbox = district.bbox

    try:
        page = _post_json(
            ELEMENT84_STAC_SEARCH_URL,
            {
                "bbox": list(district_bbox),
                "collections": ["sentinel-2-l2a"],
                "datetime": dt_range,
                "limit": 100,
                "query": {"eo:cloud_cover": {"lt": max_cloud_cover}},
            },
            timeout_s=25.0,
        )
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
        return []

    seen: set[tuple[str, str]] = set()
    records: list[dict[str, Any]] = []
    for feat in page.get("features", []):
        fb = _feature_bbox(feat)
        if fb is None:
            continue
        cov = _coverage_fraction(fb, district_bbox)
        if cov < min_coverage:
            continue
        dt = feat.get("properties", {}).get("datetime", "")
        tile = feat.get("properties", {}).get(
            "grid:code", feat.get("id", "")
        )
        key = (tile, dt)
        if key in seen:
            continue
        seen.add(key)

        bands = _read_district_bands(feat, district_bbox, out_side=out_side)
        if bands is None:
            records.append({
                "datetime": dt,
                "status": "band_read_failed",
                "coverage_fraction": round(cov, 3),
                "civilian_use_only": CIVILIAN_USE_ONLY,
            })
            continue

        analysis = analyze_district_bands(
            bands,
            wind_speed_ms=wind_speed_ms,
            methane_threshold_kg_h=methane_threshold_kg_h,
            thermal_tai_threshold=thermal_tai_threshold,
        )
        analysis["datetime"] = dt
        analysis["scene_id"] = feat.get("id", "")
        analysis["cloud_cover"] = feat.get("properties", {}).get(
            "eo:cloud_cover"
        )
        analysis["coverage_fraction"] = round(cov, 3)
        analysis["civilian_use_only"] = CIVILIAN_USE_ONLY
        records.append(analysis)

    records.sort(key=lambda r: r["datetime"])
    return records


# ---------------------------------------------------------------------------
# Aggregation + variance test
# ---------------------------------------------------------------------------


def _month_key(iso: str) -> str:
    return datetime.fromisoformat(
        iso.replace("Z", "+00:00")
    ).strftime("%Y-%m")


def _quarter_key(iso: str) -> str:
    dt = datetime.fromisoformat(iso.replace("Z", "+00:00"))
    q = (dt.month - 1) // 3 + 1
    return f"{dt.year}-Q{q}"


def _wilson_hilferty_chi2(df: int, z: float = 1.645) -> float:
    """Approximate chi-square quantile."""
    if df <= 0:
        return 0.0
    term = 1.0 - 2.0 / (9.0 * df) + z * math.sqrt(2.0 / (9.0 * df))
    return df * (max(0.0, term) ** 3)


def variance_test(records: list[dict[str, Any]]) -> dict[str, Any]:
    """
    Chi-square test: does the observed variance of district-mean dR across
    passes exceed within-pass sensor noise?
    """
    import numpy as np

    valid = [r for r in records if r.get("status") == "ok"]
    n = len(valid)
    if n < 4:
        return {
            "status": "insufficient_passes",
            "n_passes": n,
            "interpretation": "need >= 4 usable passes for the test",
        }

    means = np.array(
        [r["district_mean_dr"] for r in valid], dtype=np.float64
    )
    stds = np.array(
        [r["district_std_dr"] for r in valid], dtype=np.float64
    )
    n_pix = np.array(
        [r["n_valid_pixels"] for r in valid], dtype=np.float64
    )

    sigma_means = stds / np.sqrt(n_pix)
    expected_var = float(np.mean(sigma_means ** 2))
    observed_var = float(np.var(means, ddof=1))

    if expected_var <= 0.0:
        return {"status": "degenerate_expected_var", "n_passes": n}

    chi2 = (n - 1) * observed_var / expected_var
    df = n - 1
    chi2_crit = _wilson_hilferty_chi2(df, z=1.645)

    return {
        "status": "ok",
        "n_passes": n,
        "observed_var": round(observed_var, 10),
        "expected_var_from_noise": round(expected_var, 10),
        "chi2_statistic": round(chi2, 3),
        "chi2_critical_95pct": round(chi2_crit, 3),
        "variance_detected": chi2 > chi2_crit,
        "interpretation": (
            "real temporal variability detected"
            if chi2 > chi2_crit
            else "consistent with constant source + sensor noise"
        ),
    }


def aggregate_district_records(
    records: list[dict[str, Any]],
    methane_threshold_kg_h: float = DEFAULT_METHANE_THRESHOLD_KG_H,
) -> dict[str, Any]:
    """Monthly / quarterly / annual aggregation plus the variance test."""
    ok = [r for r in records if r.get("status") == "ok"]
    if not ok:
        return {
            "status": "no_usable_passes",
            "variance_test": variance_test(records),
            "civilian_use_only": CIVILIAN_USE_ONLY,
            "use_restriction": USE_RESTRICTION,
        }

    monthly: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in ok:
        monthly[_month_key(r["datetime"])].append(r)

    monthly_rows: list[dict[str, Any]] = []
    for m in sorted(monthly):
        recs = monthly[m]
        q_vals = [float(r["district_total_q_kg_h"]) for r in recs]
        mq_vals = [
            float(r["methane_q_kg_h"]) for r in recs
            if r.get("methane_q_kg_h") is not None
        ]
        monthly_rows.append({
            "month": m,
            "passes": len(recs),
            "mean_district_q_kg_h": round(sum(q_vals) / len(q_vals), 1),
            "max_district_q_kg_h": round(max(q_vals), 1),
            "methane_detections": sum(
                1 for r in recs if r.get("methane_detected")
            ),
            "max_methane_q_kg_h": round(max(mq_vals), 1) if mq_vals else 0.0,
            "thermal_anomalies": sum(
                1 for r in recs if r.get("thermal_anomaly_detected")
            ),
            "glint_passes": sum(
                1 for r in recs if r.get("sun_glint_suspected")
            ),
            "mean_cropland_ha": round(
                sum(r["cropland_ha"] for r in recs) / len(recs), 1
            ),
            "mean_rice_likelihood_ha": round(
                sum(r["rice_likelihood_ha"] for r in recs) / len(recs), 1
            ),
            "mean_shade_canopy_ha": round(
                sum(r["shade_canopy_ha"] for r in recs) / len(recs), 1
            ),
            "mean_ndvi": round(
                sum(r["ndvi_mean"] for r in recs) / len(recs), 4
            ),
        })

    baseline: dict[int, list[float]] = defaultdict(list)
    for row in monthly_rows:
        m_num = int(row["month"].split("-")[1])
        baseline[m_num].append(row["mean_district_q_kg_h"])
    baseline_mean = {
        m: sum(v) / len(v) for m, v in baseline.items() if v
    }
    for row in monthly_rows:
        m_num = int(row["month"].split("-")[1])
        base = baseline_mean.get(m_num)
        row["prior_mean_district_q_kg_h"] = round(base, 1) if base else None
        row["divergence_from_monthly_mean"] = (
            round((row["mean_district_q_kg_h"] - base) / base, 3)
            if base and base > 0 else None
        )

    q_buckets: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in ok:
        q_buckets[_quarter_key(r["datetime"])].append(r)
    quarterly_rows: list[dict[str, Any]] = []
    for q in sorted(q_buckets):
        recs = q_buckets[q]
        qv = [float(r["district_total_q_kg_h"]) for r in recs]
        quarterly_rows.append({
            "quarter": q,
            "passes": len(recs),
            "mean_district_q_kg_h": round(sum(qv) / len(qv), 1),
            "methane_detections": sum(
                1 for r in recs if r.get("methane_detected")
            ),
            "thermal_anomalies": sum(
                1 for r in recs if r.get("thermal_anomaly_detected")
            ),
        })

    a_buckets: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for r in ok:
        y = datetime.fromisoformat(
            r["datetime"].replace("Z", "+00:00")
        ).year
        a_buckets[y].append(r)
    annual_rows: list[dict[str, Any]] = []
    for y in sorted(a_buckets):
        recs = a_buckets[y]
        qv = [float(r["district_total_q_kg_h"]) for r in recs]
        annual_rows.append({
            "year": y,
            "passes": len(recs),
            "mean_district_q_kg_h": round(sum(qv) / len(qv), 1),
            "methane_detections": sum(
                1 for r in recs if r.get("methane_detected")
            ),
            "thermal_anomalies": sum(
                1 for r in recs if r.get("thermal_anomaly_detected")
            ),
        })

    return {
        "status": "ok",
        "methane_threshold_kg_h": methane_threshold_kg_h,
        "total_passes": len(ok),
        "total_methane_detections": sum(
            1 for r in ok if r.get("methane_detected")
        ),
        "total_thermal_anomalies": sum(
            1 for r in ok if r.get("thermal_anomaly_detected")
        ),
        "total_glint_passes": sum(
            1 for r in ok if r.get("sun_glint_suspected")
        ),
        "monthly": monthly_rows,
        "quarterly": quarterly_rows,
        "annual": annual_rows,
        "variance_test": variance_test(records),
        "civilian_use_only": CIVILIAN_USE_ONLY,
        "use_restriction": USE_RESTRICTION,
    }


# ---------------------------------------------------------------------------
# Compliance flags
# ---------------------------------------------------------------------------


def compliance_flags(
    agg: dict[str, Any],
    commodity: str,
    profile: dict[str, Any],
    methane_threshold_kg_h: float = DEFAULT_METHANE_THRESHOLD_KG_H,
) -> list[str]:
    flags: list[str] = []

    det = agg.get("total_methane_detections", 0)
    if det >= 2:
        flags.append("METHANE_PLUME_REPEAT: multiple cold methane plumes")
    elif det == 1:
        flags.append("METHANE_PLUME_SINGLE: one cold methane plume")

    thermal = agg.get("total_thermal_anomalies", 0)
    if thermal >= 1:
        flags.append(
            f"THERMAL_ANOMALY: {thermal} pass(es) with active fire/flare "
            f"(TAI > {DEFAULT_THERMAL_TAI_THRESHOLD})"
        )

    if profile.get("expected_methane_density_kg_ha_h", 0.0) > 0:
        monthly_q = [
            m["mean_district_q_kg_h"] for m in agg.get("monthly", [])
        ]
        if monthly_q:
            mx = max(monthly_q)
            if mx >= 2.0 * methane_threshold_kg_h:
                flags.append(
                    f"METHANE_HIGH: district Q peak {mx:.0f} kg/h "
                    f">= {2*methane_threshold_kg_h:.0f}"
                )
            elif mx >= methane_threshold_kg_h:
                flags.append(
                    f"METHANE_ELEVATED: district Q peak {mx:.0f} kg/h "
                    f">= {methane_threshold_kg_h:.0f}"
                )

    vt = agg.get("variance_test", {})
    if vt.get("variance_detected"):
        flags.append(
            f"VARIANCE_DETECTED: chi2={vt['chi2_statistic']} > "
            f"crit={vt['chi2_critical_95pct']}"
        )

    monthly = agg.get("monthly", [])
    if monthly:
        ndvi_vals = [
            m["mean_ndvi"] for m in monthly
            if m.get("mean_ndvi") is not None
        ]
        if ndvi_vals and max(ndvi_vals) > 0.65 and min(ndvi_vals) < 0.35:
            flags.append(
                "EUDR_DEFORESTATION: NDVI crossed forest/non-forest threshold"
            )

    return flags


def district_decision(flags: list[str], commodity: str) -> str:
    if any(
        f.startswith(("METHANE_PLUME_REPEAT", "METHANE_HIGH")) for f in flags
    ):
        return "NON_COMPLIANT"
    if any(
        f.startswith(
            ("EUDR_DEFORESTATION", "METHANE_ELEVATED", "THERMAL_ANOMALY")
        )
        for f in flags
    ):
        return "CONDITIONAL"
    if any(
        f.startswith(("VARIANCE_DETECTED", "METHANE_PLUME_SINGLE"))
        for f in flags
    ):
        return "CONDITIONAL"
    return "COMPLIANT"


# ---------------------------------------------------------------------------
# Top-level entry point
# ---------------------------------------------------------------------------


def build_district_underwriting(
    district: DistrictAOI,
    commodity: str = "rice",
    lookback_days: int = 90,
    max_cloud_cover: float = 30.0,
    min_coverage: float = 0.5,
    wind_speed_ms: float = DEFAULT_WIND_SPEED_MS,
    methane_threshold_kg_h: float = DEFAULT_METHANE_THRESHOLD_KG_H,
    thermal_tai_threshold: float = DEFAULT_THERMAL_TAI_THRESHOLD,
    fetch_data: bool = True,
) -> dict[str, Any]:
    """End-to-end district-scale underwriting for one commodity."""
    now_utc = datetime.now(timezone.utc)
    profile = DISTRICT_PROFILES.get(commodity, DISTRICT_PROFILES["rice"])

    out: dict[str, Any] = {
        "schema": SCHEMA_NAME,
        "schema_version": SCHEMA_VERSION,
        "status": "skipped",
        "source": SOFTWARE_NAME,
        "queried_at_utc": now_utc.isoformat(),
        "commodity": commodity,
        "district_area_ha": round(district.area_ha, 1),
        "min_district_ha_recommended": profile["min_district_ha"],
        "lookback_days": lookback_days,
        "civilian_use_only": CIVILIAN_USE_ONLY,
        "use_restriction": USE_RESTRICTION,
        "provenance": {
            "software": SOFTWARE_NAME,
            "software_version": SOFTWARE_VERSION,
        },
        "sensor_overrides": {},
    }

    if district.area_ha < profile["min_district_ha"]:
        out["status"] = "district_too_small_for_commodity"
        out["note"] = (
            f"District {district.area_ha:.0f} ha < "
            f"{profile['min_district_ha']} ha recommended for "
            f"{commodity}; detection floor may be unreachable."
        )
        return out

    if not fetch_data:
        out["status"] = "skipped_by_flag"
        return out

    try:
        import numpy  # noqa: F401
        import rasterio  # noqa: F401
    except ImportError:
        out["status"] = "optional_deps_missing"
        return out

    records = record_district_passes(
        district,
        commodity=commodity,
        lookback_days=lookback_days,
        max_cloud_cover=max_cloud_cover,
        min_coverage=min_coverage,
        wind_speed_ms=wind_speed_ms,
        methane_threshold_kg_h=methane_threshold_kg_h,
        thermal_tai_threshold=thermal_tai_threshold,
    )
    if not records:
        out["status"] = "no_passes"
        return out

    agg = aggregate_district_records(
        records, methane_threshold_kg_h=methane_threshold_kg_h
    )
    flags = compliance_flags(
        agg, commodity, profile,
        methane_threshold_kg_h=methane_threshold_kg_h,
    )
    decision = district_decision(flags, commodity)

    out.update({
        "status": "ok" if agg.get("status") == "ok" else agg.get("status"),
        "record_count": len(records),
        "aggregate": agg,
        "compliance_flags": flags,
        "underwriting_decision": decision,
    })

    overrides: dict[str, Any] = {
        "district_area_ha": round(district.area_ha, 1),
        "district_compliance_decision": decision,
    }
    if agg.get("monthly"):
        last = agg["monthly"][-1]
        overrides["district_last_month_q_kg_h"] = (
            last["mean_district_q_kg_h"]
        )
        overrides["district_last_month_cropland_ha"] = (
            last["mean_cropland_ha"]
        )
        overrides["district_last_month_ndvi"] = last["mean_ndvi"]
        if commodity == "rice":
            overrides["district_last_month_rice_likelihood_ha"] = (
                last["mean_rice_likelihood_ha"]
            )
        if commodity in ("coffee", "cocoa"):
            overrides["district_last_month_shade_canopy_ha"] = (
                last["mean_shade_canopy_ha"]
            )
    vt = agg.get("variance_test", {})
    if vt.get("status") == "ok":
        overrides["district_variance_detected"] = vt["variance_detected"]
    out["sensor_overrides"] = overrides
    return out


# Back-compat alias — JANUS callers continue to work.
build_district_methane_underwriting = build_district_underwriting


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _cmd_record(args: argparse.Namespace) -> None:
    center = GeoCoordinate(
        latitude=args.lat, longitude=args.lon, radius_m=args.radius_m,
    )
    district = DistrictAOI(center=center)
    records = record_district_passes(
        district,
        commodity=args.commodity,
        lookback_days=args.lookback_days,
        max_cloud_cover=args.max_cloud_cover,
        wind_speed_ms=args.wind_speed,
        methane_threshold_kg_h=args.threshold,
        thermal_tai_threshold=args.thermal_threshold,
    )
    text = "\n".join(json.dumps(r, default=str) for r in records)
    if args.output:
        Path(args.output).write_text(text + "\n", encoding="utf-8")
    else:
        sys.stdout.write(text + "\n")


def _cmd_underwrite(args: argparse.Namespace) -> None:
    path = Path(args.input)
    if not path.exists():
        raise SystemExit(f"Pass log not found: {path}")
    records = [
        json.loads(line)
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    agg = aggregate_district_records(
        records, methane_threshold_kg_h=args.threshold
    )
    profile = DISTRICT_PROFILES.get(
        args.commodity, DISTRICT_PROFILES["rice"]
    )
    flags = compliance_flags(
        agg, args.commodity, profile,
        methane_threshold_kg_h=args.threshold,
    )
    payload = {
        "commodity": args.commodity,
        "aggregate": agg,
        "compliance_flags": flags,
        "underwriting_decision": district_decision(flags, args.commodity),
        "civilian_use_only": CIVILIAN_USE_ONLY,
        "use_restriction": USE_RESTRICTION,
    }
    text = json.dumps(payload, indent=2, default=str)
    if args.output:
        Path(args.output).write_text(text, encoding="utf-8")
    else:
        print(text)


def main() -> None:
    p = argparse.ArgumentParser(
        description=(
            "District-scale environmental compliance underwriter. Detects "
            "cold methane venting and active fires/flares in the same pass, "
            "handles open-water sun-glint. Civilian environmental use only."
        )
    )
    sub = p.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("record", help="Record one line per Sentinel-2 pass")
    r.add_argument("--lat", type=float, required=True)
    r.add_argument("--lon", type=float, required=True)
    r.add_argument(
        "--radius-m", type=float, default=5000.0,
        help="District radius (m); 5000 = ~7,850 ha",
    )
    r.add_argument(
        "--commodity", type=str, default="rice",
        choices=list(DISTRICT_PROFILES),
    )
    r.add_argument("--lookback-days", type=int, default=90)
    r.add_argument("--max-cloud-cover", type=float, default=30.0)
    r.add_argument("--wind-speed", type=float, default=DEFAULT_WIND_SPEED_MS)
    r.add_argument(
        "--threshold", type=float, default=DEFAULT_METHANE_THRESHOLD_KG_H
    )
    r.add_argument(
        "--thermal-threshold", type=float,
        default=DEFAULT_THERMAL_TAI_THRESHOLD,
    )
    r.add_argument("--output", type=str, default=None, help="JSONL pass log")
    r.set_defaults(func=_cmd_record)

    u = sub.add_parser(
        "underwrite",
        help="Aggregate a pass log to monthly / quarterly / annual",
    )
    u.add_argument("--input", type=str, required=True)
    u.add_argument(
        "--commodity", type=str, default="rice",
        choices=list(DISTRICT_PROFILES),
    )
    u.add_argument(
        "--threshold", type=float, default=DEFAULT_METHANE_THRESHOLD_KG_H
    )
    u.add_argument("--output", type=str, default=None)
    u.set_defaults(func=_cmd_underwrite)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()