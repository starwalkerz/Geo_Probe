"""
domains.methane_plume

Parcel-scale methane plume monitoring on a ~500 x 500 m AOI, aggregated to
underwriting-ready monthly / quarterly / annual statistics.

Independent of any downstream application. Uses `geo_probe` only for
`GeoCoordinate`, STAC search helpers, and `INVALID_SCL_CLASSES`. All SWIR
reads and reflectance scaling are local to this module because the plume
retrieval needs raw B11/B12 with Sentinel-2 processing-baseline DN offset
correction, which is deliberately not exposed by the core's index path.

Schema: geo-probe.methane-plume / 1.0.0

Detection limit: ~1,000–5,000 kg CH4/h (super-emitters only). This is NOT a
continuous emissions monitor — absence of a plume is not zero emissions.

Usage (CLI):
    python -m domains.methane_plume record --lat -0.4167 --lon 36.9500
    python -m domains.methane_plume underwrite --input passes.jsonl
"""

from __future__ import annotations

import argparse
import json
import sys
import urllib.error
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from typing import Any

from geo_probe import (
    ELEMENT84_STAC_SEARCH_URL,
    GeoCoordinate,
    _dynamic_datetime_range,
    _post_json,
)

SCHEMA_NAME = "geo-probe.methane-plume"
SCHEMA_VERSION = "1.0.0"
SOFTWARE_NAME = "geo-probe-methane-plume"
SOFTWARE_VERSION = "1.0.0"

# Physical / retrieval constants
S2_PIXEL_M = 20.0
PIXEL_AREA_M2 = S2_PIXEL_M * S2_PIXEL_M
DEFAULT_DETECTION_THRESHOLD_KG_H = 2000.0
IME_FLUX_COEFF = 0.133  # empirical; see module docstring
DEFAULT_WIND_SPEED_MS = 3.0
MIN_PLUME_PIXELS = 4


# ---------------------------------------------------------------------------
# SWIR patch read with DN-offset correction
# ---------------------------------------------------------------------------


def _read_swir_patch(
    scene_feature: dict[str, Any],
    bbox_4326: tuple[float, float, float, float],
    out_side: int = 128,
) -> dict[str, Any] | None:
    """Read aligned B11 (SWIR1), B12 (SWIR2), B08 (NIR) with DN correction."""
    import numpy as np
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.warp import transform_bounds
    from rasterio.windows import from_bounds

    assets = scene_feature.get("assets", {})
    needed = ("swir16", "swir22", "nir")
    if not all(k in assets and "href" in assets[k] for k in needed):
        return None

    # ESA processing baseline >= 04.00 adds a +1000 DN radiometric offset.
    props = scene_feature.get("properties", {})
    try:
        baseline = float(props.get("s2:processing_baseline", "04.00"))
    except (ValueError, TypeError):
        baseline = 4.0
    dn_offset = 1000.0 if baseline >= 4.0 else 0.0

    side = max(32, min(256, out_side))
    try:
        with rasterio.Env(
            GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
            CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
        ):
            with rasterio.open(assets["nir"]["href"]) as nir_ds:
                dst_bounds = transform_bounds(
                    "EPSG:4326", nir_ds.crs, *bbox_4326
                )
                win = (
                    from_bounds(*dst_bounds, transform=nir_ds.transform)
                    .round_offsets()
                    .round_lengths()
                )
                nir_dn = nir_ds.read(
                    1, window=win, out_shape=(side, side),
                    resampling=Resampling.bilinear,
                ).astype(np.float32)

            def _band(key: str) -> Any:
                with rasterio.open(assets[key]["href"]) as ds:
                    b = transform_bounds("EPSG:4326", ds.crs, *bbox_4326)
                    w = (
                        from_bounds(*b, transform=ds.transform)
                        .round_offsets()
                        .round_lengths()
                    )
                    dn = ds.read(
                        1, window=w, out_shape=(side, side),
                        resampling=Resampling.bilinear,
                    ).astype(np.float32)
                return np.clip((dn - dn_offset) / 10_000.0, 0.0, None)

            return {
                "b11": _band("swir16"),
                "b12": _band("swir22"),
                "nir": np.clip((nir_dn - dn_offset) / 10_000.0, 0.0, None),
            }
    except Exception:
        return None


# ---------------------------------------------------------------------------
# Single-pass plume retrieval
# ---------------------------------------------------------------------------


def compute_methane_plume(
    bands: dict[str, Any],
    wind_speed_ms: float = DEFAULT_WIND_SPEED_MS,
) -> dict[str, Any]:
    """B11/B12 ratio anomaly → plume mask → integrated mass enhancement → Q."""
    import numpy as np

    b11 = bands["b11"]
    b12 = bands["b12"]
    nir = bands["nir"]
    eps = 1e-6

    ratio = b12 / (b11 + eps)
    surface_ok = (b11 > 0.05) & (b12 > 0.02) & (nir > 0.05)
    ndvi = (nir - b11) / (nir + b11 + eps)
    surface_ok &= ndvi < 0.5

    if int(np.sum(surface_ok)) < 16:
        return {
            "detected": False, "plume_pixels": 0, "mean_dr": 0.0,
            "q_kg_h": None, "status": "insufficient_valid_surface",
        }

    valid_ratio = ratio[surface_ok]
    background = float(np.median(valid_ratio))
    mad = float(np.median(np.abs(valid_ratio - background))) + 1e-9

    dr = ratio - background
    plume_mask = surface_ok & (dr > max(0.01, 4.0 * mad))
    n_plume = int(np.sum(plume_mask))
    if n_plume < MIN_PLUME_PIXELS:
        return {
            "detected": False, "plume_pixels": n_plume,
            "mean_dr": round(
                float(np.mean(dr[plume_mask])) if n_plume else 0.0, 5
            ),
            "q_kg_h": None, "status": "below_detection",
        }

    mean_dr = float(np.mean(dr[plume_mask]))
    plume_area_m2 = n_plume * PIXEL_AREA_M2
    q = IME_FLUX_COEFF * mean_dr * plume_area_m2 * wind_speed_ms

    return {
        "detected": True,
        "plume_pixels": n_plume,
        "plume_area_ha": round(plume_area_m2 / 10_000.0, 3),
        "mean_dr": round(mean_dr, 5),
        "q_kg_h": round(float(q), 1),
        "status": "detected",
    }


def record_one_pass(
    coord: GeoCoordinate,
    pass_datetime: str,
    scene_feature: dict[str, Any],
    bbox_4326: tuple[float, float, float, float],
    wind_speed_ms: float = DEFAULT_WIND_SPEED_MS,
    detection_threshold_kg_h: float = DEFAULT_DETECTION_THRESHOLD_KG_H,
) -> dict[str, Any]:
    """Build a single pass record from one Sentinel-2 scene."""
    bands = _read_swir_patch(scene_feature, bbox_4326)
    if bands is None:
        return {
            "datetime": pass_datetime, "status": "swir_read_failed",
            "detected": False, "q_kg_h": None,
        }
    plume = compute_methane_plume(bands, wind_speed_ms)
    q = plume.get("q_kg_h")
    above = q is not None and q >= detection_threshold_kg_h
    return {
        "datetime": pass_datetime,
        "status": plume["status"],
        "detected": bool(plume["detected"]),
        "above_detection_threshold": above,
        "detection_threshold_kg_h": detection_threshold_kg_h,
        "plume_pixels": plume.get("plume_pixels", 0),
        "plume_area_ha": plume.get("plume_area_ha"),
        "mean_dr": plume.get("mean_dr", 0.0),
        "q_kg_h": q,
        "wind_speed_ms": wind_speed_ms,
    }


# ---------------------------------------------------------------------------
# Adapter 1 — PassRecorder
# ---------------------------------------------------------------------------


def record_passes(
    coord: GeoCoordinate,
    lookback_days: int = 30,
    max_cloud_cover: float = 30.0,
    wind_speed_ms: float = DEFAULT_WIND_SPEED_MS,
    detection_threshold_kg_h: float = DEFAULT_DETECTION_THRESHOLD_KG_H,
    plume_search_radius_m: float = 2000.0,
) -> list[dict[str, Any]]:
    """
    Query all Sentinel-2 L2A passes over a search box larger than the parcel
    (so downwind plumes are captured), and emit one JSONL record per pass.
    """
    search_coord = GeoCoordinate(
        coord.latitude, coord.longitude, radius_m=plume_search_radius_m,
    )
    dt_range = _dynamic_datetime_range(lookback_days=lookback_days)
    bbox = search_coord.to_bbox()

    try:
        page = _post_json(
            ELEMENT84_STAC_SEARCH_URL,
            {
                "bbox": list(bbox),
                "collections": ["sentinel-2-l2a"],
                "datetime": dt_range,
                "limit": 100,
                "query": {"eo:cloud_cover": {"lt": max_cloud_cover}},
            },
            timeout_s=20.0,
        )
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
        return []

    records: list[dict[str, Any]] = []
    for feat in page.get("features", []):
        dt_str = feat.get("properties", {}).get("datetime", "")
        if not dt_str:
            continue
        rec = record_one_pass(
            coord, dt_str, feat, bbox,
            wind_speed_ms=wind_speed_ms,
            detection_threshold_kg_h=detection_threshold_kg_h,
        )
        rec["scene_id"] = feat.get("id", "")
        rec["cloud_cover"] = feat.get("properties", {}).get("eo:cloud_cover")
        records.append(rec)

    records.sort(key=lambda r: r["datetime"])
    return records


# ---------------------------------------------------------------------------
# Adapter 2 — UnderwritingAggregator
# ---------------------------------------------------------------------------


def _month_key(iso_dt: str) -> str:
    return datetime.fromisoformat(
        iso_dt.replace("Z", "+00:00")
    ).strftime("%Y-%m")


def _quarter_key(iso_dt: str) -> str:
    dt = datetime.fromisoformat(iso_dt.replace("Z", "+00:00"))
    q = (dt.month - 1) // 3 + 1
    return f"{dt.year}-Q{q}"


def aggregate_pass_records(
    records: list[dict[str, Any]],
    detection_threshold_kg_h: float = DEFAULT_DETECTION_THRESHOLD_KG_H,
) -> dict[str, Any]:
    """
    Aggregate pass records to monthly / quarterly / annual rows with
    divergence vs. same-month baseline.

    A pass with no plume contributes zero to the monthly mean (correct
    underwriting treatment: no plume != zero emissions).
    """
    monthly_buckets: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in records:
        monthly_buckets[_month_key(r["datetime"])].append(r)

    monthly_rows: list[dict[str, Any]] = []
    for month in sorted(monthly_buckets):
        recs = monthly_buckets[month]
        detections = [r for r in recs if r.get("detected")]
        q_values = [
            float(r["q_kg_h"]) for r in detections
            if r.get("q_kg_h") is not None
        ]
        monthly_rows.append({
            "month": month,
            "passes": len(recs),
            "detections": len(detections),
            "detection_frequency": round(
                len(detections) / max(1, len(recs)), 3
            ),
            "mean_q_kg_h": (
                round(sum(q_values) / len(q_values), 1)
                if q_values else 0.0
            ),
            "max_q_kg_h": round(max(q_values), 1) if q_values else 0.0,
            "above_threshold_count": sum(
                1 for r in recs if r.get("above_detection_threshold")
            ),
        })

    baseline: dict[int, list[float]] = defaultdict(list)
    for row in monthly_rows:
        m = int(row["month"].split("-")[1])
        baseline[m].append(row["mean_q_kg_h"])
    baseline_mean = {m: (sum(v) / len(v)) for m, v in baseline.items() if v}

    for row in monthly_rows:
        m = int(row["month"].split("-")[1])
        base = baseline_mean.get(m)
        row["baseline_monthly_mean_kg_h"] = round(base, 1) if base else None
        row["divergence_from_monthly_mean"] = (
            round((row["mean_q_kg_h"] - base) / base, 3)
            if base and base > 0 else None
        )

    # Quarterly
    q_buckets: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in records:
        q_buckets[_quarter_key(r["datetime"])].append(r)
    quarterly_rows: list[dict[str, Any]] = []
    for q in sorted(q_buckets):
        recs = q_buckets[q]
        dets = [r for r in recs if r.get("detected")]
        qv = [
            float(r["q_kg_h"]) for r in dets
            if r.get("q_kg_h") is not None
        ]
        quarterly_rows.append({
            "quarter": q,
            "passes": len(recs),
            "detections": len(dets),
            "mean_q_kg_h": round(sum(qv) / len(qv), 1) if qv else 0.0,
            "max_q_kg_h": round(max(qv), 1) if qv else 0.0,
        })

    # Annual
    a_buckets: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for r in records:
        y = datetime.fromisoformat(
            r["datetime"].replace("Z", "+00:00")
        ).year
        a_buckets[y].append(r)
    annual_rows: list[dict[str, Any]] = []
    for y in sorted(a_buckets):
        recs = a_buckets[y]
        dets = [r for r in recs if r.get("detected")]
        qv = [
            float(r["q_kg_h"]) for r in dets
            if r.get("q_kg_h") is not None
        ]
        annual_rows.append({
            "year": y,
            "passes": len(recs),
            "detections": len(dets),
            "mean_q_kg_h": round(sum(qv) / len(qv), 1) if qv else 0.0,
            "max_q_kg_h": round(max(qv), 1) if qv else 0.0,
        })

    return {
        "status": "ok" if records else "no_passes",
        "detection_threshold_kg_h": detection_threshold_kg_h,
        "total_passes": len(records),
        "total_detections": sum(
            1 for r in records if r.get("detected")
        ),
        "monthly": monthly_rows,
        "quarterly": quarterly_rows,
        "annual": annual_rows,
    }


def underwriting_flags(agg: dict[str, Any]) -> dict[str, Any]:
    """Map aggregated plume data to underwriting flags."""
    flags: dict[str, Any] = {}
    total_det = agg.get("total_detections", 0)
    above = sum(
        row.get("above_threshold_count", 0)
        for row in agg.get("monthly", [])
    )
    if above >= 2:
        flags["methane_status"] = "CRITICAL_REPEAT_SUPER_EMITTER"
    elif above == 1:
        flags["methane_status"] = "ELEVATED_SINGLE_SUPER_EMITTER"
    elif total_det > 0:
        flags["methane_status"] = "PLUME_DETECTED_BELOW_THRESHOLD"
    else:
        flags["methane_status"] = "NO_PLUME_ABOVE_DETECTION_LIMIT"

    diverged = [
        row["month"]
        for row in agg.get("monthly", [])
        if row.get("divergence_from_monthly_mean") is not None
        and row["divergence_from_monthly_mean"] > 2.0
    ]
    if diverged:
        flags["divergent_months"] = diverged
    return flags


# ---------------------------------------------------------------------------
# Top-level entry point
# ---------------------------------------------------------------------------


def build_methane_plume_underwriting(
    coord: GeoCoordinate,
    lookback_days: int = 30,
    max_cloud_cover: float = 30.0,
    wind_speed_ms: float = DEFAULT_WIND_SPEED_MS,
    detection_threshold_kg_h: float = DEFAULT_DETECTION_THRESHOLD_KG_H,
    fetch_data: bool = True,
) -> dict[str, Any]:
    """
    End-to-end parcel-scale methane underwriting: record all passes, aggregate,
    emit flags and a standalone result with schema metadata.
    """
    from datetime import timezone
    now_utc = datetime.now(timezone.utc)

    out: dict[str, Any] = {
        "schema": SCHEMA_NAME,
        "schema_version": SCHEMA_VERSION,
        "status": "skipped",
        "source": SOFTWARE_NAME,
        "queried_at_utc": now_utc.isoformat(),
        "coordinate": {
            "latitude": coord.latitude,
            "longitude": coord.longitude,
            "radius_m": coord.radius_m,
            "label": coord.label,
        },
        "query": {
            "lookback_days": lookback_days,
            "max_cloud_cover": max_cloud_cover,
            "wind_speed_ms": wind_speed_ms,
            "detection_threshold_kg_h": detection_threshold_kg_h,
        },
        "provenance": {
            "software": SOFTWARE_NAME,
            "software_version": SOFTWARE_VERSION,
            "detection_limit_note": (
                "~1,000-5,000 kg CH4/h (super-emitters only). Not a "
                "continuous emissions monitor; absence of a plume is not "
                "zero emissions."
            ),
        },
        "sensor_overrides": {},
    }
    if not fetch_data:
        out["status"] = "skipped_by_flag"
        return out

    try:
        import numpy  # noqa: F401
        import rasterio  # noqa: F401
    except ImportError:
        out["status"] = "optional_deps_missing"
        return out

    records = record_passes(
        coord,
        lookback_days=lookback_days,
        max_cloud_cover=max_cloud_cover,
        wind_speed_ms=wind_speed_ms,
        detection_threshold_kg_h=detection_threshold_kg_h,
    )
    if not records:
        out["status"] = "no_passes"
        return out

    agg = aggregate_pass_records(
        records, detection_threshold_kg_h=detection_threshold_kg_h
    )
    flags = underwriting_flags(agg)

    out.update({
        "status": "ok",
        "record_count": len(records),
        "aggregate": agg,
        "underwriting_flags": flags,
    })

    # Normalized sensor_overrides for optional merging into a physical snapshot
    overrides: dict[str, Any] = {
        "methane_status": flags.get("methane_status"),
    }
    if agg.get("monthly"):
        last = agg["monthly"][-1]
        overrides["methane_last_month_mean_q_kg_h"] = last["mean_q_kg_h"]
        overrides["methane_last_month_detections"] = last["detections"]
    out["sensor_overrides"] = overrides
    return out


# Back-compat aliases — JANUS callers continue to work.
build_methane_underwriting = build_methane_plume_underwriting


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _cmd_record(args: argparse.Namespace) -> None:
    coord = GeoCoordinate(args.lat, args.lon, radius_m=250.0)
    records = record_passes(
        coord,
        lookback_days=args.lookback_days,
        max_cloud_cover=args.max_cloud_cover,
        wind_speed_ms=args.wind_speed,
        detection_threshold_kg_h=args.threshold,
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
    agg = aggregate_pass_records(
        records, detection_threshold_kg_h=args.threshold
    )
    agg["underwriting_flags"] = underwriting_flags(agg)
    text = json.dumps(agg, indent=2, default=str)
    if args.output:
        Path(args.output).write_text(text, encoding="utf-8")
    else:
        print(text)


def main() -> None:
    p = argparse.ArgumentParser(
        description=(
            "Parcel-scale Sentinel-2 methane plume underwriting "
            "(super-emitter detection only)."
        )
    )
    sub = p.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("record", help="Record one pass per Sentinel-2 overpass")
    r.add_argument("--lat", type=float, required=True)
    r.add_argument("--lon", type=float, required=True)
    r.add_argument("--lookback-days", type=int, default=30)
    r.add_argument("--max-cloud-cover", type=float, default=30.0)
    r.add_argument("--wind-speed", type=float, default=DEFAULT_WIND_SPEED_MS)
    r.add_argument(
        "--threshold", type=float, default=DEFAULT_DETECTION_THRESHOLD_KG_H
    )
    r.add_argument("--output", type=str, default=None, help="JSONL pass log")
    r.set_defaults(func=_cmd_record)

    u = sub.add_parser(
        "underwrite",
        help="Aggregate pass log to monthly / quarterly / annual",
    )
    u.add_argument("--input", type=str, required=True)
    u.add_argument(
        "--threshold", type=float, default=DEFAULT_DETECTION_THRESHOLD_KG_H
    )
    u.add_argument("--output", type=str, default=None)
    u.set_defaults(func=_cmd_underwrite)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()