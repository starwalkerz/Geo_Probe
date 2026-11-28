"""
geo_probe.agri

Annual rainfall, key-crop harvest estimates, and rainfall-pattern divergence.
Independent of any downstream application; consumes `geo_probe.core` only.

Zero paid APIs. Sentinel-native where possible; free keyless reanalysis
fallback (NASA POWER / Open-Meteo ERA5) when the Sentinel COG path is
unavailable.

Schema: geo-probe.agri / 1.0.0

Outputs (per coordinate):
    rainfall.annual_rainfall_mm
    rainfall.rainfall_seasonality_divergence_index   (CV of monthly precipitation)
    rainfall.monthly_rainfall_mm                     (list of 12)
    harvest_estimates_t_ha: {maize, wheat, rice, soy, coffee, cocoa}
    underwriting_flags:    {water_stress, seasonality, ...}
    sensor_overrides:      flat dict suitable for merging into
                           `build_geo_snapshot(sensor_overrides=...)`

Usage (CLI):
    python -m geo_probe.agri --lat -0.4167 --lon 36.9500 --crops coffee,cocoa

Usage (as enricher for geo_probe.api):
    GEO_PROBE_ENRICHER=geo_probe.agri:enrich python -m geo_probe.api

Caveats
-------
* The yield coefficients are literature-ballpark figures for illustrative
  estimation, not calibrated against any specific cultivar, sowing date,
  management regime or region. Use as a first-order indicator only.
* The seasonality divergence index is a coefficient of variation over
  twelve monthly totals; it is sensitive to a single anomalous month.
"""

from __future__ import annotations

import argparse
import json
import math
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any

from geo_probe.core import (
    GeoCoordinate,
    GeoProbeInputError,
    extract_element84_cog_indices,
)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

SCHEMA_NAME = "geo-probe.agri"
SCHEMA_VERSION = "1.0.0"
SOFTWARE_NAME = "geo-probe"
SOFTWARE_VERSION = "1.0.0"

NASA_POWER_URL = "https://power.larc.nasa.gov/api/temporal/daily/point"
OPEN_METEO_ARCHIVE_URL = "https://archive-api.open-meteo.com/v1/archive"

# Literature-ballpark yield coefficients: yield_t_ha = a + b * cumulative_ndvi
# cumulative_ndvi is the season integral of NDVI (unitless, range ~0-150).
CROP_YIELD_MODELS: dict[str, dict[str, float]] = {
    "maize":  {"a": 0.8, "b": 0.085, "peak_ndvi_min": 0.55, "peak_ndvi_max": 0.85},
    "wheat":  {"a": 0.5, "b": 0.070, "peak_ndvi_min": 0.50, "peak_ndvi_max": 0.80},
    "rice":   {"a": 1.2, "b": 0.075, "peak_ndvi_min": 0.60, "peak_ndvi_max": 0.85},
    "soy":    {"a": 0.4, "b": 0.055, "peak_ndvi_min": 0.45, "peak_ndvi_max": 0.75},
    "coffee": {"a": 0.2, "b": 0.035, "peak_ndvi_min": 0.55, "peak_ndvi_max": 0.80},
    "cocoa":  {"a": 0.1, "b": 0.030, "peak_ndvi_min": 0.55, "peak_ndvi_max": 0.80},
}

# Per-crop growing-season month windows (northern-hemisphere default; reserved
# for future multi-scene compositing).
DEFAULT_SEASON_MONTHS: dict[str, tuple[int, int]] = {
    "maize": (4, 9), "wheat": (3, 7), "rice": (5, 9),
    "soy": (5, 9), "coffee": (1, 12), "cocoa": (1, 12),
}

ALL_CROPS: tuple[str, ...] = tuple(CROP_YIELD_MODELS.keys())


# ---------------------------------------------------------------------------
# 1. Free keyless precipitation (NASA POWER primary, Open-Meteo fallback)
# ---------------------------------------------------------------------------


def fetch_nasa_power_daily_precip(
    lat: float, lon: float, start_date: str, end_date: str,
    timeout_s: float = 15.0,
) -> dict[str, float] | None:
    """Return {YYYYMMDD: mm/day} from NASA POWER (no API key required)."""
    params = urllib.parse.urlencode({
        "parameters": "PRECTOTCORR",
        "community": "AG",
        "longitude": lon,
        "latitude": lat,
        "start": start_date.replace("-", ""),
        "end": end_date.replace("-", ""),
        "format": "JSON",
    })
    url = f"{NASA_POWER_URL}?{params}"
    try:
        with urllib.request.urlopen(url, timeout=timeout_s) as r:
            raw = json.loads(r.read().decode("utf-8"))
        series = raw.get("properties", {}).get("parameter", {}).get("PRECTOTCORR", {})
        if not series:
            return None
        return {k: float(v) for k, v in series.items()}
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, ValueError):
        return None


def fetch_open_meteo_daily_precip(
    lat: float, lon: float, start_date: str, end_date: str,
    timeout_s: float = 15.0,
) -> dict[str, float] | None:
    """Fallback: Open-Meteo ERA5 daily precipitation, no key."""
    params = urllib.parse.urlencode({
        "latitude": lat, "longitude": lon,
        "start_date": start_date, "end_date": end_date,
        "daily": "precipitation_sum",
        "timezone": "UTC",
    })
    try:
        with urllib.request.urlopen(
            f"{OPEN_METEO_ARCHIVE_URL}?{params}", timeout=timeout_s
        ) as r:
            raw = json.loads(r.read().decode("utf-8"))
        times = raw.get("daily", {}).get("time", [])
        vals = raw.get("daily", {}).get("precipitation_sum", [])
        if not times:
            return None
        return {
            t.replace("-", ""): (float(v) if v is not None else 0.0)
            for t, v in zip(times, vals)
        }
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, ValueError):
        return None


def monthly_rainfall_from_daily(daily: dict[str, float]) -> list[float]:
    """Aggregate a {YYYYMMDD: mm} dict into 12 monthly totals (mm)."""
    monthly = [0.0] * 12
    for ymd, mm in daily.items():
        if len(ymd) >= 6:
            month = int(ymd[4:6])
            if 1 <= month <= 12:
                monthly[month - 1] += mm
    return [round(v, 1) for v in monthly]


def annual_and_seasonality(monthly_mm: list[float]) -> dict[str, Any]:
    """Annual total and coefficient-of-variation divergence index."""
    total = sum(monthly_mm)
    if total <= 0:
        return {"annual_rainfall_mm": 0.0, "divergence_index": None, "cv": None}
    mean_month = total / 12.0
    var = sum((m - mean_month) ** 2 for m in monthly_mm) / 12.0
    sd = math.sqrt(var)
    cv = sd / mean_month if mean_month > 0 else None
    return {
        "annual_rainfall_mm": round(total, 1),
        "divergence_index": round(cv, 3) if cv is not None else None,
        "cv": round(cv, 3) if cv is not None else None,
    }


# ---------------------------------------------------------------------------
# 2. Sentinel-2 NDVI sample (via geo_probe core)
# ---------------------------------------------------------------------------


def compute_ndvi_series(
    coord: GeoCoordinate,
    lookback_days: int = 365,
    max_cloud_cover: float = 40.0,
) -> list[dict[str, Any]]:
    """
    Retrieve NDVI samples from geo_probe's Sentinel-2 COG reader.

    Returns `[{datetime, ndvi_mean, scene_id, ...}]` sorted ascending.
    Currently returns at most one sample because
    `extract_element84_cog_indices` selects the single best scene in the
    lookback window; multi-scene compositing is a future extension.
    """
    try:
        import numpy  # noqa: F401
        import rasterio  # noqa: F401
    except ImportError:
        return []

    cog = extract_element84_cog_indices(
        coord,
        lookback_days=lookback_days,
        max_cloud_cover=max_cloud_cover,
    )
    if cog.get("status") != "ok":
        return []

    return [{
        "datetime": cog.get("scene_datetime", ""),
        "ndvi_mean": cog["ndvi_mean"],
        "scene_id": cog.get("scene_id", ""),
        "scene_cloud_cover": cog.get("scene_cloud_cover"),
        "clear_pixel_fraction": cog.get("clear_pixel_fraction"),
    }]


def estimate_yields_from_ndvi(
    ndvi_series: list[dict[str, Any]],
    crop: str,
    season_months: tuple[int, int] | None = None,
) -> dict[str, Any]:
    """
    Ballpark yield_t_ha from a single NDVI sample using the literature
    coefficient for `crop`.

    With only one sample we treat it as a peak-season proxy and apply the
    peak-NDVI branch of the model. `season_months` is reserved for future
    multi-scene compositing; it is not currently used.
    """
    if not ndvi_series:
        return {"status": "no_ndvi"}
    model = CROP_YIELD_MODELS.get(crop)
    if model is None:
        return {"status": f"unknown_crop:{crop}"}

    ndvi = ndvi_series[0]["ndvi_mean"]
    peak_min, peak_max = model["peak_ndvi_min"], model["peak_ndvi_max"]
    # Convert peak NDVI to an approximate cumulative-NDVI equivalent
    # (season length ~ 120 days, triangular profile -> integral ~ 60 * peak).
    cum_ndvi_equiv = 60.0 * max(0.0, ndvi)
    yield_t_ha = model["a"] + model["b"] * cum_ndvi_equiv
    confidence = "high" if peak_min <= ndvi <= peak_max else "low"
    return {
        "crop": crop,
        "peak_ndvi": ndvi,
        "cumulative_ndvi_equiv": round(cum_ndvi_equiv, 1),
        "yield_t_ha": round(max(0.0, yield_t_ha), 2),
        "confidence": confidence,
        "status": "ok",
    }


# ---------------------------------------------------------------------------
# 3. Top-level aggregator
# ---------------------------------------------------------------------------


def build_agri_underwriting(
    coord: GeoCoordinate,
    crops: tuple[str, ...] = ALL_CROPS,
    lookback_days: int = 365,
    max_cloud_cover: float = 40.0,
) -> dict[str, Any]:
    """
    Return annual rainfall, monthly pattern divergence, and ballpark yields.

    Output is vendor-neutral (`geo-probe.agri`) and does not depend on any
    downstream application schema.
    """
    if not isinstance(crops, tuple) or not all(isinstance(c, str) for c in crops):
        raise GeoProbeInputError("crops must be a tuple of strings")
    unknown = [c for c in crops if c not in CROP_YIELD_MODELS]
    if unknown and len(unknown) == len(crops):
        raise GeoProbeInputError(
            f"all requested crops are unknown: {unknown}; "
            f"known: {list(ALL_CROPS)}"
        )

    now = datetime.now(timezone.utc)
    end_date = now.strftime("%Y-%m-%d")
    start_date = (now - timedelta(days=max(365, lookback_days))).strftime("%Y-%m-%d")

    out: dict[str, Any] = {
        "schema": SCHEMA_NAME,
        "schema_version": SCHEMA_VERSION,
        "status": "ok",
        "queried_at_utc": now.isoformat(),
        "coordinate": {
            "latitude": coord.latitude,
            "longitude": coord.longitude,
            "radius_m": coord.radius_m,
            "label": coord.label,
        },
        "crops": list(crops),
        "sensor_overrides": {},
        "provenance": {
            "software": SOFTWARE_NAME,
            "software_version": SOFTWARE_VERSION,
            "sources": [],
        },
    }
    if unknown:
        out["warnings"] = [f"unknown crops skipped: {unknown}"]

    # --- Rainfall ---------------------------------------------------------
    daily = fetch_nasa_power_daily_precip(
        coord.latitude, coord.longitude, start_date, end_date
    )
    rain_source = "nasa_power"
    if not daily:
        daily = fetch_open_meteo_daily_precip(
            coord.latitude, coord.longitude, start_date, end_date
        )
        rain_source = "open_meteo_era5"

    if daily:
        monthly = monthly_rainfall_from_daily(daily)
        agg = annual_and_seasonality(monthly)
        out["rainfall"] = {
            "source": rain_source,
            "annual_rainfall_mm": agg["annual_rainfall_mm"],
            "monthly_rainfall_mm": monthly,
            "rainfall_seasonality_divergence_index": agg["divergence_index"],
        }
        out["provenance"]["sources"].append(rain_source)
        out["sensor_overrides"]["annual_rainfall_mm"] = agg["annual_rainfall_mm"]
        if agg["divergence_index"] is not None:
            out["sensor_overrides"]["rainfall_seasonality_divergence_index"] = (
                agg["divergence_index"]
            )
    else:
        out["rainfall"] = {"status": "no_precip_data"}

    # --- Crop yields (Sentinel-2 NDVI) ------------------------------------
    try:
        import numpy  # noqa: F401
        import rasterio  # noqa: F401
        cog_missing = False
    except ImportError:
        cog_missing = True

    if cog_missing:
        out["harvest_estimates_t_ha"] = {
            "status": "optional_deps_missing",
            "note": "install rasterio and numpy for NDVI-based yield estimation",
        }
        out["ndvi_scene"] = None
    else:
        cog = extract_element84_cog_indices(
            coord,
            lookback_days=lookback_days,
            max_cloud_cover=max_cloud_cover,
        )
        if cog.get("status") != "ok":
            out["harvest_estimates_t_ha"] = {
                "status": "no_ndvi",
                "cog_status": cog.get("status"),
                "cog_error_detail": cog.get("error_detail"),
            }
            out["ndvi_scene"] = None
        else:
            ndvi_series = [{
                "datetime": cog.get("scene_datetime", ""),
                "ndvi_mean": cog["ndvi_mean"],
                "scene_id": cog.get("scene_id", ""),
                "scene_cloud_cover": cog.get("scene_cloud_cover"),
                "clear_pixel_fraction": cog.get("clear_pixel_fraction"),
            }]
            out["ndvi_scene"] = ndvi_series[0]
            out["provenance"]["sources"].append("element84_earth_search_cog")
            if cog.get("scene_id"):
                out["provenance"]["scene_id"] = cog["scene_id"]

            harvests: dict[str, Any] = {}
            for crop in crops:
                if crop not in CROP_YIELD_MODELS:
                    harvests[crop] = {"status": f"unknown_crop:{crop}"}
                    continue
                res = estimate_yields_from_ndvi(ndvi_series, crop)
                harvests[crop] = res
                if res.get("status") == "ok":
                    out["sensor_overrides"][f"harvest_{crop}_t_ha"] = res["yield_t_ha"]
            out["harvest_estimates_t_ha"] = harvests

    # --- Underwriting flags ----------------------------------------------
    flags: dict[str, Any] = {}
    rain = out.get("rainfall", {})
    annual = rain.get("annual_rainfall_mm")
    div = rain.get("rainfall_seasonality_divergence_index")
    if annual is not None:
        flags["water_stress"] = (
            "low" if annual >= 800
            else ("moderate" if annual >= 400 else "high")
        )
    if div is not None:
        flags["seasonality"] = (
            "uniform" if div < 0.5
            else ("seasonal" if div < 1.0 else "monsoonal")
        )
    out["underwriting_flags"] = flags

    return out


# ---------------------------------------------------------------------------
# Enricher hook for geo_probe.api
# ---------------------------------------------------------------------------


def enrich(
    coord: GeoCoordinate,
    result: dict[str, Any],
    request: dict[str, Any],
) -> dict[str, Any] | None:
    """
    Enricher hook compatible with `geo_probe.api`.

    Attach via:
        GEO_PROBE_ENRICHER=geo_probe.agri:enrich python -m geo_probe.api

    Reads optional `agri_crops` (tuple/list of crop names) and
    `agri_lookback_days` from the API request payload; runs the agri
    underwriting analysis for the given coordinate and returns a dict that
    the API merges into the response envelope under `enrichment`.

    The snapshot passed to `result` is not read or modified.
    """
    requested = request.get("agri_crops") or ALL_CROPS
    if isinstance(requested, str):
        requested = [c.strip().lower() for c in requested.split(",") if c.strip()]
    crops = tuple(c for c in requested if c in CROP_YIELD_MODELS)
    if not crops:
        return None
    lookback_days = int(request.get("agri_lookback_days", 365))
    return {
        "agri_underwriting": build_agri_underwriting(
            coord=coord,
            crops=crops,
            lookback_days=lookback_days,
        )
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main() -> None:
    p = argparse.ArgumentParser(
        description=(
            "Annual rainfall + crop harvest estimates + seasonality "
            "underwriting (vendor-neutral)."
        )
    )
    p.add_argument("--lat", type=float, required=True)
    p.add_argument("--lon", type=float, required=True)
    p.add_argument("--radius-m", type=float, default=500.0)
    p.add_argument("--lookback-days", type=int, default=365)
    p.add_argument(
        "--crops", type=str,
        default=",".join(ALL_CROPS),
        help=f"comma-separated crop names ({', '.join(ALL_CROPS)})",
    )
    p.add_argument("--output", type=str, default=None,
                   help="write JSON to this file instead of stdout")
    args = p.parse_args()

    coord = GeoCoordinate(args.lat, args.lon, args.radius_m)
    crops = tuple(c.strip().lower() for c in args.crops.split(",") if c.strip())
    result = build_agri_underwriting(
        coord, crops=crops, lookback_days=args.lookback_days
    )

    text = json.dumps(result, indent=2, default=str)
    if args.output:
        Path(args.output).write_text(text, encoding="utf-8")
    else:
        print(text)


if __name__ == "__main__":
    main()