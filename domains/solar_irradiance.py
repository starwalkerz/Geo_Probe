"""
domains.solar_irradiance

Single-scene surface solar irradiance estimate from free Sentinel-2 data.

Independent of any downstream application. Uses `geo_probe` for STAC search,
scene selection, and windowed COG reads. Two estimator backends:

  * "physics" : compact clear-sky + cloud-index model (numpy only)
  * "onnx"    : optional pre-trained irradiance regressor

Schema: geo-probe.solar-irradiance / 1.0.0

Nomenclature note
-----------------
"TSI" (Total Solar Irradiance) strictly refers to the solar constant
(~1361 W/m^2) at the top of the atmosphere. The `total_solar_irradiance_score`
in this module is the ratio of estimated *surface* GHI to clear-sky surface
GHI, normalized to [0, 100]. The field name is retained for backward
compatibility.

ONNX preprocessing
------------------
The default preprocessor (`default_onnx_preprocess`) does a nearest resize
to `onnx_input_size` and per-band robust (2nd–98th percentile) scaling to
[-1, 1]. If your model expects a different normalization, pass
`onnx_preprocess_fn` — a callable of `(tensor, input_size) -> array`.

Usage (CLI):
    python -m domains.solar_irradiance --lat -0.4167 --lon 36.9500
    python -m domains.solar_irradiance --lat 62.2426 --lon 25.7473 --merge
"""

from __future__ import annotations

import argparse
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable

from geo_probe import (
    GeoCoordinate,
    _dynamic_datetime_range,
    _fetch_stac_candidates,
    _read_scene_bands,
    _select_best_scene,
    build_geo_snapshot,
)

SCHEMA_NAME = "geo-probe.solar-irradiance"
SCHEMA_VERSION = "1.0.0"
SOFTWARE_NAME = "geo-probe-solar-irradiance"
SOFTWARE_VERSION = "1.0.0"

# Solar constant (W/m^2) at 1 AU, Thuillier 2003 (the Sentinel-2 model)
SOLAR_CONSTANT_W_M2 = 1361.0
DEFAULT_MAX_CLOUD_COVER = 35.0

DEFAULT_PHYSICS_BAND_KEYS: tuple[str, ...] = ("red", "nir", "swir16")
DEFAULT_ONNX_BAND_KEYS: tuple[str, ...] = (
    "blue", "green", "red", "nir", "swir16", "swir22",
)


# ---------------------------------------------------------------------------
# Physics helpers
# ---------------------------------------------------------------------------


def compute_solar_zenith_deg(
    scene_datetime: str,
    latitude: float,
    longitude: float,
) -> float:
    """Solar zenith angle (degrees) at scene acquisition time."""
    dt = datetime.fromisoformat(scene_datetime.replace("Z", "+00:00"))
    day_of_year = dt.timetuple().tm_yday
    decl = 23.45 * math.sin(
        math.radians(360.0 / 365.0 * (284 + day_of_year))
    )
    utc_hours = dt.hour + dt.minute / 60.0 + dt.second / 3600.0
    hour_angle = (utc_hours - 12.0) * 15.0 + longitude
    lat_r = math.radians(latitude)
    decl_r = math.radians(decl)
    ha_r = math.radians(hour_angle)
    cos_zen = (
        math.sin(lat_r) * math.sin(decl_r)
        + math.cos(lat_r) * math.cos(decl_r) * math.cos(ha_r)
    )
    cos_zen = max(-1.0, min(1.0, cos_zen))
    return math.degrees(math.acos(cos_zen))


def compute_cloud_features(
    bands: dict[str, Any], clear_mask: Any
) -> dict[str, float]:
    """Cloud fraction, cirrus proxy, and clear-pixel NDVI."""
    import numpy as np

    total = float(clear_mask.size)
    clear = float(np.sum(clear_mask))
    cloud_fraction = 1.0 - clear / max(1.0, total)

    nir = bands["nir"]
    swir16 = bands["swir16"]
    red = bands["red"]
    eps = 1e-6

    cirrus_proxy = float(
        np.nanmean(np.where(clear_mask, swir16 / (nir + eps), np.nan))
    )
    ndvi = (nir - red) / (nir + red + eps)
    ndvi_clear = float(np.nanmean(np.where(clear_mask, ndvi, np.nan)))

    return {
        "cloud_fraction": round(cloud_fraction, 4),
        "cirrus_proxy": round(cirrus_proxy, 4),
        "clear_ndvi_mean": round(ndvi_clear, 4),
        "clear_pixel_count": int(clear),
    }


def clear_sky_ghi_w_m2(
    solar_zenith_deg: float,
    elevation_m: float = 0.0,
    aerosol_optical_depth: float = 0.15,
) -> float:
    """Haurwitz-style clear-sky broadband GHI (W/m^2)."""
    cos_z = max(0.0, math.cos(math.radians(solar_zenith_deg)))
    if cos_z <= 0.01:
        return 0.0
    air_mass = 1.0 / cos_z
    transmittance = math.exp(-aerosol_optical_depth * air_mass)
    alt_corr = math.exp(elevation_m / 8434.0)
    return SOLAR_CONSTANT_W_M2 * cos_z * transmittance * alt_corr


def all_sky_ghi_w_m2(
    clear_ghi: float,
    cloud_fraction: float,
    cloud_attenuation: float = 0.75,
) -> float:
    """Cloud-attenuated GHI: GHI_all = GHI_clear * (1 - k * CF)."""
    cf = max(0.0, min(1.0, cloud_fraction))
    return max(0.0, clear_ghi * (1.0 - cloud_attenuation * cf))


def irradiance_score(all_sky_ghi: float, clear_sky_ghi: float) -> int:
    """Normalized score in [0, 100] relative to clear-sky maximum."""
    if clear_sky_ghi <= 1.0:
        return 0
    ratio = max(0.0, min(1.0, all_sky_ghi / clear_sky_ghi))
    return int(round(ratio * 100.0))


# ---------------------------------------------------------------------------
# ONNX path
# ---------------------------------------------------------------------------


def default_onnx_preprocess(tensor: Any, input_size: int = 224) -> Any:
    """
    Default preprocessor: nearest resize + per-band robust min-max scaling
    to [-1, 1]. Input tensor shape (C, H, W); output (1, C, input_size, input_size).
    """
    import numpy as np

    c, h, w = tensor.shape
    ys = np.linspace(0, h - 1, input_size).astype(int)
    xs = np.linspace(0, w - 1, input_size).astype(int)
    resized = tensor[:, ys[:, None], xs[None, :]].astype(np.float32)
    out = np.zeros_like(resized)
    for i in range(c):
        band = resized[i]
        finite = band[np.isfinite(band)]
        if finite.size < 2:
            continue
        lo = float(np.percentile(finite, 2))
        hi = float(np.percentile(finite, 98))
        out[i] = (
            0.0 if hi - lo < 1e-6
            else 2.0 * (band - lo) / (hi - lo) - 1.0
        )
    return out[np.newaxis, ...]


def _load_onnx_session(model_path: Path) -> tuple[Any | None, str]:
    try:
        import onnxruntime as ort  # type: ignore
    except ImportError:
        return None, "onnxruntime_not_installed"
    if not model_path.is_file():
        return None, "model_file_not_found"
    try:
        return ort.InferenceSession(str(model_path)), "ok"
    except Exception as exc:
        return None, f"onnx_load_error:{exc}"


def run_onnx_irradiance(
    tensor: Any,
    model_path: str | Path,
    input_size: int = 224,
    preprocess_fn: Callable[[Any, int], Any] | None = None,
) -> dict[str, Any]:
    """Run an ONNX irradiance regressor over the (C, H, W) band stack."""
    path = Path(model_path)
    sess, status = _load_onnx_session(path)
    if sess is None:
        return {"status": status}

    try:
        import numpy as np

        preprocess = preprocess_fn or default_onnx_preprocess
        x = preprocess(tensor, input_size)
        input_meta = sess.get_inputs()[0]
        outputs = sess.run(
            None, {input_meta.name: np.asarray(x, dtype=np.float32)}
        )
        raw = np.asarray(outputs[0]).ravel()
        ghi = float(raw[0])
        if 0.0 <= ghi <= 1.0:
            ghi *= SOLAR_CONSTANT_W_M2
        return {
            "status": "ok",
            "model": str(path),
            "estimated_ghi_w_m2": round(ghi, 2),
            "raw_output_shape": list(np.asarray(outputs[0]).shape),
        }
    except Exception as exc:
        return {"status": "onnx_run_error", "error": str(exc)}


# ---------------------------------------------------------------------------
# Top-level entry point
# ---------------------------------------------------------------------------


def build_solar_irradiance(
    coord: GeoCoordinate,
    lookback_days: int = 90,
    max_cloud_cover: float = DEFAULT_MAX_CLOUD_COVER,
    estimator: str = "physics",
    onnx_model: str | Path | None = None,
    onnx_input_size: int = 224,
    onnx_preprocess_fn: Callable[[Any, int], Any] | None = None,
    fetch_cogs: bool = True,
    band_keys: tuple[str, ...] | None = None,
) -> dict[str, Any]:
    """
    Return a dict with status, cloud features, solar geometry, GHI estimates,
    and a bounded [0, 100] irradiance score.
    """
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
            "estimator": estimator,
        },
        "cloud_features": {},
        "sensor_overrides": {},
    }
    if not fetch_cogs:
        return out

    if estimator not in {"physics", "onnx"}:
        out["status"] = "invalid_estimator"
        return out

    if band_keys is None:
        band_keys = (
            DEFAULT_ONNX_BAND_KEYS if estimator == "onnx"
            else DEFAULT_PHYSICS_BAND_KEYS
        )

    try:
        import numpy as np
        import rasterio  # noqa: F401
    except ImportError:
        out["status"] = "optional_deps_missing"
        return out

    live_dt_range = _dynamic_datetime_range(
        lookback_days=lookback_days, reference_utc=now_utc
    )
    bbox_4326 = coord.to_bbox()

    resp = _fetch_stac_candidates(
        coord, live_dt_range, max_cloud_cover, timeout_s=10.0, limit=20
    )
    if resp.get("status") != "ok":
        out.update({
            "status": resp.get("status", "network_unreachable"),
            "error_detail": resp.get("error_detail"),
            "datetime_range": live_dt_range,
        })
        return out
    features = resp.get("features", [])
    if not features:
        out.update({
            "status": "no_scenes_found",
            "datetime_range": live_dt_range,
        })
        return out

    best = _select_best_scene(
        features, reference_utc=now_utc, max_cloud_cover=max_cloud_cover
    )
    if best is None:
        out.update({
            "status": "no_scenes_found",
            "datetime_range": live_dt_range,
        })
        return out

    read = _read_scene_bands(best, bbox_4326, band_keys=tuple(band_keys))
    if read.get("status") != "ok":
        out.update({
            "status": read.get("status"),
            "error_detail": read.get("error_detail"),
            "scene_id": best.get("id", ""),
            "datetime_range": live_dt_range,
        })
        return out

    bands = read["bands"]
    clear_mask = read["clear_mask"]
    scene_dt = best.get("properties", {}).get("datetime", "")
    scene_cloud = best.get("properties", {}).get("eo:cloud_cover")

    cloud_feats = compute_cloud_features(bands, clear_mask)
    solar_zenith = compute_solar_zenith_deg(
        scene_dt, coord.latitude, coord.longitude
    )
    clear_ghi = clear_sky_ghi_w_m2(solar_zenith)

    out.update({
        "status": "ok",
        "scene_id": best.get("id", ""),
        "scene_datetime": scene_dt,
        "scene_cloud_cover": scene_cloud,
        "datetime_range": live_dt_range,
        "cloud_features": cloud_feats,
        "solar_zenith_deg": round(solar_zenith, 2),
        "clear_sky_ghi_w_m2": round(clear_ghi, 2),
        "reference_grid": {
            "reference_crs": read["reference_crs"],
            "reference_pixel_size_m": read["reference_pixel_size_m"],
            "coverage_fraction": read["coverage_fraction"],
        },
    })

    if estimator == "onnx" and onnx_model is not None:
        tensor = np.stack(
            [bands[k] for k in band_keys if k in bands], axis=0
        )
        irr = run_onnx_irradiance(
            tensor, onnx_model,
            input_size=onnx_input_size,
            preprocess_fn=onnx_preprocess_fn,
        )
        if irr.get("status") == "ok":
            ghi_all = irr["estimated_ghi_w_m2"]
            score = irradiance_score(ghi_all, clear_ghi)
            out.update({
                "estimator": "onnx",
                "onnx_model": irr["model"],
                "all_sky_ghi_w_m2": round(ghi_all, 2),
                "total_solar_irradiance_score": score,
            })
            out["sensor_overrides"]["total_solar_irradiance_score"] = score
            return out
        out["onnx_fallback_reason"] = irr.get("status")

    ghi_all = all_sky_ghi_w_m2(clear_ghi, cloud_feats["cloud_fraction"])
    score = irradiance_score(ghi_all, clear_ghi)
    out.update({
        "estimator": "physics",
        "all_sky_ghi_w_m2": round(ghi_all, 2),
        "total_solar_irradiance_score": score,
    })
    out["sensor_overrides"]["total_solar_irradiance_score"] = score
    return out


# Back-compat alias — JANUS callers continue to work.
build_tsi_adapter = build_solar_irradiance


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Single-scene surface irradiance + normalized score from free "
            "Sentinel-2 data."
        )
    )
    parser.add_argument("--lat", type=float, required=True)
    parser.add_argument("--lon", type=float, required=True)
    parser.add_argument("--radius-m", type=float, default=500.0)
    parser.add_argument("--lookback-days", type=int, default=90)
    parser.add_argument("--max-cloud-cover", type=float, default=35.0)
    parser.add_argument("--symbol", type=str, default="")
    parser.add_argument(
        "--estimator", choices=["physics", "onnx"], default="physics"
    )
    parser.add_argument("--onnx-model", type=str, default=None)
    parser.add_argument(
        "--merge", action="store_true",
        help="Also emit a physical snapshot with the score in sensor_overrides.",
    )
    parser.add_argument("--output", type=str, default=None)
    parser.add_argument("--no-cogs", action="store_true")
    args = parser.parse_args()

    coord = GeoCoordinate(
        latitude=args.lat,
        longitude=args.lon,
        radius_m=args.radius_m,
        label=args.symbol,
    )

    result = build_solar_irradiance(
        coord,
        lookback_days=args.lookback_days,
        max_cloud_cover=args.max_cloud_cover,
        estimator=args.estimator,
        onnx_model=args.onnx_model,
        fetch_cogs=not args.no_cogs,
    )

    payload: Any = result
    if args.merge:
        snapshot = build_geo_snapshot(
            coord=coord,
            lookback_days=args.lookback_days,
            max_cloud_cover=args.max_cloud_cover,
            sensor_overrides=result.get("sensor_overrides", {}),
        )
        payload = {"solar_irradiance": result, "snapshot": snapshot}

    text = json.dumps(payload, indent=2, default=str)
    if args.output:
        Path(args.output).write_text(text, encoding="utf-8")
    else:
        print(text)


if __name__ == "__main__":
    main()