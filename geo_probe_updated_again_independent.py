"""
geo_probe.py

Independent planetary WGS84 coordinate probe and free, open-source remote-sensing
extractor built on public STAC catalogues and open Sentinel data.

This module has no application-specific dependencies. It produces a vendor-neutral
snapshot (`build_geo_snapshot`) that any downstream consumer can adopt. Optional
integration adapters live in the sibling `integrations/` package.

Output schema: geo-probe.snapshot / 1.0.0

Design principles:

* Zero paid APIs, zero API keys, zero static regional tile downloads.
* Dynamic temporal anchoring to datetime.now(timezone.utc); statutory EUDR
  cutoff date (2020-12-31, Regulation (EU) 2023/1115) is retained as
  *metadata* only, never as a compliance claim.
* Unauthenticated STAC endpoints:
    1. ESA Copernicus Data Space Ecosystem
    2. Element84 Earth Search (AWS Open Data)
* Optional rasterio + numpy path performs HTTP range-request windowed reads
  directly on public Sentinel-2 L2A Cloud-Optimized GeoTIFFs, with SCL-based
  cloud masking and a single canonical reference grid (WarpedVRT) for
  all band types.
* Stdlib-only fallback when rasterio/numpy are absent.
"""

from __future__ import annotations

import argparse
import json
import math
import urllib.error
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from typing import Any

SCHEMA_NAME = "geo-probe.snapshot"
SCHEMA_VERSION = "1.0.0"
SOFTWARE_NAME = "geo-probe"
SOFTWARE_VERSION = "1.0.0"

COPERNICUS_STAC_SEARCH_URL = "https://stac.dataspace.copernicus.eu/v1/search"
ELEMENT84_STAC_SEARCH_URL = "https://earth-search.aws.element84.com/v1/search"

# EUDR is cited only as metadata; the `post_2020_vegetation_loss_indicator_pct`
# is NOT an EUDR compliance determination (see methodology notes).
EUDR_STATUTORY_CUTOFF = "2020-12-31"
EUDR_BASELINE_WINDOW = "2019-01-01T00:00:00Z/2020-12-31T23:59:59Z"

# Sentinel-2 Scene Classification Layer (SCL) invalid classes
# 0=no_data, 1=saturated/defective, 3=cloud_shadows, 8=cloud_medium_prob,
# 9=cloud_high_prob, 10=thin_cirrus, 11=snow/ice
INVALID_SCL_CLASSES = (0, 1, 3, 8, 9, 10, 11)

DEFAULT_SHADE_TREE_CANOPY_COVER_PCT = 42.0
DEFAULT_CANOPY_HEIGHT_M = 14.0
DEFAULT_SYNTHETIC_N_KG_HA_YR = 40.0
DEFAULT_SOIL_CARBON_GAIN_TC_HA_YR = 0.35

# Whitelist of known override keys with their (type, min, max) spec.
# Unknown keys are passed through unchanged; callers should ensure downstream
# consumers can interpret them.
KNOWN_OVERRIDE_SCHEMA: dict[str, tuple[str, float | None, float | None]] = {
    "heuristic_shade_tree_canopy_cover_pct": ("float", 0.0, 100.0),
    "shade_tree_canopy_cover_pct": ("float", 0.0, 100.0),  # alias
    "canopy_height_m": ("float", 0.1, 200.0),
    "synthetic_n_fertilizer_kg_ha_yr": ("float", 0.0, 10_000.0),
    "soil_carbon_gain_tc_ha_yr": ("float", -100.0, 100.0),
    "estimated_net_carbon_flux_tco2e_ha_yr": ("float", None, None),
    "heuristic_canopy_structural_maturity_score": ("float", 0.0, 100.0),
    "heuristic_multi_strata_red_edge_score": ("float", 0.0, 100.0),
    "post_2020_vegetation_loss_indicator_pct": ("float", 0.0, 100.0),
    "primary_or_peat_encroachment_score": ("float", 0.0, 100.0),
    "polygon_traceability_completeness_pct": ("float", 0.0, 100.0),
    "sar_vh_vv_volume_backscatter_score": ("float", 0.0, 100.0),
    "post_2000_disturbance_loss_pct": ("float", 0.0, 100.0),
}


# ---------------------------------------------------------------------------
# Errors and validation
# ---------------------------------------------------------------------------


class GeoProbeInputError(ValueError):
    """Raised when caller-provided input fails validation."""


def _validate_int(name: str, value: Any, lo: int, hi: int | None = None) -> int:
    if not isinstance(value, int) or isinstance(value, bool):
        raise GeoProbeInputError(f"{name} must be int, got {type(value).__name__}")
    if value < lo:
        raise GeoProbeInputError(f"{name} must be >= {lo}, got {value}")
    if hi is not None and value > hi:
        raise GeoProbeInputError(f"{name} must be <= {hi}, got {value}")
    return value


def _validate_float(
    name: str, value: Any, lo: float | None = None, hi: float | None = None
) -> float:
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        raise GeoProbeInputError(f"{name} must be a number, got {type(value).__name__}")
    v = float(value)
    if math.isnan(v) or math.isinf(v):
        raise GeoProbeInputError(f"{name} must be finite, got {v}")
    if lo is not None and v < lo:
        raise GeoProbeInputError(f"{name} must be >= {lo}, got {v}")
    if hi is not None and v > hi:
        raise GeoProbeInputError(f"{name} must be <= {hi}, got {v}")
    return v


def _validate_sensor_overrides(
    overrides: dict[str, Any] | None,
) -> tuple[dict[str, Any], list[str]]:
    """Return (validated_overrides, warnings)."""
    if overrides is None:
        return {}, []
    if not isinstance(overrides, dict):
        raise GeoProbeInputError("sensor_overrides must be a dict")
    out: dict[str, Any] = {}
    warnings: list[str] = []
    for key, value in overrides.items():
        if key in KNOWN_OVERRIDE_SCHEMA:
            kind, lo, hi = KNOWN_OVERRIDE_SCHEMA[key]
            if kind == "float":
                out[key] = _validate_float(key, value, lo, hi)
        else:
            warnings.append(f"unknown override key passed through: {key!r}")
            out[key] = value
    # Canonicalise shade_pct alias to the heuristic_* form.
    if (
        "shade_tree_canopy_cover_pct" in out
        and "heuristic_shade_tree_canopy_cover_pct" not in out
    ):
        out["heuristic_shade_tree_canopy_cover_pct"] = out.pop(
            "shade_tree_canopy_cover_pct"
        )
    return out, warnings


# ---------------------------------------------------------------------------
# Coordinate
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class GeoCoordinate:
    """Validated WGS84 planetary coordinate with bbox helper."""

    latitude: float
    longitude: float
    radius_m: float = 500.0
    label: str = ""

    def __post_init__(self) -> None:
        lat = _validate_float("latitude", self.latitude, -90.0, 90.0)
        lon = _validate_float("longitude", self.longitude, -180.0, 180.0)
        rad = _validate_float("radius_m", self.radius_m, 0.0001, None)
        object.__setattr__(self, "latitude", lat)
        object.__setattr__(self, "longitude", lon)
        object.__setattr__(self, "radius_m", rad)
        if not isinstance(self.label, str):
            raise GeoProbeInputError(
                f"label must be str, got {type(self.label).__name__}"
            )

    def to_bbox(self) -> tuple[float, float, float, float]:
        lat_deg = self.radius_m / 111_320.0
        cos_lat = max(0.05, math.cos(math.radians(self.latitude)))
        lon_deg = self.radius_m / (111_320.0 * cos_lat)
        return (
            max(-180.0, round(self.longitude - lon_deg, 6)),
            max(-90.0, round(self.latitude - lat_deg, 6)),
            min(180.0, round(self.longitude + lon_deg, 6)),
            min(90.0, round(self.latitude + lat_deg, 6)),
        )

    @property
    def is_tropical_belt(self) -> bool:
        return abs(self.latitude) <= 23.436


# ---------------------------------------------------------------------------
# HTTP helpers
# ---------------------------------------------------------------------------


class _HttpFailure(Exception):
    """Internal wrapper that carries an error_kind label."""

    def __init__(self, kind: str, detail: str) -> None:
        super().__init__(detail)
        self.kind = kind
        self.detail = detail


def _post_json(
    url: str, body: dict[str, Any], timeout_s: float = 8.0
) -> dict[str, Any]:
    """Stdlib-only HTTPS JSON POST. Raises _HttpFailure on error."""
    payload = json.dumps(body).encode("utf-8")
    req = urllib.request.Request(
        url,
        data=payload,
        headers={
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": f"{SOFTWARE_NAME}/{SOFTWARE_VERSION}",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout_s) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except (urllib.error.URLError, TimeoutError) as exc:
        raise _HttpFailure("network_unreachable", str(exc)) from exc
    except json.JSONDecodeError as exc:
        raise _HttpFailure("parse_error", str(exc)) from exc


def _dynamic_datetime_range(
    lookback_days: int = 90, reference_utc: datetime | None = None
) -> str:
    end_dt = reference_utc or datetime.now(timezone.utc)
    start_dt = end_dt - timedelta(days=_validate_int("lookback_days", lookback_days, 1, 3650))
    return (
        f"{start_dt.strftime('%Y-%m-%dT%H:%M:%SZ')}/"
        f"{end_dt.strftime('%Y-%m-%dT%H:%M:%SZ')}"
    )


# ---------------------------------------------------------------------------
# STAC catalogue clients
# ---------------------------------------------------------------------------


def query_copernicus_stac_scenes(
    coord: GeoCoordinate,
    collections: tuple[str, ...] = ("sentinel-2-l2a", "sentinel-1-grd"),
    lookback_days: int = 90,
    limit: int = 6,
    timeout_s: float = 8.0,
) -> dict[str, Any]:
    """Query Copernicus Data Space Ecosystem STAC for recent S-1/S-2 scenes."""
    limit = _validate_int("limit", limit, 1, 100)
    timeout_s = _validate_float("timeout_s", timeout_s, 0.1, None)
    dt_range = _dynamic_datetime_range(lookback_days=lookback_days)
    base = {
        "source": "copernicus_dataspace_stac",
        "datetime_range": dt_range,
    }
    try:
        raw = _post_json(
            COPERNICUS_STAC_SEARCH_URL,
            {
                "bbox": list(coord.to_bbox()),
                "collections": list(collections),
                "datetime": dt_range,
                "limit": limit,
            },
            timeout_s=timeout_s,
        )
    except _HttpFailure as exc:
        return {**base, "status": exc.kind, "error_detail": exc.detail,
                "scene_count": 0, "scenes": []}
    features = raw.get("features", [])
    scenes = [
        {
            "id": feat.get("id", ""),
            "collection": feat.get("collection", ""),
            "datetime": feat.get("properties", {}).get("datetime", ""),
            "cloud_cover": feat.get("properties", {}).get("eo:cloud_cover"),
        }
        for feat in features
    ]
    return {**base, "status": "ok", "scene_count": len(scenes), "scenes": scenes}


# ---------------------------------------------------------------------------
# Raster processing (rasterio + numpy)
# ---------------------------------------------------------------------------


def _compute_glcm_texture_stats(
    array_2d: Any, levels: int = 16
) -> tuple[float, float]:
    """Horizontal + vertical quantized GLCM entropy & contrast (no sklearn)."""
    import numpy as np

    valid = array_2d[np.isfinite(array_2d)]
    if valid.size < 4:
        return 0.0, 0.0
    vmin, vmax = float(np.min(valid)), float(np.max(valid))
    if vmax - vmin < 1e-9:
        return 0.0, 0.0
    scaled = np.clip((array_2d - vmin) / (vmax - vmin) * (levels - 1), 0, levels - 1)
    q = np.where(np.isfinite(array_2d), scaled.astype(np.int32), -1)
    glcm = np.zeros((levels, levels), dtype=np.float64)
    h_left, h_right = q[:, :-1], q[:, 1:]
    h_mask = (h_left >= 0) & (h_right >= 0)
    if np.any(h_mask):
        np.add.at(glcm, (h_left[h_mask], h_right[h_mask]), 1.0)
        np.add.at(glcm, (h_right[h_mask], h_left[h_mask]), 1.0)
    v_top, v_bot = q[:-1, :], q[1:, :]
    v_mask = (v_top >= 0) & (v_bot >= 0)
    if np.any(v_mask):
        np.add.at(glcm, (v_top[v_mask], v_bot[v_mask]), 1.0)
        np.add.at(glcm, (v_bot[v_mask], v_top[v_mask]), 1.0)
    total = float(np.sum(glcm))
    if total <= 0.0:
        return 0.0, 0.0
    prob = glcm / total
    nz = prob[prob > 0.0]
    entropy = float(-np.sum(nz * np.log2(nz)))
    idx = np.arange(levels, dtype=np.float64)
    diff_sq = (idx[:, None] - idx[None, :]) ** 2
    contrast = float(np.sum(prob * diff_sq))
    return round(entropy, 4), round(contrast, 4)


def _bbox_intersection_fraction(
    data_bounds_4326: tuple[float, float, float, float],
    bbox_4326: tuple[float, float, float, float],
) -> float:
    w = max(data_bounds_4326[0], bbox_4326[0])
    s = max(data_bounds_4326[1], bbox_4326[1])
    e = min(data_bounds_4326[2], bbox_4326[2])
    n = min(data_bounds_4326[3], bbox_4326[3])
    if e <= w or n <= s:
        return 0.0
    bbox_area = (bbox_4326[2] - bbox_4326[0]) * (bbox_4326[3] - bbox_4326[1])
    if bbox_area <= 0.0:
        return 0.0
    return max(0.0, min(1.0, ((e - w) * (n - s)) / bbox_area))


def _read_scene_bands(
    scene_feature: dict[str, Any],
    bbox_4326: tuple[float, float, float, float],
    full_multiband: bool = True,
    min_coverage_fraction: float = 0.5,
) -> dict[str, Any]:
    """
    Read aligned COG windows for a Sentinel-2 L2A feature.

    All bands are reprojected onto a single reference grid defined by the
    NIR 10 m window via `rasterio.vrt.WarpedVRT`. This guarantees that every
    band pixel in the returned arrays corresponds to the same geographic
    footprint, regardless of native band resolution (SCL and some spectral
    bands are not natively 10 m).

    Returns a dict with `status: "ok"` plus aligned numpy arrays, or a dict
    with `status` set to a specific error kind (`asset_missing`,
    `insufficient_coverage`, `raster_io_error`).
    """
    import numpy as np
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.transform import from_bounds as transform_from_bounds
    from rasterio.vrt import WarpedVRT
    from rasterio.warp import transform_bounds
    from rasterio.windows import from_bounds as window_from_bounds

    assets = scene_feature.get("assets", {})
    required = (
        ("red", "rededge1", "nir", "nir08", "swir16", "scl")
        if full_multiband
        else ("red", "nir", "scl")
    )
    missing = [k for k in required if not (k in assets and "href" in assets[k])]
    if missing:
        return {"status": "asset_missing", "missing_keys": missing}

    try:
        with rasterio.Env(
            GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
            CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
        ):
            # --- Reference grid from NIR (10 m) ---
            with rasterio.open(assets["nir"]["href"]) as nir_ds:
                if not nir_ds.crs:
                    return {"status": "raster_io_error",
                            "error_detail": "NIR asset has no CRS"}
                data_bounds_4326 = transform_bounds(
                    nir_ds.crs, "EPSG:4326", *nir_ds.bounds
                )
                coverage = _bbox_intersection_fraction(
                    data_bounds_4326, bbox_4326
                )
                if coverage < min_coverage_fraction:
                    return {
                        "status": "insufficient_coverage",
                        "coverage_fraction": round(coverage, 4),
                        "min_coverage_fraction": min_coverage_fraction,
                    }
                dst_bounds_native = transform_bounds(
                    "EPSG:4326", nir_ds.crs, *bbox_4326
                )
                win = (
                    window_from_bounds(*dst_bounds_native, transform=nir_ds.transform)
                    .round_offsets()
                    .round_lengths()
                )
                out_h = max(4, min(256, int(win.height)))
                out_w = max(4, min(256, int(win.width)))
                left, bottom, right, top = nir_ds.window_bounds(win)
                ref_transform = transform_from_bounds(
                    left, bottom, right, top, out_w, out_h
                )
                ref_crs = nir_ds.crs
                # pixel_size_m = approx metres of a reference pixel (10 m nominal)
                px_x = abs(ref_transform.a)
                px_y = abs(ref_transform.e)
                pixel_size_m = float(min(px_x, px_y))
                nir = nir_ds.read(
                    1,
                    window=win,
                    out_shape=(out_h, out_w),
                    resampling=Resampling.bilinear,
                ).astype(np.float32)

            def _read_warped(asset_key: str, is_mask: bool = False) -> Any:
                resamp = Resampling.nearest if is_mask else Resampling.bilinear
                with rasterio.open(assets[asset_key]["href"]) as src:
                    with WarpedVRT(
                        src,
                        crs=ref_crs,
                        transform=ref_transform,
                        width=out_w,
                        height=out_h,
                        resampling=resamp,
                    ) as vrt:
                        arr = vrt.read(1)
                return (
                    arr.astype(np.int32) if is_mask else arr.astype(np.float32)
                )

            red = _read_warped("red")
            scl = _read_warped("scl", is_mask=True)
            clear_mask = (
                ~np.isin(scl, INVALID_SCL_CLASSES) & (nir > 0.0) & (red > 0.0)
            )
            clear_pixels = int(np.sum(clear_mask))
            if clear_pixels < 4:
                return {
                    "status": "no_clear_pixels",
                    "clear_pixel_count": clear_pixels,
                }
            eps = 1e-6
            ndvi_2d = np.where(clear_mask, (nir - red) / (nir + red + eps), np.nan)
            result: dict[str, Any] = {
                "status": "ok",
                "clear_mask": clear_mask,
                "ndvi_2d": ndvi_2d,
                "shape": (out_h, out_w),
                "reference_crs": str(ref_crs),
                "reference_pixel_size_m": round(pixel_size_m, 3),
                "coverage_fraction": round(coverage, 4),
                "resampling": {"spectral": "bilinear", "scl": "nearest"},
            }
            if full_multiband:
                rededge1 = _read_warped("rededge1")
                nir08 = _read_warped("nir08")
                swir16 = _read_warped("swir16")
                result["ndmi_2d"] = np.where(
                    clear_mask, (nir - swir16) / (nir + swir16 + eps), np.nan
                )
                result["ndre_2d"] = np.where(
                    clear_mask, (nir08 - rededge1) / (nir08 + rededge1 + eps), np.nan
                )
            return result
    except Exception as exc:  # rasterio/GDAL runtime safety
        return {"status": "raster_io_error", "error_detail": str(exc)}


# ---------------------------------------------------------------------------
# Scene selection
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SceneSelectionWeights:
    """Weighting for combined recency / cloud / coverage score (lower = better)."""

    cloud_cover_weight: float = 1.0
    recency_weight_per_day: float = 0.1
    max_recency_days: float = 180.0


def _select_best_scene(
    features: list[dict[str, Any]],
    reference_utc: datetime,
    max_cloud_cover: float,
    weights: SceneSelectionWeights | None = None,
) -> dict[str, Any] | None:
    """Return the lowest-scored feature considering cloud and recency."""
    w = weights or SceneSelectionWeights()
    scored: list[tuple[float, dict[str, Any]]] = []
    for feat in features:
        props = feat.get("properties", {})
        try:
            cloud = float(props.get("eo:cloud_cover", 100.0))
        except (TypeError, ValueError):
            continue
        if cloud > max_cloud_cover:
            continue
        dt_str = props.get("datetime", "")
        try:
            dt = datetime.fromisoformat(dt_str.replace("Z", "+00:00"))
            age_days = max(0.0, (reference_utc - dt).total_seconds() / 86400.0)
        except Exception:
            age_days = w.max_recency_days
        score = (
            w.cloud_cover_weight * cloud
            + w.recency_weight_per_day * min(age_days, w.max_recency_days)
        )
        scored.append((score, feat))
    if not scored:
        return None
    scored.sort(key=lambda x: x[0])
    return scored[0][1]


# ---------------------------------------------------------------------------
# Element84 COG extraction
# ---------------------------------------------------------------------------


def extract_element84_cog_indices(
    coord: GeoCoordinate,
    lookback_days: int = 90,
    max_cloud_cover: float = 35.0,
    timeout_s: float = 10.0,
    selection_weights: SceneSelectionWeights | None = None,
) -> dict[str, Any]:
    """
    Query Element84 Earth Search STAC (sentinel-2-l2a), select the best
    current scene, extract per-pixel indices, and compute a simple
    NDVI-decline indicator against a 2019-2020 baseline.

    The `post_2020_vegetation_loss_indicator_pct` returned is an **indicative
    remote-sensing signal**, not a legal deforestation determination. It is
    the fraction of pixels whose 2019-2020 baseline NDVI >= 0.60 that are now
    < 0.35, restricted to pixels clear in both scenes.

    Known limitations: NDVI decline is not equivalent to deforestation
    (seasonality, harvest, drought, fire, cloud/shadow, sensor differences can
    all contribute); a single baseline scene is insufficient to reliably
    characterise historical land cover.
    """
    try:
        import numpy as np
        import rasterio  # noqa: F401
    except ImportError:
        return {
            "status": "optional_deps_missing",
            "note": (
                "Install rasterio and numpy for direct COG band extraction; "
                "stdlib-only STAC metadata remains available."
            ),
        }

    lookback_days = _validate_int("lookback_days", lookback_days, 1, 3650)
    max_cloud_cover = _validate_float("max_cloud_cover", max_cloud_cover, 0.0, 100.0)
    timeout_s = _validate_float("timeout_s", timeout_s, 0.1, None)
    now_utc = datetime.now(timezone.utc)
    live_dt_range = _dynamic_datetime_range(
        lookback_days=lookback_days, reference_utc=now_utc
    )
    bbox_4326 = coord.to_bbox()

    # --- Live scene query ---
    try:
        stac_resp = _post_json(
            ELEMENT84_STAC_SEARCH_URL,
            {
                "bbox": list(bbox_4326),
                "collections": ["sentinel-2-l2a"],
                "datetime": live_dt_range,
                "limit": 20,
                "query": {"eo:cloud_cover": {"lt": max_cloud_cover}},
            },
            timeout_s=timeout_s,
        )
    except _HttpFailure as exc:
        return {
            "status": exc.kind,
            "datetime_range": live_dt_range,
            "error_detail": exc.detail,
        }
    features = stac_resp.get("features", [])
    if not features:
        return {
            "status": "no_scenes_found",
            "datetime_range": live_dt_range,
            "max_cloud_cover": max_cloud_cover,
        }

    best = _select_best_scene(
        features, reference_utc=now_utc,
        max_cloud_cover=max_cloud_cover, weights=selection_weights,
    )
    if best is None:
        return {
            "status": "no_scenes_found",
            "datetime_range": live_dt_range,
            "max_cloud_cover": max_cloud_cover,
            "note": "all candidate scenes exceeded max_cloud_cover",
        }

    current = _read_scene_bands(best, bbox_4326, full_multiband=True)
    if current.get("status") != "ok":
        return {
            **{k: v for k, v in current.items() if k != "clear_mask"},
            "scene_id": best.get("id", ""),
            "datetime_range": live_dt_range,
        }

    clear_mask = current["clear_mask"]
    ndvi_2d = current["ndvi_2d"]
    ndmi_2d = current["ndmi_2d"]
    ndre_2d = current["ndre_2d"]

    ndvi_mean = float(np.nanmean(ndvi_2d))
    ndmi_mean = float(np.nanmean(ndmi_2d))
    ndre_mean = float(np.nanmean(ndre_2d))
    glcm_entropy, glcm_contrast = _compute_glcm_texture_stats(ndvi_2d)

    dense_canopy_mask = clear_mask & (ndvi_2d >= 0.65) & (ndre_2d >= 0.32)
    heuristic_shade_pct = round(
        float(np.sum(dense_canopy_mask)) / max(1.0, float(np.sum(clear_mask))) * 100.0,
        2,
    )

    # --- Baseline comparison (indicative only) ---
    baseline_status: dict[str, Any] = {"status": "skipped"}
    post_2020_loss_pct: float | None = None
    baseline_scene_id: str | None = None
    try:
        base_resp = _post_json(
            ELEMENT84_STAC_SEARCH_URL,
            {
                "bbox": list(bbox_4326),
                "collections": ["sentinel-2-l2a"],
                "datetime": EUDR_BASELINE_WINDOW,
                "limit": 10,
                "query": {"eo:cloud_cover": {"lt": max_cloud_cover}},
            },
            timeout_s=timeout_s,
        )
        base_features = base_resp.get("features", [])
        if not base_features:
            baseline_status = {"status": "no_scenes_found"}
        else:
            best_base = _select_best_scene(
                base_features,
                reference_utc=datetime(2021, 1, 1, tzinfo=timezone.utc),
                max_cloud_cover=max_cloud_cover,
                weights=selection_weights,
            )
            if best_base is None:
                baseline_status = {"status": "no_scenes_found"}
            else:
                base_bands = _read_scene_bands(
                    best_base, bbox_4326, full_multiband=False
                )
                if base_bands.get("status") != "ok":
                    baseline_status = {
                        "status": base_bands.get("status", "unknown"),
                        "error_detail": base_bands.get("error_detail"),
                    }
                elif base_bands["shape"] != current["shape"]:
                    baseline_status = {
                        "status": "shape_mismatch",
                        "note": "baseline and current reference grids differ",
                    }
                else:
                    joint_clear = clear_mask & base_bands["clear_mask"]
                    base_forest = joint_clear & (base_bands["ndvi_2d"] >= 0.60)
                    count = int(np.sum(base_forest))
                    if count < 4:
                        baseline_status = {
                            "status": "insufficient_baseline_forest_pixels",
                            "baseline_forest_pixel_count": count,
                        }
                    else:
                        cleared = base_forest & (ndvi_2d < 0.35)
                        post_2020_loss_pct = round(
                            float(np.sum(cleared)) / float(count) * 100.0, 3
                        )
                        baseline_scene_id = best_base.get("id", "")
                        baseline_status = {"status": "ok"}
    except _HttpFailure as exc:
        baseline_status = {"status": exc.kind, "error_detail": exc.detail}

    # --- Heuristic scores (epistemic status documented in methodology) ---
    heuristic_maturity = int(round(max(
        0.0,
        min(100.0,
            45.0 * max(0.0, ndvi_mean)
            + 35.0 * max(0.0, ndmi_mean + 0.2)
            + 8.0 * min(4.0, glcm_entropy)),
    )))
    heuristic_multi_strata = int(round(max(
        0.0,
        min(100.0,
            75.0 * max(0.0, ndre_mean)
            + 40.0 * max(0.0, ndvi_mean)
            + 5.0 * min(4.0, glcm_entropy)),
    )))

    out: dict[str, Any] = {
        "status": "ok",
        "source": "element84_earth_search_cog",
        "datetime_range": live_dt_range,
        "scene_id": best.get("id", ""),
        "scene_datetime": best.get("properties", {}).get("datetime", ""),
        "scene_cloud_cover": best.get("properties", {}).get("eo:cloud_cover"),
        "clear_pixel_fraction": round(float(np.mean(clear_mask)), 4),
        "ndvi_mean": round(ndvi_mean, 4),
        "ndmi_mean": round(ndmi_mean, 4),
        "ndre_mean": round(ndre_mean, 4),
        "glcm_entropy": glcm_entropy,
        "glcm_contrast": glcm_contrast,
        "heuristic_shade_tree_canopy_cover_pct": heuristic_shade_pct,
        "heuristic_canopy_structural_maturity_score": heuristic_maturity,
        "heuristic_multi_strata_red_edge_score": heuristic_multi_strata,
        "baseline_query": baseline_status,
        "raster_grid": {
            "reference_crs": current["reference_crs"],
            "reference_pixel_size_m": current["reference_pixel_size_m"],
            "coverage_fraction": current["coverage_fraction"],
            "resampling": current["resampling"],
        },
    }
    if post_2020_loss_pct is not None:
        out["post_2020_vegetation_loss_indicator_pct"] = post_2020_loss_pct
        out["baseline_scene_id"] = baseline_scene_id
    return out


# ---------------------------------------------------------------------------
# Simplified agroforestry carbon estimate
# ---------------------------------------------------------------------------


def estimate_agroforestry_net_carbon_flux(
    shade_tree_canopy_cover_pct: float,
    canopy_height_m: float = DEFAULT_CANOPY_HEIGHT_M,
    synthetic_n_fertilizer_kg_ha_yr: float = DEFAULT_SYNTHETIC_N_KG_HA_YR,
    soil_carbon_gain_tc_ha_yr: float = DEFAULT_SOIL_CARBON_GAIN_TC_HA_YR,
) -> float:
    """
    Simplified deterministic estimate of agroforestry net annual GHG flux
    in tCO2e / ha / yr (positive = net sink, negative = net source).

    IMPORTANT — NOT a formal IPCC Tier-1 implementation. The structure is
    loosely inspired by Tier-1 agroforestry accounting but the coefficients,
    canopy-height factor, soil-carbon treatment, and N2O emission factor are
    not formally validated against any specific IPCC (2006 / 2019 Refinement)
    land-use category, climate zone, or carbon-pool decomposition. Callers
    requiring formal Tier-1 compliance must not use this function.

    Coefficients:
      * Aboveground woody increment: 2.6 tC/ha/yr at full cover, reference
        height 15 m, scaled linearly by shade fraction and by a height factor
        clipped to [0.2, 2.0].
      * Belowground: 24% of aboveground.
      * Soil organic carbon: `soil_carbon_gain_tc_ha_yr * shade_fraction`
        when canopy cover >= 12%; otherwise -0.40 tC/ha/yr (simplistic loss
        penalty for very sparse shade).
      * Fertilizer N2O: EF = 1% of N applied, GWP_100 = 273 for N2O.
    """
    shade_frac = max(0.0, min(1.0, shade_tree_canopy_cover_pct / 100.0))
    height_factor = max(0.2, min(2.0, canopy_height_m / 15.0))
    aboveground_tc_ha_yr = 2.6 * shade_frac * height_factor
    belowground_tc_ha_yr = aboveground_tc_ha_yr * 0.24
    if shade_tree_canopy_cover_pct < 12.0:
        soc_tc_ha_yr = -0.40
    else:
        soc_tc_ha_yr = soil_carbon_gain_tc_ha_yr * shade_frac
    gross_sequestration_tco2e = (
        aboveground_tc_ha_yr + belowground_tc_ha_yr + soc_tc_ha_yr
    ) * (44.0 / 12.0)
    n2o_n_kg = max(0.0, synthetic_n_fertilizer_kg_ha_yr) * 0.01
    n2o_kg = n2o_n_kg * (44.0 / 28.0)
    n2o_emissions_tco2e = (n2o_kg * 273.0) / 1000.0
    return round(gross_sequestration_tco2e - n2o_emissions_tco2e, 3)


# ---------------------------------------------------------------------------
# Methodology notes attached to the snapshot
# ---------------------------------------------------------------------------


_METHODOLOGY: dict[str, str] = {
    "heuristic_shade_tree_canopy_cover_pct":
        "Fraction of clear SCL pixels with NDVI>=0.65 AND NDRE>=0.32, computed "
        "from the best available low-cloud Sentinel-2 L2A scene. Not a "
        "calibrated physical canopy measurement; thresholds are ecosystem- and "
        "season-dependent and are not universally transferable.",
    "heuristic_canopy_structural_maturity_score":
        "Uncalibrated linear combination of NDVI mean, NDMI mean, and GLCM "
        "entropy. Suitable for relative comparison within a single study area; "
        "not a measurement of canopy height, age, or structure.",
    "heuristic_multi_strata_red_edge_score":
        "Uncalibrated linear combination of NDRE mean, NDVI mean, and GLCM "
        "entropy. Intended as a relative indicator only; not a validated "
        "measure of vertical stratification.",
    "post_2020_vegetation_loss_indicator_pct":
        "Pixel-level NDVI-decline indicator: fraction of pixels whose "
        "2019-2020 baseline NDVI >= 0.60 that now show NDVI < 0.35, restricted "
        "to pixels clear in both scenes. INDICATIVE REMOTE-SENSING SIGNAL ONLY. "
        "NOT an EUDR deforestation determination. NDVI decline is not "
        "equivalent to deforestation; seasonality, harvest, drought, fire, "
        "cloud/shadow and sensor differences can all contribute. A single "
        "baseline scene is insufficient to reliably characterise historical "
        "land cover. Statutory cutoff 2020-12-31 (Reg. (EU) 2023/1115) is "
        "retained as metadata only.",
    "estimated_net_carbon_flux_tco2e_ha_yr":
        "Simplified parametric estimate. NOT a formal IPCC Tier-1 calculation; "
        "see `estimate_agroforestry_net_carbon_flux` docstring for coefficients "
        "and limitations.",
}


# ---------------------------------------------------------------------------
# Public snapshot builder
# ---------------------------------------------------------------------------


def build_geo_snapshot(
    coord: GeoCoordinate,
    crop_type: str = "generic",
    lookback_days: int = 90,
    sensor_overrides: dict[str, Any] | None = None,
    query_live_stac: bool = True,
    extract_cogs: bool = True,
    selection_weights: SceneSelectionWeights | None = None,
) -> dict[str, Any]:
    """
    Build a vendor-neutral geospatial snapshot.

    This is the primary public contract of GeoProbe. The output is documented
    by `SCHEMA_NAME` / `SCHEMA_VERSION` and does not reference any downstream
    application schema.

    All content in `derived_metrics` is either heuristic, an estimate, or an
    indicator; the `methodology` block documents assumptions and limitations
    for each field. The `derived_metrics_meta` block records the source
    (`cog` / `override` / `default`) for each metric.

    `sensor_overrides` keys from `KNOWN_OVERRIDE_SCHEMA` are validated for
    type and range; unknown keys are passed through with a warning.
    """
    if not isinstance(crop_type, str):
        raise GeoProbeInputError("crop_type must be a string")
    lookback_days = _validate_int("lookback_days", lookback_days, 1, 3650)
    overrides, override_warnings = _validate_sensor_overrides(sensor_overrides)

    now_utc = datetime.now(timezone.utc)

    stac_meta = (
        query_copernicus_stac_scenes(coord, lookback_days=lookback_days)
        if query_live_stac
        else {
            "status": "skipped",
            "source": "copernicus_dataspace_stac",
            "scene_count": 0,
            "scenes": [],
        }
    )

    cog_meta = (
        extract_element84_cog_indices(
            coord,
            lookback_days=lookback_days,
            selection_weights=selection_weights,
        )
        if (query_live_stac and extract_cogs)
        else {"status": "skipped"}
    )

    # --- Merge COG-derived heuristics with explicit overrides ---
    derived: dict[str, Any] = {}
    derived_meta: dict[str, dict[str, str]] = {}

    def _set(key: str, value: Any, source: str) -> None:
        derived[key] = value
        derived_meta[key] = {"source": source}

    # Shade tree canopy cover
    if "heuristic_shade_tree_canopy_cover_pct" in overrides:
        shade_pct = float(overrides["heuristic_shade_tree_canopy_cover_pct"])
        _set("heuristic_shade_tree_canopy_cover_pct", shade_pct, "override")
    elif cog_meta.get("status") == "ok":
        shade_pct = float(cog_meta["heuristic_shade_tree_canopy_cover_pct"])
        _set("heuristic_shade_tree_canopy_cover_pct", shade_pct, "cog")
    else:
        shade_pct = DEFAULT_SHADE_TREE_CANOPY_COVER_PCT
        _set(
            "heuristic_shade_tree_canopy_cover_pct",
            shade_pct,
            "default",
        )

    # Structural / red-edge scores
    for key in (
        "heuristic_canopy_structural_maturity_score",
        "heuristic_multi_strata_red_edge_score",
    ):
        if key in overrides:
            _set(key, float(overrides[key]), "override")
        elif cog_meta.get("status") == "ok" and key in cog_meta:
            _set(key, cog_meta[key], "cog")

    # Post-2020 vegetation loss indicator
    indicator_key = "post_2020_vegetation_loss_indicator_pct"
    if indicator_key in overrides:
        _set(indicator_key, float(overrides[indicator_key]), "override")
    elif indicator_key in cog_meta:
        _set(indicator_key, cog_meta[indicator_key], "cog")

    # Carbon flux estimate
    flux_key = "estimated_net_carbon_flux_tco2e_ha_yr"
    if flux_key in overrides:
        _set(flux_key, float(overrides[flux_key]), "override")
    else:
        _set(
            flux_key,
            estimate_agroforestry_net_carbon_flux(
                shade_tree_canopy_cover_pct=shade_pct,
                canopy_height_m=float(
                    overrides.get("canopy_height_m", DEFAULT_CANOPY_HEIGHT_M)
                ),
                synthetic_n_fertilizer_kg_ha_yr=float(
                    overrides.get(
                        "synthetic_n_fertilizer_kg_ha_yr",
                        DEFAULT_SYNTHETIC_N_KG_HA_YR,
                    )
                ),
                soil_carbon_gain_tc_ha_yr=float(
                    overrides.get(
                        "soil_carbon_gain_tc_ha_yr",
                        DEFAULT_SOIL_CARBON_GAIN_TC_HA_YR,
                    )
                ),
            ),
            "cog" if cog_meta.get("status") == "ok" else "default",
        )

    # --- Provenance ---
    provenance: dict[str, Any] = {
        "software": SOFTWARE_NAME,
        "software_version": SOFTWARE_VERSION,
        "sources": [stac_meta.get("source")],
        "statutory_cutoff_date": EUDR_STATUTORY_CUTOFF,
        "statutory_reference": "Regulation (EU) 2023/1115",
        "statutory_cutoff_role": (
            "metadata-only; used to bound the historical baseline window, "
            "NOT as a compliance determination"
        ),
    }
    if cog_meta.get("status") == "ok":
        provenance["sources"].append(cog_meta.get("source"))
        provenance["scene_ids"] = {
            "current": cog_meta.get("scene_id"),
            "baseline": cog_meta.get("baseline_scene_id"),
        }
        provenance["raster_grid"] = cog_meta.get("raster_grid")

    return {
        "schema": SCHEMA_NAME,
        "schema_version": SCHEMA_VERSION,
        "coordinate": {
            "latitude": coord.latitude,
            "longitude": coord.longitude,
            "radius_m": coord.radius_m,
            "bbox": list(coord.to_bbox()),
            "label": coord.label,
            "is_tropical_belt": coord.is_tropical_belt,
        },
        "query": {
            "queried_at_utc": now_utc.isoformat(),
            "as_of_date_utc": now_utc.strftime("%Y-%m-%d"),
            "lookback_days": lookback_days,
            "crop_type": crop_type.lower(),
        },
        "stac_metadata": stac_meta,
        "remote_sensing_indices": cog_meta,
        "derived_metrics": derived,
        "derived_metrics_meta": derived_meta,
        "methodology": {"derived_metrics": _METHODOLOGY},
        "provenance": provenance,
        "overrides_applied": overrides,
        "warnings": override_warnings,
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _load_janus_adapter():
    """Lazy import so the core package never depends on the adapter."""
    try:
        from integrations.janus import to_janus_external_data  # type: ignore
        return to_janus_external_data
    except ImportError:
        try:
            from .integrations.janus import to_janus_external_data  # type: ignore
            return to_janus_external_data
        except ImportError as exc:
            raise SystemExit(
                "The --janus-schema flag requires the optional 'integrations.janus' "
                f"module, which could not be imported: {exc}"
            )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Query free Copernicus / Element84 STAC COGs dynamically up to today's "
            "UTC date. Outputs a vendor-neutral snapshot by default; pass "
            "--janus-schema for the legacy JANUS layout (requires the optional "
            "'integrations.janus' adapter)."
        )
    )
    parser.add_argument("--lat", type=float, required=True,
                        help="WGS84 latitude in [-90.0, 90.0]")
    parser.add_argument("--lon", type=float, required=True,
                        help="WGS84 longitude in [-180.0, 180.0]")
    parser.add_argument("--radius-m", type=float, default=500.0,
                        help="Bounding-box radius in meters")
    parser.add_argument("--lookback-days", type=int, default=90,
                        help="Rolling lookback days up to current UTC date")
    parser.add_argument("--symbol", type=str, default="",
                        help="Optional label / ticker / asset key")
    parser.add_argument("--crop", type=str, default="generic",
                        choices=["generic", "cacao", "coffee"],
                        help="Optional tropical agroforestry crop focus")
    parser.add_argument("--shade-pct", type=float, default=None,
                        help="Optional override for overstory shade-tree canopy "
                             "cover percent (otherwise derived from COG pixels)")
    parser.add_argument("--canopy-height-m", type=float,
                        default=DEFAULT_CANOPY_HEIGHT_M,
                        help="Mean overstory canopy height in meters")
    parser.add_argument("--n-fertilizer", type=float,
                        default=DEFAULT_SYNTHETIC_N_KG_HA_YR,
                        help="Synthetic N fertilizer (kg N / ha / yr)")
    parser.add_argument("--no-live-stac", action="store_true",
                        help="Skip live STAC HTTP queries")
    parser.add_argument("--no-cogs", action="store_true",
                        help="Skip Element84 COG windowed raster reads")
    parser.add_argument("--janus-schema", action="store_true",
                        help="Emit the legacy JANUS schema instead of the "
                             "vendor-neutral snapshot")
    args = parser.parse_args()

    coord = GeoCoordinate(
        latitude=args.lat, longitude=args.lon,
        radius_m=args.radius_m, label=args.symbol,
    )
    overrides: dict[str, Any] = {
        "canopy_height_m": args.canopy_height_m,
        "synthetic_n_fertilizer_kg_ha_yr": args.n_fertilizer,
    }
    if args.shade_pct is not None:
        overrides["heuristic_shade_tree_canopy_cover_pct"] = args.shade_pct

    snapshot = build_geo_snapshot(
        coord=coord,
        crop_type=args.crop,
        lookback_days=args.lookback_days,
        sensor_overrides=overrides,
        query_live_stac=not args.no_live_stac,
        extract_cogs=not args.no_cogs,
    )

    payload = snapshot
    if args.janus_schema:
        to_janus_external_data = _load_janus_adapter()
        payload = to_janus_external_data(snapshot)
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()