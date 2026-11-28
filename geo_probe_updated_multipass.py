"""
geo_probe.py

Planetary WGS84 coordinate probe and free, open Copernicus / Element84 Earth
Search COG remote-sensing extractor. Vendor-neutral by default; can
optionally emit a downstream schema via the `integrations/` adapters.

Two primitives:

* `build_geo_snapshot(coord, ...)` — single-date, single-scene snapshot.
  Stateless, cheap, and the correct tool for a one-shot query.

* `build_geo_series(coord, ...)` — pixel-aligned multi-date series. One
  STAC query, N scenes warped onto ONE canonical reference grid, per-scene
  snapshots, cross-scene statistics, and optionally a stack of aligned
  numpy arrays for temporal analysis or transformer inference.

Design principles:

* Zero paid APIs, zero API keys, zero static regional tile downloads.
* Dynamic temporal anchoring to `datetime.now(timezone.utc)`. The EUDR
  statutory cutoff (2020-12-31, Regulation (EU) 2023/1115) is retained as
  *metadata only* — never as a compliance determination.
* Unauthenticated STAC endpoints:
    1. ESA Copernicus Data Space Ecosystem
    2. Element84 Earth Search (AWS Open Data)
* Optional rasterio + numpy path performs HTTP range-request windowed reads
  directly on public Sentinel-2 L2A Cloud-Optimized GeoTIFFs, with SCL-based
  cloud masking and a single canonical reference grid (`WarpedVRT`) for all
  band types regardless of native resolution.
* Stdlib-only fallback when rasterio/numpy are absent.

Schemas:
    geo-probe.snapshot / 1.0.0
    geo-probe.series   / 1.0.0
"""

from __future__ import annotations

import argparse
import base64
import importlib
import io
import json
import math
import urllib.error
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from typing import Any

SCHEMA_NAME = "geo-probe.snapshot"
SCHEMA_VERSION = "1.0.0"
SERIES_SCHEMA_NAME = "geo-probe.series"
SERIES_SCHEMA_VERSION = "1.0.0"
SOFTWARE_NAME = "geo-probe"
SOFTWARE_VERSION = "1.0.0"

COPERNICUS_STAC_SEARCH_URL = "https://stac.dataspace.copernicus.eu/v1/search"
ELEMENT84_STAC_SEARCH_URL = "https://earth-search.aws.element84.com/v1/search"

EUDR_STATUTORY_CUTOFF = "2020-12-31"
EUDR_BASELINE_WINDOW = "2019-01-01T00:00:00Z/2020-12-31T23:59:59Z"

INVALID_SCL_CLASSES = (0, 1, 3, 8, 9, 10, 11)

DEFAULT_SHADE_TREE_CANOPY_COVER_PCT = 42.0
DEFAULT_CANOPY_HEIGHT_M = 14.0
DEFAULT_SYNTHETIC_N_KG_HA_YR = 40.0
DEFAULT_SOIL_CARBON_GAIN_TC_HA_YR = 0.35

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
        object.__setattr__(
            self, "latitude", _validate_float("latitude", self.latitude, -90.0, 90.0)
        )
        object.__setattr__(
            self, "longitude",
            _validate_float("longitude", self.longitude, -180.0, 180.0),
        )
        object.__setattr__(
            self, "radius_m", _validate_float("radius_m", self.radius_m, 0.0001, None)
        )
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
# Reference grid (used by the series primitive to align all scenes)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class RasterReferenceGrid:
    """Fixed geographic grid, reusable across scenes for pixel-aligned stacks."""

    crs: str
    transform: tuple[float, float, float, float, float, float]
    width: int
    height: int
    coverage_fraction: float = 1.0

    def to_dict(self) -> dict[str, Any]:
        return {
            "crs": self.crs,
            "transform": list(self.transform),
            "width": self.width,
            "height": self.height,
            "coverage_fraction": round(self.coverage_fraction, 4),
        }


def _compute_reference_grid(
    nir_href: str,
    bbox_4326: tuple[float, float, float, float],
    max_output_size: int = 256,
    min_coverage_fraction: float = 0.5,
) -> RasterReferenceGrid | None:
    """Establish a canonical reference grid from a scene's NIR band."""
    import rasterio
    from rasterio.transform import from_bounds as transform_from_bounds
    from rasterio.warp import transform_bounds
    from rasterio.windows import from_bounds as window_from_bounds

    with rasterio.open(nir_href) as ds:
        if not ds.crs:
            return None
        data_bounds_4326 = transform_bounds(ds.crs, "EPSG:4326", *ds.bounds)
        coverage = _bbox_intersection_fraction(data_bounds_4326, bbox_4326)
        if coverage < min_coverage_fraction:
            return None
        dst_bounds_native = transform_bounds("EPSG:4326", ds.crs, *bbox_4326)
        win = (
            window_from_bounds(*dst_bounds_native, transform=ds.transform)
            .round_offsets()
            .round_lengths()
        )
        out_h = max(4, min(max_output_size, int(win.height)))
        out_w = max(4, min(max_output_size, int(win.width)))
        left, bottom, right, top = ds.window_bounds(win)
        t = transform_from_bounds(left, bottom, right, top, out_w, out_h)
        return RasterReferenceGrid(
            crs=str(ds.crs),
            transform=(t.a, t.b, t.c, t.d, t.e, t.f),
            width=out_w,
            height=out_h,
            coverage_fraction=coverage,
        )


# ---------------------------------------------------------------------------
# HTTP helpers
# ---------------------------------------------------------------------------


class _HttpFailure(Exception):
    def __init__(self, kind: str, detail: str) -> None:
        super().__init__(detail)
        self.kind = kind
        self.detail = detail


def _post_json(
    url: str, body: dict[str, Any], timeout_s: float = 8.0
) -> dict[str, Any]:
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
    start_dt = end_dt - timedelta(
        days=_validate_int("lookback_days", lookback_days, 1, 3650)
    )
    return (
        f"{start_dt.strftime('%Y-%m-%dT%H:%M:%SZ')}/"
        f"{end_dt.strftime('%Y-%m-%dT%H:%M:%SZ')}"
    )


# ---------------------------------------------------------------------------
# STAC catalogue client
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
    base = {"source": "copernicus_dataspace_stac", "datetime_range": dt_range}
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


def _fetch_stac_candidates(
    coord: GeoCoordinate,
    dt_range: str,
    max_cloud_cover: float,
    timeout_s: float,
    limit: int = 50,
) -> dict[str, Any]:
    """Fetch Element84 STAC candidates for a bbox + datetime range."""
    try:
        return _post_json(
            ELEMENT84_STAC_SEARCH_URL,
            {
                "bbox": list(coord.to_bbox()),
                "collections": ["sentinel-2-l2a"],
                "datetime": dt_range,
                "limit": limit,
                "query": {"eo:cloud_cover": {"lt": max_cloud_cover}},
            },
            timeout_s=timeout_s,
        )
    except _HttpFailure as exc:
        return {"features": [], "status": exc.kind, "error_detail": exc.detail}


# ---------------------------------------------------------------------------
# Raster processing
# ---------------------------------------------------------------------------


def _compute_glcm_texture_stats(array_2d: Any, levels: int = 16) -> tuple[float, float]:
    """Horizontal + vertical quantized GLCM entropy & contrast."""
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
    ref_grid: RasterReferenceGrid | None = None,
    return_raw_bands: bool = False,
) -> dict[str, Any]:
    """
    Read aligned COG windows for a Sentinel-2 L2A feature.

    When `ref_grid` is None, a reference grid is derived from this scene's
    NIR band. When provided, all bands are warped onto that grid — this is
    how the series primitive achieves pixel alignment across dates.

    Returns a status-tagged dict; callers must check `result["status"] == "ok"`.
    """
    import numpy as np
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.transform import Affine
    from rasterio.vrt import WarpedVRT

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
            if ref_grid is None:
                ref_grid = _compute_reference_grid(
                    assets["nir"]["href"], bbox_4326,
                    min_coverage_fraction=min_coverage_fraction,
                )
                if ref_grid is None:
                    return {"status": "insufficient_coverage"}

            ref_transform = Affine(*ref_grid.transform)

            def _read_warped(asset_key: str, is_mask: bool = False) -> Any:
                resamp = Resampling.nearest if is_mask else Resampling.bilinear
                with rasterio.open(assets[asset_key]["href"]) as src:
                    with WarpedVRT(
                        src,
                        crs=ref_grid.crs,
                        transform=ref_transform,
                        width=ref_grid.width,
                        height=ref_grid.height,
                        resampling=resamp,
                    ) as vrt:
                        arr = vrt.read(1)
                return arr.astype(np.int32) if is_mask else arr.astype(np.float32)

            bands: dict[str, Any] = {}
            for key in required:
                bands[key] = _read_warped(key, is_mask=(key == "scl"))

            nir = bands["nir"]
            red = bands["red"]
            scl = bands["scl"]
            clear_mask = (
                ~np.isin(scl, INVALID_SCL_CLASSES) & (nir > 0.0) & (red > 0.0)
            )
            clear_pixels = int(np.sum(clear_mask))
            if clear_pixels < 4:
                return {"status": "no_clear_pixels",
                        "clear_pixel_count": clear_pixels}

            eps = 1e-6
            ndvi_2d = np.where(clear_mask, (nir - red) / (nir + red + eps), np.nan)
            result: dict[str, Any] = {
                "status": "ok",
                "clear_mask": clear_mask,
                "ndvi_2d": ndvi_2d,
                "shape": (ref_grid.height, ref_grid.width),
                "reference_crs": ref_grid.crs,
                "reference_pixel_size_m": round(abs(ref_transform.a), 3),
                "coverage_fraction": ref_grid.coverage_fraction,
                "resampling": {"spectral": "bilinear", "scl": "nearest"},
            }
            if full_multiband:
                nir08 = bands["nir08"]
                rededge1 = bands["rededge1"]
                swir16 = bands["swir16"]
                result["ndmi_2d"] = np.where(
                    clear_mask, (nir - swir16) / (nir + swir16 + eps), np.nan
                )
                result["ndre_2d"] = np.where(
                    clear_mask, (nir08 - rededge1) / (nir08 + rededge1 + eps), np.nan
                )
            if return_raw_bands:
                result["raw_bands"] = bands
            return result
    except Exception as exc:
        return {"status": "raster_io_error", "error_detail": str(exc)}


# ---------------------------------------------------------------------------
# Scene selection
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SceneSelectionWeights:
    """Weighting for combined recency / cloud score (lower = better)."""

    cloud_cover_weight: float = 1.0
    recency_weight_per_day: float = 0.1
    max_recency_days: float = 180.0


def _select_best_scene(
    features: list[dict[str, Any]],
    reference_utc: datetime,
    max_cloud_cover: float,
    weights: SceneSelectionWeights | None = None,
) -> dict[str, Any] | None:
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


def _select_scene_series(
    features: list[dict[str, Any]],
    max_scenes: int,
    min_days_between: int,
    temporal_mode: str,
) -> list[dict[str, Any]]:
    """
    Select up to `max_scenes` scenes with a minimum day separation.

    temporal_mode:
      "recent" — newest first, deduplicated against `min_days_between`
      "even"   — stratified across the candidate window
    """
    scored: list[tuple[datetime, float, dict[str, Any]]] = []
    for feat in features:
        props = feat.get("properties", {})
        try:
            cloud = float(props.get("eo:cloud_cover", 100.0))
        except (TypeError, ValueError):
            continue
        try:
            dt = datetime.fromisoformat(
                props.get("datetime", "").replace("Z", "+00:00")
            )
        except (ValueError, TypeError):
            continue
        scored.append((dt, cloud, feat))

    if temporal_mode == "recent":
        scored.sort(key=lambda x: (-x[0].timestamp(), x[1]))
    else:  # "even"
        scored.sort(key=lambda x: (x[0].timestamp(), x[1]))

    selected: list[tuple[datetime, float, dict[str, Any]]] = []
    for dt, cloud, feat in scored:
        if all(
            abs((dt - s[0]).total_seconds()) >= min_days_between * 86400
            for s in selected
        ):
            selected.append((dt, cloud, feat))

    if temporal_mode == "even" and len(selected) > max_scenes:
        step = max(1, len(selected) // max_scenes)
        selected = selected[::step][:max_scenes]
    elif temporal_mode == "recent":
        selected = selected[:max_scenes]

    return [s[2] for s in selected]


# ---------------------------------------------------------------------------
# Element84 COG extraction (single-pass)
# ---------------------------------------------------------------------------


def extract_element84_cog_indices(
    coord: GeoCoordinate,
    lookback_days: int = 90,
    max_cloud_cover: float = 35.0,
    timeout_s: float = 10.0,
    selection_weights: SceneSelectionWeights | None = None,
) -> dict[str, Any]:
    """
    Single-date Element84 Earth Search extraction with a 2019-2020 baseline
    comparison. Returns a status-tagged dict, never raises on network failure.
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

    resp = _fetch_stac_candidates(
        coord, live_dt_range, max_cloud_cover, timeout_s, limit=20
    )
    if "status" in resp and resp["status"] != "ok" and not resp.get("features"):
        return {
            "status": resp["status"],
            "datetime_range": live_dt_range,
            "error_detail": resp.get("error_detail"),
        }
    features = resp.get("features", [])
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

    baseline_status: dict[str, Any] = {"status": "skipped"}
    post_2020_loss_pct: float | None = None
    baseline_scene_id: str | None = None
    base_resp = _fetch_stac_candidates(
        coord, EUDR_BASELINE_WINDOW, max_cloud_cover, timeout_s, limit=10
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

    heuristic_maturity = int(round(max(
        0.0, min(100.0,
            45.0 * max(0.0, ndvi_mean)
            + 35.0 * max(0.0, ndmi_mean + 0.2)
            + 8.0 * min(4.0, glcm_entropy)),
    )))
    heuristic_multi_strata = int(round(max(
        0.0, min(100.0,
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
# Agroforestry carbon estimate
# ---------------------------------------------------------------------------


def estimate_agroforestry_net_carbon_flux(
    shade_tree_canopy_cover_pct: float,
    canopy_height_m: float = DEFAULT_CANOPY_HEIGHT_M,
    synthetic_n_fertilizer_kg_ha_yr: float = DEFAULT_SYNTHETIC_N_KG_HA_YR,
    soil_carbon_gain_tc_ha_yr: float = DEFAULT_SOIL_CARBON_GAIN_TC_HA_YR,
) -> float:
    """
    Simplified parametric estimate of agroforestry net annual GHG flux in
    tCO2e / ha / yr (positive = net sink, negative = net source).

    NOT a formal IPCC Tier-1 implementation. See README disclaimers.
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


# Deprecated alias; kept for callers using the older (misleading) name.
compute_ipcc_tier1_agroforestry_flux = estimate_agroforestry_net_carbon_flux


# ---------------------------------------------------------------------------
# Methodology notes
# ---------------------------------------------------------------------------


_METHODOLOGY: dict[str, str] = {
    "heuristic_shade_tree_canopy_cover_pct":
        "Fraction of clear SCL pixels with NDVI>=0.65 AND NDRE>=0.32, computed "
        "from the best available low-cloud Sentinel-2 L2A scene. Not a "
        "calibrated physical canopy measurement; thresholds are ecosystem- "
        "and season-dependent.",
    "heuristic_canopy_structural_maturity_score":
        "Uncalibrated linear combination of NDVI mean, NDMI mean, and GLCM "
        "entropy. Suitable for relative comparison within a single study "
        "area; not a measurement of canopy height, age, or structure.",
    "heuristic_multi_strata_red_edge_score":
        "Uncalibrated linear combination of NDRE mean, NDVI mean, and GLCM "
        "entropy. Relative indicator only; not a validated measure of "
        "vertical stratification.",
    "post_2020_vegetation_loss_indicator_pct":
        "Pixel-level NDVI-decline indicator: fraction of pixels whose "
        "2019-2020 baseline NDVI >= 0.60 now show NDVI < 0.35, restricted to "
        "pixels clear in both scenes. INDICATIVE REMOTE-SENSING SIGNAL ONLY. "
        "Not an EUDR deforestation determination. NDVI decline is not "
        "equivalent to deforestation; seasonality, harvest, drought, fire, "
        "cloud/shadow and sensor differences can all contribute. A single "
        "baseline scene is insufficient to reliably characterise historical "
        "land cover. Statutory cutoff 2020-12-31 (Reg. (EU) 2023/1115) is "
        "retained as metadata only.",
    "estimated_net_carbon_flux_tco2e_ha_yr":
        "Simplified parametric estimate. NOT a formal IPCC Tier-1 "
        "calculation; see estimate_agroforestry_net_carbon_flux docstring.",
}


# ---------------------------------------------------------------------------
# Public snapshot builder (single-date)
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
    """Build a vendor-neutral, single-date geospatial snapshot."""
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

    derived: dict[str, Any] = {}
    derived_meta: dict[str, dict[str, str]] = {}

    def _set(key: str, value: Any, source: str) -> None:
        derived[key] = value
        derived_meta[key] = {"source": source}

    if "heuristic_shade_tree_canopy_cover_pct" in overrides:
        shade_pct = float(overrides["heuristic_shade_tree_canopy_cover_pct"])
        _set("heuristic_shade_tree_canopy_cover_pct", shade_pct, "override")
    elif cog_meta.get("status") == "ok":
        shade_pct = float(cog_meta["heuristic_shade_tree_canopy_cover_pct"])
        _set("heuristic_shade_tree_canopy_cover_pct", shade_pct, "cog")
    else:
        shade_pct = DEFAULT_SHADE_TREE_CANOPY_COVER_PCT
        _set("heuristic_shade_tree_canopy_cover_pct", shade_pct, "default")

    for key in (
        "heuristic_canopy_structural_maturity_score",
        "heuristic_multi_strata_red_edge_score",
    ):
        if key in overrides:
            _set(key, float(overrides[key]), "override")
        elif cog_meta.get("status") == "ok" and key in cog_meta:
            _set(key, cog_meta[key], "cog")

    indicator_key = "post_2020_vegetation_loss_indicator_pct"
    if indicator_key in overrides:
        _set(indicator_key, float(overrides[indicator_key]), "override")
    elif indicator_key in cog_meta:
        _set(indicator_key, cog_meta[indicator_key], "cog")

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
# Tensor export (used by build_geo_series when include_tensors=True)
# ---------------------------------------------------------------------------


def _export_aligned_tensor(
    per_scene_computed: list[dict[str, Any] | None],
    per_scene_meta: list[dict[str, Any]],
    tensor_format: str = "numpy",
    include_raw_bands: bool = False,
) -> dict[str, Any]:
    """
    Stack per-scene arrays into tensors of shape (n_scenes, H, W) or
    (n_scenes, n_bands, H, W) for raw bands.

    tensor_format:
      "numpy"  — payloads are np.ndarray (library use)
      "base64" — payloads are base64-encoded .npy (JSON transport)
    """
    import numpy as np

    valid = [
        (c, m) for c, m in zip(per_scene_computed, per_scene_meta)
        if c is not None and c.get("status") == "ok"
    ]
    if not valid:
        return {"status": "no_valid_scenes"}

    ndvi = np.stack([c["ndvi_2d"] for c, _ in valid], axis=0)
    ndmi = np.stack([c["ndmi_2d"] for c, _ in valid], axis=0)
    ndre = np.stack([c["ndre_2d"] for c, _ in valid], axis=0)
    clear = np.stack([c["clear_mask"] for c, _ in valid], axis=0)
    ndvi_filled = np.where(clear, ndvi, np.nan)

    def _encode(arr: np.ndarray) -> Any:
        if tensor_format == "numpy":
            return arr
        buf = io.BytesIO()
        np.save(buf, arr, allow_pickle=False)
        return base64.b64encode(buf.getvalue()).decode("ascii")

    arrays: dict[str, Any] = {
        "ndvi": {"shape": list(ndvi_filled.shape), "dtype": "float64",
                 "data": _encode(ndvi_filled)},
        "ndmi": {"shape": list(ndmi.shape), "dtype": "float64",
                 "data": _encode(ndmi)},
        "ndre": {"shape": list(ndre.shape), "dtype": "float64",
                 "data": _encode(ndre)},
        "clear_mask": {"shape": list(clear.shape), "dtype": "bool",
                       "data": _encode(clear)},
    }

    if include_raw_bands and "raw_bands" in valid[0][0]:
        first = valid[0][0]["raw_bands"]
        if first:
            raw: dict[str, Any] = {}
            for band_key in first.keys():
                band_stack = np.stack(
                    [c["raw_bands"][band_key] for c, _ in valid], axis=0
                )
                raw[band_key] = {
                    "shape": list(band_stack.shape),
                    "dtype": str(band_stack.dtype),
                    "data": _encode(band_stack),
                }
            arrays["raw_bands"] = raw

    return {
        "status": "ok",
        "n_scenes": len(valid),
        "scene_ids": [m["scene_id"] for _, m in valid],
        "scene_datetimes": [m.get("scene_datetime") for _, m in valid],
        "format": tensor_format,
        "arrays": arrays,
    }


# ---------------------------------------------------------------------------
# Public series builder (multi-date)
# ---------------------------------------------------------------------------


def build_geo_series(
    coord: GeoCoordinate,
    dates: list[str] | None = None,
    max_scenes: int = 6,
    max_cloud_cover: float = 35.0,
    min_days_between: int = 5,
    temporal_mode: str = "recent",
    lookback_days: int = 90,
    include_tensors: bool = False,
    include_raw_bands: bool = False,
    tensor_format: str = "numpy",
    max_output_size: int = 128,
    timeout_s: float = 10.0,
) -> dict[str, Any]:
    """
    Build a pixel-aligned multi-date series for one coordinate.

    Every scene is warped onto one canonical reference grid, so the returned
    arrays can be stacked for temporal analysis, median compositing, or
    transformer inference without extra alignment glue.

    Deliberately does *not* composite, choose seasons automatically, or run
    change detection. Those are consumer concerns.
    """
    if temporal_mode not in {"recent", "even"}:
        raise GeoProbeInputError(
            f"temporal_mode must be 'recent' or 'even', got {temporal_mode!r}"
        )
    if tensor_format not in {"numpy", "base64", "none"}:
        raise GeoProbeInputError(
            f"tensor_format must be numpy|base64|none, got {tensor_format!r}"
        )
    max_scenes = _validate_int("max_scenes", max_scenes, 1, 50)
    min_days_between = _validate_int("min_days_between", min_days_between, 0, 365)
    max_cloud_cover = _validate_float("max_cloud_cover", max_cloud_cover, 0.0, 100.0)
    lookback_days = _validate_int("lookback_days", lookback_days, 1, 3650)
    max_output_size = _validate_int("max_output_size", max_output_size, 8, 512)
    timeout_s = _validate_float("timeout_s", timeout_s, 0.1, None)

    try:
        import numpy as np
        import rasterio  # noqa: F401
    except ImportError:
        return {
            "schema": SERIES_SCHEMA_NAME,
            "schema_version": SERIES_SCHEMA_VERSION,
            "status": "optional_deps_missing",
            "note": "install rasterio and numpy for series / tensor export",
        }

    now_utc = datetime.now(timezone.utc)
    bbox_4326 = coord.to_bbox()

    # --- 1. Select scenes ---
    per_date_status: dict[str, str] = {}
    if dates:
        scene_features: list[dict[str, Any]] = []
        for date_str in dates:
            try:
                datetime.strptime(date_str, "%Y-%m-%d")
            except ValueError:
                per_date_status[date_str] = "invalid_date"
                continue
            dt_range = f"{date_str}T00:00:00Z/{date_str}T23:59:59Z"
            resp = _fetch_stac_candidates(
                coord, dt_range, max_cloud_cover, timeout_s, limit=10
            )
            feats = resp.get("features", [])
            if not feats:
                per_date_status[date_str] = "no_scenes_found"
                continue
            best = _select_best_scene(feats, now_utc, max_cloud_cover)
            if best is None:
                per_date_status[date_str] = "cloud_filter_excluded"
                continue
            scene_features.append(best)
            per_date_status[date_str] = "ok"
    else:
        dt_range = _dynamic_datetime_range(lookback_days, reference_utc=now_utc)
        resp = _fetch_stac_candidates(
            coord, dt_range, max_cloud_cover, timeout_s, limit=50
        )
        scene_features = _select_scene_series(
            resp.get("features", []),
            max_scenes=max_scenes,
            min_days_between=min_days_between,
            temporal_mode=temporal_mode,
        )

    common: dict[str, Any] = {
        "schema": SERIES_SCHEMA_NAME,
        "schema_version": SERIES_SCHEMA_VERSION,
        "coordinate": {
            "latitude": coord.latitude,
            "longitude": coord.longitude,
            "radius_m": coord.radius_m,
            "bbox": list(bbox_4326),
            "label": coord.label,
        },
        "query": {
            "queried_at_utc": now_utc.isoformat(),
            "requested_dates": dates,
            "temporal_mode": temporal_mode,
            "max_scenes": max_scenes,
            "min_days_between": min_days_between,
            "lookback_days": lookback_days,
            "max_cloud_cover": max_cloud_cover,
            "include_tensors": include_tensors,
            "tensor_format": tensor_format,
        },
        "per_date_status": per_date_status,
    }

    if not scene_features:
        return {
            **common,
            "status": "no_scenes_found",
            "scenes": [],
            "series_metrics": {"n_valid_scenes": 0, "n_requested_scenes": 0},
            "tensor_export": None,
        }

    # --- 2. Establish canonical grid from the first usable scene ---
    ref_grid: RasterReferenceGrid | None = None
    for feat in scene_features:
        assets = feat.get("assets", {})
        if "nir" not in assets or "href" not in assets["nir"]:
            continue
        ref_grid = _compute_reference_grid(
            assets["nir"]["href"], bbox_4326, max_output_size=max_output_size
        )
        if ref_grid is not None:
            break
    if ref_grid is None:
        return {
            **common,
            "status": "reference_grid_failed",
            "note": "no candidate scene provided sufficient bbox coverage",
            "scenes": [],
        }

    # --- 3. Per-scene compute ---
    per_scene_snapshots: list[dict[str, Any]] = []
    per_scene_computed: list[dict[str, Any] | None] = []

    for feat in scene_features:
        computed = _read_scene_bands(
            feat, bbox_4326, full_multiband=True,
            ref_grid=ref_grid,
            return_raw_bands=(include_tensors and include_raw_bands),
        )
        scene_id = feat.get("id", "")
        scene_dt = feat.get("properties", {}).get("datetime", "")
        scene_cloud = feat.get("properties", {}).get("eo:cloud_cover")

        if computed.get("status") != "ok":
            per_scene_computed.append(None)
            per_scene_snapshots.append({
                "status": computed.get("status"),
                "scene_id": scene_id,
                "scene_datetime": scene_dt,
                "scene_cloud_cover": scene_cloud,
                "error_detail": computed.get("error_detail"),
            })
            continue

        per_scene_computed.append(computed)

        ndvi = computed["ndvi_2d"]
        ndmi = computed["ndmi_2d"]
        ndre = computed["ndre_2d"]
        clear = computed["clear_mask"]
        ndvi_mean = float(np.nanmean(ndvi))
        ndmi_mean = float(np.nanmean(ndmi))
        ndre_mean = float(np.nanmean(ndre))
        glcm_entropy, glcm_contrast = _compute_glcm_texture_stats(ndvi)

        dense = clear & (ndvi >= 0.65) & (ndre >= 0.32)
        shade_pct = round(
            float(np.sum(dense)) / max(1.0, float(np.sum(clear))) * 100.0, 2
        )
        heuristic_maturity = int(round(max(0.0, min(100.0,
            45.0 * max(0.0, ndvi_mean)
            + 35.0 * max(0.0, ndmi_mean + 0.2)
            + 8.0 * min(4.0, glcm_entropy),
        ))))
        heuristic_multi_strata = int(round(max(0.0, min(100.0,
            75.0 * max(0.0, ndre_mean)
            + 40.0 * max(0.0, ndvi_mean)
            + 5.0 * min(4.0, glcm_entropy),
        ))))

        per_scene_snapshots.append({
            "status": "ok",
            "scene_id": scene_id,
            "scene_datetime": scene_dt,
            "scene_cloud_cover": scene_cloud,
            "clear_pixel_fraction": round(float(np.mean(clear)), 4),
            "ndvi_mean": round(ndvi_mean, 4),
            "ndmi_mean": round(ndmi_mean, 4),
            "ndre_mean": round(ndre_mean, 4),
            "glcm_entropy": glcm_entropy,
            "glcm_contrast": glcm_contrast,
            "heuristic_shade_tree_canopy_cover_pct": shade_pct,
            "heuristic_canopy_structural_maturity_score": heuristic_maturity,
            "heuristic_multi_strata_red_edge_score": heuristic_multi_strata,
        })

    # --- 4. Cross-scene statistics ---
    ok_scenes = [s for s in per_scene_snapshots if s.get("status") == "ok"]
    ndvi_series = [s["ndvi_mean"] for s in ok_scenes]
    ndmi_series = [s["ndmi_mean"] for s in ok_scenes]
    ndre_series = [s["ndre_mean"] for s in ok_scenes]

    series_metrics: dict[str, Any] = {
        "n_valid_scenes": len(ok_scenes),
        "n_requested_scenes": len(scene_features),
    }
    if ndvi_series:
        arr = np.asarray(ndvi_series, dtype=np.float64)
        series_metrics.update({
            "ndvi_mean_series": [round(v, 4) for v in ndvi_series],
            "ndmi_mean_series": [round(v, 4) for v in ndmi_series],
            "ndre_mean_series": [round(v, 4) for v in ndre_series],
            "ndvi_temporal_mean": round(float(np.mean(arr)), 4),
            "ndvi_temporal_std": round(float(np.std(arr)), 4),
            "ndvi_temporal_cv": round(
                float(np.std(arr) / max(1e-9, float(np.mean(arr)))), 4
            ),
            "ndvi_temporal_range": [
                round(float(np.min(arr)), 4),
                round(float(np.max(arr)), 4),
            ],
            "ndvi_consecutive_deltas": [
                round(ndvi_series[i + 1] - ndvi_series[i], 4)
                for i in range(len(ndvi_series) - 1)
            ],
        })

    # --- 5. Optional tensor export ---
    tensor_export: dict[str, Any] | None = None
    if include_tensors and tensor_format != "none":
        tensor_export = _export_aligned_tensor(
            per_scene_computed=per_scene_computed,
            per_scene_meta=ok_scenes,
            tensor_format=tensor_format,
            include_raw_bands=include_raw_bands,
        )

    return {
        **common,
        "status": "ok" if ok_scenes else "all_scenes_failed",
        "reference_grid": ref_grid.to_dict(),
        "scenes": per_scene_snapshots,
        "series_metrics": series_metrics,
        "tensor_export": tensor_export,
        "provenance": {
            "software": SOFTWARE_NAME,
            "software_version": SOFTWARE_VERSION,
            "source": "element84_earth_search_cog",
            "scene_ids": [s.get("scene_id") for s in ok_scenes],
        },
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _load_janus_adapter():
    """Lazy import of the optional JANUS adapter from `integrations/`."""
    candidates = (
        "integrations.janus",
        "geo_probe.integrations.janus",
        "janus.geo_probe.integrations.janus",
    )
    last_err: Exception | None = None
    for modpath in candidates:
        try:
            mod = importlib.import_module(modpath)
            fn = getattr(mod, "to_janus_external_data", None)
            if fn is not None:
                return fn
        except ImportError as exc:
            last_err = exc
            continue
    raise SystemExit(
        "The --janus-schema flag requires the optional 'integrations.janus' "
        f"module, which could not be imported: {last_err}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Query free Copernicus / Element84 STAC COGs dynamically up to "
            "today's UTC date. Two modes: 'snapshot' (single date) and "
            "'series' (pixel-aligned multi-date)."
        )
    )
    parser.add_argument("--lat", type=float, required=True)
    parser.add_argument("--lon", type=float, required=True)
    parser.add_argument("--radius-m", type=float, default=500.0)
    parser.add_argument("--lookback-days", type=int, default=90)
    parser.add_argument("--symbol", type=str, default="")
    parser.add_argument("--crop", type=str, default="generic",
                        choices=["generic", "cacao", "coffee"])
    parser.add_argument("--shade-pct", type=float, default=None)
    parser.add_argument("--canopy-height-m", type=float,
                        default=DEFAULT_CANOPY_HEIGHT_M)
    parser.add_argument("--n-fertilizer", type=float,
                        default=DEFAULT_SYNTHETIC_N_KG_HA_YR)
    parser.add_argument("--no-live-stac", action="store_true")
    parser.add_argument("--no-cogs", action="store_true")
    parser.add_argument("--janus-schema", action="store_true",
                        help="Emit the legacy JANUS schema (snapshot mode only)")
    # Series-mode flags
    parser.add_argument("--mode", choices=["snapshot", "series"],
                        default="snapshot")
    parser.add_argument("--dates", type=str, default=None,
                        help="Comma-separated ISO dates (series mode)")
    parser.add_argument("--max-scenes", type=int, default=6)
    parser.add_argument("--min-days-between", type=int, default=5)
    parser.add_argument("--temporal-mode", choices=["recent", "even"],
                        default="recent")
    parser.add_argument("--tensors", action="store_true",
                        help="Emit base64 .npy arrays (series mode)")
    parser.add_argument("--include-raw-bands", action="store_true")
    parser.add_argument("--max-output-size", type=int, default=128)
    args = parser.parse_args()

    coord = GeoCoordinate(
        latitude=args.lat, longitude=args.lon,
        radius_m=args.radius_m, label=args.symbol,
    )

    if args.mode == "series":
        if args.janus_schema:
            parser.error("--janus-schema is not compatible with --mode series")
        dates = (
            [d.strip() for d in args.dates.split(",") if d.strip()]
            if args.dates else None
        )
        result = build_geo_series(
            coord=coord,
            dates=dates,
            max_scenes=args.max_scenes,
            min_days_between=args.min_days_between,
            temporal_mode=args.temporal_mode,
            lookback_days=args.lookback_days,
            include_tensors=args.tensors,
            include_raw_bands=args.include_raw_bands,
            tensor_format="base64" if args.tensors else "none",
            max_output_size=args.max_output_size,
        )
        print(json.dumps(result, indent=2))
        return

    # Default: snapshot mode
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