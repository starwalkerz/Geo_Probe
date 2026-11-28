"""
geo_probe.py

Planetary WGS84 coordinate probe and free, open-source remote-sensing
acquisition primitive.

Scope: pure physical observables only. This module queries public STAC
catalogues and returns calibrated spectral indices and texture statistics
for one coordinate, or a pixel-aligned multi-date stack. It has no
domain-specific heuristics, no carbon accounting, no compliance baselines,
and no application schema. Those live in `domains/` and `integrations/`.

Schemas:
    geo-probe.snapshot / 2.0.0   — single-date physical observation
    geo-probe.series   / 2.0.0   — multi-date aligned stack

Design principles:
  * Zero paid APIs, zero API keys, zero static tiles.
  * Dynamic temporal anchoring to now (UTC). No statutory cutoff is
    referenced by the core.
  * Unauthenticated STAC endpoints (Copernicus, Element84 Earth Search).
  * Optional rasterio + numpy path performs HTTP range-request windowed
    reads directly on public Sentinel-2 L2A COGs, with SCL-based cloud
    masking and a single canonical reference grid (`WarpedVRT`) applied to
    all band types regardless of native resolution.
  * Stdlib-only fallback when rasterio/numpy are absent.

Domain-specific extensions (agroforestry, EUDR, JANUS external_data) live
under `domains/` and `integrations/` and are never imported by this file.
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
from typing import Any, Callable

SCHEMA_NAME = "geo-probe.snapshot"
SCHEMA_VERSION = "2.0.0"
SERIES_SCHEMA_NAME = "geo-probe.series"
SERIES_SCHEMA_VERSION = "2.0.0"
SOFTWARE_NAME = "geo-probe"
SOFTWARE_VERSION = "2.0.0"

COPERNICUS_STAC_SEARCH_URL = "https://stac.dataspace.copernicus.eu/v1/search"
ELEMENT84_STAC_SEARCH_URL = "https://earth-search.aws.element84.com/v1/search"

INVALID_SCL_CLASSES = (0, 1, 3, 8, 9, 10, 11)


# ---------------------------------------------------------------------------
# Physical index definitions
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class IndexDefinition:
    """A calibrated spectral index computable from Sentinel-2 L2A bands."""

    name: str
    band_keys: tuple[str, ...]
    formula: Callable[[dict[str, Any], float], Any]
    reference: str
    description: str
    valid_range: tuple[float | None, float | None] = (-1.0, 1.0)


INDEX_DEFINITIONS: dict[str, IndexDefinition] = {
    "ndvi": IndexDefinition(
        name="ndvi",
        band_keys=("nir", "red"),
        formula=lambda b, eps: (b["nir"] - b["red"]) / (b["nir"] + b["red"] + eps),
        reference="Rouse et al. 1974",
        description="Normalized Difference Vegetation Index — canopy greenness / cover",
    ),
    "ndmi": IndexDefinition(
        name="ndmi",
        band_keys=("nir", "swir16"),
        formula=lambda b, eps: (b["nir"] - b["swir16"]) / (b["nir"] + b["swir16"] + eps),
        reference="Gao 1996",
        description="Normalized Difference Moisture Index — canopy water content",
    ),
    "ndre": IndexDefinition(
        name="ndre",
        band_keys=("nir08", "rededge1"),
        formula=lambda b, eps: (b["nir08"] - b["rededge1"]) / (b["nir08"] + b["rededge1"] + eps),
        reference="Gitelson & Merzlyak 1994",
        description="Normalized Difference Red Edge — canopy chlorophyll / stress",
    ),
    "ndwi": IndexDefinition(
        name="ndwi",
        band_keys=("green", "nir"),
        formula=lambda b, eps: (b["green"] - b["nir"]) / (b["green"] + b["nir"] + eps),
        reference="McFeeters 1996",
        description="Normalized Difference Water Index — water bodies / flooding",
    ),
    "mndwi": IndexDefinition(
        name="mndwi",
        band_keys=("green", "swir16"),
        formula=lambda b, eps: (b["green"] - b["swir16"]) / (b["green"] + b["swir16"] + eps),
        reference="Xu 2006",
        description="Modified NDWI — improved water separation vs built-up / soil",
    ),
    "nbr": IndexDefinition(
        name="nbr",
        band_keys=("nir", "swir22"),
        formula=lambda b, eps: (b["nir"] - b["swir22"]) / (b["nir"] + b["swir22"] + eps),
        reference="Key & Benson 1999",
        description="Normalized Burn Ratio — burn severity / fire scars",
    ),
    "nbr2": IndexDefinition(
        name="nbr2",
        band_keys=("swir16", "swir22"),
        formula=lambda b, eps: (b["swir16"] - b["swir22"]) / (b["swir16"] + b["swir22"] + eps),
        reference="USGS Landsat Surface Reflectance Products",
        description="Normalized Burn Ratio 2 — complementary fire severity signal",
    ),
    "ndsi": IndexDefinition(
        name="ndsi",
        band_keys=("green", "swir16"),
        formula=lambda b, eps: (b["green"] - b["swir16"]) / (b["green"] + b["swir16"] + eps),
        reference="Hall et al. 1995",
        description=(
            "Normalized Difference Snow Index — snow / ice. Shares formula "
            "with MNDWI; the interpretation differs by threshold and context."
        ),
    ),
    "bsi": IndexDefinition(
        name="bsi",
        band_keys=("swir16", "red", "nir", "blue"),
        formula=lambda b, eps: (
            ((b["swir16"] + b["red"]) - (b["nir"] + b["blue"]))
            / ((b["swir16"] + b["red"]) + (b["nir"] + b["blue"]) + eps)
        ),
        reference="Rikimaru et al. 2002",
        description="Bare Soil Index — exposed soil / mining / urban surfaces",
    ),
    "evi": IndexDefinition(
        name="evi",
        band_keys=("nir", "red", "blue"),
        formula=lambda b, eps: (
            2.5 * (b["nir"] - b["red"])
            / (b["nir"] + 6.0 * b["red"] - 7.5 * b["blue"] + 1.0 + eps)
        ),
        reference="Huete et al. 1997",
        description="Enhanced Vegetation Index — reduced atmospheric / soil noise",
        valid_range=(-1.0, 1.5),
    ),
}

DEFAULT_INDICES: tuple[str, ...] = (
    "ndvi", "ndmi", "ndre", "ndwi", "mndwi", "nbr", "ndsi",
)

# SCL is always read for masking; it is not a spectral index.
_MASK_BAND_KEY = "scl"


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
        raise GeoProbeInputError(
            f"{name} must be a number, got {type(value).__name__}"
        )
    v = float(value)
    if math.isnan(v) or math.isinf(v):
        raise GeoProbeInputError(f"{name} must be finite, got {v}")
    if lo is not None and v < lo:
        raise GeoProbeInputError(f"{name} must be >= {lo}, got {v}")
    if hi is not None and v > hi:
        raise GeoProbeInputError(f"{name} must be <= {hi}, got {v}")
    return v


def _validate_indices(indices: Any) -> tuple[str, ...]:
    if not isinstance(indices, (tuple, list)):
        raise GeoProbeInputError("indices must be a tuple or list of strings")
    validated: list[str] = []
    for name in indices:
        if not isinstance(name, str):
            raise GeoProbeInputError(
                f"index name must be str, got {type(name).__name__}"
            )
        if name not in INDEX_DEFINITIONS:
            raise GeoProbeInputError(
                f"unknown index {name!r}; known: {sorted(INDEX_DEFINITIONS)}"
            )
        if name not in validated:
            validated.append(name)
    if not validated:
        raise GeoProbeInputError("at least one index must be requested")
    return tuple(validated)


def _validate_sensor_overrides(
    overrides: dict[str, Any] | None,
) -> dict[str, Any]:
    """Untyped pass-through; the core does not interpret caller metadata."""
    if overrides is None:
        return {}
    if not isinstance(overrides, dict):
        raise GeoProbeInputError("sensor_overrides must be a dict")
    return dict(overrides)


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
            self, "latitude",
            _validate_float("latitude", self.latitude, -90.0, 90.0),
        )
        object.__setattr__(
            self, "longitude",
            _validate_float("longitude", self.longitude, -180.0, 180.0),
        )
        object.__setattr__(
            self, "radius_m",
            _validate_float("radius_m", self.radius_m, 0.0001, None),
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
        """Latitude within ±23.436°. Purely geometric; no domain semantics."""
        return abs(self.latitude) <= 23.436


# ---------------------------------------------------------------------------
# Reference grid
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class RasterReferenceGrid:
    """Fixed geographic grid, reusable across scenes for aligned stacks."""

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
# STAC clients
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
        raw = _post_json(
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
        return {
            "features": [], "status": exc.kind, "error_detail": exc.detail,
        }
    return {"features": raw.get("features", []), "status": "ok"}


# ---------------------------------------------------------------------------
# Texture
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
    scaled = np.clip(
        (array_2d - vmin) / (vmax - vmin) * (levels - 1), 0, levels - 1
    )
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


# ---------------------------------------------------------------------------
# Raster processing
# ---------------------------------------------------------------------------


def _read_scene_bands(
    scene_feature: dict[str, Any],
    bbox_4326: tuple[float, float, float, float],
    band_keys: tuple[str, ...],
    ref_grid: RasterReferenceGrid | None = None,
    min_coverage_fraction: float = 0.5,
    max_output_size: int = 256,
) -> dict[str, Any]:
    """
    Read aligned COG windows for a Sentinel-2 L2A feature.

    `band_keys` must be Sentinel-2 L2A asset names from the Element84
    Earth Search catalogue (e.g. "red", "green", "nir", "swir16"). SCL is
    always read for masking and does not need to appear in `band_keys`.

    When `ref_grid` is None, a reference grid is derived from this scene's
    NIR band. When provided, all bands are warped onto that grid, so that
    pixel (i,j) refers to the same ground location across every scene.

    Returns a status-tagged dict:
      status: "ok"                       — arrays present under `bands`
              "asset_missing"            — one or more assets absent
              "insufficient_coverage"    — bbox not covered by scene
              "no_clear_pixels"          — fewer than 4 clear pixels
              "raster_io_error"          — GDAL runtime failure
    """
    import numpy as np
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.transform import Affine
    from rasterio.vrt import WarpedVRT

    assets = scene_feature.get("assets", {})
    needed = tuple(dict.fromkeys((*band_keys, _MASK_BAND_KEY)))
    missing = [k for k in needed if not (k in assets and "href" in assets[k])]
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
                    max_output_size=max_output_size,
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
                return (
                    arr.astype(np.int32) if is_mask
                    else arr.astype(np.float32)
                )

            bands: dict[str, Any] = {}
            for key in needed:
                bands[key] = _read_warped(
                    key, is_mask=(key == _MASK_BAND_KEY)
                )

            # Build the clear mask
            scl = bands[_MASK_BAND_KEY]
            spectral = [bands[k] for k in band_keys if k in bands]
            clear_mask = ~np.isin(scl, INVALID_SCL_CLASSES)
            for arr in spectral:
                clear_mask = clear_mask & (arr > 0.0)
            clear_pixels = int(np.sum(clear_mask))
            if clear_pixels < 4:
                return {
                    "status": "no_clear_pixels",
                    "clear_pixel_count": clear_pixels,
                }

            return {
                "status": "ok",
                "bands": bands,
                "clear_mask": clear_mask,
                "shape": (ref_grid.height, ref_grid.width),
                "reference_crs": ref_grid.crs,
                "reference_pixel_size_m": round(abs(ref_transform.a), 3),
                "coverage_fraction": ref_grid.coverage_fraction,
                "resampling": {"spectral": "bilinear", "scl": "nearest"},
            }
    except Exception as exc:
        return {"status": "raster_io_error", "error_detail": str(exc)}


# ---------------------------------------------------------------------------
# Index computation and statistics
# ---------------------------------------------------------------------------


def _compute_index_arrays(
    bands: dict[str, Any],
    clear_mask: Any,
    indices: tuple[str, ...],
) -> dict[str, Any]:
    """Compute per-index 2D arrays (NaN where not clear)."""
    import numpy as np

    eps = 1e-6
    arrays: dict[str, Any] = {}
    for name in indices:
        definition = INDEX_DEFINITIONS[name]
        try:
            arr = definition.formula(bands, eps)
        except KeyError:
            # A required band is missing → skip this index (with warning by caller)
            continue
        arrays[name] = np.where(clear_mask, arr, np.nan)
    return arrays


def _summarize_2d(array_2d: Any, clear_mask: Any) -> dict[str, Any]:
    """Compute mean/std/min/max/percentiles over clear pixels."""
    import numpy as np

    valid = array_2d[np.isfinite(array_2d)]
    if valid.size == 0:
        return {
            "mean": None, "std": None, "min": None, "max": None,
            "p10": None, "p50": None, "p90": None,
            "valid_pixel_fraction": 0.0,
        }
    valid_px = int(valid.size)
    total_px = int(clear_mask.size)
    return {
        "mean": round(float(np.mean(valid)), 4),
        "std": round(float(np.std(valid)), 4),
        "min": round(float(np.min(valid)), 4),
        "max": round(float(np.max(valid)), 4),
        "p10": round(float(np.percentile(valid, 10)), 4),
        "p50": round(float(np.percentile(valid, 50)), 4),
        "p90": round(float(np.percentile(valid, 90)), 4),
        "valid_pixel_fraction": round(valid_px / max(1, total_px), 4),
    }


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
        try:
            dt = datetime.fromisoformat(
                props.get("datetime", "").replace("Z", "+00:00")
            )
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
    """Select up to `max_scenes` scenes with a minimum day separation."""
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
    else:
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
# Public snapshot builder (single-date, physical only)
# ---------------------------------------------------------------------------


def build_geo_snapshot(
    coord: GeoCoordinate,
    indices: tuple[str, ...] = DEFAULT_INDICES,
    lookback_days: int = 90,
    max_cloud_cover: float = 35.0,
    query_live_stac: bool = True,
    extract_cogs: bool = True,
    selection_weights: SceneSelectionWeights | None = None,
    max_output_size: int = 256,
    sensor_overrides: dict[str, Any] | None = None,
    include_raw_arrays: bool = False,
) -> dict[str, Any]:
    """
    Build a vendor-neutral, single-date physical snapshot.

    Returns calibrated spectral indices (NDVI, NDMI, NDRE, NDWI, MNDWI,
    NBR, NDSI by default) and GLCM texture on a pixel-aligned grid. No
    domain heuristics, no carbon accounting, no compliance baselines.

    Parameters
    ----------
    indices : tuple of str
        Subset of `INDEX_DEFINITIONS` keys. Defaults to `DEFAULT_INDICES`.
    include_raw_arrays : bool
        When True, includes numpy 2D arrays under
        `remote_sensing.raw_arrays` (only available when numpy is
        installed). The result is then NOT JSON-serializable; callers must
        strip `raw_arrays` before serialization. Intended for library
        consumers that feed domain packs.
    sensor_overrides : dict, optional
        Arbitrary caller metadata; passed through untyped under
        `sensor_overrides_applied`. The core does not interpret it.
    """
    indices = _validate_indices(indices)
    lookback_days = _validate_int("lookback_days", lookback_days, 1, 3650)
    max_cloud_cover = _validate_float(
        "max_cloud_cover", max_cloud_cover, 0.0, 100.0
    )
    max_output_size = _validate_int(
        "max_output_size", max_output_size, 8, 512
    )
    overrides = _validate_sensor_overrides(sensor_overrides)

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

    rs_block = _build_remote_sensing_block(
        coord=coord,
        indices=indices,
        lookback_days=lookback_days,
        max_cloud_cover=max_cloud_cover,
        query_live_stac=query_live_stac,
        extract_cogs=extract_cogs,
        selection_weights=selection_weights,
        max_output_size=max_output_size,
        include_raw_arrays=include_raw_arrays,
    )

    provenance: dict[str, Any] = {
        "software": SOFTWARE_NAME,
        "software_version": SOFTWARE_VERSION,
        "sources": [stac_meta.get("source")],
    }
    if rs_block.get("status") == "ok":
        provenance["sources"].append(rs_block.get("source"))
        provenance["scene_id"] = rs_block.get("scene_id")
        provenance["raster_grid"] = rs_block.get("reference_grid")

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
            "max_cloud_cover": max_cloud_cover,
            "indices": list(indices),
            "include_raw_arrays": include_raw_arrays,
        },
        "stac_metadata": stac_meta,
        "remote_sensing": rs_block,
        "methodology": _methodology_block(indices),
        "provenance": provenance,
        "sensor_overrides_applied": overrides,
        "warnings": [],
    }


def _methodology_block(indices: tuple[str, ...]) -> dict[str, Any]:
    """Document the physical formulas and their literature references."""
    return {
        "indices": {
            name: {
                "reference": INDEX_DEFINITIONS[name].reference,
                "description": INDEX_DEFINITIONS[name].description,
                "valid_range": list(INDEX_DEFINITIONS[name].valid_range),
            }
            for name in indices
        },
        "texture": {
            "description": (
                "GLCM entropy and contrast computed on the NDVI array after "
                "quantization to 16 gray levels. Horizontal and vertical "
                "neighbor pairs only."
            ),
        },
        "scope": (
            "This snapshot contains physical remote-sensing observables "
            "only. Domain-specific derived metrics (canopy cover heuristics, "
            "carbon estimates, compliance indicators) are provided by "
            "optional domain packs under domains/."
        ),
    }


def _build_remote_sensing_block(
    coord: GeoCoordinate,
    indices: tuple[str, ...],
    lookback_days: int,
    max_cloud_cover: float,
    query_live_stac: bool,
    extract_cogs: bool,
    selection_weights: SceneSelectionWeights | None,
    max_output_size: int,
    include_raw_arrays: bool,
) -> dict[str, Any]:
    """Internal: build the `remote_sensing` section of a snapshot."""
    if not (query_live_stac and extract_cogs):
        return {"status": "skipped"}

    try:
        import numpy as np
        import rasterio  # noqa: F401
    except ImportError:
        return {
            "status": "optional_deps_missing",
            "note": (
                "Install rasterio and numpy for direct COG extraction. "
                "STAC metadata remains available above."
            ),
        }

    now_utc = datetime.now(timezone.utc)
    live_dt_range = _dynamic_datetime_range(
        lookback_days=lookback_days, reference_utc=now_utc
    )
    bbox_4326 = coord.to_bbox()

    needed_bands: set[str] = set()
    for name in indices:
        needed_bands.update(INDEX_DEFINITIONS[name].band_keys)
    band_keys = tuple(sorted(needed_bands))

    resp = _fetch_stac_candidates(
        coord, live_dt_range, max_cloud_cover, 10.0, limit=20
    )
    if resp.get("status") != "ok":
        return {
            "status": resp.get("status", "network_unreachable"),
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

    read = _read_scene_bands(
        best, bbox_4326, band_keys=band_keys,
        max_output_size=max_output_size,
    )
    if read.get("status") != "ok":
        return {
            **{k: v for k, v in read.items() if k not in ("bands", "clear_mask")},
            "scene_id": best.get("id", ""),
            "datetime_range": live_dt_range,
        }

    clear_mask = read["clear_mask"]
    index_arrays = _compute_index_arrays(read["bands"], clear_mask, indices)

    per_index: dict[str, Any] = {}
    missing_bands_for: list[str] = []
    for name in indices:
        if name in index_arrays:
            per_index[name] = _summarize_2d(index_arrays[name], clear_mask)
        else:
            missing_bands_for.append(name)

    texture: dict[str, Any] = {}
    if "ndvi" in index_arrays:
        entropy, contrast = _compute_glcm_texture_stats(index_arrays["ndvi"])
        texture["ndvi"] = {"glcm_entropy": entropy, "glcm_contrast": contrast}

    block: dict[str, Any] = {
        "status": "ok",
        "source": "element84_earth_search_cog",
        "datetime_range": live_dt_range,
        "scene_id": best.get("id", ""),
        "scene_datetime": best.get("properties", {}).get("datetime", ""),
        "scene_cloud_cover": best.get("properties", {}).get("eo:cloud_cover"),
        "clear_pixel_fraction": round(float(np.mean(clear_mask)), 4),
        "reference_grid": {
            "reference_crs": read["reference_crs"],
            "reference_pixel_size_m": read["reference_pixel_size_m"],
            "coverage_fraction": read["coverage_fraction"],
            "resampling": read["resampling"],
        },
        "indices": per_index,
        "texture": texture,
    }
    if missing_bands_for:
        block["indices_unavailable"] = missing_bands_for

    if include_raw_arrays:
        block["raw_arrays"] = {
            **{f"{name}_2d": arr for name, arr in index_arrays.items()},
            "clear_mask": clear_mask,
        }

    return block


# ---------------------------------------------------------------------------
# Series primitive (multi-date, physical only)
# ---------------------------------------------------------------------------


def build_geo_series(
    coord: GeoCoordinate,
    dates: list[str] | None = None,
    indices: tuple[str, ...] = DEFAULT_INDICES,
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
    transformer inference without extra alignment glue. No compositing,
    seasonal selection, or change detection is performed — those are
    consumer concerns.
    """
    if temporal_mode not in {"recent", "even"}:
        raise GeoProbeInputError(
            f"temporal_mode must be 'recent' or 'even', got {temporal_mode!r}"
        )
    if tensor_format not in {"numpy", "base64", "none"}:
        raise GeoProbeInputError(
            f"tensor_format must be numpy|base64|none, got {tensor_format!r}"
        )
    indices = _validate_indices(indices)
    max_scenes = _validate_int("max_scenes", max_scenes, 1, 50)
    min_days_between = _validate_int(
        "min_days_between", min_days_between, 0, 365
    )
    max_cloud_cover = _validate_float(
        "max_cloud_cover", max_cloud_cover, 0.0, 100.0
    )
    lookback_days = _validate_int("lookback_days", lookback_days, 1, 3650)
    max_output_size = _validate_int(
        "max_output_size", max_output_size, 8, 512
    )
    timeout_s = _validate_float("timeout_s", timeout_s, 0.1, None)

    try:
        import numpy as np
        import rasterio  # noqa: F401
    except ImportError:
        return {
            "schema": SERIES_SCHEMA_NAME,
            "schema_version": SERIES_SCHEMA_VERSION,
            "status": "optional_deps_missing",
        }

    now_utc = datetime.now(timezone.utc)
    bbox_4326 = coord.to_bbox()

    needed_bands: set[str] = set()
    for name in indices:
        needed_bands.update(INDEX_DEFINITIONS[name].band_keys)
    band_keys = tuple(sorted(needed_bands))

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
        dt_range = _dynamic_datetime_range(
            lookback_days, reference_utc=now_utc
        )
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
            "indices": list(indices),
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

    # Establish canonical grid from first usable scene
    ref_grid: RasterReferenceGrid | None = None
    for feat in scene_features:
        assets = feat.get("assets", {})
        if "nir" not in assets or "href" not in assets["nir"]:
            continue
        ref_grid = _compute_reference_grid(
            assets["nir"]["href"], bbox_4326,
            max_output_size=max_output_size,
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

    per_scene_snapshots: list[dict[str, Any]] = []
    per_scene_arrays: list[dict[str, Any] | None] = []

    for feat in scene_features:
        read = _read_scene_bands(
            feat, bbox_4326, band_keys=band_keys, ref_grid=ref_grid,
        )
        scene_id = feat.get("id", "")
        scene_dt = feat.get("properties", {}).get("datetime", "")
        scene_cloud = feat.get("properties", {}).get("eo:cloud_cover")

        if read.get("status") != "ok":
            per_scene_arrays.append(None)
            per_scene_snapshots.append({
                "status": read.get("status"),
                "scene_id": scene_id,
                "scene_datetime": scene_dt,
                "scene_cloud_cover": scene_cloud,
                "error_detail": read.get("error_detail"),
            })
            continue

        clear_mask = read["clear_mask"]
        index_arrays = _compute_index_arrays(
            read["bands"], clear_mask, indices
        )
        per_scene_arrays.append({
            "index_arrays": index_arrays,
            "clear_mask": clear_mask,
            "bands": read["bands"] if include_raw_bands else None,
        })

        per_index_summary: dict[str, Any] = {}
        for name in indices:
            if name in index_arrays:
                per_index_summary[name] = _summarize_2d(
                    index_arrays[name], clear_mask
                )

        texture = {}
        if "ndvi" in index_arrays:
            entropy, contrast = _compute_glcm_texture_stats(
                index_arrays["ndvi"]
            )
            texture["ndvi"] = {
                "glcm_entropy": entropy, "glcm_contrast": contrast,
            }

        per_scene_snapshots.append({
            "status": "ok",
            "scene_id": scene_id,
            "scene_datetime": scene_dt,
            "scene_cloud_cover": scene_cloud,
            "clear_pixel_fraction": round(float(np.mean(clear_mask)), 4),
            "indices": per_index_summary,
            "texture": texture,
        })

    # Cross-scene statistics
    ok_scenes = [s for s in per_scene_snapshots if s.get("status") == "ok"]
    series_metrics: dict[str, Any] = {
        "n_valid_scenes": len(ok_scenes),
        "n_requested_scenes": len(scene_features),
    }
    for name in indices:
        series_vals = [
            s["indices"][name]["mean"]
            for s in ok_scenes
            if name in s["indices"] and s["indices"][name]["mean"] is not None
        ]
        if not series_vals:
            continue
        arr = np.asarray(series_vals, dtype=np.float64)
        series_metrics[f"{name}_temporal_mean"] = round(float(np.mean(arr)), 4)
        series_metrics[f"{name}_temporal_std"] = round(float(np.std(arr)), 4)
        series_metrics[f"{name}_temporal_cv"] = round(
            float(np.std(arr) / max(1e-9, abs(float(np.mean(arr))))), 4
        )
        series_metrics[f"{name}_temporal_range"] = [
            round(float(np.min(arr)), 4),
            round(float(np.max(arr)), 4),
        ]
        series_metrics[f"{name}_consecutive_deltas"] = [
            round(series_vals[i + 1] - series_vals[i], 4)
            for i in range(len(series_vals) - 1)
        ]

    tensor_export: dict[str, Any] | None = None
    if include_tensors and tensor_format != "none":
        tensor_export = _export_aligned_tensor(
            per_scene_arrays=per_scene_arrays,
            per_scene_meta=ok_scenes,
            indices=indices,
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


def _export_aligned_tensor(
    per_scene_arrays: list[dict[str, Any] | None],
    per_scene_meta: list[dict[str, Any]],
    indices: tuple[str, ...],
    tensor_format: str,
    include_raw_bands: bool = False,
) -> dict[str, Any]:
    """Stack per-scene index arrays into tensors of shape (n_scenes, H, W)."""
    import numpy as np

    valid = [
        (arr, meta) for arr, meta in zip(per_scene_arrays, per_scene_meta)
        if arr is not None
    ]
    if not valid:
        return {"status": "no_valid_scenes"}

    def _encode(a: np.ndarray) -> Any:
        if tensor_format == "numpy":
            return a
        buf = io.BytesIO()
        np.save(buf, a, allow_pickle=False)
        return base64.b64encode(buf.getvalue()).decode("ascii")

    arrays: dict[str, Any] = {}
    for name in indices:
        stacked_list = [
            arr["index_arrays"][name]
            for arr, _ in valid
            if name in arr["index_arrays"]
        ]
        if not stacked_list:
            continue
        stack = np.stack(stacked_list, axis=0)
        arrays[name] = {
            "shape": list(stack.shape),
            "dtype": str(stack.dtype),
            "data": _encode(stack),
        }

    clear_stack = np.stack([arr["clear_mask"] for arr, _ in valid], axis=0)
    arrays["clear_mask"] = {
        "shape": list(clear_stack.shape),
        "dtype": "bool",
        "data": _encode(clear_stack),
    }

    if include_raw_bands and valid[0][0].get("bands"):
        first_bands = valid[0][0]["bands"] or {}
        raw: dict[str, Any] = {}
        for key in first_bands.keys():
            if key == _MASK_BAND_KEY:
                continue
            stacks = [
                arr["bands"][key] for arr, _ in valid
                if arr.get("bands") and key in arr["bands"]
            ]
            if len(stacks) == len(valid):
                band_stack = np.stack(stacks, axis=0)
                raw[key] = {
                    "shape": list(band_stack.shape),
                    "dtype": str(band_stack.dtype),
                    "data": _encode(band_stack),
                }
        if raw:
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
# CLI
# ---------------------------------------------------------------------------


def _load_janus_adapter():
    """Lazy import of the optional JANUS adapter."""
    candidates = (
        "integrations.janus",
        "geo_probe.integrations.janus",
    )
    last_err: Exception | None = None
    for modpath in candidates:
        try:
            mod = importlib.import_module(modpath)
            fn = getattr(mod, "build_geo_external_data", None)
            if fn is not None:
                return fn
        except ImportError as exc:
            last_err = exc
            continue
    raise SystemExit(
        "The --janus-schema flag requires the optional 'integrations.janus' "
        f"module, which could not be imported: {last_err}"
    )


def _parse_indices_arg(value: str) -> tuple[str, ...]:
    value = value.strip()
    if not value:
        return DEFAULT_INDICES
    if value == "all":
        return tuple(INDEX_DEFINITIONS.keys())
    return tuple(
        name.strip() for name in value.split(",") if name.strip()
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Planetary physical remote-sensing probe. Queries free, keyless "
            "STAC endpoints and computes calibrated spectral indices on "
            "Sentinel-2 L2A COGs. Domain-specific extensions (agroforestry, "
            "EUDR, downstream schemas) are opt-in via --janus-schema."
        )
    )
    parser.add_argument("--lat", type=float, required=True)
    parser.add_argument("--lon", type=float, required=True)
    parser.add_argument("--radius-m", type=float, default=500.0)
    parser.add_argument("--lookback-days", type=int, default=90)
    parser.add_argument("--max-cloud-cover", type=float, default=35.0)
    parser.add_argument("--symbol", type=str, default="")
    parser.add_argument(
        "--indices", type=str, default=",".join(DEFAULT_INDICES),
        help=(
            "Comma-separated list of indices, or 'all'. Known: "
            f"{', '.join(INDEX_DEFINITIONS)}."
        ),
    )
    parser.add_argument("--max-output-size", type=int, default=256)
    parser.add_argument("--no-live-stac", action="store_true")
    parser.add_argument("--no-cogs", action="store_true")
    parser.add_argument(
        "--janus-schema", action="store_true",
        help=(
            "Emit the legacy JANUS external_data schema. Requires the "
            "optional integrations/janus.py adapter and the domains/ packs."
        ),
    )
    parser.add_argument(
        "--mode", choices=["snapshot", "series"], default="snapshot"
    )
    # Series flags
    parser.add_argument("--dates", type=str, default=None)
    parser.add_argument("--max-scenes", type=int, default=6)
    parser.add_argument("--min-days-between", type=int, default=5)
    parser.add_argument(
        "--temporal-mode", choices=["recent", "even"], default="recent"
    )
    parser.add_argument("--tensors", action="store_true")
    parser.add_argument("--include-raw-bands", action="store_true")
    args = parser.parse_args()

    coord = GeoCoordinate(
        latitude=args.lat, longitude=args.lon,
        radius_m=args.radius_m, label=args.symbol,
    )
    indices = _parse_indices_arg(args.indices)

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
            indices=indices,
            max_scenes=args.max_scenes,
            max_cloud_cover=args.max_cloud_cover,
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

    if args.janus_schema:
        build_geo_external_data = _load_janus_adapter()
        payload = build_geo_external_data(
            coord=coord,
            lookback_days=args.lookback_days,
            query_live_stac=not args.no_live_stac,
            extract_cogs=not args.no_cogs,
        )
    else:
        payload = build_geo_snapshot(
            coord=coord,
            indices=indices,
            lookback_days=args.lookback_days,
            max_cloud_cover=args.max_cloud_cover,
            query_live_stac=not args.no_live_stac,
            extract_cogs=not args.no_cogs,
            max_output_size=args.max_output_size,
        )
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()