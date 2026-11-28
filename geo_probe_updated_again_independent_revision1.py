"""
geo_probe_updated_again_independent.py

Planetary WGS84 coordinate probe and free Copernicus / Element84
Earth Search STAC and Sentinel-2 COG extractor.

Design principles:
- No paid APIs or API keys.
- Dynamic UTC imagery queries.
- Direct access to public Sentinel-2 COG assets.
- Common-grid reprojection before spectral calculations.
- Explicit nodata and cloud masking.
- No fabricated environmental observations.
- Spectral vegetation-loss screening, not legal EUDR determinations.
- Carbon estimates are explicitly non-IPCC unless independently
  calculated using applicable IPCC methodology and activity data.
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

COPERNICUS_STAC_SEARCH_URL = (
    "https://stac.dataspace.copernicus.eu/v1/search"
)

ELEMENT84_STAC_SEARCH_URL = (
    "https://earth-search.aws.element84.com/v1/search"
)

EUDR_BASELINE_DATETIME_RANGE = (
    "2019-01-01T00:00:00Z/2020-12-31T23:59:59Z"
)

INVALID_SCL_CLASSES = (0, 1, 3, 8, 9, 10, 11)


@dataclass(frozen=True)
class GeoCoordinate:
    latitude: float
    longitude: float
    radius_m: float = 500.0
    label: str = ""

    def __post_init__(self):
        _validate_coordinate(
            self.latitude,
            self.longitude,
            self.radius_m,
        )

    @property
    def is_tropical_belt(self):
        return abs(self.latitude) <= 23.436

    def to_bbox(self):
        """
        Return conventional WGS84 bbox.

        For antimeridian-crossing areas, west > east indicates
        that the area crosses the longitude discontinuity.
        """
        lat_delta = self.radius_m / 111320.0

        cos_lat = max(
            0.01,
            abs(math.cos(math.radians(self.latitude))),
        )

        lon_delta = self.radius_m / (111320.0 * cos_lat)

        south = max(-90.0, self.latitude - lat_delta)
        north = min(90.0, self.latitude + lat_delta)

        west_raw = self.longitude - lon_delta
        east_raw = self.longitude + lon_delta

        west = ((west_raw + 180.0) % 360.0) - 180.0
        east = ((east_raw + 180.0) % 360.0) - 180.0

        return (
            round(west, 7),
            round(south, 7),
            round(east, 7),
            round(north, 7),
        )

    def to_bboxes(self):
        west, south, east, north = self.to_bbox()

        if west <= east:
            return [[west, south, east, north]]

        return [
            [west, south, 180.0, north],
            [-180.0, south, east, north],
        ]


def _validate_coordinate(latitude, longitude, radius_m):
    values = (latitude, longitude, radius_m)

    if not all(math.isfinite(float(v)) for v in values):
        raise ValueError("Coordinates and radius must be finite.")

    if not -90 <= latitude <= 90:
        raise ValueError("Latitude must be within [-90, 90].")

    if not -180 <= longitude <= 180:
        raise ValueError("Longitude must be within [-180, 180].")

    if radius_m <= 0:
        raise ValueError("Radius must be positive.")


def _dynamic_datetime_range(
    lookback_days=90,
    reference_utc=None,
):
    if not isinstance(lookback_days, int) or lookback_days < 1:
        raise ValueError("lookback_days must be a positive integer.")

    end = reference_utc or datetime.now(timezone.utc)

    if end.tzinfo is None:
        raise ValueError("reference_utc must be timezone-aware.")

    end = end.astimezone(timezone.utc)
    start = end - timedelta(days=lookback_days)

    return (
        f"{start.strftime('%Y-%m-%dT%H:%M:%SZ')}/"
        f"{end.strftime('%Y-%m-%dT%H:%M:%SZ')}"
    )


def _post_json(url, body, timeout_s=15.0):
    payload = json.dumps(body).encode("utf-8")

    request = urllib.request.Request(
        url,
        data=payload,
        headers={
            "Content-Type": "application/json",
            "Accept": "application/geo+json, application/json",
            "User-Agent": "GeoProbe/2.0",
        },
        method="POST",
    )

    try:
        with urllib.request.urlopen(
            request,
            timeout=timeout_s,
        ) as response:
            result = json.loads(
                response.read().decode("utf-8")
            )

    except urllib.error.HTTPError as exc:
        raise RuntimeError(
            f"STAC HTTP error: {exc.code}"
        ) from exc

    except urllib.error.URLError as exc:
        raise RuntimeError(
            f"STAC connection error: {exc.reason}"
        ) from exc

    except json.JSONDecodeError as exc:
        raise RuntimeError(
            "STAC returned invalid JSON."
        ) from exc

    if not isinstance(result, dict):
        raise RuntimeError("Unexpected STAC response.")

    return result


def _stac_search(
    endpoint,
    coord,
    collections,
    datetime_range,
    limit=6,
    timeout_s=15.0,
    query=None,
):
    """
    Query all bbox fragments and deduplicate by item ID.
    """

    features = {}

    for bbox in coord.to_bboxes():
        body = {
            "bbox": bbox,
            "collections": list(collections),
            "datetime": datetime_range,
            "limit": limit,
        }

        if query:
            body["query"] = query

        response = _post_json(
            endpoint,
            body,
            timeout_s=timeout_s,
        )

        for feature in response.get("features", []):
            item_id = feature.get("id")

            if item_id:
                features[item_id] = feature

    return list(features.values())


def query_copernicus_stac_scenes(
    coord,
    collections=("sentinel-2-l2a", "sentinel-1-grd"),
    lookback_days=90,
    limit=6,
    timeout_s=15.0,
):
    dt_range = _dynamic_datetime_range(lookback_days)

    try:
        features = _stac_search(
            COPERNICUS_STAC_SEARCH_URL,
            coord,
            collections,
            dt_range,
            limit,
            timeout_s,
        )

        scenes = [
            {
                "id": item.get("id"),
                "collection": item.get("collection"),
                "datetime": item.get(
                    "properties", {}
                ).get("datetime"),
                "cloud_cover": item.get(
                    "properties", {}
                ).get("eo:cloud_cover"),
            }
            for item in features
        ]

        return {
            "status": "ok",
            "source": "copernicus_dataspace_stac",
            "datetime_range": dt_range,
            "scene_count": len(scenes),
            "scenes": scenes,
        }

    except Exception as exc:
        return {
            "status": "unavailable",
            "source": "copernicus_dataspace_stac",
            "datetime_range": dt_range,
            "error": str(exc),
            "scene_count": 0,
            "scenes": [],
        }


def safe_normalized_difference(a, b, epsilon=1e-8):
    import numpy as np

    a = np.asarray(a, dtype=np.float32)
    b = np.asarray(b, dtype=np.float32)

    result = np.full(a.shape, np.nan, dtype=np.float32)

    valid = (
        np.isfinite(a)
        & np.isfinite(b)
        & (np.abs(a + b) > epsilon)
    )

    np.divide(
        a - b,
        a + b,
        out=result,
        where=valid,
    )

    return result


def _compute_glcm_texture_stats(array_2d, levels=16):
    import numpy as np

    valid = array_2d[np.isfinite(array_2d)]

    if valid.size < 4:
        return None, None

    vmin = float(valid.min())
    vmax = float(valid.max())

    if vmax - vmin < 1e-9:
        return 0.0, 0.0

    scaled = (
        (array_2d - vmin)
        / (vmax - vmin)
        * (levels - 1)
    )

    q = np.full(array_2d.shape, -1, dtype=np.int32)

    mask = np.isfinite(array_2d)

    q[mask] = np.clip(
        scaled[mask],
        0,
        levels - 1,
    ).astype(np.int32)

    glcm = np.zeros(
        (levels, levels),
        dtype=np.float64,
    )

    for first, second in (
        (q[:, :-1], q[:, 1:]),
        (q[:-1, :], q[1:, :]),
    ):
        valid_pairs = (first >= 0) & (second >= 0)

        a = first[valid_pairs]
        b = second[valid_pairs]

        np.add.at(glcm, (a, b), 1)
        np.add.at(glcm, (b, a), 1)

    total = glcm.sum()

    if total == 0:
        return None, None

    probability = glcm / total

    nonzero = probability[probability > 0]

    entropy = -np.sum(
        nonzero * np.log2(nonzero)
    )

    indices = np.arange(levels)

    contrast = np.sum(
        probability
        * (indices[:, None] - indices[None, :]) ** 2
    )

    return round(float(entropy), 4), round(
        float(contrast), 4
    )


def _read_scene_bands(
    scene_feature,
    bbox_4326,
    full_multiband=True,
):
    """
    Read all bands onto one common NIR reference grid.

    The reference transform, CRS and dimensions are shared by every
    output band. Equal array dimensions alone are not considered
    sufficient evidence of spatial alignment.
    """

    import numpy as np
    import rasterio

    from rasterio.enums import Resampling
    from rasterio.warp import (
        transform_bounds,
        reproject,
    )
    from rasterio.windows import from_bounds

    assets = scene_feature.get("assets", {})

    required = (
        ("red", "rededge1", "nir", "nir08", "swir16", "scl")
        if full_multiband
        else ("red", "nir", "scl")
    )

    for key in required:
        if not assets.get(key, {}).get("href"):
            return None

    with rasterio.Env(
        GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
        CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
    ):

        with rasterio.open(
            assets["nir"]["href"]
        ) as reference:

            bounds = transform_bounds(
                "EPSG:4326",
                reference.crs,
                *bbox_4326,
                densify_pts=21,
            )

            window = (
                from_bounds(
                    *bounds,
                    transform=reference.transform,
                )
                .round_offsets()
                .round_lengths()
            )

            window = window.intersection(
                rasterio.windows.Window(
                    0,
                    0,
                    reference.width,
                    reference.height,
                )
            )

            if window.width <= 0 or window.height <= 0:
                return None

            height = max(
                4,
                min(512, int(window.height)),
            )

            width = max(
                4,
                min(512, int(window.width)),
            )

            reference_transform = reference.window_transform(
                window
            )

            output_transform = reference_transform * (
                reference.width / reference.width,
                1,
                0,
                0,
                reference.height / reference.height,
            )

            # Preserve the reference grid while limiting output size.
            from rasterio.transform import Affine

            scale_x = window.width / width
            scale_y = window.height / height

            output_transform = (
                reference.window_transform(window)
                * Affine.scale(scale_x, scale_y)
            )

            target_crs = reference.crs

        def read_aligned(key, categorical=False):
            destination = np.full(
                (height, width),
                np.nan,
                dtype=np.float32,
            )

            with rasterio.open(
                assets[key]["href"]
            ) as source:

                raw = source.read(1).astype(
                    np.float32
                )

                source_nodata = source.nodata

                if source_nodata is not None:
                    raw[raw == source_nodata] = np.nan

                reproject(
                    source=raw,
                    destination=destination,
                    src_transform=source.transform,
                    src_crs=source.crs,
                    src_nodata=np.nan,
                    dst_transform=output_transform,
                    dst_crs=target_crs,
                    dst_nodata=np.nan,
                    resampling=(
                        Resampling.nearest
                        if categorical
                        else Resampling.bilinear
                    ),
                )

            return destination

        nir = read_aligned("nir")
        red = read_aligned("red")
        scl = read_aligned("scl", categorical=True)

        clear = (
            np.isfinite(nir)
            & np.isfinite(red)
            & np.isfinite(scl)
            & ~np.isin(
                np.nan_to_num(scl, nan=0).astype(np.int32),
                INVALID_SCL_CLASSES,
            )
        )

        if int(clear.sum()) < 4:
            return None

        ndvi = safe_normalized_difference(
            nir,
            red,
        )

        result = {
            "clear_mask": clear,
            "ndvi_2d": ndvi,
            "transform": output_transform,
            "crs": target_crs,
            "shape": (height, width),
        }

        if full_multiband:
            rededge1 = read_aligned("rededge1")
            nir08 = read_aligned("nir08")
            swir16 = read_aligned("swir16")

            result["ndmi_2d"] = safe_normalized_difference(
                nir,
                swir16,
            )

            result["ndre_2d"] = safe_normalized_difference(
                nir08,
                rededge1,
            )

            all_valid = (
                clear
                & np.isfinite(result["ndvi_2d"])
                & np.isfinite(result["ndmi_2d"])
                & np.isfinite(result["ndre_2d"])
            )

            result["clear_mask"] = all_valid

            for key in ("ndvi_2d", "ndmi_2d", "ndre_2d"):
                result[key][~all_valid] = np.nan

        else:
            result["ndvi_2d"][~clear] = np.nan

        return result


def _mean_valid(array):
    import numpy as np

    if not np.any(np.isfinite(array)):
        return None

    return round(float(np.nanmean(array)), 4)


def extract_element84_cog_indices(
    coord,
    lookback_days=90,
    max_cloud_cover=35.0,
    timeout_s=15.0,
):
    try:
        import numpy as np
        import rasterio  # noqa
    except ImportError:
        return {
            "status": "optional_deps_missing",
            "note": "Install numpy and rasterio.",
        }

    live_range = _dynamic_datetime_range(
        lookback_days
    )

    try:
        features = _stac_search(
            ELEMENT84_STAC_SEARCH_URL,
            coord,
            ["sentinel-2-l2a"],
            live_range,
            limit=10,
            timeout_s=timeout_s,
            query={
                "eo:cloud_cover": {
                    "lt": max_cloud_cover
                }
            },
        )

    except Exception as exc:
        return {
            "status": "stac_unreachable",
            "datetime_range": live_range,
            "error": str(exc),
        }

    if not features:
        return {
            "status": "no_scenes",
            "datetime_range": live_range,
        }

    best = min(
        features,
        key=lambda item: float(
            item.get("properties", {}).get(
                "eo:cloud_cover", 100
            )
            or 100
        ),
    )

    try:
        current = _read_scene_bands(
            best,
            coord.to_bbox(),
            full_multiband=True,
        )

        if current is None:
            return {
                "status": "no_valid_pixels",
                "scene_id": best.get("id"),
            }

        clear = current["clear_mask"]

        ndvi = current["ndvi_2d"]
        ndmi = current["ndmi_2d"]
        ndre = current["ndre_2d"]

        clear_fraction = float(clear.mean())

        entropy, contrast = (
            _compute_glcm_texture_stats(ndvi)
        )

        # A spectral threshold indicator, not a validated
        # physical measurement of shade-tree canopy cover.
        canopy_indicator = (
            clear
            & (ndvi >= 0.65)
            & (ndre >= 0.32)
        )

        canopy_fraction = (
            float(canopy_indicator.sum())
            / max(1.0, float(clear.sum()))
            * 100
        )

        baseline_loss = None
        baseline_id = None

        try:
            baseline_features = _stac_search(
                ELEMENT84_STAC_SEARCH_URL,
                coord,
                ["sentinel-2-l2a"],
                EUDR_BASELINE_DATETIME_RANGE,
                limit=10,
                timeout_s=timeout_s,
                query={
                    "eo:cloud_cover": {
                        "lt": max_cloud_cover
                    }
                },
            )

            if baseline_features:
                baseline_scene = min(
                    baseline_features,
                    key=lambda item: float(
                        item.get("properties", {}).get(
                            "eo:cloud_cover", 100
                        )
                        or 100
                    ),
                )

                baseline = _read_scene_bands(
                    baseline_scene,
                    coord.to_bbox(),
                    full_multiband=False,
                )

                if baseline is not None:
                    from rasterio.warp import reproject
                    from rasterio.enums import Resampling

                    aligned_baseline = np.full(
                        current["shape"],
                        np.nan,
                        dtype=np.float32,
                    )

                    reproject(
                        source=baseline["ndvi_2d"],
                        destination=aligned_baseline,
                        src_transform=baseline["transform"],
                        src_crs=baseline["crs"],
                        dst_transform=current["transform"],
                        dst_crs=current["crs"],
                        src_nodata=np.nan,
                        dst_nodata=np.nan,
                        resampling=Resampling.bilinear,
                    )

                    joint = (
                        clear
                        & np.isfinite(aligned_baseline)
                    )

                    baseline_vegetation = (
                        joint
                        & (aligned_baseline >= 0.60)
                    )

                    denominator = int(
                        baseline_vegetation.sum()
                    )

                    if denominator >= 4:
                        loss = (
                            baseline_vegetation
                            & (ndvi < 0.35)
                        )

                        baseline_loss = round(
                            float(loss.sum())
                            / denominator
                            * 100,
                            3,
                        )

                        baseline_id = baseline_scene.get(
                            "id"
                        )

        except Exception:
            baseline_loss = None

        return {
            "status": "ok",
            "source": "element84_earth_search_cog",
            "datetime_range": live_range,
            "scene_id": best.get("id"),
            "datetime": best.get(
                "properties", {}
            ).get("datetime"),
            "scene_cloud_cover": best.get(
                "properties", {}
            ).get("eo:cloud_cover"),
            "clear_pixel_fraction": round(
                clear_fraction,
                4,
            ),
            "ndvi_mean": _mean_valid(ndvi),
            "ndmi_mean": _mean_valid(ndmi),
            "ndre_mean": _mean_valid(ndre),
            "glcm_entropy": entropy,
            "glcm_contrast": contrast,
            "spectral_dense_vegetation_fraction_pct": round(
                canopy_fraction,
                2,
            ),
            "vegetation_loss_screening_pct": baseline_loss,
            "baseline_scene_id": baseline_id,
            "legal_deforestation_determination": None,
            "methodology": {
                "spectral_indices": "normalized_difference",
                "vegetation_loss": "spectral_change_screening",
                "canopy_fraction": "spectral_threshold_indicator",
            },
        }

    except Exception as exc:
        return {
            "status": "cog_read_error",
            "scene_id": best.get("id"),
            "error": str(exc),
        }


def compute_ipcc_tier1_agroforestry_flux(*args, **kwargs):
    raise NotImplementedError(
        "This implementation does not claim IPCC Tier 1 compliance. "
        "Use an explicitly documented methodology, applicable IPCC "
        "default factors and verified activity data before calculating "
        "or publishing a carbon flux estimate."
    )


def build_geo_external_data(
    coord,
    crop_type="generic",
    lookback_days=90,
    sensor_overrides=None,
    query_live_stac=True,
    extract_cogs=True,
):
    now = datetime.now(timezone.utc)

    overrides = dict(sensor_overrides or {})

    stac = (
        query_copernicus_stac_scenes(
            coord,
            lookback_days=lookback_days,
        )
        if query_live_stac
        else {"status": "skipped"}
    )

    cog = (
        extract_element84_cog_indices(
            coord,
            lookback_days=lookback_days,
        )
        if query_live_stac and extract_cogs
        else {"status": "skipped"}
    )

    observations = {
        "latitude": coord.latitude,
        "longitude": coord.longitude,
    }

    derived = {}
    estimates = {}

    if cog.get("status") == "ok":
        derived.update({
            "ndvi_mean": cog.get("ndvi_mean"),
            "ndmi_mean": cog.get("ndmi_mean"),
            "ndre_mean": cog.get("ndre_mean"),
            "glcm_entropy": cog.get("glcm_entropy"),
            "glcm_contrast": cog.get("glcm_contrast"),
            "spectral_dense_vegetation_fraction_pct": (
                cog.get(
                    "spectral_dense_vegetation_fraction_pct"
                )
            ),
            "vegetation_loss_screening_pct": (
                cog.get("vegetation_loss_screening_pct")
            ),
        })

    # User-supplied values are retained as supplied data,
    # never silently promoted to satellite observations.
    for key, value in overrides.items():
        observations[key] = value

    key = (
        coord.label.strip()
        or f"{coord.latitude:.5f},{coord.longitude:.5f}"
    )

    return {
        "geo_coordinate": {
            "key": key,
            "latitude": coord.latitude,
            "longitude": coord.longitude,
            "radius_m": coord.radius_m,
            "bbox": coord.to_bbox(),
            "bbox_parts": coord.to_bboxes(),
            "is_tropical_belt": coord.is_tropical_belt,
            "as_of_date_utc": now.strftime("%Y-%m-%d"),
            "queried_at_utc": now.isoformat(),
            "lookback_days": lookback_days,
            "copernicus_stac": stac,
            "element84_cog": cog,
        },
        "observations": observations,
        "derived_indicators": derived,
        "estimates": estimates,
        "methodology": {
            "carbon_flux": "not_calculated",
            "ipcc_tier": None,
            "eudr_legal_determination": None,
            "vegetation_loss": "spectral_screening_only",
        },
    }


def main():
    parser = argparse.ArgumentParser(
        description="Open Copernicus / Element84 satellite probe."
    )

    parser.add_argument("--lat", type=float, required=True)
    parser.add_argument("--lon", type=float, required=True)

    parser.add_argument(
        "--radius-m",
        type=float,
        default=500.0,
    )

    parser.add_argument(
        "--lookback-days",
        type=int,
        default=90,
    )

    parser.add_argument("--symbol", default="")
    parser.add_argument("--crop", default="generic")

    parser.add_argument(
        "--no-live-stac",
        action="store_true",
    )

    parser.add_argument(
        "--no-cogs",
        action="store_true",
    )

    args = parser.parse_args()

    coord = GeoCoordinate(
        latitude=args.lat,
        longitude=args.lon,
        radius_m=args.radius_m,
        label=args.symbol,
    )

    result = build_geo_external_data(
        coord,
        crop_type=args.crop,
        lookback_days=args.lookback_days,
        query_live_stac=not args.no_live_stac,
        extract_cogs=not args.no_cogs,
    )

    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()