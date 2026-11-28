
"""
geo_probe_updated_again_independent.py

Planetary WGS84 coordinate probe and free Copernicus / Element84
Earth Search STAC and Sentinel-2 COG extractor.

Design principles:
- No paid APIs or API keys.
- Dynamic UTC imagery queries.
- Direct access to public Sentinel-2 COG assets.
- Common local projected grid for all bands and dates.
- Explicit raster scale/offset, nodata and cloud masking.
- Multi-scene 2020 Sentinel-2 baseline for EUDR-relevant screening.
- Spectral change is evidence for screening, not a legal determination.
- No fabricated canopy, shade, biomass or carbon observations.
- No unsupported IPCC Tier 1 calculations.

Optional dependencies:
    pip install numpy rasterio

The module uses the Element84 Earth Search Sentinel-2 L2A collection
for public COG access. It also queries Copernicus Data Space STAC for
catalogue discovery.

Important:
Sentinel-2 spectral change can identify possible vegetation loss.
It cannot, by itself, establish the EUDR legal definition of
deforestation, which requires forest-to-agricultural-use conversion
and consideration of the Regulation's forest criteria.
"""

from __future__ import annotations

import argparse
import json
import math
import time
import urllib.error
import urllib.request

from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from typing import Any
from urllib.parse import urlparse


# The new CDSE STAC endpoint was announced in October 2026.
# The previous endpoint remains available during the transition.
COPERNICUS_STAC_SEARCH_URL = (
    "https://stac.opensearch.dataspace.copernicus.eu/v1/search"
)

COPERNICUS_STAC_FALLBACK_URL = (
    "https://stac.dataspace.copernicus.eu/v1/search"
)

ELEMENT84_STAC_SEARCH_URL = (
    "https://earth-search.aws.element84.com/v1/search"
)

EUDR_REFERENCE_DATE = "2020-12-31"

EUDR_BASELINE_DATETIME_RANGE = (
    "2020-01-01T00:00:00Z/2020-12-31T23:59:59Z"
)

# Sentinel-2 Scene Classification Layer classes excluded from
# the clear-pixel mask:
# 0  = no data
# 1  = saturated or defective
# 3  = cloud shadow
# 8  = medium-probability cloud
# 9  = high-probability cloud
# 10 = thin cirrus
# 11 = snow or ice
INVALID_SCL_CLASSES = (0, 1, 3, 8, 9, 10, 11)

DEFAULT_BASELINE_NDVI_THRESHOLD = 0.60
DEFAULT_CURRENT_NDVI_THRESHOLD = 0.35


@dataclass(frozen=True)
class GeoCoordinate:
    latitude: float
    longitude: float
    radius_m: float = 500.0
    label: str = ""

    def __post_init__(self):
        latitude = float(self.latitude)
        longitude = float(self.longitude)
        radius_m = float(self.radius_m)

        _validate_coordinate(
            latitude,
            longitude,
            radius_m,
        )

        object.__setattr__(self, "latitude", latitude)
        object.__setattr__(self, "longitude", longitude)
        object.__setattr__(self, "radius_m", radius_m)
        object.__setattr__(self, "label", str(self.label or ""))

    @property
    def is_tropical_belt(self):
        return abs(self.latitude) <= 23.436

    def to_bbox(self):
        """
        Return a conventional WGS84 bounding box.

        For an antimeridian-crossing area, west > east.
        Use to_bboxes() when passing the geometry to STAC.
        """

        lat_delta = self.radius_m / 111320.0

        cos_lat = max(
            0.01,
            abs(math.cos(math.radians(self.latitude))),
        )

        lon_delta = self.radius_m / (
            111320.0 * cos_lat
        )

        south = max(
            -90.0,
            self.latitude - lat_delta,
        )

        north = min(
            90.0,
            self.latitude + lat_delta,
        )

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
        """
        Return one or two valid STAC bboxes.

        A location crossing the antimeridian is represented by
        two boxes rather than an invalid west/east interval.
        """

        west, south, east, north = self.to_bbox()

        if west <= east:
            return [[west, south, east, north]]

        return [
            [west, south, 180.0, north],
            [-180.0, south, east, north],
        ]


def _validate_coordinate(
    latitude,
    longitude,
    radius_m,
):
    values = (
        latitude,
        longitude,
        radius_m,
    )

    if not all(
        math.isfinite(float(value))
        for value in values
    ):
        raise ValueError(
            "Coordinates and radius must be finite."
        )

    if not -90.0 <= latitude <= 90.0:
        raise ValueError(
            "Latitude must be within [-90, 90]."
        )

    if not -180.0 <= longitude <= 180.0:
        raise ValueError(
            "Longitude must be within [-180, 180]."
        )

    if radius_m <= 0:
        raise ValueError(
            "Radius must be positive."
        )


def _dynamic_datetime_range(
    lookback_days=90,
    reference_utc=None,
):
    if (
        isinstance(lookback_days, bool)
        or not isinstance(lookback_days, int)
        or lookback_days < 1
    ):
        raise ValueError(
            "lookback_days must be a positive integer."
        )

    end = reference_utc or datetime.now(timezone.utc)

    if end.tzinfo is None:
        raise ValueError(
            "reference_utc must be timezone-aware."
        )

    end = end.astimezone(timezone.utc)
    start = end - timedelta(days=lookback_days)

    return (
        f"{start.strftime('%Y-%m-%dT%H:%M:%SZ')}/"
        f"{end.strftime('%Y-%m-%dT%H:%M:%SZ')}"
    )


def _decode_json_response(response):
    try:
        result = json.loads(
            response.read().decode("utf-8")
        )
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise RuntimeError(
            "STAC returned invalid JSON."
        ) from exc

    if not isinstance(result, dict):
        raise RuntimeError(
            "Unexpected STAC response: expected a JSON object."
        )

    return result


def _post_json(
    url,
    body,
    timeout_s=20.0,
):
    payload = json.dumps(body).encode("utf-8")

    request = urllib.request.Request(
        url,
        data=payload,
        headers={
            "Content-Type": "application/json",
            "Accept": "application/geo+json, application/json",
            "User-Agent": "GeoProbe/2.1",
        },
        method="POST",
    )

    try:
        with urllib.request.urlopen(
            request,
            timeout=timeout_s,
        ) as response:
            return _decode_json_response(response)

    except urllib.error.HTTPError as exc:
        detail = ""

        try:
            detail = exc.read(500).decode(
                "utf-8",
                errors="replace",
            )
        except Exception:
            pass

        raise RuntimeError(
            f"STAC HTTP error {exc.code}: {detail}"
        ) from exc

    except urllib.error.URLError as exc:
        raise RuntimeError(
            f"STAC connection error: {exc.reason}"
        ) from exc

    except TimeoutError as exc:
        raise RuntimeError(
            "STAC request timed out."
        ) from exc


def _get_json(
    url,
    timeout_s=20.0,
):
    request = urllib.request.Request(
        url,
        headers={
            "Accept": "application/geo+json, application/json",
            "User-Agent": "GeoProbe/2.1",
        },
        method="GET",
    )

    try:
        with urllib.request.urlopen(
            request,
            timeout=timeout_s,
        ) as response:
            return _decode_json_response(response)

    except urllib.error.HTTPError as exc:
        raise RuntimeError(
            f"STAC pagination HTTP error: {exc.code}"
        ) from exc

    except urllib.error.URLError as exc:
        raise RuntimeError(
            f"STAC pagination connection error: {exc.reason}"
        ) from exc

    except TimeoutError as exc:
        raise RuntimeError(
            "STAC pagination request timed out."
        ) from exc


def _request_stac_page(
    url,
    body=None,
    method="POST",
    timeout_s=20.0,
):
    method = (method or "GET").upper()

    if method == "POST":
        return _post_json(
            url,
            body or {},
            timeout_s=timeout_s,
        )

    if method == "GET":
        return _get_json(
            url,
            timeout_s=timeout_s,
        )

    raise RuntimeError(
        f"Unsupported STAC pagination method: {method}"
    )


def _stac_search_single_endpoint(
    endpoint,
    coord,
    collections,
    datetime_range,
    limit=50,
    timeout_s=20.0,
    query=None,
    max_items=100,
):
    """
    Query all bbox fragments and follow STAC pagination links.

    Results are deduplicated by Item ID. Pagination is bounded by
    max_items so an unexpectedly large catalogue response cannot
    cause an unbounded download.
    """

    features = {}

    for bbox in coord.to_bboxes():
        body = {
            "bbox": bbox,
            "collections": list(collections),
            "datetime": datetime_range,
            "limit": min(int(limit), 200),
        }

        if query:
            body["query"] = query

        response = _post_json(
            endpoint,
            body,
            timeout_s=timeout_s,
        )

        pages = 0

        while isinstance(response, dict):
            pages += 1

            for feature in response.get("features", []):
                if not isinstance(feature, dict):
                    continue

                item_id = feature.get("id")

                if item_id:
                    features[item_id] = feature

                if len(features) >= max_items:
                    return list(features.values())

            next_link = next(
                (
                    link
                    for link in response.get("links", [])
                    if link.get("rel") == "next"
                    and link.get("href")
                ),
                None,
            )

            if not next_link or pages >= 20:
                break

            next_method = next_link.get(
                "method",
                "GET",
            )

            next_body = next_link.get("body")

            response = _request_stac_page(
                next_link["href"],
                body=next_body,
                method=next_method,
                timeout_s=timeout_s,
            )

    return list(features.values())


def _stac_search(
    endpoint,
    coord,
    collections,
    datetime_range,
    limit=50,
    timeout_s=20.0,
    query=None,
    max_items=100,
):
    """
    Search the preferred endpoint, falling back to the current
    CDSE endpoint if the new endpoint is unavailable.

    Element84 searches use their own endpoint and do not use
    the Copernicus fallback.
    """

    endpoints = [endpoint]

    if endpoint == COPERNICUS_STAC_SEARCH_URL:
        endpoints.append(
            COPERNICUS_STAC_FALLBACK_URL
        )

    errors = []

    for candidate in endpoints:
        try:
            return _stac_search_single_endpoint(
                candidate,
                coord,
                collections,
                datetime_range,
                limit=limit,
                timeout_s=timeout_s,
                query=query,
                max_items=max_items,
            )

        except Exception as exc:
            errors.append(
                f"{candidate}: {exc}"
            )

    raise RuntimeError(
        "All configured STAC endpoints failed. "
        + " | ".join(errors)
    )


def query_copernicus_stac_scenes(
    coord,
    collections=(
        "sentinel-2-l2a",
        "sentinel-1-grd",
    ),
    lookback_days=90,
    limit=20,
    timeout_s=20.0,
):
    dt_range = _dynamic_datetime_range(
        lookback_days
    )

    try:
        features = _stac_search(
            COPERNICUS_STAC_SEARCH_URL,
            coord,
            collections,
            dt_range,
            limit=limit,
            timeout_s=timeout_s,
            max_items=100,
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
                "platform": item.get(
                    "properties", {}
                ).get("platform"),
            }
            for item in features
        ]

        return {
            "status": "ok",
            "source": "copernicus_dataspace_stac",
            "endpoint": COPERNICUS_STAC_SEARCH_URL,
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


def safe_normalized_difference(
    a,
    b,
    epsilon=1e-8,
):
    """
    Calculate (a - b) / (a + b).

    Invalid and near-zero denominators are returned as NaN.
    """

    import numpy as np

    a = np.asarray(
        a,
        dtype=np.float32,
    )

    b = np.asarray(
        b,
        dtype=np.float32,
    )

    result = np.full(
        a.shape,
        np.nan,
        dtype=np.float32,
    )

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


def _compute_glcm_texture_stats(
    array_2d,
    levels=16,
):
    """
    Calculate simple two-direction GLCM entropy and contrast.

    This is a descriptive texture statistic, not a land-cover
    classifier or a validated forest-structure measurement.
    """

    import numpy as np

    valid = array_2d[
        np.isfinite(array_2d)
    ]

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

    quantized = np.full(
        array_2d.shape,
        -1,
        dtype=np.int32,
    )

    mask = np.isfinite(array_2d)

    quantized[mask] = np.clip(
        scaled[mask],
        0,
        levels - 1,
    ).astype(np.int32)

    glcm = np.zeros(
        (levels, levels),
        dtype=np.float64,
    )

    for first, second in (
        (quantized[:, :-1], quantized[:, 1:]),
        (quantized[:-1, :], quantized[1:, :]),
    ):
        valid_pairs = (
            (first >= 0)
            & (second >= 0)
        )

        a = first[valid_pairs]
        b = second[valid_pairs]

        np.add.at(
            glcm,
            (a, b),
            1,
        )

        np.add.at(
            glcm,
            (b, a),
            1,
        )

    total = glcm.sum()

    if total == 0:
        return None, None

    probability = glcm / total

    nonzero = probability[
        probability > 0
    ]

    entropy = -np.sum(
        nonzero * np.log2(nonzero)
    )

    indices = np.arange(levels)

    contrast = np.sum(
        probability
        * (
            indices[:, None]
            - indices[None, :]
        ) ** 2
    )

    return (
        round(float(entropy), 4),
        round(float(contrast), 4),
    )


def _target_grid(coord):
    """
    Create a stable local azimuthal-equidistant grid.

    All scenes and bands for a coordinate use exactly this CRS,
    transform and shape. This avoids comparing rasters merely
    because their NumPy arrays happen to have equal dimensions.

    The output is capped at 512 pixels per side. At the default
    500 m radius, the nominal resolution is approximately 10 m.
    """

    from rasterio.crs import CRS
    from rasterio.transform import from_origin

    radius = coord.radius_m

    width = min(
        512,
        max(4, int(math.ceil((2.0 * radius) / 10.0))),
    )

    height = width

    pixel_size = (
        (2.0 * radius) / width
    )

    target_crs = CRS.from_proj4(
        "+proj=aeqd "
        f"+lat_0={coord.latitude} "
        f"+lon_0={coord.longitude} "
        "+datum=WGS84 "
        "+units=m "
        "+no_defs"
    )

    transform = from_origin(
        -radius,
        radius,
        pixel_size,
        pixel_size,
    )

    return (
        target_crs,
        transform,
        width,
        height,
    )


def _asset_nodata(asset, source):
    """
    Prefer the opened raster's nodata metadata.
    Fall back to STAC raster:bands metadata.
    """

    if source.nodata is not None:
        return source.nodata

    raster_bands = asset.get(
        "raster:bands",
        [],
    )

    if raster_bands:
        return raster_bands[0].get("nodata")

    return None


def _asset_scale_offset(asset, source):
    """
    Read scale and offset from the raster or STAC asset metadata.
    """

    scale = 1.0
    offset = 0.0

    try:
        if source.scales:
            scale = float(source.scales[0])

        if source.offsets:
            offset = float(source.offsets[0])

    except Exception:
        pass

    raster_bands = asset.get(
        "raster:bands",
        [],
    )

    if raster_bands:
        metadata = raster_bands[0]

        if scale == 1.0:
            scale = float(
                metadata.get("scale", scale)
            )

        if offset == 0.0:
            offset = float(
                metadata.get("offset", offset)
            )

    return scale, offset


def _read_scene_bands(
    scene_feature,
    coord,
    full_multiband=True,
):
    """
    Read Sentinel-2 assets onto one common local projected grid.

    Reflectance bands use bilinear resampling.
    The categorical SCL layer uses nearest-neighbour resampling.

    Reflectance scale and offset metadata are applied after
    reprojection. Nodata is propagated as NaN.

    Required Element84 Sentinel-2 asset names:
        red, nir, scl

    Additional assets for full_multiband=True:
        rededge1, nir08, swir16
    """

    import numpy as np
    import rasterio

    from rasterio.enums import Resampling
    from rasterio.warp import reproject

    assets = scene_feature.get(
        "assets",
        {},
    )

    required = (
        (
            "red",
            "rededge1",
            "nir",
            "nir08",
            "swir16",
            "scl",
        )
        if full_multiband
        else (
            "red",
            "nir",
            "scl",
        )
    )

    for key in required:
        if not assets.get(key, {}).get("href"):
            return None

    (
        target_crs,
        target_transform,
        width,
        height,
    ) = _target_grid(coord)

    def read_aligned(
        key,
        categorical=False,
    ):
        asset = assets[key]

        destination = np.full(
            (height, width),
            np.nan,
            dtype=np.float32,
        )

        with rasterio.open(
            asset["href"]
        ) as source:

            nodata = _asset_nodata(
                asset,
                source,
            )

            scale, offset = (
                _asset_scale_offset(
                    asset,
                    source,
                )
            )

            reproject(
                source=rasterio.band(
                    source,
                    1,
                ),
                destination=destination,
                src_transform=source.transform,
                src_crs=source.crs,
                src_nodata=nodata,
                dst_transform=target_transform,
                dst_crs=target_crs,
                dst_nodata=np.nan,
                resampling=(
                    Resampling.nearest
                    if categorical
                    else Resampling.bilinear
                ),
                init_dest_nodata=True,
            )

        if not categorical:
            destination = (
                destination * scale
                + offset
            )

        return destination

    try:
        with rasterio.Env(
            GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
            CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
        ):
            red = read_aligned("red")
            nir = read_aligned("nir")
            scl = read_aligned(
                "scl",
                categorical=True,
            )

            clear = (
                np.isfinite(red)
                & np.isfinite(nir)
                & np.isfinite(scl)
                & ~np.isin(
                    np.nan_to_num(
                        scl,
                        nan=0,
                    ).astype(np.int32),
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
                "transform": target_transform,
                "crs": target_crs,
                "shape": (height, width),
                "pixel_size_m": (
                    2.0 * coord.radius_m / width
                ),
            }

            if full_multiband:
                rededge1 = read_aligned(
                    "rededge1"
                )

                nir08 = read_aligned(
                    "nir08"
                )

                swir16 = read_aligned(
                    "swir16"
                )

                ndmi = safe_normalized_difference(
                    nir,
                    swir16,
                )

                ndre = safe_normalized_difference(
                    nir08,
                    rededge1,
                )

                all_valid = (
                    clear
                    & np.isfinite(ndvi)
                    & np.isfinite(ndmi)
                    & np.isfinite(ndre)
                )

                result["clear_mask"] = all_valid

                ndvi[~all_valid] = np.nan
                ndmi[~all_valid] = np.nan
                ndre[~all_valid] = np.nan

                result["ndvi_2d"] = ndvi
                result["ndmi_2d"] = ndmi
                result["ndre_2d"] = ndre

            else:
                ndvi[~clear] = np.nan
                result["ndvi_2d"] = ndvi

            return result

    except Exception:
        raise


def _mean_valid(array):
    import numpy as np

    valid = np.isfinite(array)

    if not np.any(valid):
        return None

    return round(
        float(np.mean(array[valid])),
        4,
    )


def _parse_stac_datetime(feature):
    value = feature.get(
        "properties",
        {},
    ).get("datetime")

    if not value:
        return None

    try:
        parsed = datetime.fromisoformat(
            value.replace("Z", "+00:00")
        )

        if parsed.tzinfo is None:
            parsed = parsed.replace(
                tzinfo=timezone.utc
            )

        return parsed.astimezone(
            timezone.utc
        )

    except (TypeError, ValueError):
        return None


def _cloud_cover(feature):
    value = feature.get(
        "properties",
        {},
    ).get("eo:cloud_cover")

    if value is None:
        return None

    try:
        result = float(value)

        if not math.isfinite(result):
            return None

        return result

    except (TypeError, ValueError):
        return None


def _select_current_scene(
    features,
    max_cloud_cover,
):
    """
    Select the most recent scene satisfying the metadata cloud
    threshold. Pixel-level SCL masking is still applied afterwards.

    If cloud metadata is missing, the scene is not rejected solely
    for that reason; SCL remains the pixel-level quality control.
    """

    candidates = []

    for feature in features:
        cloud = _cloud_cover(feature)

        if (
            cloud is not None
            and cloud > max_cloud_cover
        ):
            continue

        scene_date = _parse_stac_datetime(
            feature
        )

        if scene_date is None:
            continue

        candidates.append(
            (
                scene_date,
                cloud if cloud is not None else 100.0,
                feature,
            )
        )

    if not candidates:
        return None

    candidates.sort(
        key=lambda item: (
            item[0],
            -item[1],
        ),
        reverse=True,
    )

    return candidates[0][2]


def _build_2020_baseline(
    coord,
    max_cloud_cover=35.0,
    timeout_s=20.0,
    max_scenes=80,
    min_observations_per_pixel=2,
):
    """
    Build a per-pixel median NDVI baseline from Sentinel-2 L2A
    scenes acquired during calendar year 2020.

    All scenes are reprojected to the same target grid before
    compositing.

    The baseline is not a forest classification. It is a
    historical spectral reference for subsequent change screening.
    """

    import numpy as np

    features = _stac_search(
        ELEMENT84_STAC_SEARCH_URL,
        coord,
        ["sentinel-2-l2a"],
        EUDR_BASELINE_DATETIME_RANGE,
        limit=100,
        timeout_s=timeout_s,
        query={
            "eo:cloud_cover": {
                "lt": max_cloud_cover,
            }
        },
        max_items=max_scenes,
    )

    features = [
        feature
        for feature in features
        if (
            _parse_stac_datetime(feature)
            is not None
            and _parse_stac_datetime(feature).year == 2020
            and (
                _cloud_cover(feature) is None
                or _cloud_cover(feature) <= max_cloud_cover
            )
        )
    ]

    features.sort(
        key=lambda feature: (
            _parse_stac_datetime(feature)
        )
    )

    arrays = []
    scene_ids = []
    scene_dates = []

    for feature in features:
        try:
            data = _read_scene_bands(
                feature,
                coord,
                full_multiband=False,
            )

            if data is None:
                continue

            ndvi = data["ndvi_2d"].copy()

            ndvi[~data["clear_mask"]] = np.nan

            if np.isfinite(ndvi).sum() < 4:
                continue

            arrays.append(ndvi)

            scene_ids.append(
                feature.get("id")
            )

            scene_dates.append(
                feature.get(
                    "properties", {}
                ).get("datetime")
            )

        except Exception:
            # One malformed or inaccessible scene must not
            # invalidate the other usable historical observations.
            continue

    if not arrays:
        return {
            "status": "no_valid_baseline_scenes",
            "baseline_date_range": (
                EUDR_BASELINE_DATETIME_RANGE
            ),
            "scene_count": 0,
        }

    stack = np.stack(
        arrays,
        axis=0,
    )

    observation_count = np.sum(
        np.isfinite(stack),
        axis=0,
    )

    with np.errstate(
        all="ignore"
    ):
        median_ndvi = np.nanmedian(
            stack,
            axis=0,
        )

    insufficient = (
        observation_count
        < min_observations_per_pixel
    )

    median_ndvi[insufficient] = np.nan

    return {
        "status": "ok",
        "baseline_date_range": (
            EUDR_BASELINE_DATETIME_RANGE
        ),
        "baseline_ndvi_2d": median_ndvi,
        "observation_count_2d": observation_count,
        "scene_count": len(arrays),
        "scene_ids": scene_ids,
        "scene_dates": scene_dates,
        "min_observations_per_pixel": (
            min_observations_per_pixel
        ),
    }


def _screen_vegetation_change(
    baseline_ndvi,
    baseline_observation_count,
    current_ndvi,
    current_clear_mask,
    baseline_threshold=DEFAULT_BASELINE_NDVI_THRESHOLD,
    current_threshold=DEFAULT_CURRENT_NDVI_THRESHOLD,
    min_observations_per_pixel=2,
):
    """
    Compare historical 2020 spectral conditions with current
    Sentinel-2 NDVI.

    The returned percentage is the proportion of currently
    observable baseline-high-NDVI pixels whose current NDVI
    is below the configured threshold.

    It is not a measured deforestation percentage.
    It does not distinguish forest conversion from harvesting,
    seasonal vegetation changes, drought, fire, crop rotation,
    temporary disturbance or other causes.
    """

    import numpy as np

    valid = (
        np.isfinite(baseline_ndvi)
        & np.isfinite(current_ndvi)
        & np.isfinite(baseline_observation_count)
        & current_clear_mask
        & (
            baseline_observation_count
            >= min_observations_per_pixel
        )
    )

    baseline_high = (
        valid
        & (baseline_ndvi >= baseline_threshold)
    )

    denominator = int(
        baseline_high.sum()
    )

    if denominator < 4:
        return {
            "status": "insufficient_comparable_pixels",
            "screening_pct": None,
            "baseline_candidate_pixel_count": denominator,
            "comparable_pixel_count": int(valid.sum()),
        }

    current_low = (
        baseline_high
        & (current_ndvi < current_threshold)
    )

    numerator = int(
        current_low.sum()
    )

    return {
        "status": "ok",
        "screening_pct": round(
            numerator / denominator * 100.0,
            3,
        ),
        "baseline_candidate_pixel_count": denominator,
        "current_low_ndvi_pixel_count": numerator,
        "comparable_pixel_count": int(valid.sum()),
        "baseline_ndvi_threshold": (
            baseline_threshold
        ),
        "current_ndvi_threshold": (
            current_threshold
        ),
        "min_baseline_observations_per_pixel": (
            min_observations_per_pixel
        ),
    }


def extract_element84_cog_indices(
    coord,
    lookback_days=90,
    max_cloud_cover=35.0,
    timeout_s=20.0,
    baseline_min_observations=2,
    baseline_max_scenes=80,
    baseline_ndvi_threshold=DEFAULT_BASELINE_NDVI_THRESHOLD,
    current_ndvi_threshold=DEFAULT_CURRENT_NDVI_THRESHOLD,
):
    """
    Extract current Sentinel-2 spectral indices and compare current
    conditions with a multi-scene 2020 Sentinel-2 baseline.

    EUDR-related output is explicitly screening evidence. This
    function does not determine legal deforestation or compliance.
    """

    try:
        import numpy as np
        import rasterio  # noqa: F401

    except ImportError:
        return {
            "status": "optional_deps_missing",
            "note": (
                "Install numpy and rasterio: "
                "pip install numpy rasterio"
            ),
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
            limit=50,
            timeout_s=timeout_s,
            query={
                "eo:cloud_cover": {
                    "lt": max_cloud_cover,
                }
            },
            max_items=100,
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

    best = _select_current_scene(
        features,
        max_cloud_cover,
    )

    if best is None:
        return {
            "status": "no_acceptable_scenes",
            "datetime_range": live_range,
            "candidate_scene_count": len(features),
        }

    try:
        current = _read_scene_bands(
            best,
            coord,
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

        clear_fraction = float(
            clear.mean()
        )

        entropy, contrast = (
            _compute_glcm_texture_stats(
                ndvi
            )
        )

        # This is deliberately not called canopy cover.
        # It is only the fraction of clear pixels meeting two
        # explicitly stated spectral thresholds.
        high_ndvi_high_ndre = (
            clear
            & (ndvi >= 0.65)
            & (ndre >= 0.32)
        )

        spectral_indicator_fraction = (
            float(high_ndvi_high_ndre.sum())
            / max(
                1.0,
                float(clear.sum()),
            )
            * 100.0
        )

        current_datetime = _parse_stac_datetime(
            best
        )

        baseline_result = _build_2020_baseline(
            coord,
            max_cloud_cover=max_cloud_cover,
            timeout_s=timeout_s,
            max_scenes=baseline_max_scenes,
            min_observations_per_pixel=(
                baseline_min_observations
            ),
        )

        vegetation_screening = {
            "status": "not_available",
            "screening_pct": None,
        }

        if (
            baseline_result.get("status") == "ok"
            and current_datetime is not None
            and current_datetime.date()
            > datetime.fromisoformat(
                EUDR_REFERENCE_DATE
            ).date()
        ):
            vegetation_screening = (
                _screen_vegetation_change(
                    baseline_result[
                        "baseline_ndvi_2d"
                    ],
                    baseline_result[
                        "observation_count_2d"
                    ],
                    ndvi,
                    clear,
                    baseline_threshold=(
                        baseline_ndvi_threshold
                    ),
                    current_threshold=(
                        current_ndvi_threshold
                    ),
                    min_observations_per_pixel=(
                        baseline_min_observations
                    ),
                )
            )

        elif (
            current_datetime is not None
            and current_datetime.date()
            <= datetime.fromisoformat(
                EUDR_REFERENCE_DATE
            ).date()
        ):
            vegetation_screening = {
                "status": "current_scene_not_after_reference_date",
                "screening_pct": None,
            }

        baseline_summary = {
            "status": baseline_result.get(
                "status"
            ),
            "baseline_date_range": (
                baseline_result.get(
                    "baseline_date_range"
                )
            ),
            "scene_count": baseline_result.get(
                "scene_count",
                0,
            ),
            "scene_ids": baseline_result.get(
                "scene_ids",
                [],
            ),
            "scene_dates": baseline_result.get(
                "scene_dates",
                [],
            ),
            "min_observations_per_pixel": (
                baseline_result.get(
                    "min_observations_per_pixel"
                )
            ),
        }

        screening_summary = {
            **vegetation_screening,
            "reference_date": EUDR_REFERENCE_DATE,
            "baseline": baseline_summary,
            "interpretation": (
                "Spectral vegetation-change screening only. "
                "A positive result is not proof of deforestation, "
                "forest conversion, agricultural use or EUDR "
                "non-compliance."
            ),
        }

        return {
            "status": "ok",
            "source": "element84_earth_search_cog",
            "datetime_range": live_range,
            "scene_id": best.get("id"),
            "datetime": (
                best.get("properties", {}).get(
                    "datetime"
                )
            ),
            "scene_cloud_cover": _cloud_cover(
                best
            ),
            "clear_pixel_fraction": round(
                clear_fraction,
                4,
            ),
            "ndvi_mean": _mean_valid(ndvi),
            "ndmi_mean": _mean_valid(ndmi),
            "ndre_mean": _mean_valid(ndre),
            "glcm_entropy": entropy,
            "glcm_contrast": contrast,
            "high_ndvi_high_ndre_pixel_fraction_pct": (
                round(
                    spectral_indicator_fraction,
                    2,
                )
            ),
            "vegetation_change_screening": (
                screening_summary
            ),
            "legal_deforestation_determination": None,
            "eudr_compliance_determination": None,
            "grid": {
                "crs": current["crs"].to_string(),
                "shape": list(current["shape"]),
                "pixel_size_m": round(
                    current["pixel_size_m"],
                    3,
                ),
            },
            "methodology": {
                "spectral_indices": (
                    "normalized_difference"
                ),
                "baseline": (
                    "2020_sentinel2_l2a_per_pixel_median"
                ),
                "change_detection": (
                    "baseline_high_ndvi_to_current_low_ndvi"
                ),
                "high_ndvi_high_ndre_indicator": (
                    "spectral_threshold_indicator_only"
                ),
                "cloud_mask": (
                    "sentinel2_scene_classification_layer"
                ),
                "spatial_alignment": (
                    "common_local_aeqd_grid"
                ),
                "eudr_role": (
                    "remote_sensing_evidence_for_screening"
                ),
            },
        }

    except Exception as exc:
        return {
            "status": "cog_read_error",
            "scene_id": best.get("id"),
            "error": str(exc),
        }


def compute_ipcc_tier1_agroforestry_flux(
    *args,
    **kwargs,
):
    """
    Intentionally unimplemented.

    A defensible IPCC Tier 1 estimate requires an applicable
    methodology, appropriate default factors and verified
    activity data. Sentinel spectral indices alone are not
    sufficient to produce a carbon flux estimate.
    """

    raise NotImplementedError(
        "No IPCC Tier 1 carbon flux is calculated by Geo_Probe. "
        "Implement a documented IPCC methodology with applicable "
        "default factors and verified activity data before "
        "publishing a carbon stock or flux estimate."
    )


def build_geo_external_data(
    coord,
    crop_type="generic",
    lookback_days=90,
    sensor_overrides=None,
    query_live_stac=True,
    extract_cogs=True,
):
    """
    Build the external-data structure.

    Satellite-derived values are kept under derived_indicators.
    User-provided overrides are kept under user_supplied_inputs.
    No unobserved environmental values are populated by default.
    """

    now = datetime.now(timezone.utc)

    overrides = dict(
        sensor_overrides or {}
    )

    stac = (
        query_copernicus_stac_scenes(
            coord,
            lookback_days=lookback_days,
        )
        if query_live_stac
        else {
            "status": "skipped"
        }
    )

    cog = (
        extract_element84_cog_indices(
            coord,
            lookback_days=lookback_days,
        )
        if query_live_stac and extract_cogs
        else {
            "status": "skipped"
        }
    )

    derived = {}

    if cog.get("status") == "ok":
        derived.update({
            "ndvi_mean": cog.get(
                "ndvi_mean"
            ),
            "ndmi_mean": cog.get(
                "ndmi_mean"
            ),
            "ndre_mean": cog.get(
                "ndre_mean"
            ),
            "glcm_entropy": cog.get(
                "glcm_entropy"
            ),
            "glcm_contrast": cog.get(
                "glcm_contrast"
            ),
            "high_ndvi_high_ndre_pixel_fraction_pct": (
                cog.get(
                    "high_ndvi_high_ndre_pixel_fraction_pct"
                )
            ),
            "vegetation_change_screening": (
                cog.get(
                    "vegetation_change_screening"
                )
            ),
        })

    key = (
        coord.label.strip()
        or (
            f"{coord.latitude:.5f},"
            f"{coord.longitude:.5f}"
        )
    )

    return {
        "geo_coordinate": {
            "key": key,
            "latitude": coord.latitude,
            "longitude": coord.longitude,
            "radius_m": coord.radius_m,
            "bbox": coord.to_bbox(),
            "bbox_parts": coord.to_bboxes(),
            "is_tropical_belt": (
                coord.is_tropical_belt
            ),
            "as_of_date_utc": (
                now.strftime("%Y-%m-%d")
            ),
            "queried_at_utc": (
                now.isoformat()
            ),
            "lookback_days": lookback_days,
            "crop_type": crop_type,
            "copernicus_stac": stac,
            "element84_cog": cog,
        },
        "observations": {},
        "derived_indicators": derived,
        "user_supplied_inputs": overrides,
        "estimates": {},
        "methodology": {
            "carbon_flux": "not_calculated",
            "carbon_stock": "not_calculated",
            "ipcc_tier": None,
            "canopy_cover": "not_measured",
            "shade_cover": "not_measured",
            "eudr_legal_determination": None,
            "eudr_role": (
                "sentinel_based_remote_sensing_screening"
            ),
            "vegetation_change": (
                "spectral_screening_only"
            ),
        },
    }


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Open Copernicus / Element84 Sentinel-2 "
            "satellite coordinate probe."
        )
    )

    parser.add_argument(
        "--lat",
        type=float,
        required=True,
    )

    parser.add_argument(
        "--lon",
        type=float,
        required=True,
    )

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

    parser.add_argument(
        "--symbol",
        default="",
    )

    parser.add_argument(
        "--crop",
        default="generic",
    )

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
        query_live_stac=(
            not args.no_live_stac
        ),
        extract_cogs=(
            not args.no_cogs
        ),
    )

    print(
        json.dumps(
            result,
            indent=2,
            default=str,
        )
    )


if __name__ == "__main__":
    main()
