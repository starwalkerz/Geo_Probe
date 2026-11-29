"""
domains.eudr

EUDR-related vegetation-loss indicator computed against a 2019-2020
baseline window. Indicator only — NOT a legal EUDR determination.
"""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

from geo_probe import (
    GeoCoordinate,
    _fetch_stac_candidates,
    _read_scene_bands,
    _select_best_scene,
)

EUDR_STATUTORY_CUTOFF = "2020-12-31"
EUDR_BASELINE_WINDOW = "2019-01-01T00:00:00Z/2020-12-31T23:59:59Z"


def apply_eudr_profile(
    coord: GeoCoordinate,
    snapshot: dict[str, Any],
    max_cloud_cover: float = 35.0,
    timeout_s: float = 10.0,
) -> dict[str, Any]:
    """
    Compute a pixel-level NDVI-decline indicator against a 2019-2020
    baseline. Requires a snapshot built with `include_raw_arrays=True`.

    Returns a dict suitable for `snapshot["profiles"]["eudr"]`.

    Known limitations
    -----------------
    * NDVI decline is not equivalent to deforestation.
    * Seasonality, harvest, drought, fire, cloud/shadow, and sensor
      differences all contribute.
    * A single baseline scene is insufficient to establish historical
      land cover.
    * Pixel comparison does not establish a legally relevant plot boundary.
    """
    rs = snapshot.get("remote_sensing", {})
    if rs.get("status") != "ok":
        return {
            "status": "no_remote_sensing_data",
            "note": "snapshot has no physical indices to compare against",
        }
    raw = rs.get("raw_arrays")
    if raw is None:
        raise ValueError(
            "apply_eudr_profile requires a snapshot built with "
            "include_raw_arrays=True"
        )

    current_ndvi = raw["ndvi_2d"]
    current_clear = raw["clear_mask"]
    current_shape = current_ndvi.shape

    resp = _fetch_stac_candidates(
        coord, EUDR_BASELINE_WINDOW, max_cloud_cover, timeout_s, limit=10
    )
    if resp.get("status") != "ok":
        return {
            "status": resp.get("status", "network_unreachable"),
            "error_detail": resp.get("error_detail"),
        }
    base_features = resp.get("features", [])
    if not base_features:
        return {"status": "no_baseline_scenes_found"}

    best_base = _select_best_scene(
        base_features,
        reference_utc=datetime(2021, 1, 1, tzinfo=timezone.utc),
        max_cloud_cover=max_cloud_cover,
    )
    if best_base is None:
        return {"status": "no_baseline_scenes_found"}

    base_read = _read_scene_bands(
        best_base, coord.to_bbox(), band_keys=("red", "nir"),
    )
    if base_read.get("status") != "ok":
        return {
            "status": base_read.get("status"),
            "error_detail": base_read.get("error_detail"),
        }
    if base_read["shape"] != current_shape:
        return {
            "status": "shape_mismatch",
            "note": "baseline and current reference grids differ",
        }

    import numpy as np

    base_bands = base_read["bands"]
    eps = 1e-6
    base_ndvi = (base_bands["nir"] - base_bands["red"]) / (
        base_bands["nir"] + base_bands["red"] + eps
    )
    base_clear = base_read["clear_mask"]

    joint_clear = current_clear & base_clear
    base_forest = joint_clear & (base_ndvi >= 0.60)
    base_forest_count = int(np.sum(base_forest))
    if base_forest_count < 4:
        return {
            "status": "insufficient_baseline_forest_pixels",
            "baseline_forest_pixel_count": base_forest_count,
        }

    cleared = base_forest & (current_ndvi < 0.35)
    loss_pct = round(
        float(np.sum(cleared)) / float(base_forest_count) * 100.0, 3
    )

    return {
        "status": "ok",
        "post_2020_vegetation_loss_indicator_pct": loss_pct,
        "baseline_scene_id": best_base.get("id", ""),
        "baseline_datetime_range": EUDR_BASELINE_WINDOW,
        "provenance": {
            "statutory_cutoff_date": EUDR_STATUTORY_CUTOFF,
            "statutory_reference": "Regulation (EU) 2023/1115",
            "statutory_cutoff_role": (
                "metadata-only; used to bound the historical baseline "
                "window, NOT a compliance determination"
            ),
        },
        "methodology": {
            "post_2020_vegetation_loss_indicator_pct":
                "Fraction of pixels whose 2019-2020 baseline NDVI >= 0.60 "
                "that now show NDVI < 0.35, restricted to pixels clear in "
                "both scenes. INDICATIVE REMOTE-SENSING SIGNAL ONLY. Not an "
                "EUDR determination. NDVI decline is not equivalent to "
                "deforestation; seasonality, harvest, drought, fire, "
                "cloud/shadow, and sensor differences all contribute.",
        },
    }