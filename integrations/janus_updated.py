"""
integrations.janus

Optional adapter: compose a physical snapshot with the agroforestry and
EUDR domain profiles, then translate to the legacy JANUS `external_data`
schema. This is the ONLY file that knows JANUS key names.

If you don't need JANUS compatibility, delete the entire `integrations/`
directory and the `domains/` directory — nothing in `geo_probe.py`
depends on either.
"""

from __future__ import annotations

from typing import Any

from geo_probe import (
    DEFAULT_INDICES,
    GeoCoordinate,
    build_geo_snapshot,
)
from domains.agroforestry import apply_agroforestry_profile
from domains.eudr import apply_eudr_profile

_JANUS_INDICES = ("ndvi", "ndmi", "ndre")


def to_janus_external_data(
    snapshot: dict[str, Any],
    coord: GeoCoordinate | None = None,
    crop_type: str = "generic",
    max_cloud_cover: float = 35.0,
) -> dict[str, Any]:
    """
    Compose domain profiles and translate to the JANUS external_data schema.

    If `snapshot` lacks `profiles`, they are computed on the fly when raw
    arrays are present and `coord` is provided. Otherwise profiles are
    omitted and JANUS-side defaults are used.
    """
    coord_data = snapshot["coordinate"]
    query = snapshot["query"]
    rs = snapshot.get("remote_sensing", {})
    profiles = snapshot.get("profiles", {})
    extras = snapshot.get("sensor_overrides_applied", {})

    lat = coord_data["latitude"]
    lon = coord_data["longitude"]
    is_tropical = coord_data["is_tropical_belt"]
    key = (coord_data.get("label") or "").strip() or f"{lat:.5f},{lon:.5f}"

    # Lazy profile computation if not already present
    if "agroforestry" not in profiles and rs.get("raw_arrays") is not None:
        try:
            profiles["agroforestry"] = apply_agroforestry_profile(snapshot)
        except Exception:
            pass
    if "eudr" not in profiles and coord is not None and rs.get("raw_arrays") is not None:
        try:
            profiles["eudr"] = apply_eudr_profile(
                coord, snapshot, max_cloud_cover=max_cloud_cover
            )
        except Exception:
            pass

    agro = profiles.get("agroforestry", {})
    eudr = profiles.get("eudr", {})

    shade_pct = agro.get("heuristic_shade_tree_canopy_cover_pct", 42.0)
    maturity = agro.get("heuristic_canopy_structural_maturity_score", 55)
    multi_strata = agro.get("heuristic_multi_strata_red_edge_score", 68)
    carbon_flux = agro.get("estimated_net_carbon_flux_tco2e_ha_yr", 0.0)
    loss_pct = eudr.get("post_2020_vegetation_loss_indicator_pct", 0.0)

    old_growth_entry = {
        "latitude": lat,
        "longitude": lon,
        "canopy_structural_maturity_score": maturity,
        "sar_vh_vv_volume_backscatter_score": extras.get(
            "sar_vh_vv_volume_backscatter_score", 55
        ),
        "post_2000_disturbance_loss_pct": extras.get(
            "post_2000_disturbance_loss_pct", 4.0
        ),
        "consecutive_disturbance_ticks": extras.get(
            "consecutive_disturbance_ticks", 0
        ),
    }

    eu_tropical_entry = {
        "latitude": lat,
        "longitude": lon,
        "is_tropical_belt": is_tropical,
        "post_2020_deforestation_pct": loss_pct,
        "primary_or_peat_encroachment_score": extras.get(
            "primary_or_peat_encroachment_score", 10
        ),
        "polygon_traceability_completeness_pct": extras.get(
            "polygon_traceability_completeness_pct", 95.0
        ),
        "consecutive_eudr_breach_ticks": extras.get(
            "consecutive_eudr_breach_ticks", 0
        ),
    }

    agroforestry_entry = {
        "latitude": lat,
        "longitude": lon,
        "crop_species": crop_type.lower(),
        "shade_tree_canopy_cover_pct": shade_pct,
        "net_carbon_flux_tco2e_ha_yr": carbon_flux,
        "multi_strata_sar_red_edge_score": multi_strata,
        "consecutive_net_source_ticks": extras.get(
            "consecutive_net_source_ticks", 0
        ),
    }

    return {
        "geo_coordinate": {
            "key": key,
            "latitude": lat,
            "longitude": lon,
            "radius_m": coord_data["radius_m"],
            "bbox": coord_data["bbox"],
            "is_tropical_belt": is_tropical,
            "as_of_date_utc": query["as_of_date_utc"],
            "queried_at_utc": query["queried_at_utc"],
            "lookback_days": query["lookback_days"],
            "copernicus_stac": snapshot["stac_metadata"],
            "element84_cog": rs,
            "profiles_available": list(profiles.keys()),
        },
        "old_growth_forest": {
            key: old_growth_entry,
            "global_baseline": old_growth_entry,
        },
        "eu_carbon_tropical_compliance": {
            key: eu_tropical_entry,
            "global_baseline": eu_tropical_entry,
        },
        "agroforestry_cacao_coffee_carbon": {
            key: agroforestry_entry,
            "global_baseline": agroforestry_entry,
        },
    }


def build_geo_external_data(
    coord: GeoCoordinate,
    crop_type: str = "generic",
    lookback_days: int = 90,
    max_cloud_cover: float = 35.0,
    query_live_stac: bool = True,
    extract_cogs: bool = True,
) -> dict[str, Any]:
    """
    Back-compat entry point: build a physical snapshot, apply domain
    profiles, and translate to JANUS external_data.
    """
    snapshot = build_geo_snapshot(
        coord=coord,
        indices=_JANUS_INDICES,
        lookback_days=lookback_days,
        max_cloud_cover=max_cloud_cover,
        query_live_stac=query_live_stac,
        extract_cogs=extract_cogs,
        include_raw_arrays=extract_cogs,  # only meaningful when reading COGs
    )

    if extract_cogs and query_live_stac:
        snapshot["profiles"] = {}
        try:
            snapshot["profiles"]["agroforestry"] = (
                apply_agroforestry_profile(snapshot)
            )
        except Exception:
            pass
        try:
            snapshot["profiles"]["eudr"] = apply_eudr_profile(
                coord, snapshot, max_cloud_cover=max_cloud_cover
            )
        except Exception:
            pass

    external = to_janus_external_data(
        snapshot, coord=coord, crop_type=crop_type,
        max_cloud_cover=max_cloud_cover,
    )

    # Strip numpy arrays before returning (external_data is JSON-safe).
    cog = external["geo_coordinate"].get("element84_cog", {})
    cog.pop("raw_arrays", None)
    return external