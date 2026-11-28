"""
integrations/janus.py

Optional adapter: convert a vendor-neutral `geo-probe.snapshot` to the legacy
JANUS `external_data` schema.

This is the ONLY module in the project that is aware of JANUS key names.
New JANUS-compatible callers should use `to_janus_external_data`; the older
`build_geo_external_data` signature is retained as a convenience wrapper.
"""

from __future__ import annotations

from typing import Any

from geo_probe import GeoCoordinate, build_geo_snapshot


def to_janus_external_data(snapshot: dict[str, Any]) -> dict[str, Any]:
    """
    Convert a `geo-probe.snapshot` dict into the JANUS `external_data` shape.

    Reads only the following keys from the snapshot:
        coordinate, query, stac_metadata, remote_sensing_indices,
        derived_metrics, derived_metrics_meta, overrides_applied

    Emits:
        {geo_coordinate, old_growth_forest,
         eu_carbon_tropical_compliance,
         agroforestry_cacao_coffee_carbon}

    JANUS-specific defaults are applied here; the upstream snapshot is
    untouched.
    """
    coord_data = snapshot["coordinate"]
    query = snapshot["query"]
    metrics = snapshot["derived_metrics"]
    metrics_meta = snapshot.get("derived_metrics_meta", {})
    extras = snapshot.get("overrides_applied", {})
    crop_type = query.get("crop_type", "generic")

    lat = coord_data["latitude"]
    lon = coord_data["longitude"]
    is_tropical = coord_data["is_tropical_belt"]
    key = (coord_data.get("label") or "").strip() or f"{lat:.5f},{lon:.5f}"

    shade_pct = metrics["heuristic_shade_tree_canopy_cover_pct"]
    carbon_flux = metrics["estimated_net_carbon_flux_tco2e_ha_yr"]
    multi_strata = metrics.get("heuristic_multi_strata_red_edge_score")

    old_growth_entry = {
        "latitude": lat,
        "longitude": lon,
        "canopy_structural_maturity_score": metrics.get(
            "heuristic_canopy_structural_maturity_score", 55
        ),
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
        "post_2020_deforestation_pct": metrics.get(
            "post_2020_vegetation_loss_indicator_pct", 0.0
        ),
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
        "multi_strata_sar_red_edge_score": (
            multi_strata if multi_strata is not None
            else extras.get("multi_strata_sar_red_edge_score", 68)
        ),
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
            "element84_cog": snapshot["remote_sensing_indices"],
            # Expose the epistemic status of each derived metric to JANUS
            # consumers so they can decide how to interpret it.
            "derived_metrics_meta": metrics_meta,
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
    sensor_overrides: dict[str, Any] | None = None,
    query_live_stac: bool = True,
    extract_cogs: bool = True,
) -> dict[str, Any]:
    """
    DEPRECATED — legacy one-shot wrapper: build neutral snapshot then translate
    to the JANUS schema. Retained for backward compatibility with existing
    JANUS call sites.
    """
    snapshot = build_geo_snapshot(
        coord=coord,
        crop_type=crop_type,
        lookback_days=lookback_days,
        sensor_overrides=sensor_overrides,
        query_live_stac=query_live_stac,
        extract_cogs=extract_cogs,
    )
    return to_janus_external_data(snapshot)