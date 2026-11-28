"""
geo_probe — Planetary WGS84 coordinate probe and free/open Sentinel COG
extractor built on public STAC catalogues.

Public API is defined in `core`. Nothing in this package imports any
downstream application. Optional adapters live under
`geo_probe.integrations` and are never imported by core.
"""

from geo_probe.core import (
    SCHEMA_NAME,
    SCHEMA_VERSION,
    GeoCoordinate,
    GeoProbeInputError,
    SceneSelectionWeights,
    build_geo_snapshot,
    compute_ipcc_tier1_agroforestry_flux,  # deprecated alias
    estimate_agroforestry_net_carbon_flux,
    extract_element84_cog_indices,
    query_copernicus_stac_scenes,
)

__version__ = "1.0.0"

__all__ = [
    "SCHEMA_NAME",
    "SCHEMA_VERSION",
    "GeoCoordinate",
    "GeoProbeInputError",
    "SceneSelectionWeights",
    "build_geo_snapshot",
    "estimate_agroforestry_net_carbon_flux",
    "compute_ipcc_tier1_agroforestry_flux",
    "extract_element84_cog_indices",
    "query_copernicus_stac_scenes",
]