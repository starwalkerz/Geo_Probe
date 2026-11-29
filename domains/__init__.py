"""
Optional domain packs.

Profile domains — consume a physical snapshot and return derived metrics.
    agroforestry        — shade tree canopy, structural scores, carbon flux
    eudr                — vegetation-loss indicator vs. 2019-2020 baseline

Acquisition domains — do their own STAC + COG acquisition and return a
standalone result. Use these when the domain needs a different band set,
different scene-selection criteria, multi-scene aggregation, or raw
reflectance that the core's index path intentionally abstracts away.
    solar_irradiance    — single-scene surface irradiance + normalized score
    solar_underwriting  — annual aggregation, capacity factor, specific yield
    methane_plume       — parcel-scale super-emitter detection
    district_underwriting — district-scale methane + thermal + crop underwriting

Nothing in `geo_probe.py` imports from this directory.
"""
