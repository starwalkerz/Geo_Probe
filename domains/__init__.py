"""
Optional domain packs.

Each submodule consumes a physical snapshot produced by
`geo_probe.build_geo_snapshot` and returns a dict of domain-specific
derived metrics. Nothing in `geo_probe.py` imports from this directory.

Consumers that want a domain profile opt in explicitly:

    from geo_probe import GeoCoordinate, build_geo_snapshot
    from domains.agroforestry import apply_agroforestry_profile

    snapshot = build_geo_snapshot(coord, include_raw_arrays=True)
    snapshot["profiles"] = {
        "agroforestry": apply_agroforestry_profile(snapshot),
    }
    del snapshot["remote_sensing"]["raw_arrays"]  # not JSON-serializable

Available profiles
------------------
agroforestry  — shade tree canopy cover, structural scores, carbon flux
eudr          — vegetation loss indicator vs. 2019-2020 baseline
"""