"""
domains.agroforestry

Agroforestry-specific derived metrics computed from a physical snapshot.
Requires a snapshot built with `include_raw_arrays=True` so the shade
canopy cover computation has access to the raw NDVI/NDRE pixel arrays.

Explicitly labelled as heuristic; coefficients are NOT formally validated
against IPCC Tier-1 or any compliance framework.
"""

from __future__ import annotations

from typing import Any

DEFAULT_CANOPY_HEIGHT_M = 14.0
DEFAULT_SYNTHETIC_N_KG_HA_YR = 40.0
DEFAULT_SOIL_CARBON_GAIN_TC_HA_YR = 0.35


def apply_agroforestry_profile(
    snapshot: dict[str, Any],
    canopy_height_m: float = DEFAULT_CANOPY_HEIGHT_M,
    synthetic_n_fertilizer_kg_ha_yr: float = DEFAULT_SYNTHETIC_N_KG_HA_YR,
    soil_carbon_gain_tc_ha_yr: float = DEFAULT_SOIL_CARBON_GAIN_TC_HA_YR,
) -> dict[str, Any]:
    """
    Compute shade canopy cover, structural scores, and carbon flux from a
    snapshot's physical indices.

    Returns a dict suitable for `snapshot["profiles"]["agroforestry"]`.
    Raises ValueError if the snapshot does not carry raw arrays.
    """
    rs = snapshot.get("remote_sensing", {})
    if rs.get("status") != "ok":
        return {
            "status": "no_remote_sensing_data",
            "note": "snapshot has no physical indices to build a profile from",
        }

    raw = rs.get("raw_arrays")
    if raw is None:
        raise ValueError(
            "apply_agroforestry_profile requires a snapshot built with "
            "include_raw_arrays=True"
        )

    indices = rs.get("indices", {})
    ndvi_summary = indices.get("ndvi", {})
    ndre_summary = indices.get("ndre", {})
    ndmi_summary = indices.get("ndmi", {})
    texture = rs.get("texture", {}).get("ndvi", {})

    ndvi_mean = ndvi_summary.get("mean")
    ndre_mean = ndre_summary.get("mean")
    ndmi_mean = ndmi_summary.get("mean")
    glcm_entropy = texture.get("glcm_entropy", 0.0)

    if ndvi_mean is None or ndre_mean is None:
        return {
            "status": "insufficient_indices",
            "note": "NDVI and NDRE are required for agroforestry profile",
        }

    import numpy as np

    ndvi_2d = raw["ndvi_2d"]
    ndre_2d = raw["ndre_2d"]
    clear = raw["clear_mask"]

    dense = clear & (ndvi_2d >= 0.65) & (ndre_2d >= 0.32)
    clear_px = max(1.0, float(np.sum(clear)))
    shade_pct = round(float(np.sum(dense)) / clear_px * 100.0, 2)

    heuristic_maturity = int(round(max(
        0.0, min(100.0,
            45.0 * max(0.0, ndvi_mean)
            + 35.0 * max(0.0, (ndmi_mean or 0.0) + 0.2)
            + 8.0 * min(4.0, glcm_entropy)),
    )))
    heuristic_multi_strata = int(round(max(
        0.0, min(100.0,
            75.0 * max(0.0, ndre_mean)
            + 40.0 * max(0.0, ndvi_mean)
            + 5.0 * min(4.0, glcm_entropy)),
    )))

    carbon_flux = _estimate_net_carbon_flux(
        shade_tree_canopy_cover_pct=shade_pct,
        canopy_height_m=canopy_height_m,
        synthetic_n_fertilizer_kg_ha_yr=synthetic_n_fertilizer_kg_ha_yr,
        soil_carbon_gain_tc_ha_yr=soil_carbon_gain_tc_ha_yr,
    )

    return {
        "status": "ok",
        "heuristic_shade_tree_canopy_cover_pct": shade_pct,
        "heuristic_canopy_structural_maturity_score": heuristic_maturity,
        "heuristic_multi_strata_red_edge_score": heuristic_multi_strata,
        "estimated_net_carbon_flux_tco2e_ha_yr": carbon_flux,
        "inputs": {
            "canopy_height_m": canopy_height_m,
            "synthetic_n_fertilizer_kg_ha_yr": synthetic_n_fertilizer_kg_ha_yr,
            "soil_carbon_gain_tc_ha_yr": soil_carbon_gain_tc_ha_yr,
        },
        "methodology": {
            "heuristic_shade_tree_canopy_cover_pct":
                "Fraction of clear pixels with NDVI>=0.65 AND NDRE>=0.32. "
                "Not a calibrated physical measurement; thresholds are "
                "ecosystem- and season-dependent.",
            "heuristic_canopy_structural_maturity_score":
                "Uncalibrated linear combination of NDVI mean, NDMI mean, "
                "and GLCM entropy. Relative comparison only.",
            "heuristic_multi_strata_red_edge_score":
                "Uncalibrated linear combination of NDRE mean, NDVI mean, "
                "and GLCM entropy. Relative indicator only.",
            "estimated_net_carbon_flux_tco2e_ha_yr":
                "Simplified parametric estimate. NOT a formal IPCC Tier-1 "
                "calculation; coefficients are illustrative, not validated.",
        },
    }


def _estimate_net_carbon_flux(
    shade_tree_canopy_cover_pct: float,
    canopy_height_m: float,
    synthetic_n_fertilizer_kg_ha_yr: float,
    soil_carbon_gain_tc_ha_yr: float,
) -> float:
    """Simplified parametric GHG flux estimate in tCO2e/ha/yr (positive = sink)."""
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