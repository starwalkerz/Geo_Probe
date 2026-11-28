# geo-probe

**Independent planetary coordinate probe & free/open Sentinel COG extractor.**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)
[![Status: alpha](https://img.shields.io/badge/status-alpha-orange.svg)](#project-status)

Coordinate in. Sentinel out.

`geo-probe` takes a WGS84 coordinate and returns a **vendor-neutral
geospatial snapshot**: STAC catalogue metadata from public Copernicus and
Element84 endpoints, and — when `rasterio` and `numpy` are installed —
windowed remote-sensing indices computed directly from public Sentinel-2 L2A
Cloud-Optimized GeoTIFFs, with no API keys and no paid services.

The output is a stable, versioned contract (`geo-probe.snapshot / 1.0.0`)
that any downstream consumer — a research notebook, an underwriting
pipeline, a carbon-market dashboard, an ESG reporting tool — can adopt
without inheriting this project's code or design choices.

## Why geo-probe?

* **Zero keys, zero paid APIs.** Every data source is unauthenticated and
  free: ESA Copernicus Data Space Ecosystem, Element84 Earth Search (AWS
  Open Data), NASA POWER, Open-Meteo ERA5.
* **Planetary.** Any valid WGS84 coordinate is a legitimate query.
* **Portable.** Core has no runtime dependencies. `pip install` and run.
  Optional `rasterio` + `numpy` extras unlock band-level extraction; skip
  them and you still get full STAC metadata.
* **Adapter-friendly.** Downstream applications translate the neutral
  snapshot into their own schema via clearly isolated adapter modules.
  `geo-probe` never needs to know what they are.
* **Epistemically honest.** Every derived field is named `heuristic_*`,
  `*_indicator_*`, or `estimated_*`. The `methodology` block in each
  snapshot documents scope and limitations. This is *not* a legal
  compliance tool.

## Features

- Validated WGS84 coordinate + bounding-box computation
- Copernicus Data Space Ecosystem STAC scene listing (S-1, S-2)
- Element84 Earth Search COG reads via HTTP range requests
- SCL-based cloud / shadow / snow masking (invalid classes 0, 1, 3, 8, 9, 10, 11)
- NDVI / NDMI / NDRE per-pixel computation on a single aligned 10 m reference grid
- GLCM texture entropy & contrast on NDVI
- `heuristic_shade_tree_canopy_cover_pct` (NDVI ≥ 0.65 & NDRE ≥ 0.32)
- `post_2020_vegetation_loss_indicator_pct` (NDVI decline vs. 2019–2020 baseline)
- `estimate_agroforestry_net_carbon_flux` (simplified parametric estimate)
- Local loopback HTTP bridge with optional enricher hook
- Stdlib-only fallback path when `rasterio` is absent

## Repository layout (as it currently exists)

```
Geo_Probe/
├── geo_probe.py                    core module (stdlib-only + optional raster path)
├── integrations/
│   ├── __init__.py
│   └── janus.py                    optional downstream adapter (JANUS legacy schema)
├── tests/                          test suite (in progress)
├── pyproject.toml
├── README.md
└── LICENSE                         MIT
```

`integrations/` is a **root-level** directory, deliberately not a subpackage
of `geo_probe`. It exists solely to hold downstream-schema adapters that
nothing else in the project depends on. Delete the directory and the core
project is unaffected.

The adapter ships as `integrations/janus.py`. It is optional; the core
module never imports it.

## Requirements

- **Python 3.10 or newer.**
- **No runtime dependencies** for the core snapshot builder, CLI, or
  HTTP bridge — the standard library is enough.
- **Optional, for direct Sentinel-2 band extraction:**
  - `rasterio` ≥ 1.3
  - `numpy` ≥ 1.24
- **Optional, for development:**
  - `pytest`, `ruff`, `mypy`

## Installation

### From GitHub (recommended while packaging is being finalised)

```bash
git clone https://github.com/starwalkerz/Geo_Probe.git
cd Geo_Probe
pip install -e .
```

For raster support:

```bash
pip install "rasterio>=1.3" "numpy>=1.24"
```

Or run directly from the repo without installing (the repo root must be on
`sys.path`, which is the case when running `python geo_probe.py` from the
repo root):

```bash
cd Geo_Probe
python geo_probe.py --lat -0.4167 --lon 36.9500 --crop coffee
```

## Usage

### Library

```python
from geo_probe import GeoCoordinate, build_geo_snapshot

coord = GeoCoordinate(latitude=-0.4167, longitude=36.9500, radius_m=500.0)
snapshot = build_geo_snapshot(coord, crop_type="coffee")

print(snapshot["schema"])              # "geo-probe.snapshot"
print(snapshot["schema_version"])      # "1.0.0"
print(snapshot["derived_metrics"])
```

### CLI

```bash
# Neutral snapshot (default)
python geo_probe.py --lat -0.4167 --lon 36.9500 --crop coffee

# Skip live network for local dev
python geo_probe.py --lat 62.2426 --lon 25.7473 --no-live-stac --no-cogs

# Full help
python geo_probe.py --help
```

### HTTP bridge

When `geo_probe_api.py` is present in the repo root:

```bash
python geo_probe_api.py --host 127.0.0.1 --port 8765
```

```bash
curl -s http://127.0.0.1:8765/health | jq .

curl -s -X POST http://127.0.0.1:8765/api/probe \
  -H 'Content-Type: application/json' \
  -d '{"latitude": -0.4167, "longitude": 36.9500, "crop_type": "coffee"}' | jq .
```

The bridge binds to loopback only, rejects non-allowlisted `Origin`
headers, and rejects bodies larger than 1 MB.

## Optional adapter — `integrations/janus.py`

`integrations/janus.py` translates a neutral snapshot into a legacy
`external_data` schema used by one specific downstream application
(JANUS). It is the **only** file in the repo that mentions that
application's key names, and nothing in `geo_probe.py` imports it.

```python
from geo_probe import GeoCoordinate, build_geo_snapshot
from integrations.janus import to_janus_external_data

snapshot = build_geo_snapshot(GeoCoordinate(-0.4167, 36.9500))
external_data = to_janus_external_data(snapshot)
```

If you don't need this schema, delete the entire `integrations/` directory.
Nothing else breaks.

## Output schema — `geo-probe.snapshot / 1.0.0`

```jsonc
{
  "schema": "geo-probe.snapshot",
  "schema_version": "1.0.0",
  "coordinate": {
    "latitude": -0.4167,
    "longitude": 36.95,
    "radius_m": 500.0,
    "bbox": [36.9455, -0.4212, 36.9545, -0.4122],
    "label": "",
    "is_tropical_belt": true
  },
  "query": {
    "queried_at_utc": "2025-01-15T12:34:56+00:00",
    "as_of_date_utc": "2025-01-15",
    "lookback_days": 90,
    "crop_type": "coffee"
  },
  "stac_metadata": { "status": "ok", "source": "copernicus_dataspace_stac", "..." : "..." },
  "remote_sensing_indices": {
    "status": "ok",
    "source": "element84_earth_search_cog",
    "scene_id": "S2B_...",
    "ndvi_mean": 0.68,
    "ndmi_mean": 0.14,
    "ndre_mean": 0.29,
    "glcm_entropy": 2.14,
    "glcm_contrast": 62.3,
    "heuristic_shade_tree_canopy_cover_pct": 41.2,
    "heuristic_canopy_structural_maturity_score": 68,
    "heuristic_multi_strata_red_edge_score": 72,
    "post_2020_vegetation_loss_indicator_pct": 2.3,
    "raster_grid": {
      "reference_crs": "EPSG:32637",
      "reference_pixel_size_m": 10.0,
      "coverage_fraction": 1.0,
      "resampling": { "spectral": "bilinear", "scl": "nearest" }
    }
  },
  "derived_metrics": { "..." : "..." },
  "derived_metrics_meta": { "..." : "source: cog | override | default" },
  "methodology": { "derived_metrics": { "..." : "per-field notes" } },
  "provenance": { "software": "geo-probe", "software_version": "1.0.0", "sources": ["..."], "scene_ids": { "..." : "..." } },
  "overrides_applied": {},
  "warnings": []
}
```

The neutral schema is **stable**. When it changes, `schema_version` will
follow semver: `1.x.y` for backwards-compatible additions, `2.0.0` for
breaking changes.

## Methodology & disclaimers

Please read this before using any output in a decision context.

### `post_2020_vegetation_loss_indicator_pct`

**Not an EUDR determination.** This is a pixel-level NDVI-decline signal:
the fraction of pixels whose 2019–2020 baseline NDVI ≥ 0.60 that now show
NDVI < 0.35, restricted to pixels clear in both scenes.

Known limitations:

- NDVI decline is not equivalent to deforestation.
- Seasonality, harvest, drought, fire, cloud/shadow, and sensor differences
  all produce NDVI decline.
- A single baseline scene is insufficient to establish historical land cover.
- Pixel-level comparison does not establish a legally relevant plot boundary
  or land-use history.

The statutory EUDR cutoff date (2020-12-31, Regulation (EU) 2023/1115) is
retained as **metadata only**, in `provenance.statutory_cutoff_date`. It
bounds the historical baseline window. It is not used to make a compliance
claim.

### `estimate_agroforestry_net_carbon_flux`

**Not a formal IPCC Tier-1 implementation.** Coefficients, canopy-height
factor, soil-carbon treatment, and N₂O emission factor are simplified
parametric assumptions — not formally validated against any specific IPCC
(2006 / 2019 Refinement) land-use category, climate zone, or carbon-pool
decomposition. Callers requiring formal compliance must not use this
function.

The original name `compute_ipcc_tier1_agroforestry_flux` is retained as a
deprecated alias for backwards compatibility. New code should use
`estimate_agroforestry_net_carbon_flux`.

### `heuristic_*` metrics

All `heuristic_*` fields are formula-based indicators, not calibrated
physical measurements. Thresholds (e.g. NDVI ≥ 0.65 & NDRE ≥ 0.32 for
canopy cover) are ecosystem- and season-dependent and are not universally
transferable. Suitable for relative comparison within a single study area;
not for cross-region or cross-season comparison without local calibration.

## Development

```bash
git clone https://github.com/starwalkerz/Geo_Probe.git
cd Geo_Probe

python -m venv .venv
. .venv/bin/activate
pip install -e .
pip install "rasterio>=1.3" "numpy>=1.24" pytest ruff mypy

pytest
ruff check .
mypy geo_probe.py
```

## Contributing

Issues and pull requests are welcome.

For changes that touch the output schema:

- Bump `SCHEMA_VERSION` in `geo_probe.py` following semver.
- Add a note under "Methodology & disclaimers" if you introduce a new
  derived field.
- Keep `integrations/` free of new core dependencies.
- Add tests for any new numeric behaviour.

For changes to the HTTP bridge: keep the loopback-only constraint, the
`Origin` allowlist, and the body-size limit intact.

## Project status

**Alpha.** The neutral schema and API are usable and versioned, but the
scientific methods (heuristics, yield coefficients, carbon-flux
coefficients) are not validated for regulatory or financial decision
contexts. Treat this project as a research and prototyping utility.

## License

[MIT](LICENSE) © 2025 The Geo-Probe Authors

The MIT license covers all source code, documentation, and configuration
in this repository. The names of third-party services (Copernicus, ESA,
Amazon, Element84, NASA, Open-Meteo) are used descriptively; no trademark
rights are claimed.

## Acknowledgments

`geo-probe` stands on:

- The **ESA Copernicus Programme** and the
  [Copernicus Data Space Ecosystem](https://dataspace.copernicus.eu/) for
  free and open Sentinel data.
- **Element84** and [AWS Open Data](https://registry.opendata.aws/) for
  hosting the Sentinel-2 L2A COGs queried by
  [Earth Search](https://earth-search.aws.element84.com/).
- **NASA POWER** for free keyless agro-climatology.
- **Open-Meteo** for free keyless ERA5 reanalysis.
