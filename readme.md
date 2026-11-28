# geo-probe

**Independent planetary coordinate probe & free/open Sentinel COG extractor.**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)
[![Status: alpha](https://img.shields.io/badge/status-alpha-orange.svg)](#project-status)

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
* **Portable.** Core has no dependencies. `pip install geo-probe` and run.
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
- NDVI / NDMI / NDRE per-pixel computation on aligned 10 m reference grid
- GLCM texture entropy & contrast on NDVI
- `heuristic_shade_tree_canopy_cover_pct` (NDVI ≥ 0.65 & NDRE ≥ 0.32)
- `post_2020_vegetation_loss_indicator_pct` (NDVI decline vs. 2019–2020 baseline)
- `estimate_agroforestry_net_carbon_flux` (simplified parametric estimate)
- `geo-probe.agri`: annual rainfall, monthly seasonality divergence, and
  ballpark crop-yield estimates (NASA POWER / Open-Meteo + NDVI)
- Local loopback HTTP bridge with optional enricher hook
- Stdlib-only fallback path when `rasterio` is absent

## Quick start

```bash
pip install "geo-probe @ git+https://github.com/starwalkerz/geo-probe.git"
```

```python
from geo_probe import GeoCoordinate, build_geo_snapshot

coord = GeoCoordinate(latitude=-0.4167, longitude=36.9500, radius_m=500.0)
snapshot = build_geo_snapshot(coord, crop_type="coffee")
print(snapshot["derived_metrics"])
```

```bash
geo-probe --lat -0.4167 --lon 36.9500 --crop coffee
```

## Installation

### Requirements

- **Python 3.10 or newer.**
- No runtime dependencies for the core snapshot builder, CLI, or HTTP
  bridge. The stdlib is enough.
- For direct Sentinel-2 band extraction:
  - `rasterio` ≥ 1.3
  - `numpy` ≥ 1.24

### From GitHub (recommended until a PyPI release exists)

```bash
# Core only (stdlib metadata + STAC + agri-underwriting rainfall/yield)
pip install "geo-probe @ git+https://github.com/starwalkerz/geo-probe.git"

# Core + raster support
pip install "geo-probe[raster] @ git+https://github.com/starwalkerz/geo-probe.git"
```

### From source (for development)

```bash
git clone https://github.com/starwalkerz/geo-probe.git
cd geo-probe
pip install -e ".[raster,dev]"
```

### Optional dependency groups

| Extra | Provides |
|---|---|
| `raster` | `rasterio`, `numpy` — windowed COG extraction and NDVI yields |
| `dev` | `pytest`, `ruff`, `mypy`, `build`, `twine` |

## Usage

### Library

```python
from geo_probe import GeoCoordinate, build_geo_snapshot

snapshot = build_geo_snapshot(
    GeoCoordinate(latitude=62.2426, longitude=25.7473),
    lookback_days=90,
)

# Snapshot contents (see "Output schema" below)
print(snapshot["schema"])              # "geo-probe.snapshot"
print(snapshot["schema_version"])      # "1.0.0"
print(snapshot["derived_metrics"])
print(snapshot["methodology"]["derived_metrics"]["heuristic_shade_tree_canopy_cover_pct"])
```

### CLI

Three entry points are installed:

```bash
# 1. Core snapshot
geo-probe --lat -0.4167 --lon 36.9500 --crop coffee

# 2. Local HTTP bridge on loopback
geo-probe-api --host 127.0.0.1 --port 8765

# 3. Agricultural underwriting report
geo-probe-agri --lat -0.4167 --lon 36.9500 --crops coffee,cocoa
```

All three can also be run as modules:

```bash
python -m geo_probe.core --lat ... --lon ...
python -m geo_probe.api  --host 127.0.0.1 --port 8765
python -m geo_probe.agri --lat ... --lon ...
```

### HTTP API

```bash
geo-probe-api --port 8765 &

# Health / capability report
curl -s http://127.0.0.1:8765/health | jq .

# Neutral snapshot (default)
curl -s -X POST http://127.0.0.1:8765/api/probe \
  -H 'Content-Type: application/json' \
  -d '{"latitude": -0.4167, "longitude": 36.9500, "crop_type": "coffee"}' | jq .
```

Response envelope:

```jsonc
{
  "status": "ok",
  "engine": "geo-probe",
  "schema": "geo-probe.snapshot",
  "result": { /* geo-probe.snapshot */ },
  "enrichment": { /* present if an enricher returned data */ }
}
```

**Security posture.** The bridge binds to loopback only (enforced at CLI),
rejects non-allowlisted `Origin` headers, sends `Cache-Control: no-store`
and `X-Content-Type-Options: nosniff`, and rejects bodies larger than 1 MB.

Extend the allowed browser origins if needed:

```bash
GEO_PROBE_ALLOWED_ORIGINS=https://my.app,https://my.app:8443 geo-probe-api
```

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
  "stac_metadata": {
    "status": "ok",
    "source": "copernicus_dataspace_stac",
    "datetime_range": "2024-10-17T.../2025-01-15T...",
    "scene_count": 6,
    "scenes": [ /* ... */ ]
  },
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
  "derived_metrics": { /* named, provenance-tagged */ },
  "derived_metrics_meta": { /* source: "cog" | "override" | "default" */ },
  "methodology": { "derived_metrics": { /* per-field notes */ } },
  "provenance": { /* software, sources, scene_ids, raster_grid */ },
  "overrides_applied": { /* validated caller overrides */ },
  "warnings": []
}
```

The neutral schema is **stable**. When it changes, `schema_version` will
follow semver: `1.x.y` for backwards-compatible additions, `2.0.0` for
breaking changes.

## Optional integrations

### Enrichers — `geo-probe.agri`

Attach any `module:function` callable that mutates or returns enrichment
data. The shipped `geo_probe.agri:enrich` adds agricultural underwriting:

```bash
GEO_PROBE_ENRICHER=geo_probe.agri:enrich geo-probe-api
```

```bash
curl -s -X POST http://127.0.0.1:8765/api/probe \
  -H 'Content-Type: application/json' \
  -d '{
        "latitude": -0.4167,
        "longitude": 36.9500,
        "agri_crops": ["coffee", "cocoa"],
        "agri_lookback_days": 365
      }' | jq '.enrichment.agri_underwriting'
```

Enricher signature:

```python
def enrich(coord, result, request) -> dict | None:
    """
    coord    — GeoCoordinate
    result   — the neutral snapshot dict (do not rely on schema if you
               want to remain portable across `?schema=` values)
    request  — the raw JSON request body
    """
```

### Downstream adapters — `geo_probe.integrations.janus_legacy`

`integrations/janus_legacy.py` demonstrates the adapter pattern by
translating a neutral snapshot to a legacy `external_data` schema used by
one specific downstream application. It is the **only** file in the package
that mentions that application's key names, and the core never imports it.

```bash
curl -s -X POST 'http://127.0.0.1:8765/api/probe?schema=janus' \
  -H 'Content-Type: application/json' \
  -d '{"latitude": -0.4167, "longitude": 36.9500}' | jq .
```

You can drop the whole `integrations/` directory if you don't need it —
nothing else in `geo-probe` imports from it.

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
- A single baseline scene is insufficient to establish historical land
  cover.
- Pixel-level comparison does not establish a legally relevant plot
  boundary or land-use history.

The statutory EUDR cutoff date (2020-12-31, Regulation (EU) 2023/1115) is
retained as **metadata only**, in `provenance.statutory_cutoff_date`. It is
used to bound the historical baseline window. It is not used to make a
compliance claim.

### `estimate_agroforestry_net_carbon_flux`

**Not a formal IPCC Tier-1 implementation.** The coefficients,
canopy-height factor, soil-carbon treatment, and N₂O emission factor are
simplified parametric assumptions — not formally validated against any
specific IPCC (2006 / 2019 Refinement) land-use category, climate zone, or
carbon-pool decomposition. Callers requiring formal compliance must not
use this function.

The original name `compute_ipcc_tier1_agroforestry_flux` is retained as a
deprecated alias for backwards compatibility. New code should use
`estimate_agroforestry_net_carbon_flux`.

### `heuristic_*` metrics

All `heuristic_*` fields are formula-based indicators, not calibrated
physical measurements. Thresholds (e.g. NDVI ≥ 0.65 & NDRE ≥ 0.32 for
canopy cover) are ecosystem- and season-dependent and are not universally
transferable. Suitable for relative comparison within a single study area;
not for cross-region or cross-season comparison without local calibration.

### `geo_probe.agri` yield coefficients

The crop-yield models (`yield_t_ha = a + b · cumulative_ndvi`) are
literature-ballpark figures for illustrative estimation. They are not
calibrated against any specific cultivar, sowing date, management regime,
or region. Treat yields as a first-order indicator only.

## Project structure

```
geo-probe/
├── README.md
├── LICENSE                       — MIT
├── pyproject.toml
├── geo_probe/
│   ├── __init__.py               — public re-exports from core
│   ├── py.typed                  — PEP 561 marker
│   ├── core.py                   — neutral snapshot builder, CLI
│   ├── api.py                    — HTTP bridge (loopback)
│   ├── agri.py                   — agricultural underwriting module
│   └── integrations/
│       ├── __init__.py
│       └── janus_legacy.py       — example downstream adapter (optional)
├── examples/
│   └── basic_snapshot.py         — minimal library example
└── tests/
    └── __init__.py
```

## Development

```bash
git clone https://github.com/starwalkerz/geo-probe.git
cd geo-probe

# Create a virtual environment and install dev + raster deps
python -m venv .venv
. .venv/bin/activate
pip install -e ".[raster,dev]"

# Run tests
pytest

# Lint
ruff check .
ruff format --check .

# Type check
mypy geo_probe
```

Building a wheel:

```bash
python -m build
twine check dist/*
```

## Contributing

Issues and pull requests are welcome.

For changes that touch the output schema:

- Bump `SCHEMA_VERSION` in `geo_probe/core.py` following semver.
- Add a note under "Methodology & disclaimers" if you introduce a new
  derived field.
- Keep the `integrations/` directory free of new core dependencies.
- Add tests for any new numeric behaviour.

For changes to the HTTP bridge: keep the loopback-only constraint, the
`Origin` allowlist, and the body-size limit intact.

## Project status

**Alpha.** The neutral schema and API are usable and versioned, but the
scientific methods (heuristics, yield coefficients, carbon-flux
coefficients) are not validated for regulatory or financial decision
contexts. Treat this project as a research and prototyping utility.

Extraction to a standalone package from the parent `janus` project is
complete as of `1.0.0`.

## License

[MIT](LICENSE) © 2025 The Geo-Probe Authors

The MIT license covers all source code, documentation, and configuration
in this repository. The names of third-party services (Copernicus, ESA,
Amazon, Element84, NASA, Open-Meteo, JANUS) are used descriptively; no
trademark rights are claimed.

## Acknowledgments

`geo-probe` stands on:

- The **ESA Copernicus Programme** and the
  [Copernicus Data Space Ecosystem](https://dataspace.copernicus.eu/) for
  free and open Sentinel data.
- **Element84** and the [AWS Open Data](https://registry.opendata.aws/)
  programme for hosting the Sentinel-2 L2A COGs queried by
  [Earth Search](https://earth-search.aws.element84.com/).
- **NASA POWER** for free keyless agro-climatology.
- **Open-Meteo** for free keyless ERA5 reanalysis.

If you build something on `geo-probe`, a note about what worked and what
didn't is more useful than a citation. Open an issue or start a
discussion.