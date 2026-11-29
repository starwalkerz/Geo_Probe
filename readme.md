# Geo_Probe

**An open geospatial observation foundation for multi-pass, AI-assisted Earth intelligence.**

[![MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue.svg)](https://www.python.org/)
[![Alpha](https://img.shields.io/badge/status-alpha-orange.svg)](#status-and-limitations)

> Coordinate in. Open observations out. Intelligence is built downstream.

Geo_Probe is an independent, planetary WGS84 coordinate probe and open remote-sensing data extractor. It queries public STAC catalogues and, when optional raster dependencies are installed, reads Sentinel-2 Level-2A Cloud-Optimized GeoTIFFs (COGs) directly to produce spatially aligned spectral observations and derived indices.

It is designed as a **reproducible observation layer** that can be used by researchers, analysts, developers, and AI-assisted workflows. It does not claim that a single coordinate query, satellite pass, spectral index, heuristic, or model can establish a complete interpretation of a landscape.

## What it provides

- Public, unauthenticated STAC discovery through Copernicus Data Space and Element84 Earth Search.
- WGS84 coordinate validation and bounding-box construction.
- Direct Sentinel-2 L2A COG access using HTTP range requests where supported.
- Cloud, shadow, snow, and invalid-pixel masking using Sentinel Scene Classification Layer (SCL).
- Spectral bands warped to a common reference grid before pixel-level calculations.
- Spectral indices and descriptive statistics.
- GLCM texture measures.
- Single-observation snapshots and temporal/multi-observation workflows, where supported by the selected implementation.
- Optional domain-specific analyses and downstream schema adapters.
- A local HTTP bridge for programmatic and agent-assisted workflows.

**No paid APIs or API keys are required for the public data sources described here.** Availability, catalogue coverage, asset access, network conditions, and optional dependency availability can still affect a run.

## Architecture and epistemic boundaries

Geo_Probe separates three kinds of work:

1. **Observation and extraction** — retrieve catalogue metadata and imagery; align data; mask invalid pixels; calculate spectral measurements.
2. **Domain analysis** — apply optional domain-specific indicators, assumptions, thresholds, or underwriting methods.
3. **Interpretation and decision** — combine repeated observations, contextual datasets, models, field evidence, and human judgement into a defensible conclusion.

The core is intended to remain vendor- and application-neutral. Domain modules and adapters are optional and should not silently redefine the physical observations.

### A single pass is not a conclusion

A single satellite scene is a snapshot with limitations. Clouds, haze, shadows, seasonality, crop cycles, drought, fire, sensor differences, spatial resolution, and scene selection can all influence the result.

For serious analytical work, users should design **multiple passes**:

- Select appropriate temporal windows and revisit dates.
- Acquire multiple observations rather than relying on one scene.
- Inspect scene metadata, cloud conditions, masking, coverage, and quality.
- Compare like with like: seasons, phenological stages, sensors, grids, and spatial extents.
- Build composites or temporal stacks appropriate to the question.
- Investigate anomalies across more than one index and, where useful, more than one sensor or data source.
- Preserve the original observations, processing choices, model versions, and intermediate outputs.

Geo_Probe can supply building blocks for this workflow. The analytical design and validation remain the user's responsibility.

## AI-assisted analysis: the user owns the orchestration

Geo_Probe can be used as input to AI and machine-learning pipelines, including workflows involving **open-weight transformers, computer-vision models, temporal models, and large language models (LLMs)**.

These models do not become ground truth merely because they are chained together. A robust workflow may involve several distinct stages:

1. **Acquire:** collect repeated observations for the area and periods relevant to the question.
2. **Prepare:** align spatial grids, normalize or otherwise prepare inputs, apply quality masks, and document missing data.
3. **Compare:** compute temporal changes, composites, trends, and cross-index relationships.
4. **Model:** use suitable open-weight models or other analytical methods for the specific task; record model identity, weights, configuration, and preprocessing.
5. **Synthesize:** use an LLM, if appropriate, to organize evidence, compare hypotheses, explain uncertainty, or assist with analysis—not to invent missing observations.
6. **Verify:** test interpretations against source data, independent evidence, local knowledge, and field observations where required.
7. **Document:** retain the pass history, source scenes, preprocessing, model choices, prompts/configuration where relevant, and limitations.

The user chooses the number of passes, the temporal and spatial design, the models, the orchestration logic, and the validation standard. Geo_Probe does not automatically perform or certify this complete process.

**AI output is an interpretation, not a measurement.** Transformer or LLM-generated descriptions can be wrong, overconfident, biased by incomplete inputs, or inconsistent between runs. Independent verification is essential for high-consequence use.

## Data sources

The project uses public services and datasets, including:

| Source | Role |
|---|---|
| Copernicus Data Space Ecosystem | STAC catalogue discovery for Sentinel data |
| Element84 Earth Search / AWS Open Data | Public Sentinel-2 COG assets |
| NASA POWER | Agro-climatological data used by relevant optional workflows |
| Open-Meteo / ERA5 | Weather and reanalysis data used by relevant optional workflows |

The exact source, scene, timestamp, and processing path should be checked in the output provenance for each run. Service availability and dataset coverage are not guaranteed.

## Core remote-sensing features

Depending on the implementation and optional dependencies, the core extraction path includes:

- WGS84 coordinate and bounding-box validation.
- STAC scene discovery.
- Sentinel-2 L2A band extraction from COGs.
- SCL quality masking.
- Common-grid reprojection/alignment.
- Spectral index calculations, including:
  - NDVI — vegetation greenness
  - NDMI — vegetation moisture signal
  - NDRE — red-edge vegetation signal
  - NDWI / MNDWI — water-related indices
  - NBR / NBR2 — burn-related signals
  - NDSI — snow/ice-related signal
  - Optional BSI and EVI, where implemented
- Per-index descriptive statistics.
- GLCM texture statistics, including entropy and contrast.
- Snapshot and temporal-series output, including aligned tensor export where supported.

Index meaning is contextual. No index is a universal classification rule; interpretation depends on ecosystem, season, acquisition conditions, resolution, and the question being investigated.

## Optional domain modules

Domain analyses are opt-in. They are not equivalent to core physical observations.

| Domain | Intended use | Important limitation |
|---|---|---|
| Agroforestry | Canopy/shade indicators, structural heuristics, simplified carbon estimates | Heuristic thresholds and carbon coefficients are not universally calibrated |
| EUDR / vegetation-loss screening | Historical NDVI-decline indicator | Not a legal determination of deforestation, land use, plot boundaries, or EUDR compliance |
| Solar irradiance | Indicative surface irradiance screening | Not a bankable resource assessment or site measurement |
| Solar underwriting | Indicative annual GHI/yield statistics | Model and aggregation assumptions require validation |
| Methane plume screening | Detecting large plume anomalies | Limited detection capability; not continuous monitoring |
| District underwriting | Multi-pass environmental screening and aggregate analysis | Research/underwriting indicator, not regulatory certification |

Domain outputs should be read alongside their methodology, provenance, warnings, and limitations. A heuristic score should not be mistaken for a calibrated measurement.

## Installation

Python **3.10 or newer** is required.

### Clone the repository

```bash
git clone https://github.com/starwalkerz/Geo_Probe.git
cd Geo_Probe
```

Install the project (if using the package configuration in the repository):

```bash
pip install -e .
```

### Optional raster dependencies

```bash
pip install "rasterio>=1.3" "numpy>=1.24"
```

Without raster dependencies, metadata-only or standard-library fallback functionality may remain available; raster extraction and array-based calculations require the optional stack.

Development tools:

```bash
pip install pytest ruff mypy
```

Check the current `pyproject.toml` and entry points before assuming that every module or command is installable in a given checkout.

## Usage

### Python API

The API names and import paths depend on the active implementation/revision. A representative core workflow is:

```python
from geo_probe import GeoCoordinate, build_geo_snapshot

coordinate = GeoCoordinate(
    latitude=-0.4167,
    longitude=36.9500,
    radius_m=500.0,
)

snapshot = build_geo_snapshot(coordinate)
print(snapshot)
```

For temporal analysis, use the series/multi-pass interface provided by the implementation you're running. Prefer a set of quality-screened observations over an isolated scene, and retain scene-level provenance rather than only a final aggregate.

### Command line

Example coordinate probe:

```bash
geo-probe --lat -0.4167 --lon 36.9500
```

Where the CLI is available from the active checkout, consult its help for supported modes and options:

```bash
geo-probe --help
```

### Local API

Where the HTTP bridge is available:

```bash
geo-probe-api --host 127.0.0.1 --port 8765
```

Health endpoint:

```bash
curl -s http://127.0.0.1:8765/health
```

A local bridge is intended for local workflows. Review its bind address, origin controls, request limits, and configuration before exposing it beyond localhost.

## Output and provenance

Outputs are intended to be machine-readable and versioned. Inspect the schema/version emitted by the exact implementation you're running; do not assume examples in this README describe every branch or revision.

Retain, wherever available:

- Coordinate and AOI geometry/extent.
- Query time and requested temporal range.
- Scene identifiers, acquisition times, catalogue/source information.
- Cloud cover, masking, coverage, and quality metadata.
- CRS, grid, pixel size, and resampling method.
- Indices and summary statistics.
- Processing parameters and overrides.
- Software/schema version.
- Warnings, missing assets, and failure statuses.

For multi-pass projects, keep the individual observations as well as derived composites, deltas, and model outputs. Aggregation can hide contradictory evidence or quality problems.

## Methodology and limitations

### Vegetation-loss screening

An NDVI decline is not synonymous with deforestation or land-use conversion. Seasonality, harvest, drought, fire, cloud/shadow, sensor differences, and scene selection may produce apparent change.

A historical comparison should ideally use repeated observations, seasonally comparable periods, transparent masking, independent land-cover evidence, and spatially valid boundaries. A single baseline scene cannot reliably establish historical land cover.

### Agroforestry and carbon

Simplified canopy or carbon-flux outputs are **heuristic/estimated indicators** unless their methods and coefficients have been independently calibrated and validated for the relevant ecosystem and accounting framework. Do not describe a simplified estimate as formal IPCC Tier-1 accounting unless it genuinely implements and satisfies that methodology.

### Solar

Satellite-derived irradiance/yield screening is not a substitute for site measurements, long-term validated resource data, engineering design, or bankable yield assessment.

### Methane

Plume-screening approaches may only detect large emitters under suitable observation conditions. A non-detection does **not** establish zero emissions. These workflows are not continuous monitoring systems.

### Compliance and decision use

Geo_Probe is not a legal compliance tool, certification system, or autonomous decision authority. Outputs may support research, screening, or workflows that require further investigation; they do not independently establish legal facts.

## Repository structure

The repository is evolving. Check the actual files in your checkout rather than relying on this illustrative structure:

```text
Geo_Probe/
├── geo_probe.py                 # core probe (in revisions using this layout)
├── geo_probe_api.py             # HTTP bridge (where present)
├── domains/                     # optional domain-specific workflows
├── integrations/                # downstream adapters
├── schemas/                     # tool/function schemas (where present)
├── examples/
├── tests/
├── pyproject.toml
├── README.md
└── LICENSE
```

The repository currently contains development/revision files and evolving module layouts. Where multiple implementations are present, identify which one you are executing and avoid mixing APIs or output schemas from different revisions.

## Development and testing

```bash
pytest
ruff check .
```

Add tests for new numeric or geospatial behaviour. Changes to index calculations, masking, temporal selection, resampling, or output schemas should be documented with their assumptions and limitations.

## Status

**Alpha / research and prototyping.**

The project provides an open foundation for extracting and organizing remote-sensing observations. Domain methods and derived indicators may be experimental, heuristic, or unvalidated for regulatory, financial, or high-consequence decisions. Coverage and data availability vary. AI-assisted interpretations require user-directed multi-pass analysis and independent validation.

## License

MIT. See [LICENSE](LICENSE).

## Acknowledgments

Geo_Probe builds on open infrastructure and datasets from the ESA Copernicus Programme, Copernicus Data Space Ecosystem, Element84 Earth Search, AWS Open Data, NASA POWER, and Open-Meteo/ERA5, as applicable to each workflow.
