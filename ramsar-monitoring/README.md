# Ramsar Wetland Condition Monitor

A tool that uses **remotely sensed data** to monitor and evaluate the condition
of **Ramsar wetlands of international importance** worldwide. It combines
satellite observations of surface water, vegetation, rainfall and land-surface
temperature into a single, transparent **Wetland Condition Index (WCI)**, and
presents the results as an interactive global map and condition dashboard.

Reference site: **ramsar-monitoring.org** (this repository is the source for
that deployment).

![dashboard](docs/screenshot.png)

## What it does

- **Monitors** every wetland in the inventory with an annual time series of four
  satellite indicators (2000–2024 in the bundled dataset).
- **Evaluates** condition with the Wetland Condition Index (0–100) → a status
  class (Good / Fair / Poor / Critical) and a direction of travel
  (Improving / Stable / Declining), derived from the change in surface-water
  extent — the measure used for UN SDG indicator 6.6.1.
- **Presents** it in a zero-build web app: filterable, rankable site list; a
  colour-coded world map sized by wetland area; and a per-site panel with the
  condition trajectory, sub-index breakdown and indicator sparklines.

## Repository layout

```
ramsar-monitoring/
  pipeline/                 Python data pipeline (stdlib-only in demo mode)
    ramsar_sites.csv        curated global Ramsar inventory (site metadata)
    earth_engine.py         Google Earth Engine-ready indicator extractors
    condition_index.py      Wetland Condition Index (WCI) methodology
    demo_series.py          reproducible demonstration series generator
    build_dataset.py        orchestrator -> web/data/sites.json
    requirements.txt
  web/                      static front-end (no framework, no build step)
    index.html
    css/styles.css
    js/app.js
    vendor/leaflet/         vendored Leaflet (no external script dependency)
    data/sites.json         generated dataset the app renders
  docs/
    METHODOLOGY.md          how the WCI is computed
    DATA_SOURCES.md         satellite datasets and site inventory provenance
```

## Quick start

**View the tool** (any static server; the app fetches `data/sites.json`, so it
must be served over HTTP, not opened as a `file://`):

```bash
cd web
python3 -m http.server 8000
# open http://localhost:8000
```

**Rebuild the dataset** from the inventory + indicators:

```bash
cd pipeline
python3 build_dataset.py            # bundled demonstration series (no deps)
```

## Running against live satellite data

The bundled dataset uses reproducible **demonstration** indicator series so the
tool is complete out of the box (see `docs/DATA_SOURCES.md` for exactly what is
and is not a measurement). To populate it with real retrievals from Google
Earth Engine (JRC Global Surface Water, MODIS, CHIRPS):

```bash
cd pipeline
pip install -r requirements.txt
earthengine authenticate
python3 build_dataset.py --source ee --project YOUR_GEE_PROJECT
```

`earth_engine.py` contains the real extraction code (documented, per dataset).
Any site that fails in live mode falls back to the demonstration series and is
flagged `"source": "demo"` in the output, so provenance is explicit per value.

## Extending the inventory

The shipped inventory is a curated set of 54 globally distributed Ramsar sites.
To monitor the full ~2,500-site network, replace `pipeline/ramsar_sites.csv`
with an export from the Ramsar Sites Information Service (RSIS) that provides
`site_code, name, country, region, lat, lon, area_ha, designated, wetland_type`
— or, better, join site polygons and set `SiteGeometry.ee_geometry` in
`earth_engine.py` so indicators are computed over true wetland boundaries rather
than a buffered centroid. See `docs/DATA_SOURCES.md`.

## Licence

Code: MIT (see `LICENSE`). Satellite datasets and boundary data retain their own
licences — see `docs/DATA_SOURCES.md`.
