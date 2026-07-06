# Data sources and provenance

## Honest statement about the bundled dataset

`web/data/sites.json` as shipped is built in **demonstration mode**. The site
**metadata** (name, country, coordinates, area, designation year, wetland type)
is curated from public knowledge of these well-known Ramsar sites. The
**indicator values** are *reproducible, physically plausible model series*, not
satellite measurements: they are generated deterministically from a per-site
seed (`pipeline/demo_series.py`) so the tool is complete and every run is
identical. For a set of well-documented sites the modelled *direction of travel*
reflects the broadly reported reality (e.g. Lake Urmia's desiccation, the
reflooding of the Mesopotamian Marshes, Everglades restoration), which is why
the map looks realistic — but the exact numbers are modelled.

To replace them with real retrievals, run the pipeline with `--source ee` (see
below). The provenance of every value is recorded per site in the output as
`"source": "demo"` or `"source": "earth-engine"`.

## Satellite datasets (live mode)

Extraction code: `pipeline/earth_engine.py`. All are open datasets available in
the Google Earth Engine catalogue.

| Indicator | Dataset | Reference |
|---|---|---|
| Surface-water extent | JRC Global Surface Water, Monthly History (`JRC/GSW1_4/MonthlyHistory`), 30 m | Pekel, J.-F. et al. (2016) *High-resolution mapping of global surface water and its long-term changes.* Nature 540, 418–422. |
| Vegetation (NDVI) | MODIS `MODIS/061/MOD13Q1`, 250 m, 16-day | Didan, K. (2015) *MOD13Q1 MODIS/Terra Vegetation Indices 16-Day L3 Global 250 m.* NASA LP DAAC. |
| Precipitation | CHIRPS Daily (`UCSB-CHG/CHIRPS/DAILY`), ~5 km | Funk, C. et al. (2015) *The climate hazards infrared precipitation with stations.* Scientific Data 2, 150066. |
| Land-surface temperature | MODIS `MODIS/061/MOD11A2`, 1 km, 8-day | Wan, Z., Hook, S., Hulley, G. (2021) *MOD11A2 MODIS/Terra LST/Emissivity 8-Day L3 Global 1 km.* NASA LP DAAC. |

Surface-water extent follows the operational definition used for **UN SDG
indicator 6.6.1** (change in the extent of water-related ecosystems): a pixel is
counted as water in a year when classified water in ≥ 2 months, and per-year
extent is the summed water-pixel area within the site footprint.

Sentinel-1 (SAR, all-weather inundation) and Sentinel-2 (10 m optical) are
natural higher-resolution substitutes for JRC GSW and MODIS respectively and can
be swapped into the extractors where sub-250 m detail is needed.

## Ramsar site inventory

`pipeline/ramsar_sites.csv` — 54 globally distributed sites across all six
Ramsar regions, curated for this demonstration. Fields: `site_code, name,
country, region, lat, lon, area_ha, designated, wetland_type`.

For operational use, replace it with an export from the **Ramsar Sites
Information Service (RSIS)**, the Convention's official register of ~2,500
Wetlands of International Importance, which also carries the official Ramsar Site
Number and site boundaries. Coordinates and areas in the bundled CSV are curated
approximations and should be reconciled against RSIS before any operational use.

- Ramsar Sites Information Service: https://rsis.ramsar.org/
- The Convention on Wetlands: https://www.ramsar.org/

## Basemap

The web map uses CARTO "Positron" tiles over OpenStreetMap data
(© OpenStreetMap contributors, © CARTO), loaded at runtime in the browser.
Leaflet itself is vendored in `web/vendor/leaflet/` so the app has no external
script dependency; only the map tiles require network access, and the dashboard
degrades gracefully to a list-only view if they are unavailable.
