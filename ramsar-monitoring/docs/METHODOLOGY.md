# Methodology — Wetland Condition Index (WCI)

The WCI is a transparent, auditable 0–100 composite that summarises the current
ecological state of a wetland and its direction of travel using only remotely
sensed indicators. Every sub-score is a documented, monotone transform of an
observable quantity, and the weights are explicit — nothing is a black box.

It is designed to align with two established frameworks:

- The Ramsar Convention's concept of **ecological character** — the combination
  of ecosystem components and processes that make a wetland internationally
  important; a change in condition is a change in ecological character.
- **UN Sustainable Development Goal indicator 6.6.1** — *change in the extent of
  water-related ecosystems over time* — for which satellite surface-water extent
  is the primary operational measure. The WCI's headline trend uses exactly this
  quantity.

## Inputs

For each site, four annual indicator series (see `DATA_SOURCES.md`):

| Indicator | Symbol | Source | Meaning |
|---|---|---|---|
| Surface-water extent | `surface_water_extent` (km²) | JRC Global Surface Water / Sentinel-1 | inundated area |
| Vegetation greenness | `ndvi` | MODIS MOD13Q1 / Sentinel-2 | wetland vegetation vigour |
| Precipitation | `precipitation` (mm/yr) | CHIRPS | water-balance driver |
| LST anomaly | `lst_anomaly` (°C) | MODIS MOD11A2 | thermal stress / drying |

## Sub-indices

Each sub-index is scored 0–100. Implementation: `pipeline/condition_index.py`.

**Surface water (weight 0.40).** The dominant control on wetland condition.
- *Level* (0.50): recent 3-year mean extent as a fraction of the site's
  long-term maximum — how full the wetland is relative to its own potential.
- *Stability* (0.30): `100 · (1 − CV)` of the extent record; penalises
  collapse/refill volatility.
- *Trend* (0.20): Theil–Sen slope normalised by the mean extent; ±10 %/yr
  saturates the term.

**Vegetation (weight 0.25).** From NDVI, recent greenness vs the site's own
baseline (parity → 70), plus a robust greenness trend term. Captures die-back
and desiccation of wetland vegetation.

**Water balance (weight 0.20).** Recent rainfall vs the site normal, plus the
rainfall trend — the meteorological driver of inundation and drought exposure.

**Thermal stress (weight 0.15).** `80 − 20·(recent LST anomaly °C)`. Rising
surface temperature indicates exposure of substrate and loss of the evaporative
cooling a wet wetland provides.

Robust (Theil–Sen) slopes are used throughout so short records and outlier years
do not dominate.

## Composite and classification

```
WCI = 0.40·water + 0.25·veg + 0.20·water_balance + 0.15·thermal   (clamped 0–100)
```

**Status bands:** Good ≥ 70 · Fair 50–69 · Poor 30–49 · Critical < 30.

**Trend (direction of travel).** Reported from the change in surface-water
extent — the SDG 6.6.1 measure — as a Theil–Sen slope expressed in %/yr:
Improving ≥ +0.5 %/yr, Declining ≤ −0.5 %/yr, otherwise Stable. The ±0.5 %/yr
dead-band reflects the limit below which change is not reliably separable from
inter-annual variability and sensor noise.

An annual WCI series is also computed with an expanding window (each year scored
from the record up to that year) purely to draw the condition *trajectory*
sparkline in the dashboard.

## Design choices and limitations

- **Self-referential scoring.** Condition is measured against each site's own
  historical envelope, not an absolute area target, so a small stable wetland
  and a large stable wetland can both score "Good". The WCI answers "is this
  wetland holding its character?", not "is it big?".
- **Centroid buffer vs polygon.** With a point inventory the extractors reduce
  indicators over a 10 km buffer around the site centroid. For operational use,
  supply true site polygons (`SiteGeometry.ee_geometry`) so indicators are
  computed over the actual wetland footprint.
- **Not a substitute for field assessment.** The WCI is a screening and
  prioritisation instrument. It flags where remotely observable conditions are
  poor or deteriorating; confirming ecological-character change and its causes
  requires ground data and the Convention's own assessment processes.
- **Weights are a starting point.** They are exposed in `condition_index.py`
  (`WEIGHTS`) and in the dataset `meta`, and can be recalibrated against
  ground-truth condition assessments where those exist.
