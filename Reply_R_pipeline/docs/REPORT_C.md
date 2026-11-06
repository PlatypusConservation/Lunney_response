# REPORT C — spatial and coverage analyses ported to R
**AZ26036 Reply (Bino & Hawke, *Australian Zoologist*). Agent C.**
Package root: `Rport/`. All paths below are relative to it.

## Headline

Every coverage number in Supplementary Section S8 and every number Figure 3
carries reproduces in R. **101 reported quantities compared; 99 PASS, 0 DIFFER,
2 recorded as NOTE** (they are statements about method, not values).
`outputs/COMPARISON_C.csv` carries the row-by-row table.

The catchment boundaries are now deposited inside the package as a simplified
GeoJSON, and the simplification **moves nothing**: not one of the 22,958 Atlas
records with coordinates changes catchment, so no catchment's record count and
no cell count moves. The pipeline was run twice from a clean tree, the second
time in a fresh session with a scrubbed environment, and all 19 artefacts —
including the GeoJSON and both PNGs — are byte-identical between runs. It was
then run a third time with the source shapefile removed from the machine
altogether; R19 stopped politely and R20–R24 reproduced all 15 non-geometry
artefacts byte-identically from the deposited GeoJSON alone.

---

## 1. The deposited geometry

### 1.1 What was done
`code/R19_build_catchments_geojson.R` reads the NSW catchment shapefile, unions
the 44 features into 43 polygons keyed on `TAG` (the attribute the analysis
uses), simplifies, and writes `data/nsw_catchments_simplified.geojson`.
The CRS is preserved as GDA94 / EPSG:4283, written as a named CRS in the file.
The attributes carried are `TAG`, `group` (Coastal / Murray-Darling), the source
polygon area and perimeter as provenance, the simplification method and
parameter, and the source dataset, custodian, scale and licence on every
feature.

### 1.2 The tolerance was chosen by test, not by eye
26 candidates were swept: two simplification families crossed with three
coordinate precisions. **Each candidate was tested on the file as it would be
deposited** — written to GeoJSON at the candidate precision, read back, and the
point-in-polygon assignment repeated on what came back. For each candidate the
sweep records the vertex count, the file size, the greatest boundary
displacement (Hausdorff, in metres), the number of records that change
catchment, and the number of catchments whose record count changes.
`outputs/S8_geometry_simplification_test.csv` has the full table;
`outputs/S8_geometry_record_counts_by_tolerance.csv` has the per-catchment 2006
counts under every candidate.

| method | param | dp | vertices | max shift | file | records moved | catchments moved (2006/pooled/all) |
|---|---|---|---|---|---|---|---|
| none | – | 4 | 56,644 | 6.6 m | 1,325 kB | **3** | 0 / 0 / 4 |
| none | – | 5 | 56,644 | 0.7 m | 1,435 kB | 0 | 0 / 0 / 0 |
| ms_simplify | 0.995 | 5 | 56,316 | 1.4 m | 1,427 kB | 0 | 0 / 0 / 0 |
| ms_simplify | 0.99 | 5 | 55,984 | 29.7 m | 1,419 kB | 0 | 0 / 0 / 0 |
| **ms_simplify** | **0.98** | **5** | **55,320** | **29.7 m** | **1,402 kB** | **0** | **0 / 0 / 0** |
| ms_simplify | 0.95 | 5 | 53,389 | 259 m | 1,353 kB | 0 | 0 / 0 / 0 |
| ms_simplify | 0.90 | 5 | 50,953 | 587 m | 1,292 kB | **1** | 0 / 0 / 1 |
| ms_simplify | 0.80 | 5 | 46,017 | 802 m | 1,168 kB | 7 | **1** / 1 / 1 |
| ms_simplify | 0.50 | 5 | 29,451 | 1,142 m | 751 kB | 28 | 1 / 1 / 3 |
| ms_simplify | 0.10 | 5 | 6,222 | 4,898 m | 166 kB | 91 | 8 / 10 / 16 |
| st_simplify | 0.0005° | 6 | 51,299 | 46.7 m | 1,401 kB | 0 | 0 / 0 / 0 |
| st_simplify | 0.002° | 6 | 21,485 | 187 m | 592 kB | 32 | 1 / 1 / 3 |

**Why `rmapshaper::ms_simplify` and not `sf::st_simplify`.** `ms_simplify` runs
Visvalingam simplification on a *shared* topology: an internal boundary between
two catchments is simplified once and stays shared, so no sliver or gap opens
between neighbours and a point cannot fall through a crack into no catchment at
all. `st_simplify` applies Douglas–Peucker to each feature independently, so
every internal boundary is simplified twice and differently; that it survives at
small tolerances here is luck, not design, and it fails catastrophically sooner
(at 0.002° it has already moved 32 records while `ms_simplify` at a comparable
file size has moved 28 and opened gaps). `rmapshaper` is used only by R19, the
one-off provenance step, so it is **not** a dependency of the reproduction path.

**Tolerance settled on: `ms_simplify(keep = 0.98)`, coordinates written at 5
decimal places.** The selection rule in the script is: among candidates where
*not one* of the 22,958 records changes catchment — strictly stronger than the
required "no catchment's count moves", and it also protects selections nobody
has thought of yet — take the smallest file, then step one level back towards
the source for margin. The smallest admissible candidate was `keep = 0.95`
(1,353 kB); the deposited file is one step safer at `keep = 0.98`.

**File sizes.** Source shapefile (.shp + .dbf + .shx + .prj) 915,392 bytes;
unsimplified GeoJSON 2,602,892 bytes; **deposited GeoJSON 1,450,736 bytes**
(56 per cent of the unsimplified GeoJSON). Note honestly that the deposited
GeoJSON is *larger* than the source shapefile: GeoJSON is text, so it is
bulkier per vertex than a binary shapefile. The gain is self-containment and a
single readable file, not size.

### 1.3 Evidence that no number moved
`outputs/S8_geometry_proof.csv`, recomputed on the deposited file at every run:

| check | value |
|---|---|
| records reassigned by the deposited geometry (of 22,958) | **0** |
| catchments whose 2006-survey record count moved | **0** |
| catchments whose pooled record count moved | **0** |
| catchments whose all-record count moved | **0** |
| 2006-survey records inside a NSW catchment, source geometry | 2,614 |
| 2006-survey records inside a NSW catchment, deposited geometry | **2,614** |
| geometries valid | yes |
| CRS preserved (EPSG:4283) | yes |

R19 *stops with an error* if the deposited file reassigns any record, so the
guarantee cannot silently lapse if the sweep is ever rerun on different data.

**A finding worth recording:** this boundary set tolerates far less
simplification than one would guess. A 587 m boundary shift already moves a
record. That is not a defect of the method — it is because catchment divides
follow ridgelines and rivers, and platypus records sit on rivers. Records are
literally on the boundaries. Anyone tempted to ship a 150 kB "web-friendly"
version of these boundaries would move eight catchments' record counts.

### 1.4 Licence and attribution — what was found
The metadata shipped **with the files** (`Catchments.shp.xml`,
`Documents/catchment_boundaries.xml`, ANZLIC / AS-NZS ISO 19115:2005 profile
v1.1, dated 2013-02-26) gives:

* Title: *Catchment Boundaries of New South Wales*
* Custodian at the time: NSW Office of Environment and Heritage (OEH) — Office of Water
* Lineage: digitised from 1:100,000 topographic base maps by the Soil
  Conservation Service of New South Wales, from the *Atlas of New South Wales*;
  boundaries east of the Lachlan gazetted about 1986, western boundaries not
  notified (hence the `(NOT_NOTIFIED)` suffixes in `TAG`)
* Scale 1:100,000; reference system GDA94; positional accuracy "broad scale only"
* ISO restriction code: **`license`**
* **Access constraints, Use constraints, Use limitation and Other constraints:
  ALL EMPTY.** No licence text travels with the data.

Because the files themselves assert a licence but do not name it, the licence
was taken from the publisher's own catalogue record, which lists the dataset as
**Creative Commons Attribution** and names the current publisher as the **NSW
Department of Climate Change, Energy, the Environment and Water** (successor to
OEH) — <https://data.nsw.gov.au/data/dataset/catchment-boundaries-of-new-south-wales7d60c>.

**Attribution is therefore required**, and is carried three ways: on every
feature of the deposited GeoJSON (`source_dataset`, `source_custodian`,
`source_scale`, `source_licence`), in
`outputs/S8_geometry_provenance.csv`, and in the R19 header. The statement to
reproduce in the Dryad README and any figure caption that needs one:

> Catchment boundaries derived from *Catchment Boundaries of New South Wales*,
> NSW Department of Climate Change, Energy, the Environment and Water (formerly
> Office of Environment and Heritage), licensed Creative Commons Attribution;
> dissolved by catchment TAG and simplified for deposit.

**Outstanding, for the author:** the catalogue page states "Creative Commons
Attribution" without a version number in the record as fetched. If the journal
or Dryad demands a versioned licence (CC BY 3.0 AU vs CC BY 4.0), confirm it on
the portal before deposit. This is the only licence question left open.

---

## 2. The scripts

Run order, all relative to the package root, no `setwd()`, no absolute paths,
pure ASCII source (non-ASCII glyphs written as `\uXXXX` escapes so the files are
safe on Windows). One entry point: `source("code/run_C_spatial_coverage.R")`.

| script | what it does | run time |
|---|---|---|
| `code/R_coverage_common.R` | shared paths, the dividing-longitude rule, the Murray-Darling set, loaders, the point-in-polygon assigner, the console/CSV ledger | instant |
| `code/R19_build_catchments_geojson.R` | shapefile → deposited GeoJSON, with the tolerance sweep and the proof. **One-off; not needed to reproduce** | ~2 min |
| `code/R20_coverage_2006.R` | the corrected coverage build: Tables S8.1 and S8.2, northern MDB, group summary | ~2 s |
| `code/R21_S8_stats.R` | the S8 chi-square tests, region ratios, mask class counts | ~2 s |
| `code/R22_deepwest.R` | the < 146° E count and the eight records themselves | ~2 s |
| `code/R23_figure3.R` | Figure 3 in ggplot2 from the deposited GeoJSON; PNG, PDF, greyscale proof | ~9 s |
| `code/R24_comparison_C.R` | `outputs/COMPARISON_C.csv` | ~1 s |

Every script prints its numbers in a labelled form **and** writes them to a CSV;
no reported number lives only in a console log. Nothing is stochastic, so no
seed is needed and none is set.

### 2.1 The selection rule (R20)
Reproduced exactly, and the justification travels with the code as a header
comment rather than being left in a Python file the author will not open:

* `datasetName == "Dan Lunney's Community Wildlife Survey"` (Atlas
  `dataResourceUid` dr368, `datasetID` 65) — n = 2,623.
* The 2019-21 Community Wildlife Survey (`datasetID` 3504, n = 810) is dropped;
  it postdates the 1987–2006 comparison entirely and made up 23.6 per cent of
  the published pooled selection.
* **The filter is on the survey, not on the sighting date.** Within datasetID 65
  every record shares one provenance signature and `eventDate` takes nine values
  dominated by two placeholders (2004-07-01 n = 1,649; 1980-01-01 n = 963); 195
  form numbers occur in both bins and paired records sharing a form number lie a
  median of 1.4 km apart against 347 km for random cross-bin pairs. The two
  bins are the same respondent forms reporting sightings of different vintages,
  not two surveys, so filtering on date would split one survey's coverage. The
  date-restricted variant is computed and reported as a sensitivity only
  (1,657 records; eastern 74.6 per cent against inland 19.9 per cent; ratio 3.75
  against 3.62 — same direction).

`06_coverage_SUPERSEDED.R` was read for structure only. Its pooled selection is
**not** carried forward; R20 supersedes it and the module can be dropped from
the deposit or kept flagged, as the author prefers.

### 2.2 A structural improvement over the Python
`coverage_2006_build_R2.py` reads `total_effort`, the three effort windows,
`platypus_records` and `mask_class` verbatim from a pre-existing CSV
(`rangemask_catchment_classes.csv`) that no deposited script produces. R does
not inherit those columns: R20 **recomputes** effort and platypus records from
`data/effort_cellyear.csv` and `data/records_with_cells_allyears.csv` through
the cell grid. They agree with the Python file exactly, in all 36 catchments and
all four columns (rows in `COMPARISON_C.csv`). Only `mask_class` remains a
curated lookup — it is a substantive hydrological judgement, not a computation —
and it is deposited explicitly as `data/catchment_mask_class.csv` rather than
smuggled in inside a results table.

### 2.3 Continuity correction (R21)
Section S8 quotes three 2×2 chi-square statistics. **The convention adopted in R
is Yates' continuity correction on every one of them**, for three reasons: it
leaves the two already-published coverage statistics at 288.3 and 316.8, so
fixing the inconsistency moves one number rather than three; it is the default
of both `scipy.stats.chi2_contingency` and R's `stats::chisq.test` for 2×2
tables, so the deposit agrees with what a reader gets from either language's
default; and it is conservative, which is the honest direction for a test whose
point is that no difference is detectable.

Both conventions are computed, printed and written for every test, in
`outputs/S8_stats_chisq_conventions.csv`, so the effect of the choice is visible
and checkable:

| test | Yates | uncorrected | printed value moves? |
|---|---|---|---|
| cell coverage, 2006 | **288.3** (p 1.14e-64) | 291.0 (p 3.01e-65) | yes, at 1 dp |
| cell coverage, pooled | **316.8** (p 7.29e-71) | 319.5 (p 1.83e-71) | yes, at 1 dp |
| record share | **0.28** (p 0.60) | 0.31 (p 0.58) | yes, at 2 dp |

**On the reported defect.** Checking the deposited Python, both families in
`coverage_2006_S8_stats_R2.py` in fact pass `correction=True`, so its *output
files* are already internally consistent and match R exactly. The inconsistency
was in the earlier, undeposited derivation of the record-share test and in the
Python docstrings, which claim the correction for one family only. R makes the
treatment explicit rather than implicit; no manuscript number changes.

---

## 3. Comparison table

`outputs/COMPARISON_C.csv` — 101 rows, columns `quantity`,
`manuscript_location`, `python_value`, `r_value`, `difference`, `verdict`,
`note`. **99 PASS, 0 DIFFERS, 2 NOTE.** Every headline target is hit:

| quantity | target | R | verdict |
|---|---|---|---|
| 2006 survey records | 2,623 | 2,623 | PASS |
| in a NSW catchment polygon | 2,614 | 2,614 | PASS |
| in the 957-cell frame | 2,561 | 2,561 | PASS |
| eastern cell coverage | 84.1 % (195/232) | 84.1 % (195/232) | PASS |
| inland, in-range incl. marginal | 23.2 % (159/685) | 23.2 % (159/685) | PASS |
| inland, core only | 26.6 % | 26.6 % | PASS |
| inland, all-NSW | 21.9 % | 21.9 % | PASS |
| east:inland ratio | 3.62 | 3.62 | PASS |
| Castlereagh | 3.3 % | 3.3 % | PASS |
| Condamine/Culgoa | nil | 0 | PASS |
| northern Murray-Darling | 23.2 % (74/319) | 23.2 % (74/319) | PASS |
| deep west < 146° E | 8, all core | 8, all core | PASS |
| cell-coverage χ², 2006 | 288.3 | 288.3 | PASS |
| cell-coverage χ², pooled | 316.8 | 316.8 | PASS |
| record share | 73.0 vs 72.5 % | 73.0 vs 72.5 % | PASS |
| record-share χ², p | 0.28, 0.60 | 0.28, 0.60 | PASS |

Table S8.2 is compared column by column across all 36 catchments (maximum
absolute difference 0 in every numeric column, 0 catchments differing in every
character column). The group summary is compared across all six group ×
mask-version rows (maximum absolute difference 0 in all nine columns). The deep
west is compared across all 16 selection × threshold × frame-stage cells **and**
record by record — the eight records match on longitude, latitude and cell_id.

**The 2 NOTE rows and their causes.** Neither is a numerical difference.
1. *Table S8.2 effort and platypus columns.* Python reads them from a CSV; R
   recomputes them from raw inputs. The values agree exactly (see §2.2); the row
   records the change of method, because it changes what the deposit depends on.
2. *Record-share chi-square, uncorrected.* R reports 0.31 (p 0.58) alongside the
   quoted 0.28; the Python reports only the corrected value. The row records the
   addition, not a disagreement.

**There is no third cause to investigate: nothing differs.**

---

## 4. Figure 3

`figures/Figure3_R.png` (300 dpi), `figures/Figure3_R.pdf` (vector),
`figures/Figure3_R_grey.png` (greyscale proof). Numbers the figure carries are
written to `outputs/F3_figure_values.csv`.

Design requirements, all met: panels labelled **(a)** and **(b)**; "Lunney et
al. (2026)" named in full in panel (b) and in the overall title; the range mask
shown with all three classes distinguished (grey "no record", hatched "marginal
range, episodic dispersal", white "masked, outside plausible range");
logarithmic colour scales on **their own ranges** (209–63,679 for effort,
1–361 for survey records) with **their own colour maps** (YlOrRd, PuBu); "New
South Wales" spelled out; en dash in "2004–2024"; 300 dpi PNG and vector PDF.

Hatching: ggplot2 3.4.4 has no pattern fill, and `ggpattern` is not worth a
dependency for one hatch. The hatch is drawn as real diagonal line segments
clipped to the marginal catchments — which is what a matplotlib hatch is — and
the matching legend key is a small custom `grid` grob. To keep one fill scale
free for the colourbar, the class legend is built on the `colour` aesthetic with
that custom key.

### Inspection notes (I looked at each render and iterated)
* **Pass 1.** Three faults. (i) The hatch was invisible: the diagonal-line family
  was parametrised as `y = c` instead of `y = x + b`, so every line missed the
  map by ~90°. (ii) The en dash in the panel (a) title rendered as "…" on the
  default PNG device. (iii) Roughly 0.7 in of dead white space above the title
  and below the panels, because the fixed map aspect left the panels floating in
  an over-tall canvas.
* **Fix.** Reparametrised the hatch family; switched the PNG device to `ragg`
  (with a fallback to the default device if `ragg` is absent, and a message
  saying to check the dash); trimmed the canvas from 6.6 in to 4.85 in high.
* **Pass 2.** Hatch present on all four marginal catchments in both panels and
  in both legend keys. En dash and degree signs correct. No overlapping or
  clipped label anywhere; both legends complete in both panels; panel labels
  clearly visible. Axis labels reworded to "Longitude"/"Latitude" with °E/°S
  tick labels (the Python used bare numbers).
* **Legend placement differs from the Python deliberately.** The Python put the
  class legend inside the panel at lower left; here both guides sit to the right
  of each panel. Inside placement in ggplot2 3.4.4 cannot position two guides
  independently, and the outside placement is what guarantees "no overlapping or
  clipped labels". The maps are correspondingly a little narrower.
* **Greyscale proof inspected.** Legible: both colour ramps read as monotone
  light-to-dark, the hatch survives, and the white masked far west stays
  distinct. **One residual ambiguity, inherited from the design:** the grey
  "no record" swatch (#bdbdbd) reads as a mid-scale value in mono. It is
  unambiguous for the marginal catchments because they are also hatched; the
  only unhatched grey catchment is Moonie in panel (a), a single 25 km cell that
  is invisible at this scale either way. If the journal prints mono and this
  matters, the fix is to hatch or cross-hatch the "no record" fill as well.
* **The PDF is vector.** The only raster objects in it are the two 3 × 305 pixel
  colourbar ramps, which is how ggplot2 draws a colourbar; every polygon,
  hatch line, tick and glyph is a path.

---

## 5. Verification

1. **Run 1** — cleaned all block-C outputs, figures and the GeoJSON, ran
   `code/run_C_spatial_coverage.R` end to end. Exit 0, 2 min 6 s.
2. **Run 2, fresh session** — cleaned again, ran under `env -i` with a scrubbed
   environment (`HOME`, `PATH`, `LANG`, `TZ` only) in a new shell and a new R
   process. **All 19 artefacts byte-identical to run 1**, including
   `data/nsw_catchments_simplified.geojson`, `figures/Figure3_R.png` and
   `figures/Figure3_R_grey.png`.
3. **Self-containment** — moved the source shapefile off the machine entirely,
   cleaned the outputs but kept the deposited GeoJSON, ran again in a fresh
   session. R19 reported that the shapefile is absent, said the deposited
   GeoJSON is what the rest of the pipeline reads, and stopped without error;
   R20–R24 ran and reproduced all 15 non-geometry artefacts byte-identically,
   with `COMPARISON_C` again 99 PASS / 0 DIFFERS. **The pipeline runs from the
   deposited GeoJSON alone.**
4. **Portability** — no absolute path, no `setwd()`, no `rm(list = ls())`, no
   `/sessions/...` path in any script; every path built with `file.path()` from
   the package root, overridable with `REPLY_ROOT`; all source files pure ASCII.
   Checked by grep across all seven scripts.

**Packages.** The reproduction path (R20–R24) needs only `sf`, `ggplot2`,
`patchwork` and base R, plus `png` and `ragg` for the greyscale proof and text
shaping — both already present in the stack and both guarded by
`requireNamespace()` with a graceful fallback. **One package was added:
`rmapshaper`**, justified because topology-preserving simplification is the
whole point of task 1 and `sf::st_simplify` cannot do it; it is used only by
R19, the one-off provenance step, so a reader reproducing the results never
needs it. `RColorBrewer` supplies YlOrRd and PuBu through `scales`, which
`ggplot2` already depends on.

---

## 6. Files

**Deposited inputs added by this block**
* `data/nsw_catchments_simplified.geojson` — 43 catchments, GDA94, 1.45 MB
* `data/catchment_mask_class.csv` — the curated per-catchment range-mask class
* `data/ms_cell_state_catchment.csv` — cell → state/catchment map (staged; the
  Python needed it too)

**Outputs**
`T_S8_1_region_summary_2006.csv`, `T_S8_2_catchment_classes_2006.csv`,
`S8_catchment_classes_pooled_superseded.csv`, `S8_northern_mdb_2006.csv`,
`S8_catchment_group_2006.csv`, `S8_coverage_2006_headline.csv`,
`S8_stats.csv`, `S8_stats_chisq_conventions.csv`,
`S8_deepwest_146E.csv`, `S8_deepwest_records.csv`,
`S8_geometry_simplification_test.csv`, `S8_geometry_proof.csv`,
`S8_geometry_provenance.csv`, `S8_geometry_record_counts_by_tolerance.csv`,
`F3_figure_values.csv`, `COMPARISON_C.csv`.

**Figures**
`Figure3_R.png`, `Figure3_R.pdf`, `Figure3_R_grey.png`.

**Reference material (not deposit inputs)**
`ref/source_shapefile/` holds the original shapefile and its two metadata files,
kept for provenance and for anyone who wants to re-run R19. It can be deleted
from the deposit without affecting anything, as test 3 above proves.

---

## 7. Outstanding

1. **Licence version.** The publisher's catalogue lists "Creative Commons
   Attribution" without a version in the record as fetched. Confirm CC BY 3.0 AU
   vs CC BY 4.0 on the portal before public deposit. Everything else about the
   attribution is settled and recorded.
2. **Greyscale "no record" swatch.** Mid-grey reads as a mid-scale value in mono
   (§4). Inherited from the submitted figure; cosmetic; fix only if the journal
   prints mono and the author wants it fixed.
3. **`06_coverage_SUPERSEDED.R`.** Now fully superseded by R20–R21. The author
   should decide whether to keep it in the deposit as an audit trail (flagged as
   it already is) or drop it.
4. **`mask_class` provenance.** The per-catchment range-mask class is a curated
   hydrological judgement with no generating script anywhere in the deposit —
   it is documented in `analysis/RANGEMASK_RESULTS.md` but not derivable from
   it (Peacock Creek is listed there as an excluded TAG yet carries
   `mask_class = marginal` in the table). R now deposits it explicitly as
   `data/catchment_mask_class.csv` so the dependency is visible rather than
   hidden inside a results table, but **the discrepancy between the prose rule
   and the table is real and predates this port**; the author should reconcile
   the two before deposit. It changes no reported number: Peacock Creek has zero
   2006-survey records under either class.
5. **Effort windows.** `MOONIE(NOT_NOTIFIED)` has zero recorded effort in all
   three windows, so it is drawn grey in panel (a). This is correct given the
   data and matches the Python; noted only because a reader may ask.
