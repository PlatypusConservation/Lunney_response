# Reply to Lunney *et al.* (2026) — R reproduction package

**Bino & Hawke, *Australian Zoologist*, https://doi.org/10.1071/AZ26036 (manuscript AZ26036).**
Everything the Reply and its Supplementary report — every table, every reported
number and every figure — is produced by the scripts in `code/` from the data in
`data/`, by one command.

**R is the canonical implementation.** This package is the reproduction route
for the paper, not a supplement to a Python one. Where an R value differs from
the value previously reported from the Python implementation, the R value is the
one the manuscript carries; every such quantity is listed in
`outputs/VERIFICATION.md`, section 2. The national regressions of Section S5 and
the mixed model are in section 3: their earlier Python values rest on a different
panel and, for the mixed model, a different estimator, so they are shown for
reference, and each printed number is checked against the R value instead.

**Correction, 25 December 2026.** The national colonisation–extinction fits (R08,
R10, R11) and the 116-cell South East Coast (Victoria) fit (R11) include two
survey datasets that Supplementary Section S1 says were excluded. The top-level
`README.md` of this repository gives the correction, and `R29` shows the effect.
R29 was run on its own on 25 December 2026, under R 4.5.1 and `unmarked` 1.5.2.
`outputs/VERIFICATION.md`, `outputs/RUN_TIMINGS.csv` and `outputs/sessionInfo.txt`
still describe the run behind the published article.

---

## 1. Quick start on Windows

**Prerequisites**

| | |
|---|---|
| R | 4.3.3, the version `renv.lock` pins. The files in `outputs/` are from a run under 4.5.1, and every reported number is the same under both (see §7) |
| RStudio | any recent version — optional, but the easiest way to run this |
| Rtools | **not** needed if `renv::restore()` installs binaries, which it will on Windows for every package here |

**Steps**

1. Unzip the package somewhere without spaces in the path if you can
   (`C:\Users\<you>\Reply_R_pipeline` is fine either way).
2. Open `Reply_R_pipeline` in RStudio by double-clicking any file in it, then
   **Session → Set Working Directory → To Source File Location**, or simply
   `setwd("C:/Users/<you>/Reply_R_pipeline")` in the console. The working
   directory must be the package root — the folder that contains `code/`,
   `data/`, `outputs/` and `figures/`.
3. Install the packages. Two routes.

   **The simple route, recommended, and the one that has been tested on
   Windows under R 4.5.1:**

   ```r
   source("setup.R")
   ```

   It installs current CRAN versions of the six packages the pipeline loads
   (`sf`, `unmarked`, `ggplot2`, `patchwork`, `sandwich`, `lmtest`) and reports
   the versions it ended up with.

   **The archival route**, using the pinned versions in `renv.lock`:

   ```r
   renv::restore()   # activates the project and RESTARTS R -- nothing installed yet
   renv::restore()   # call it again in the new session; this one installs
   ```

   The double call is not a typo. Activating the project restarts R, which
   cancels whatever call triggered it. Note also that `renv.lock` records the
   versions the deposited results were produced under, R 4.3.3 on Linux. On a
   newer R, and on Windows in particular, CRAN serves binaries only for the
   current R version, so some of those older versions may need compiling from
   source, which needs Rtools. If that happens, use `setup.R` instead. Every
   reported number has been checked under both routes and none moves.

   To pin your own environment once it works, run `renv::snapshot()`; that
   records the versions that actually reproduced the results on your machine.

4. Run everything:

   ```r
   source("reproduce.R")
   ```

   or, from a terminal, with the package root as the working directory:

   ```
   Rscript reproduce.R
   ```

**Do not run this from a synced folder.** The scripts write continuously to
`outputs/` and `figures/`, and OneDrive, Dropbox or iCloud holding a file open
produces `Permission denied`. Copy the package to a local path first.

That is the whole procedure. No script calls `setwd()`, none contains an
absolute path or a hard-coded path separator, and every path is built with
`file.path()`, so the package runs unchanged on Windows, macOS and Linux.

**A smoke test first, if you want one.** `Sys.setenv(REPLY_QUICK = "1")` before
sourcing drops the bootstrap from 2,000 replicates per scope to 20 and brings
the whole run down to about five minutes. It proves the package works; it does
**not** reproduce the deposited bootstrap intervals.

---

## 2. Run time

Measured in the container the deposited results were produced in
(Linux, R 4.3.3, two physical cores). `outputs/RUN_TIMINGS.csv` records the
per-script timing of whatever run produced the outputs you are looking at.

| Part | Time |
|---|---|
| Everything except the bootstrap (25 scripts) | **about 4 minutes** |
| The bootstrap (`R11_bootstrap.R`), 2,000 replicates × 4 scopes | **about 1 hour 20 minutes** |
| **Total** | **about 1 hour 25 minutes** |
| The correction (`R29_national_focal_excluded.R`), added 25 December 2026 | about 8 minutes on 12 cores |

**On Windows, allow roughly twice as long for the bootstrap.** The bootstrap
uses `parallel::mclapply`, which forks; Windows has no `fork()`, so R falls back
to running the replicates serially. Apart from `R29`, which starts
its own worker processes on every platform, nothing else is parallel, so
the fast part takes the same time on Windows as on Linux. If the wait is
inconvenient, `Sys.setenv(REPLY_CORES = "1")` changes nothing on Windows (it is
already serial) but you can leave the machine to it: the bootstrap writes
nothing until it finishes, so it is safe to walk away.

---

## 3. What each script produces

Run order is the file-name order, with one exception: `R26` to `R29` were added
later and run where `reproduce.R` places them — `R29` straight after `R11`, `R28`
before `R12`, and `R26` and `R27` straight after `R12`. `R07` and `R15` are libraries: they
define shared functions and are `source()`d by the scripts that need them, never
run on their own.

| # | Script | Manuscript object it supports | Principal outputs |
|---|---|---|---|
| 01 | `R01_feasibility_band.R` | Supplementary S3; Tables S3.1 and S3.2; the Figure 1 annotations | `S3_feasibility_band.csv`, `S3_1_feasibility_sweep.csv`, `S3_2_band_by_effort_ratio.csv`, `S3_headline_values.csv` |
| 02 | `R02_window_identifiability_sweep.R` | Figure 1 (the sweep the figure plots) | `Fig1_window_identifiability_sweep.csv`, `Fig1_headline_values.csv` |
| 03 | `R03_20km_replication.R` | Supplementary S4; Tables S4.1 and S4.3 | `S4_1_nsw_20km_replication.csv`, `S4_3_20km_window_duration.csv`, `S4_nsw_record_totals.csv` |
| 04 | `R04_grid_origin_sweep.R` | Supplementary S4; Table S4.2; the direction-invariance claim | `S4_2_grid_origin_sweep.csv`, `S4_2_grid_origin_direction_summary.csv`, `S4_2_attenuation_by_resolution.csv`, `S4_2_origin_deviation.csv` |
| 05 | `R05_binomial_symmetry.R` | Supplementary Figure SFig2 (the series) | `SFig2_binomial_symmetry_series.csv`, `SFig2_headline_values.csv` |
| 06 | `R06_comparison_A.R` | the reproducibility statement | `COMPARISON_A.csv` |
| — | `R07_colext_helpers.R` | *library:* panel construction, multi-start `colext` fitting, trajectories, Monte Carlo intervals | — |
| 08 | `R08_colext_national.R` | Supplementary S9; the national colonisation–extinction contrast | `S9_national_colext_aic.csv`, `S9_national_colext_trajectory.csv`, `S9_national_colext_convergence.csv` |
| 09 | `R09_colext_nsw.R` | Supplementary S9; the New South Wales fit | `S9_nsw_colext_summary.csv`, `S9_nsw_colext_trajectory.csv`, `S9_nsw_mc_interval_precision.csv` |
| 10 | `R10_frame_sensitivity.R` | Supplementary Tables S9.1 and S9.2 | `T_S9_1_S9_2_frame_sensitivity.csv`, `S9_frame_sensitivity_convergence.csv` |
| 11 | `R11_bootstrap.R` **(slow)** | Supplementary Tables S9.3 and S9.4 | `T_S9_3_S9_4_bootstrap_cis.csv`, `S9_bootstrap_replicates.csv`, `S9_bootstrap_stability.csv`, `S9_bootstrap_deep.csv` |
| 12 | `R12_identifiability.R` | Supplementary S5; the Figure 2 regressions | `S5_identifiability_nsw_coefficients.csv`, `S5_identifiability_nsw_annual_series.csv`, `S5_identifiability_nsw_panel_dimensions.csv` |
| 13 | `R13_figure2.R` | **Figure 2** | `figures/Figure2_identifiability_nsw.{png,pdf}`, `_grey.png`, `F2_panel_a_estimates.csv` |
| 14 | `R14_comparison_B.R` | the reproducibility statement | `COMPARISON_B.csv` |
| — | `R15_coverage_common.R` | *library:* the dividing-longitude rule, the Murray-Darling set, the loaders, the point-in-polygon assigner | — |
| 16 | `R16_build_catchments_geojson.R` | provenance of `data/nsw_catchments_simplified.geojson` — **optional, see §6** | `S8_geometry_proof.csv`, `S8_geometry_simplification_test.csv`, `S8_geometry_provenance.csv`, `S8_geometry_record_counts_by_tolerance.csv` |
| 17 | `R17_coverage_2006.R` | Supplementary S8; Tables S8.1 and S8.2 | `T_S8_1_region_summary_2006.csv`, `T_S8_2_catchment_classes_2006.csv`, `S8_coverage_2006_headline.csv`, `S8_northern_mdb_2006.csv`, `S8_catchment_group_2006.csv` |
| 18 | `R18_S8_stats.R` | Supplementary S8; the chi-square tests and region ratios | `S8_stats.csv`, `S8_stats_chisq_conventions.csv` |
| 19 | `R19_deepwest.R` | Supplementary S8; the deep inland west (< 146° E) | `S8_deepwest_146E.csv`, `S8_deepwest_records.csv` |
| 20 | `R20_figure3.R` | **Figure 3** | `figures/Figure3_R.{png,pdf}`, `_grey.png`, `F3_figure_values.csv` |
| 21 | `R21_comparison_C.R` | the reproducibility statement | `COMPARISON_C.csv` |
| 22 | `R22_figure1.R` | **Figure 1** | `figures/Figure1_R.{png,pdf}`, `_grey.png`, `Fig1_annotation_values.csv` |
| 23 | `R23_sfig2.R` | **Supplementary Figure SFig2** | `figures/SFig2_R.{png,pdf}`, `_grey.png`, `SFig2_summary.csv` |
| 24 | `R24_sfig1.R` | **Supplementary Figure SFig1** | `figures/SFig1_R.{png,pdf}`, `_grey.png`, `SFig1_effort_occupancy_timecourse.csv`, `SFig1_state_assignment_check.csv` |
| 25 | `R25_verification.R` | `outputs/VERIFICATION.md` — the number-by-number audit table | `VERIFICATION.md`, `VERIFICATION.csv` |
| 26 | `R26_identifiability_national.R` | Supplementary S5; Tables S5.1–S5.3, the full national panel, the collinearity statistics and the cross-scale coupling. `CMP_S5_national.csv` checks every number Section S5 prints from it against the R value | `S5_national_coefficients.csv`, `S5_national_panel_dimensions.csv`, `S5_national_full_panel.csv`, `CMP_S5_national.csv` |
| 27 | `R27_mixed_logistic.R` | Supplementary S5; the cell random-intercept models — **optional, needs `lme4`**. `CMP_S5_mixed.csv` checks the numbers the mixed-model sentence prints | `S5_mixed_logistic.csv`, `CMP_S5_mixed.csv` |
| 28 | `R28_identifiability_panel.R` | Supplementary S5 and Figure 2: the cell-year panel that R12, R26 and R27 fit on, and the drainage division of each cell as Section S5 uses it | `S5_identifiability_panel.csv`, `S5_identifiability_panel_changes.csv`, `S5_cell_divisions.csv` |
| 29 | `R29_national_focal_excluded.R` **(slow)** | the correction of 25 December 2026 to Supplementary S1, S2 and S9: the national fit and the South East Coast (Victoria) fit, with the two community wildlife survey datasets included and excluded | `S9_national_focal_excluded.csv`, `S9_national_2004_detections_by_state.csv`, `S9_secvic_focal_decomposition.csv`, `S1_focal_record_dates.csv` |

Every script prints the numbers it produces to the console in a labelled form
**and** writes them to a CSV. No reported number lives only in a console log.
`reproduce.R` keeps one console log per script in `outputs/logs/`.

---

## 4. Deterministic and Monte Carlo results

**Deterministic — byte-reproducible on the same machine, and reproducible to the
last digit on any machine.** Scripts R01–R06, R08–R10, R12, R14, R16–R22, R24,
R25, R27, R28. None of them draws a random number. Re-running them overwrites their
outputs with byte-identical files.

**Monte Carlo.** Four steps use random numbers. All four set their seed
explicitly, so all four are exactly reproducible **in R**; none can be
bit-identical to the earlier Python, because R's Mersenne–Twister and NumPy's
PCG64 are unrelated generators and no seed makes them agree.

| Where | What | Seed | Reproducible? |
|---|---|---|---|
| `R07_colext_helpers.R` | jitters for the multi-start optimiser | `set.seed(2024)` | yes; and every fit reached the same optimum from all five starts, so the result does not depend on the jitter at all |
| `R07_colext_helpers.R`, used by R09, R11 and R29 | parametric Monte Carlo interval on the percentage change: 4,000 draws from the asymptotic multivariate normal of the maximum likelihood estimate | `set.seed(42)` | yes |
| `R11_bootstrap.R` | block bootstrap over whole cells, 2,000 replicates per scope | replicate *r* uses `set.seed(10000 + r)` | yes — and because the seed is per replicate, the draw does not depend on the order in which replicates are evaluated or on whether they run in parallel, and a longer run is a strict superset of a shorter one |
| `R29_national_focal_excluded.R` | block bootstrap of the national fit without the two survey datasets, 2,000 replicates | replicate *r* uses `set.seed(10000 + r)` | yes, on any number of cores |

`figures/*.pdf` are the one class of file that is not byte-identical between
runs: `cairo_pdf` embeds a creation timestamp. Their content is identical; the
PNGs are byte-identical.

---

## 5. Data

Everything the pipeline reads is in `data/`. Nothing is fetched from the
network, and no script reads anything outside the package.

| File | Rows | What it is |
|---|---|---|
| `records_with_cells_allyears.csv` | 22,958 | Cleaned platypus occurrence records, all years, joined to the 25 km modelling grid (`cell_id`). Derived from the Atlas of Living Australia download used throughout the project. |
| `records_cleaned_allyears.csv` | 22,958 | The same records before the grid join (used by R03, which rebuilds a 20 km tiling from the coordinates). |
| `effort_cellyear.csv` | 20,452 | Target-group recording effort: records of the aquatic target group per cell per year. |
| `nsw_cells.csv` | 957 | The 957 New South Wales (including ACT) cells of the modelling grid. |
| `national_cell_divisions.csv` | 3,018 | `cell_id`, centroid longitude and latitude, and the gazetted drainage division of every cell of the 25 km grid. 416 cells, whose centre falls outside every division polygon (most of them offshore), carry `Unassigned`. Section S5 places each of them in the division of the nearest cell that has one (R28, `outputs/S5_cell_divisions.csv`); the other sections use the file as it is. |
| `cell_state.csv` | 3,018 | `cell_id` → state (ACT merged into New South Wales). **New in this deposit — see §8.** |
| `ms_cell_state_catchment.csv` | 3,018 | `cell_id` → division, state and catchment. Required by R12 for the catchment clustering of the Figure 2 regressions. |
| `identifiability_panel.csv` | 11,655 | The cell-year panel as first built (in Python), which took each record's year from the column `year`. That column is blank on 3,812 records, so ten real cell-years were coded unoccupied. **No model is fitted on this file.** `R28` rebuilds the panel from the records on the analysis year `yr`, checks that a build on `year` reproduces this file exactly, and lists the ten cell-years that differ in `outputs/S5_identifiability_panel_changes.csv`. `R24` reads its state labels as a check. |
| `range_mask_cells.csv` | 957 | Per-cell range-mask class (core, marginal, masked). |
| `catchment_mask_class.csv` | 36 | Per-catchment range-mask class. A curated hydrological judgement, not a computation; deposited explicitly rather than carried inside a results table. |
| `nsw_catchments_simplified.geojson` | 43 features | New South Wales catchment boundaries, dissolved by `TAG` and simplified for deposit. GDA94 / EPSG:4283. See §6. |
| `states.geojson` | 9 features | Australian state and territory outlines (ABS). |
| `effort_aquaticcore_cellyear.csv`, `effort_listlength_cellyear.csv`, `nsw_cell_basins.csv` | 16,599 / 20,338 / 957 | **Not read by any script in this pipeline.** They are alternative effort measures and a basin lookup from earlier exploratory work, kept in the deposit because they are cheap and a reader may want them. Deleting them changes nothing. |

`ref/` holds the deposited **Python** outputs and console logs that the three
comparison scripts (R06, R14, R21) check the R values against, plus the source
catchment shapefile in `ref/source_shapefile/`. `ref/` is not an input to any
analysis — it exists so that the R-versus-Python comparison in
`outputs/VERIFICATION.md` can be recomputed rather than taken on trust. Deleting
`ref/` would leave R01–R05, R08–R13 and R16–R25 working and would break only the
three comparison scripts.

`docs/` holds the porting reports (`REPORT_A`, `REPORT_B`, `REPORT_C`) and
the brief the port was written to. They are documentation, not inputs.

The code of the independent Python implementation that wrote the outputs in
`ref/` is deposited alongside this package, in `python_crosscheck/` at the top
of the repository. It is the record of the cross-check, not a second
reproduction route: it reads raw Atlas of Living Australia downloads that are
not redistributed and carries paths from the environment it ran in. Its README
says what it covers.

### Catchment boundaries — licence and attribution

`data/nsw_catchments_simplified.geojson` is derived from **Catchment Boundaries
of New South Wales**, digitised at 1:100,000 from the *Atlas of New South Wales*
by the Soil Conservation Service of New South Wales. Publisher: the **NSW
Department of Climate Change, Energy, the Environment and Water** (successor to
the Office of Environment and Heritage, the custodian named in the metadata that
ships with the files). Catalogue record:
<https://data.nsw.gov.au/data/dataset/catchment-boundaries-of-new-south-wales7d60c>.

**Licence: Creative Commons Attribution.** The publisher's catalogue record
names the licence as "Creative Commons Attribution" **without a version number**,
and the ISO 19115 metadata that travels with the files asserts the restriction
code `license` but leaves every access-, use- and other-constraint field empty.
The version is therefore **unconfirmed**: it is not stated whether this is CC BY
3.0 AU or CC BY 4.0. This is stated here rather than guessed.

Attribution is required and is carried three ways: on every feature of the
GeoJSON (`source_dataset`, `source_custodian`, `source_scale`,
`source_licence`), in `outputs/S8_geometry_provenance.csv`, and in the header of
`code/R16_build_catchments_geojson.R`. The statement to reproduce in a data
availability section or figure caption:

> Catchment boundaries derived from *Catchment Boundaries of New South Wales*,
> NSW Department of Climate Change, Energy, the Environment and Water (formerly
> Office of Environment and Heritage), licensed Creative Commons Attribution;
> dissolved by catchment TAG and simplified for deposit.

---

## 6. The one optional step

`R16_build_catchments_geojson.R` rebuilds `data/nsw_catchments_simplified.geojson`
from the source shapefile in `ref/source_shapefile/`. It is the only script that
writes into `data/`, it takes about two minutes, and it is the only script that
needs the extra package **`rmapshaper`** (which in turn needs `V8`). It is
therefore **skipped by default**. To run it:

```r
Sys.setenv(REPLY_BUILD_GEOMETRY = "1")
source("reproduce.R")
```

It has been run, and it reproduces the deposited GeoJSON **byte for byte under
sf 1.0-15**, the pinned version. Under sf 1.1-2 and later the rebuilt file differs
by a few bytes; a rebuild on 2 September 2026 under sf 1.1-2 came out 35 bytes
larger. **No record moved between catchments, the CRS was preserved and every
catchment count was unchanged** (`outputs/S8_geometry_proof.csv`). The byte count
was never the guarantee. The guarantee is that R16 stops with an error if a
rebuild would move even one of the 22,958 records between catchments, so the
correctness of the deposited file cannot silently lapse. Nothing else in the pipeline loads `rmapshaper`; a reader reproducing the
results never needs it.

---

## 7. The environment (renv)

### Two environments, both verified

`renv.lock` records the pinned environment, **R 4.3.3 on Linux**. On 29 September
2026 the whole pipeline was run in exactly that environment, and every reported
number was produced there.

The same day every reported number was reproduced under **R 4.5.1 on Windows 11**
with current CRAN versions of the packages — including ggplot2 4.0.3 against the
pinned 3.4.4 and sf 1.1-2 against the pinned 1.0-15. All 458 rows then in
`outputs/VERIFICATION.csv` came back with the same verdict, and every R value agreed
to at least six significant figures. The files in `outputs/` are from that Windows
run, and `outputs/sessionInfo.txt` records it. On Windows, R16 was skipped, as §6
advises for any sf other than 1.0-15; under the pinned environment it rebuilt the
GeoJSON byte for byte. lme4 was 1.1-37 in both; `renv.lock` pins it since 30 September.

On 30 September the Section S5 division rule changed (R28; see the data table in
§5) and block E was added to `outputs/VERIFICATION.md` (R25, R26, R27). R28, R12,
R26, R27, R14 and R25 were then re-run in both environments; R12 and R14 gave
byte-identical outputs, and every block E row matched the printed text in both.

**The results do not depend on the pinned versions**, with one exception: the
standard errors of the mixed logistic need lme4 1.1-37 (see the table below). That
is a stronger statement than a lockfile alone can make, and it is why the two
records are both kept.

Two consequences for a reader:

- On R 4.3.x, `renv::restore()` is the exact route and it works.
- On R 4.5 or later, restoring the pinned versions needs source builds and
  Rtools, with sf 1.0-15 and ragg the likely failure points. Installing current
  CRAN versions of the nine packages listed below is the practical route, and it
  has been verified to give the same numbers. Figures rendered under ggplot2 4.0.3
  differ from the deposited PNGs in text metrics only; no plotted value moves.

### What the lockfile records

The package is pinned with [renv](https://rstudio.github.io/renv/). `renv.lock`
records **81 packages** and the R version they were used under:

```
R 4.3.3 (2024-02-29) "Angel Food Cake"
```

The packages the pipeline itself loads, at the pinned versions:

| Package | Version | Used by |
|---|---|---|
| `sf` | 1.0-15 | R03, R04, R15–R21, R24 |
| `ggplot2` | 3.4.4 | R13, R20 |
| `patchwork` | 1.2.0 | R13, R20 |
| `unmarked` | 1.5.2 | R07–R11, R29 |
| `sandwich` | 3.1-0 | R12 |
| `lmtest` | 0.9-40 | R12 |
| `ragg` | 1.2.7 | R13, R20 (text shaping in the PNG device; guarded, with a fallback) |
| `png` | 0.1-8 | R13, R20 (greyscale proofs; guarded) |
| `rmapshaper` | 0.6.1 | R16 only — the optional provenance step |
| `lme4` | 1.1-37 | R27 only — the optional mixed-model refit; nothing else uses it. Pinned on 30 September 2026 with the three dependencies the lockfile lacked (minqa 1.2.8, nloptr 2.2.1, boot 1.3-30), so `renv::restore()` installs it. The version matters: lme4 2.0 gives the same estimates with standard errors 1 to 2 per cent smaller, which can move the fourth decimal place (0.0039 against 0.0040), and block E of `VERIFICATION.md` then reports MISMATCH. Outside renv, install it with `remotes::install_version("lme4", "1.1-37")`. On Linux, prefer a binary (for example from Posit Package Manager): a source build of 1.1-37 in the test container failed at random while fitting. |

Everything else in the lockfile is a recursive dependency of those ten.
`parallel`, `grid`, `stats`, `utils` and `grDevices` ship with R.

**Note that ggplot2 is pinned at 3.4.4, not 3.5 or later.** The figure code
avoids functions added in 3.5; restoring the lockfile keeps you on the version
the figures were drawn with.

### What to expect on your first `renv::restore()` on Windows

R package **binaries differ by platform**. The lockfile records package names,
versions and sources, not compiled objects, so `renv::restore()` on Windows
fetches the Windows binaries from CRAN rather than reusing anything from the
Linux machine the results were produced on. Concretely:

* The first restore **downloads and installs 77 packages** and will take
  roughly **10 to 30 minutes** on a normal connection. Later restores are
  near-instant, because renv caches packages per user, not per project.
* You will see them installed as **`[bin]`** — CRAN ships Windows binaries for
  every package here, including `sf`, so **you do not need Rtools** and nothing
  is compiled from source.
* `sf` bundles its own GDAL, GEOS and PROJ on Windows. You do not need to
  install any GIS software. (On Linux those are system libraries, which is the
  main way the two platforms differ.)
* If renv reports that a version is no longer on CRAN, it will fall back to the
  CRAN archive and may then need Rtools for that one package. Nothing in this
  lockfile is old enough for that to be likely.
* Numerical results are **not** platform-dependent here beyond the last couple
  of digits of floating-point noise: the optimiser protocol is deterministic and
  every fit reached the same optimum from all five starts.

`outputs/sessionInfo.txt` is rewritten by `reproduce.R` on every run and records
the exact environment the outputs beside it were produced in.

---

## 8. What changed relative to the previous deposit

1. **R is now the canonical implementation.** The previous deposit
   (`Dryad_package_Reply_R2`) was a Python pipeline with a few partial R
   modules. Every analysis is now in R, and where the two languages disagree the
   R value is the one the manuscript carries. The Python outputs are retained in
   `ref/` only as the reference the comparison scripts check against.
   `outputs/VERIFICATION.md` lists every quantity where the R value differs from
   the previously reported Python value, with the cause; none is a specification
   difference or an implementation error.

2. **One command reproduces the paper.** `reproduce.R` runs all 27 analysis
   steps in dependency order in fresh R processes, reports progress, keeps a
   console log per script, and writes `outputs/RUN_TIMINGS.csv`.

3. **The scripts are renumbered in run order.** The four porting agents numbered
   independently, leaving collisions in intent and gaps in the sequence. The
   mapping is in §9, so the reports in `docs/` remain traceable.

4. **`data/cell_state.csv` is new, and closes a reproducibility gap.** SFig1
   needs a cell → state lookup. The original was built by `ms_01_assign.py` from
   a GIS layer, `StateOutline.shp`, that was never deposited — and neither was
   that step's output. SFig1 could therefore only be approximated, by rebuilding
   the state column from the ABS outlines in `states.geojson`; the two
   coastlines differ, 28 of the 3,018 cells were assigned differently, and the
   state panels of SFig1 came out right only to about three significant figures.
   The 3,018-row lookup is now deposited. With it, the state column agrees with
   the state labels the original pipeline wrote into `identifiability_panel.csv`
   on **every** frame cell (0 differing, 0 lost, 0 gained, against 4 lost and 2
   gained before), and the recording-effort panel of SFig1 now matches the
   deposited figure at every point.

5. **The catchment boundaries are deposited, and simplified without moving
   anything.** `data/nsw_catchments_simplified.geojson` replaces a dependency on
   an undeposited shapefile. Not one of the 22,958 records changes catchment
   under the simplification.

6. **`data/catchment_mask_class.csv` is deposited explicitly** rather than being
   read out of a results table that no deposited script produces.

7. **The bootstrap is deposited at 2,000 replicates for all four scopes**, not
   250 for all and 2,000 for two. See `outputs/VERIFICATION.md` §4 and
   `docs/REPORT_B.md` §6.1 for why the count matters for the South East Coast
   (Victoria) 112-cell frame.

8. **`outputs/VERIFICATION.md` is new**: one table mapping every reported number
   to the script that produces it, the file it lands in, the R value, the
   previously reported Python value and the verdict. Block E checks every number
   Section S5 prints from R26 and R27 against the R value. It is regenerated by
   `R25_verification.R` on every run, so it cannot go stale.

---

## 9. Script name mapping, old to new

The four porting agents numbered independently: A used `R01`–`R06`, B `R09`–`R16`,
C `R19`–`R24` plus a shared library and its own entry point, D `R30`–`R32`. The
sequence is now continuous and in dependency order. Use this table when reading
the reports in `docs/`.

| New name | Old name | Agent | Report |
|---|---|---|---|
| `R01_feasibility_band.R` | `R01_feasibility_band.R` | A | `docs/REPORT_A.md` |
| `R02_window_identifiability_sweep.R` | `R02_window_identifiability_sweep.R` | A | `docs/REPORT_A.md` |
| `R03_20km_replication.R` | `R03_20km_replication.R` | A | `docs/REPORT_A.md` |
| `R04_grid_origin_sweep.R` | `R04_grid_origin_sweep.R` | A | `docs/REPORT_A.md` |
| `R05_binomial_symmetry.R` | `R05_binomial_symmetry.R` | A | `docs/REPORT_A.md` |
| `R06_comparison_A.R` | `R06_comparison_A.R` | A | `docs/REPORT_A.md` |
| `R07_colext_helpers.R` | `R09_colext_helpers.R` | B | `docs/REPORT_B.md` |
| `R08_colext_national.R` | `R10_colext_national.R` | B | `docs/REPORT_B.md` |
| `R09_colext_nsw.R` | `R11_colext_nsw.R` | B | `docs/REPORT_B.md` |
| `R10_frame_sensitivity.R` | `R12_frame_sensitivity.R` | B | `docs/REPORT_B.md` |
| `R11_bootstrap.R` | `R13_bootstrap.R` | B | `docs/REPORT_B.md` |
| `R12_identifiability.R` | `R14_identifiability.R` | B | `docs/REPORT_B.md` |
| `R13_figure2.R` | `R15_figure2.R` | B | `docs/REPORT_B.md` |
| `R14_comparison_B.R` | `R16_comparison_B.R` | B | `docs/REPORT_B.md` |
| `R15_coverage_common.R` | `R_coverage_common.R` | C | `docs/REPORT_C.md` |
| `R16_build_catchments_geojson.R` | `R19_build_catchments_geojson.R` | C | `docs/REPORT_C.md` |
| `R17_coverage_2006.R` | `R20_coverage_2006.R` | C | `docs/REPORT_C.md` |
| `R18_S8_stats.R` | `R21_S8_stats.R` | C | `docs/REPORT_C.md` |
| `R19_deepwest.R` | `R22_deepwest.R` | C | `docs/REPORT_C.md` |
| `R20_figure3.R` | `R23_figure3.R` | C | `docs/REPORT_C.md` |
| `R21_comparison_C.R` | `R24_comparison_C.R` | C | `docs/REPORT_C.md` |
| `R22_figure1.R` | `R30_figure1.R` | D | headers of the script itself |
| `R23_sfig2.R` | `R31_sfig2.R` | D | headers of the script itself |
| `R24_sfig1.R` | `R32_sfig1.R` | D | headers of the script itself |
| `R25_verification.R` | *(new)* | E | *(no separate report)* |
| `reproduce.R` | *(new; supersedes `run_C_spatial_coverage.R`)* | E | *(no separate report)* |

Cross-references inside the scripts, and the `script` column of
`COMPARISON_B.csv`, use the **new** names.

---

## 10. Layout

```
Reply_R_pipeline/
├─ reproduce.R          the single entry point — run this
├─ README.md            this file
├─ renv.lock            pinned package versions
├─ .Rprofile, renv/     renv activation (renv/library/ is not deposited)
├─ code/                29 scripts, numbered in run order: 27 steps, 2 shared helpers
├─ data/                every input the pipeline reads
├─ ref/                 the Python outputs the comparison scripts check against,
│                       and the source catchment shapefile
├─ outputs/             every CSV of reported numbers; VERIFICATION.md;
│                       RUN_TIMINGS.csv; sessionInfo.txt; logs/
├─ figures/             Figures 1–3, SFig1 and SFig2: PNG, PDF, greyscale proof
└─ docs/                the porting reports (A–C) and the porting brief
```

British/Australian spelling throughout the code, the comments and the outputs.
