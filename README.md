# Lunney_response

Code and data for:

> Bino G, Hawke T. Effort, coverage, and the limits of detection: bounding the
> distributional change consistent with two questionnaire surveys of the Platypus
> *Ornithorhynchus anatinus* in New South Wales – a Reply to Lunney et al. (2026).
> *Australian Zoologist*. https://doi.org/10.1071/AZ26036

## Correction, 25 December 2026

Section S1 of the Supplementary Material says that two Atlas of Living Australia
datasets, *Dan Lunney's Community Wildlife Survey* and *2019-21 Community Wildlife
Survey*, were excluded from every independent reanalysis. That statement is wrong
for two sets of results, which include both datasets:

- the national colonisation–extinction fit: Table S2.1, Table S9.1, and the
  national rows of Tables S9.3 and S9.4;
- the 116-cell South East Coast (Victoria) fit in Tables S9.3 and S9.4.

The cause is in the code. `R07_colext_helpers.R` drops the two datasets by default
for the New South Wales fits only, and `R11_bootstrap.R` keeps them in the 116-cell fit.

**Effect on the national fit** (cells with records in two or more years, 2004–2024):

| Two survey datasets | Cells | Cells detected in 2004 | Smoothed change, 2004 to 2024 | Marginal change, 2004 to 2024 |
|---|---|---|---|---|
| Included, as published | 628 | 375 | −24.4% [−30.5, −18.4] | −48.7% [−52.8, −44.0] |
| Excluded, as Section S1 states | 555 | 132 | +91.1% [+65.2, +123.2] | +33.4% [+15.9, +54.1] |

Brackets give 95% block-bootstrap intervals from 2,000 replicates. **Neither row
is an estimate of change in platypus occupancy.** Recording effort rose steeply
over these years, and the records cannot separate a trend from it (Section S5).
Please do not cite either value as a trend.

**Statements in the Supplementary Material that this corrects**

- **Section S1** says that 2,614 of the 2,623 records in the larger dataset are
  undated, and that the 2004–2024 filter drops most of them. Those records have a
  blank `year` field, but every one has an event date. By event date,
  1,654 of the 2,623 fall in 2004–2024, 1,649 of them in 2004.
- **Sections S2, S9 and S10** attribute the national decline to a high-effort early
  baseline in Victoria and Tasmania. Of the 375 cells detected in 2004 in the
  published fit, 265 are in New South Wales, 83 in Victoria and 6 in Tasmania. The
  decline depends on the survey records.
- **Section S9** says that every frame rule gives a negative national change. With
  the two datasets excluded, the smoothed change is positive under all four rules.
  The marginal change is positive under three rules and −13.8% under the
  early-window rule.
- **Section S9** says that adding four cells moves the South East Coast (Victoria)
  interval off zero. The survey records do that. With them excluded, the interval on
  the marginal change spans zero on both frames: −21.8% [−35.7, +3.0] on
  112 cells and −20.9% [−35.4, +4.2] on 116 cells. With them included, it
  lies below zero on both: −31.3% [−42.1, −12.2] and
  −34.1% [−44.2, −16.3]. These four intervals are asymptotic. The published
  bootstrap interval on 112 cells, [−36.6, −0.5], has an upper bound close to zero.

**Unaffected:** the main text, which reports no national estimate; the New South
Wales fits; Section S5; and Figures 1 to 3.

`Reply_R_pipeline/code/R29_national_focal_excluded.R` produces every new number
above. Its results are in `Reply_R_pipeline/outputs/`:
`S9_national_focal_excluded.csv`, `S9_national_2004_detections_by_state.csv`,
`S9_secvic_focal_decomposition.csv` and `S1_focal_record_dates.csv`. The outputs
behind the published article are unchanged.

## What is here

| Folder | What it holds |
|---|---|
| `Reply_R_pipeline/` | The R reproduction package. Every table, every reported number and every figure in the Reply and its Supplementary Material is produced by one command, `Rscript reproduce.R`, run from this folder. An renv lockfile pins R and every package version. **Start with `Reply_R_pipeline/README.md`.** |
| `python_crosscheck/` | The code of the independent Python implementation the analyses were first run in, deposited as the record of the R-versus-Python cross-check. Its outputs are in `Reply_R_pipeline/ref/`, and the tables comparing the two implementations are in `Reply_R_pipeline/outputs/`. It does not run from this repository; see `python_crosscheck/README.md`. |

R is the canonical implementation. Where the two implementations differ, the R
value is the one the paper reports, and `Reply_R_pipeline/outputs/VERIFICATION.md`
lists each difference and its cause.

## Versions

- **25 December 2026:** adds the correction above, the script `R29` and its four
  output files. No output behind the published article changed.
- **6 November 2026:** the package that accompanies the published article. It replaced
  `Dryad_package_Reply_R.zip` (29 June 2026), which accompanied the manuscript as
  first submitted. That file remains in this repository's history.

## Data sources and licences

The occurrence and recording-effort data are derived from Atlas of Living
Australia downloads. The New South Wales catchment boundaries are redistributed
under Creative Commons Attribution. Sources, attribution and licence details are
in `Reply_R_pipeline/README.md`, section 5, and in Section S1 of the
Supplementary Material.
