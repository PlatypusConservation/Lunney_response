# Data and code archive for the Reply to Lunney et al. (2026)

This Dryad package accompanies the manuscript *"Effort, coverage and the limits of detection: why two questionnaire snapshots cannot establish stability in the distribution of the platypus (Ornithorhynchus anatinus) in New South Wales — A Reply to Lunney et al. (2026)"* (Bino and Hawke), submitted to *Australian Zoologist*. It contains the data and code to reproduce every quantitative result and Figures 1–2 of the Reply and its Supplementary Material. The analyses are effort- and coverage-diagnostics; no decline or stability is asserted from these data.

## Software

All analyses run in **R** (>= 4.5). Dynamic (multi-season) occupancy models are fitted with the standard package **`unmarked::colext`** (Fiske and Chandler 2011), implementing the MacKenzie et al. (2003) colonisation–extinction model by maximum likelihood. Cluster-robust inference for the identifiability GLMs uses **`sandwich`** and **`lmtest`**. No bespoke likelihood code is used.

Required packages: `unmarked`, `sandwich`, `lmtest` (optional: `lme4` for the supplementary random-intercept check; `sf` only to rebuild the spatial layer from raw downloads). Versions in `code/sessionInfo.txt`.

## Reproducing the analyses

From the package root:

    Rscript code/run_all.R

This sources the modules in order, writing results to `outputs/` and figures to `figures/`. Each module also runs on its own.

## Package contents

    code/
      helpers.R                    matrix construction + colext fit/trajectory helpers
      01_colext_national_nsw.R     national + NSW colext (M0/M2), trajectories, MC change CIs
      02_frame_sensitivity.R       frame-rule sensitivity (>=1/>=2/>=3 yr; early-window-fixed)
      03_bootstrap_subnational.R   block-bootstrap CIs + SEC-Victoria contrast (slow)
      04_identifiability.R         cell-year & annual GLMs, cluster-robust SEs, collinearity
      05_binomial_symmetry.R       binomial detection-occupancy symmetry + Figure 1
      06_coverage.R                coverage statistics + range-mask + chi-square
      07_figure2_identifiability.R Figure 2
      run_all.R                    runs the full pipeline
      sessionInfo.txt              R and package versions
    data/    cleaned, cell-joined inputs (raw ALA is free; see Provenance)
    outputs/ derived results referenced in the Reply and Supplementary
    figures/ Figure1.png, Figure2.png, and supporting figures

## How it works

`helpers.R` builds the detection (y) and log-effort matrices on the chosen frame (national: all records; NSW: focal-excluded, NSW cells; frame = cells detected in >=2 distinct years, 2004–2024) and fits `colext(~1,~1,~1,~1)` (M0) and `colext(~1,~1,~1,~logeff)` (M2). Smoothed trajectories use `unmarked::smoothed()`; marginal trajectories use `projected()`. The binomial symmetry (Figure 1) extends Lunney et al.'s Appendix 2 analytically. The coverage map (Reply Figure 3) needs the NSW catchment polygons and is drawn separately with `sf`; the statistics it depicts come from `06_coverage.R`. The upstream spatial build (assigning raw ALA records to the 25 km grid) was run once; the cleaned, cell-joined records distributed here are the pipeline's starting point.

## Provenance and licensing

- ALA occurrence and target-group data: © Atlas of Living Australia contributors, CC-BY 4.0 (Atlas of Living Australia 2026, https://doi.org/10.26197/ala.5f22dada-42a1-4e3d-8174-a5d991f9214f, accessed 3 March 2026); freely re-downloadable, so the raw download is not re-deposited.
- NSW catchment boundaries: NSW DCCEEW, Catchment Boundaries of New South Wales (SEED).
- State/territory outlines: Australian Bureau of Statistics, ASGS.
- Code: © authors, MIT licence.

## Contact

Gilad Bino — g.bino@unsw.edu.au, Centre for Ecosystem Science, UNSW Sydney.
