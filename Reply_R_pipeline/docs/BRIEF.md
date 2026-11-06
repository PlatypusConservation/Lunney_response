# R PORT BRIEF — AZ26036 Reply (Bino & Hawke). Read first; comply exactly.

## Goal
Port the whole analysis pipeline to R so the author can reproduce every reported
number and figure on his own machine. **Decision taken by the author: R becomes
canonical.** Where R and the existing Python differ, the R value is the one the
manuscript will carry — so every difference must be found, quantified and
reported. Do not tune R to match Python. Fit the model correctly in R and report
what it gives.

## Where things are

Container working directory: `/home/claude/Rport/`
  `data/`     staged inputs (read-only originals; copy before modifying)
  `code/`     your R scripts go here
  `outputs/`  your CSV/JSON outputs go here
  `figures/`  your figures go here
  `ref/`      reference copies of Python outputs for comparison

The user's machine (reach it with `mcp__remote-devices__device_bash`; base
`$HOME/mnt/EPC_2026/Lunney rebuttal/`) holds:
  `analysis/*.py`                     the Python implementations you are porting
  `Dryad_package_Reply_R2/code/*.R`   existing partial R modules — read these first,
                                      several analyses are already written in R
  `Dryad_package_Reply_R2/outputs/`   the Python outputs to compare against
  `Revision/_worktext/FINAL_main.md`, `FINAL_supplementary.md`  the manuscript

To compare against a Python output, read it from the user's machine with
device_bash (`cat`) or stage it. Do not modify anything on the user's machine
except where a task says so.

## R environment (already installed in the container)
R 4.3.3; unmarked 1.5.2; sf 1.0.15; ggplot2 3.4.4; patchwork 1.2.0; data.table;
dplyr; tidyr; readr; sandwich; lmtest; jsonlite; renv; Rcpp; RcppArmadillo; TMB.
Install anything else with `install.packages(..., repos="https://cloud.r-project.org")`.
Note ggplot2 is 3.4.4, so avoid functions added in 3.5+.

## Rules for every script you write

1. **Portable paths.** No absolute paths. Resolve everything relative to the
   package root. Put this at the top of each script and use `p()`:
       root <- Sys.getenv("REPLY_ROOT", unset = normalizePath(file.path(dirname(sys.frame(1)$ofile %||% "."), "..")))
   or simpler: assume the working directory is the package root and use
   `file.path("data", ...)`, `file.path("outputs", ...)`. State the assumption in
   a header comment. It must run on Windows as well as Linux, so use `file.path()`,
   never a hard-coded separator, and never a `/sessions/...` path.
2. **Deterministic.** `set.seed()` before anything stochastic, and say what seed.
3. **Self-reporting.** Every script prints the numbers it produces to the console
   in a labelled form, and writes them to a CSV in `outputs/`. A number that
   exists only in a console log is not reproducible.
4. **Comparison is part of the job.** For every quantity the manuscript reports,
   compare your R value against the Python value and record both plus the
   difference in a comparison CSV. Report agreement to the precision the
   manuscript prints. Flag anything that differs at the printed precision.
5. **Header comment** on each script: what it does, what it reads, what it writes,
   which manuscript section, table or figure it supports, and roughly how long it
   takes to run.
6. **British/Australian spelling** in comments and output labels.
7. Do not use `setwd()` inside a script. Do not use `rm(list=ls())`.
8. Prefer base R and the packages listed above. Do not add a dependency for
   convenience alone; every added package must be justified and will go in renv.

## Naming
`code/R01_...R`, `R02_...` etc., numbered in run order. Outputs named after the
manuscript object they support, e.g. `outputs/S3_feasibility_band.csv`,
`outputs/S4_2_grid_origin_sweep.csv`, `outputs/T_S8_1_coverage_by_region.csv`.

## The numbers currently reported (Python). Your R values must be compared to these.
- Break-even 1987 detection rate: 0.605 / 0.611 / 0.611 at effort ratios 5, 11.2, 22.9;
  bounded above by 302/494 = 0.611336 for every ratio.
- Feasibility band lower edge: -56.68 / -71.81 / -76.22 per cent at those ratios.
  Upper edge +63.576 per cent at detection 1.000, ratio-independent.
- Masked-decline threshold R_feas = 1.7250409.
- Upward mirror: detection 0.90 implies +47.22 per cent.
- 20 km windows (Atlas, Lunney deposits excluded): 1986-1988 117 records / 72 cells;
  2005-2007 210 / 102; 2018-2024 2,727 / 393; 2018-2020 720 / 204; 2022-2024 1,666 / 331.
- Grid and origin sweep: 5 resolutions (10, 20, 25, 30, 40 km) x 6 origins x 5 windows
  x 2 dataset panels; 180 of 180 combinations monotonically increasing.
- Coverage, 2006 survey only: eastern 84.1 per cent (195/232); inland 23.2 per cent
  (159/685) in-range including marginal; core-only 26.6; all-NSW 21.9; Castlereagh 3.3;
  Condamine-Culgoa nil; northern MDB 23.2 per cent (74/319); east:inland ratio 3.62;
  deep west (< 146 E) 8 records; record share 73.0 vs 72.5 per cent, chi-square 0.28, p 0.60.
- NSW identifiability (Figure 2): year slope +1.139 to +0.517 logit per decade,
  54.6 per cent attenuation, p 5.9e-08 to 0.099, r(index, log-effort) 0.883,
  242 cells, 5,082 cell-years, 28 catchments.
- National colext contrast: M0 AIC 14905.96, M2 AIC 14637.15, psi 0.87165 / 0.65904,
  change -24.4 per cent (supplementary only, never the main text).

## What "reproduce" means here
The author must be able to open RStudio on Windows, run one script, and obtain
every table and figure the manuscript and supplementary report. Anything that
cannot be reproduced that way is a defect, not a footnote.
