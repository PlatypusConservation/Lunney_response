# REPORT B — R port of the occupancy models, the robustness tables and Figure 2

AZ26036 Reply (Bino & Hawke, *Australian Zoologist*). Agent B.
Scripts `code/R09`–`code/R16`. Everything below was produced by running those
scripts from the package root with `Rscript`, R 4.3.3, `unmarked` 1.5.2,
`sandwich` 3.1.0, `lmtest` 0.9.40, `ggplot2` 3.4.4, `patchwork` 1.2.0.

**Headline.** The R port reproduces the manuscript's occupancy estimates. Of
205 compared quantities, 51 match to 1e-12, 110 agree at the precision the
manuscript prints, and 44 differ at that precision. **None of the 44 is a
specification difference or an implementation error.** Forty are Monte Carlo
percentiles that R and Python cannot reproduce across languages by
construction; four are one documented package default in the cluster-robust
variance estimator. Two of the 44 are decision-relevant and are set out in
section 6.

---

## 1. Model specification note

Written from `analysis/common.py` (the likelihood, the smoother and the
fitter), `analysis/fit_national.py`, `analysis/fit_nsw.py` and
`analysis/rob_common.py`, **before** any model code was written. This is the
specification `code/R09_colext_helpers.R` implements.

### 1.1 What the model is

A two-state hidden Markov model over 21 primary periods (2004–2024), fitted by
maximum likelihood. It is exactly the multi-season occupancy model of
MacKenzie *et al.* (2003), which is what `unmarked::colext` fits, so the port
is a like-for-like re-implementation rather than an approximation.

**State process.** Cell *i* is occupied or not in year *t*.

- Initial occupancy `psi1 = plogis(par[1])`, constant across cells.
- Transition matrix, rows = state in year *t*, columns = state in year *t+1*:

  ```
  T = [ 1 - gamma      gamma    ]      gamma   = plogis(par[2])  colonisation
      [ epsilon    1 - epsilon  ]      epsilon = plogis(par[3])  extinction
  ```

  Both are constant in time and across cells. There is no covariate anywhere
  in the state process.

**Detection process.** **One secondary occasion per primary period.** The
observation for cell-year (*i*,*t*) is a single Bernoulli draw:
`y[i,t] = 1` if the cell has at least one retained record that year, else 0.
Emission probabilities are `P(y=1 | unoccupied) = 0`,
`P(y=1 | occupied) = p[i,t]`.

- **M0**: `p = plogis(par[4])`, constant.
- **M2**: `p[i,t] = plogis(par[4] + par[5] * log_effort[i,t])`.

**The effort covariate.** `log_effort = log1p(n_effort)` on the **raw**
target-group record count for that cell-year, from `effort_cellyear.csv`. It
is **not standardised, not centred and not scaled**. A cell-year absent from
the effort file takes `n_effort = 0`, hence `log_effort = 0`. On the national
frame that is 4,064 of 13,188 cell-years (31 per cent), with a median
`log_effort` of 1.386 and a maximum of 9.862.

**Cell-years with no visit.** This is the point a careless port gets wrong.
The Python `y` matrix is built by `np.zeros(...)` and then setting ones; it
**never contains NaN**. `common.py` does carry a missing-value branch
(`em[miss] = 1.0`), but it is dead code on these data. A cell-year with no
recording effort therefore enters the likelihood as an **observed
non-detection**, not as a missing observation. The R port reproduces this: `y`
is an integer 0/1 matrix with no `NA`, and `unmarked` is given no missing
values to handle. Treating unvisited cell-years as `NA` would be a different
model and would change every estimate.

**Link functions.** All four (M0) or five (M2) parameters are on the logit
scale, in the order `psi1, gamma, epsilon, p-intercept, p-slope`. This is the
same order `unmarked::colext` uses, so the Python starting values transfer
directly.

### 1.2 Panel construction

1. Read `records_with_cells_allyears.csv`; keep `2004 <= yr <= 2024` and
   `cell_id > 0`.
2. Scope. **National**: all deposits retained, including the two focal-author
   community-survey deposits. **New South Wales**: the two focal deposits
   (`datasetName` in *Dan Lunney's Community Wildlife Survey*,
   *2019-21 Community Wildlife Survey*) are dropped and cells are restricted to
   the 957 New South Wales (including ACT) grid cells of `nsw_cells.csv`.
3. Reduce to distinct (`cell_id`, `year`) detections. (`fit_nsw.py` first
   de-duplicates on lat/lon/year; that step cannot change the set of distinct
   cell-years, and the R port confirms it does not.)
4. **Frame membership** on distinct detection-years: `ge1` >= 1, `ge2` >= 2
   (the published rule), `ge3` >= 3, or `early` >= 1 within 2004–2010 with the
   history then evaluated over the full window.
5. Build `y` (n x 21) and `n_effort` (n x 21), take `log1p`.

Every frame size reproduces exactly: national 628 / 851 / 510 / 618 and New
South Wales 241 / 326 / 195 / 153 for `ge2` / `ge1` / `ge3` / `early`, and the
South East Coast (Victoria) frames at 116 cells (records including the focal
deposits) and 112 cells (the published frame, from the focal-excluded
drainage-division records file).

### 1.3 The two trajectories

The manuscript reports two different things, and they must not be confused.

- **Marginal ("projected")**: `psi[t] = psi[t-1](1-eps) + (1-psi[t-1])gamma`,
  a pure function of the parameters. `unmarked::projected()`.
- **Smoothed**: the forward–backward empirical-Bayes posterior probability of
  occupancy averaged over cells. `unmarked::smoothed()`.

The headline national figures **psi 0.87165 -> 0.65904, -24.4 per cent are the
smoothed trajectory**; the marginal trajectory for the same fit runs
0.87165 -> 0.44749, -48.7 per cent.

### 1.4 Optimiser protocol

`common.py::fit_colext` runs L-BFGS-B from four starts, polishes each with
Nelder–Mead to `xatol = fatol = 1e-6`, and keeps the best. The R port mirrors
this: five deterministic starts (unmarked's own zero vector, the Python base
seed, and three `set.seed(2024)` jitters of it), each with
`control = list(maxit = 10000, reltol = 1e-14)`, then a Nelder–Mead polish from
the best solution.

**This matters.** With `unmarked`'s default BFGS stopping rule the New South
Wales M2 fit stops about 1e-5 short of the optimum, which moves psi(2024) from
0.554378 to 0.554282 — a changed digit at the four decimal places the
manuscript prints. Tightening `reltol` removes it. This is a like-for-like
optimisation protocol, not a tuning of R towards the Python answer: the
tightened R fit reaches a **lower** negative log-likelihood than Python
(2657.1733507002 versus 2657.173350700176, a difference of -1.3e-11).

---

## 2. The scripts

| Script | Purpose | Run time |
|---|---|---|
| `code/R09_colext_helpers.R` | Panel construction, multi-start `colext` fitting, trajectories, Monte Carlo intervals, comparison helpers | library load only |
| `code/R10_colext_national.R` | National model set, trajectory, percentage change | 15 s |
| `code/R11_colext_nsw.R` | New South Wales model set, trajectory, change and Monte Carlo interval, interval-precision diagnostics | 7 s |
| `code/R12_frame_sensitivity.R` | Tables S9.1 and S9.2, 8 fits | 43 s |
| `code/R13_bootstrap.R` | Tables S9.3 and S9.4; block bootstrap, 4 scopes | 22 min (500 replicates); 32 min including the 2,000-replicate deep run |
| `code/R14_identifiability.R` | Figure 2 regressions and Table S5.4 | 1 s |
| `code/R15_figure2.R` | Figure 2, PNG + PDF + greyscale proof | 3 s |
| `code/R16_comparison_B.R` | Assembles `outputs/COMPARISON_B.csv` | < 1 s |

All resolve paths with `file.path()` relative to the package root. No
`setwd()`, no `rm(list=ls())`, no absolute path, no hard-coded separator. The
only added dependency beyond the brief's list is base R's `parallel`, used in
`R13` and falling back to serial evaluation on Windows.

**New data file.** `data/ms_cell_state_catchment.csv` was staged from
`analysis/` on the author's machine. `R14` needs it: the identifiability panel
carries only the 8 drainage divisions, of which just 3 fall in New South
Wales, and Figure 2 clusters on the 28 New South Wales catchments.

---

## 3. Results and comparison

### 3.1 National (Task 2) — `outputs/S9_national_colext_*.csv`

| Quantity | Python | R | Verdict |
|---|---|---|---|
| M0 AIC | 14905.9629 | 14905.9629 | matches to 6.6e-09 |
| M2 AIC | 14637.1472 | 14637.1472 | matches to 8.4e-08 |
| dAIC (M0 - M2) | 268.8158 | 268.8158 | matches |
| Smoothed psi 2004 | 0.87165 | 0.87165 | matches to 1.3e-08 |
| Smoothed psi 2024 | 0.65904 | 0.65904 | matches to 3e-08 |
| Smoothed change | -24.392 % | -24.392 % | matches |
| Marginal change | -48.662 % | -48.662 % | matches |
| Frame | 628 cells | 628 cells | exact |

Maximum absolute deviation over the whole 21-year trajectory: 2.8e-08
(smoothed), 4.3e-08 (marginal). **The national contrast is reproduced.**

### 3.2 New South Wales (Task 3) — `outputs/S9_nsw_colext_*.csv`

Never previously fitted in R. It reproduces.

| Quantity | Python | R |
|---|---|---|
| Frame | 241 cells | 241 cells |
| M0 AIC / M2 AIC | 5452.5234 / 5324.3467 | 5452.5234 / 5324.3467 (to 3e-11) |
| dAIC | 128.1767 | 128.1767 |
| M2 marginal psi 2004 -> 2024 | 0.240526 -> 0.554378 | 0.240526 -> 0.554378 (to 7e-08) |
| M2 smoothed psi 2004 -> 2024 | 0.240526 -> 0.815637 | 0.240526 -> 0.815637 |
| M2 marginal change (point) | +130.485 % | +130.485 % |
| M2 smoothed change | +239.105 % | +239.105 % |
| M2 change, Monte Carlo mean | +134.656 % | +134.667 % |
| M2 change 95 % interval | [+71.5, +219.7] | [+70.8, +222.2] — see 6.1 |

Maximum absolute deviation over the M2 trajectory: 4.8e-08 (smoothed),
7.0e-08 (marginal). M2 is strongly preferred (dAIC 128).

### 3.3 Frame sensitivity (Task 4) — `outputs/T_S9_1_S9_2_frame_sensitivity.csv`

All **80 cells** of Tables S9.1 and S9.2 reproduce at the printed precision.
Ten are exact; the remaining 70 differ only because the deposited Python table
is itself rounded to 3 decimal places (psi) or 1 decimal place (change, AIC).
All 8 fits converged from all 5 starts with zero spread in the log-likelihood.

### 3.4 Bootstrap (Task 5) — `outputs/T_S9_3_S9_4_bootstrap_cis.csv`

**Replicate count actually run: 500 per scope for all four fits, plus 2,000 for
the two unstable fits.** The headline table uses the first 250, which is the
count of the deposited Python table, so the comparison is like for like. Seed:
replicate *r* uses `set.seed(10000 + r)`, so the draw is deterministic and
independent of evaluation order or parallelism; a deep run is a strict superset
of a shallow one. Convergence: **100 per cent of replicates converged in every
scope.**

| Fit | Change | Python bootstrap 95 % | R bootstrap 95 % (250) | R (2,000) |
|---|---|---|---|---|
| National, 628 | -48.7 % | [-52.89, -44.19] | [-52.73, -44.32] | — |
| New South Wales, 241 | +130.5 % | [+73.19, +229.29] | [+80.16, +213.00] | **[+73.35, +222.91]** |
| SEC (Victoria), 116 | -34.1 % | [-43.69, -19.14] | [-45.08, -18.07] | — |
| SEC (Victoria), 112 published | -21.8 % | [-36.88, **+3.49**] | [-36.54, **-2.02**] | **[-36.64, -0.52]** |

Point estimates, naive occupancy and the asymptotic intervals all reproduce.
The bootstrap bounds differ; section 6 explains why and what to do.

**What the author must run for the full set.** Nothing further is required for
the national and 116-cell South East Coast (Victoria) fits: 250 replicates
already places their intervals far from any decision boundary and the
split-half check (`outputs/S9_bootstrap_stability.csv`) shows both bounds
stable to about half a percentage point. For the other two, run

```
REPLY_DEEP_SCOPES=nsw,secvic112 REPLY_NBOOT_DEEP=2000 Rscript code/R13_bootstrap.R
```

which is what produced the 2,000-replicate column above (32 minutes on two
cores; roughly double that on Windows, where the parallel backend falls back to
serial). If the author wants every fit at 2,000 replicates,
`REPLY_DEEP_SCOPES=national,nsw,secvic,secvic112` costs about 100 minutes on
two cores.

### 3.5 Identifiability (Task 6) — `outputs/S5_identifiability_nsw_*.csv`

Panel: **242 cells, 5,082 cell-years, 28 catchments**, 2004–2024, mean
occupancy 0.2763 — all exact.

| Quantity | Python | R |
|---|---|---|
| Cell-year year slope, no effort | +1.253 [1.081, 1.424] | +1.2526 [1.0812, 1.4239] |
| Cell-year year slope, with effort | +1.162 [0.985, 1.339] | +1.1618 [0.9851, 1.3385] |
| Cell-year effort slope | +2.214 [1.325, 3.103] | +2.2138 [1.3250, 3.1025] |
| **Annual year slope, no effort** | **+1.139** [0.861, 1.417], p 5.9e-08 | **+1.1393** [0.8612, 1.4174], p 5.90e-08 |
| **Annual year slope, with effort** | **+0.517** [-0.108, 1.142], p 0.0992 | **+0.5172** [-0.1078, 1.1422], p 0.0992 |
| **Annual attenuation** | **54.6 %** | **54.6006 %** |
| r(year, log effort), annual | 0.915 (VIF 6.13) | 0.9148 (VIF 6.128) |
| **r(occupancy index, log effort)** | **0.883** | **0.8834** |

Both cell-year GLMs converged in 4 IRLS iterations. Every headline number of
Figure 2 reproduces.

### 3.6 Figure 2 (Task 7) — `figures/Figure2_identifiability_nsw.{png,pdf}`

Regenerated in `ggplot2` from the R fits, with `R15` sourcing `R14` so the
figure cannot drift from the reported numbers. Two panels labelled (a) and (b),
New South Wales scope and panel dimensions stated on the figure, 300 dpi PNG
plus a vector PDF.

Colour-blind safety: Okabe–Ito blue `#0072B2`, vermillion `#D55E00`, grey
`#595959` and a slightly darkened orange `#C87F0A` (the pure `#E69F00` is low
contrast on white). Greyscale legibility does not rely on colour at all —
every series is separated additionally by marker shape (circle versus square),
fill (open versus solid) and line type (solid versus dashed). A greyscale proof
is written to `figures/Figure2_identifiability_nsw_grey.png` and was inspected;
both panels remain fully readable.

---

## 4. Convergence diagnostics

Reported for every fit, as required. Files:
`outputs/S9_national_colext_convergence.csv`,
`outputs/S9_nsw_colext_convergence.csv`,
`outputs/S9_frame_sensitivity_convergence.csv`, and the
`boot_convergence_pct` column of `outputs/T_S9_3_S9_4_bootstrap_cis.csv`.

- **Every point fit converged** (`optim` convergence code 0) with finite
  standard errors from an invertible Hessian.
- **Every fit reached the same optimum from all five starts**, with a spread in
  the negative log-likelihood of exactly 0.00e+00 in all 12 point fits
  (national M0/M2, New South Wales M0/M2, 8 frame-sensitivity M2 fits, 4
  bootstrap point fits). There is no evidence of multimodality anywhere in this
  model set.
- The Nelder–Mead polish never improved on the tightened BFGS solution, which
  is the expected result when BFGS has genuinely converged.
- **Bootstrap: 100 per cent of replicates converged** in all four scopes, at
  500 replicates and at 2,000 for the two deep scopes. No replicate was
  discarded, so no silent selection is biasing any interval.
- Both cell-year binomial GLMs converged in 4 IRLS iterations.

No non-converged fit is reported anywhere as an estimate.

---

## 5. Reproducibility verification

- Run from the package root as the working directory, three times, the
  second and third in fresh `Rscript` sessions.
- **All 18 output CSVs are byte-identical between runs.** The PNG and greyscale
  figures are byte-identical (MD5 unchanged). The PDF differs between runs only
  in the creation timestamp `cairo_pdf` embeds; its content is identical.
- `R13` was run twice independently at 500 replicates; the 250-replicate
  Tables S9.3/S9.4 were **identical**, confirming that the per-replicate seeding
  makes the bootstrap fully deterministic and independent of the parallel
  backend.
- Every stochastic step names its seed in the script header: `set.seed(2024)`
  for the multi-start jitters, `set.seed(42)` with 4,000 draws for the
  parametric Monte Carlo intervals, `set.seed(10000 + r)` per bootstrap
  replicate.

---

## 6. The differences that matter, and their causes

`outputs/COMPARISON_B.csv` — 205 rows, each with quantity, manuscript location,
Python value, R value, absolute and relative difference, verdict, a diagnosed
cause and an explanatory note.

| Verdict | Count |
|---|---|
| MATCHES (to 1e-12) | 51 |
| DIFFERS-IMMATERIAL (agrees at the printed precision) | 110 |
| DIFFERS-MATERIAL (would change a printed digit) | 44 |

Causes of the 44 material differences: **40 Monte Carlo, 4 package default.
Zero specification differences. Zero implementation errors.**

### 6.1 Monte Carlo (40 rows) — not a defect, but two are decision-relevant

Every one of these is a simulation percentile: either a percentile of a
4,000-draw parametric Monte Carlo from the asymptotic multivariate normal of
the maximum likelihood estimate, or a percentile over resampled-cell bootstrap
replicates. **R and Python draw from unrelated random number generators, so
these quantities cannot agree across languages however correct both
implementations are.** The question is only whether the disagreement is inside
the estimator's own simulation error. I measured it rather than asserting it.

**(a) The asymptotic Monte Carlo intervals** (`outputs/S9_nsw_mc_interval_precision.csv`).
Re-drawing the New South Wales M2 interval under 20 further seeds at the
protocol's 4,000 draws gives a lower bound of +71.34 ± 0.74 and an upper bound
of +217.20 ± 2.82. Python's [+71.47, +219.65] and R's [+70.81, +222.22] both
sit inside that spread. At 200,000 draws — the same estimator with the
simulation error driven down — R gives **[+71.43, +218.93]**, which is the
value both languages are converging on. *Recommendation: report the
200,000-draw interval, and raise `nsim` in `mc_change_ci()` from 4,000 to
200,000; it costs under a second and removes the irreproducibility entirely.*

**(b) The bootstrap intervals.** The R and Python replicate distributions agree
closely in shape. For the published 112-cell South East Coast (Victoria) frame
the medians are -19.8 (R) and -20.7 (Python), the minima -41.0 and -42.6, the
maxima +8.2 and +18.7. What differs is the extreme upper tail, which is exactly
what a 97.5th percentile of 250 replicates depends on — it is the sixth or
seventh largest value.

**This is the first decision-relevant item.** Python's 250 replicates put eight
values above zero and gave an upper bound of **+3.49**, so Table S9.3 records
that this interval **spans zero**. R's 250 replicates put five above zero and
gave **-2.02**, which does not span zero. Running 2,000 R replicates gives
**[-36.64, -0.52]** — still not spanning zero, but with the upper bound half a
percentage point from it, and across five disjoint 400-replicate blocks that
upper bound ranges from **-2.54 to +0.34**, crossing zero within its own Monte
Carlo error.

*The honest conclusion is that neither replicate count settles the question.*
The manuscript should not assert either verdict for this fit. I recommend the
text say that on the published 112-cell frame the upper bound of the bootstrap
interval on the marginal change is **indistinguishable from zero** (2,000
replicates: -36.6 to -0.5 per cent, with the upper bound moving across zero
between replicate blocks), which is a stronger and more defensible statement
than "spans zero" and does not depend on which language drew the resamples.
Note that on the **smoothed** scale both languages agree that the interval
spans zero ([-23.5, +19.4] at 2,000 R replicates), so the qualitative claim
that this fit is the fragile one survives intact.

**The second decision-relevant item** is the New South Wales bootstrap interval.
Python reports [+73.19, +229.29] from 250 replicates. R's first 250 give
[+80.16, +213.00] and its second 250 give [+63.44, +212.22] — a 17-point swing
in the lower bound from resampling noise alone. At 2,000 replicates R gives
**[+73.35, +222.91]**, whose lower bound is within 0.16 of the deposited Python
figure. *Recommendation: carry the 2,000-replicate R interval, +73.4 to +222.9
per cent. It rounds to the same conclusion as the deposited value and is
reproducible.*

The remaining Monte Carlo rows (national and 116-cell South East Coast) differ
by 0.1 to 1.5 percentage points on interval bounds that lie tens of points from
zero. They change no conclusion; the author should simply carry the R value.

### 6.2 Package default in the cluster-robust variance (4 rows)

`sandwich::vcovCL` applied to a `glm` defaults to the HC0 meat with the
`g/(g-1)` cluster adjustment only. `statsmodels`, with `cov_type="cluster"` and
its default `use_correction=True`, multiplies in addition by `(n-1)/(n-k)`.
With n = 5,082 and k = 3 that factor is 5081/5079, changing each standard error
by 0.02 per cent — but four printed digits sit on a rounding boundary:

| Quantity | Python | R (sandwich default) | R (with the statsmodels factor) |
|---|---|---|---|
| Cell-year year slope, no effort: p | 1.44e-46 | 1.409e-46 | 1.438e-46 -> **1.44e-46** |
| Cell-year year slope, with effort: upper bound | 1.339 | 1.33848 -> 1.338 | 1.33851 -> **1.339** |
| Cell-year year slope, with effort: p | 5.39e-38 | 5.219e-38 | 5.394e-38 -> **5.39e-38** |
| Cell-year effort slope: p | 1.06e-06 | 1.0513e-06 -> 1.05e-06 | 1.0565e-06 -> **1.06e-06** |

Applying the statsmodels factor reproduces all four deposited digits exactly,
which identifies the cause beyond doubt. Both variants are written to
`outputs/S5_identifiability_nsw_coefficients.csv` (`ci_*_smallsample`,
`p_value_smallsample`).

*Recommendation.* This affects only cell-year quantities, none of which is a
headline number: the four Figure 2 headline values (+1.139, +0.517, 54.6 per
cent, r = 0.883) are all annual-scale and are unaffected. Either convention is
defensible. Simplest is to keep `sandwich`'s default, which is what an R reader
reproduces by typing `vcovCL(m, cluster = ~catchment)`, and edit the four
affected cell-year digits to 1.338, 1.41e-46, 5.22e-38 and 1.05e-06. If the
author would rather leave the supplementary text untouched, multiply the
variance by `(n-1)/(n-k)` and say so in the methods. **Do not leave it
undocumented**, because a reader running the obvious R command will get the
other digit.

### 6.3 What did not differ

Worth stating explicitly, because these were the risks going in:

- The **panel construction** is identical: every one of the ten frame sizes,
  the naive occupancy series and the detection counts match exactly. There is
  no data-handling difference between the languages.
- The **likelihood** is identical: `unmarked::colext` and the hand-written
  Python forward algorithm reach the same negative log-likelihood to 1e-11 on
  every fit, national and sub-national.
- The **smoother** is identical: `unmarked::smoothed()` and
  `common.py::smoothed_trajectory()` agree to 5e-08 across all 21 years on
  both frames.
- The **treatment of unvisited cell-years** as observed non-detections is
  matched, and is the single specification choice most likely to have broken
  the port.

---

## 7. Files produced

**Code** — `code/R09_colext_helpers.R`, `R10_colext_national.R`,
`R11_colext_nsw.R`, `R12_frame_sensitivity.R`, `R13_bootstrap.R`,
`R14_identifiability.R`, `R15_figure2.R`, `R16_comparison_B.R`.

**Outputs** — `COMPARISON_B.csv` (the master comparison);
`S9_national_colext_{aic,trajectory,convergence}.csv`;
`S9_nsw_colext_{summary,trajectory,convergence}.csv`;
`S9_nsw_mc_interval_precision.csv`;
`T_S9_1_S9_2_frame_sensitivity.csv` and `S9_frame_sensitivity_convergence.csv`;
`T_S9_3_S9_4_bootstrap_cis.csv`, `S9_bootstrap_replicates.csv`,
`S9_bootstrap_stability.csv`, `S9_bootstrap_deep.csv`;
`S5_identifiability_nsw_{coefficients,annual_series,panel_dimensions}.csv`;
`F2_panel_a_estimates.csv`; the per-script `CMP_B_*.csv` parts; and a console
log `_<script>_console.txt` for each script.

**Figures** — `figures/Figure2_identifiability_nsw.png` (300 dpi),
`.pdf`, `_grey.png`.

**Reference copies of the Python values** — `ref/validation_aic.csv`,
`ref/validation_trajectory.csv`, `ref/nsw_model_summary.csv`,
`ref/nsw_fit_python_exact.csv` (full precision, from `analysis/nsw_fit.json`),
`ref/nsw_colext_trajectory.csv`, `ref/colext_frame_sensitivity_R2.csv`,
`ref/colext_bootstrap_cis_R2.csv`, `ref/identifiability_python_R1.csv`.

**New input** — `data/ms_cell_state_catchment.csv`, staged from the author's
`analysis/` directory; required by `R14` for the catchment clustering.
