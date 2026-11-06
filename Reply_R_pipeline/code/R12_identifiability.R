## ---------------------------------------------------------------------------
## R12_identifiability.R
##
## WHAT IT DOES
##   The identifiability regressions behind Figure 2, restricted to New South
##   Wales.  Over 2004-2024 the apparent occupancy trend cannot be separated
##   from the recording-effort trend, because year and log effort are
##   collinear.  Four regressions are fitted:
##     cell-year scale, occupancy ~ year                    (binomial GLM)
##     cell-year scale, occupancy ~ year + log effort       (binomial GLM)
##     annual-index scale, logit(index) ~ year              (OLS, 21 points)
##     annual-index scale, logit(index) ~ year + log effort (OLS, 21 points)
##   The cell-year models carry standard errors clustered on the 28 New South
##   Wales catchments (sandwich::vcovCL with lmtest::coeftest).  Reported: the
##   year slope in logit per decade with and without effort, the attenuation,
##   the p-values, the correlation between the annual occupancy index and the
##   annual mean log effort, and the panel dimensions.
##
##   This is an identifiability argument, not a causal decomposition and not a
##   decline finding.
##
## READS   outputs/S5_identifiability_panel.csv (national cell-year panel,
##                                               written by R28)
##         data/ms_cell_state_catchment.csv     (cell -> catchment lookup)
##         ref/identifiability_python_R1.csv    (Python)
## WRITES  outputs/S5_identifiability_nsw_coefficients.csv
##         outputs/S5_identifiability_nsw_annual_series.csv
##         outputs/S5_identifiability_nsw_panel_dimensions.csv
##         outputs/CMP_B_identifiability.csv
## SUPPORTS  Figure 2 and Supplementary Table S5.4.
## RUNTIME  about 5 seconds.
##
## PATHS   Working directory must be the package root.  No setwd().
## DETERMINISM  Nothing stochastic; no seed required.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({library(sandwich); library(lmtest)})

DATA <- "data"; OUT <- "outputs"; REF <- "ref"
dir.create(OUT, showWarnings = FALSE)

t_start <- Sys.time()

## ---- 1. Panel -------------------------------------------------------------
## Built by R28_identifiability_panel.R from the analysis year `yr`.  The
## deposited data/identifiability_panel.csv is the earlier Python build, which
## used the column `year` and coded ten real cell-years unoccupied; R28 checks
## it and lists the difference, and nothing fits on it any more.
panel_f <- file.path(OUT, "S5_identifiability_panel.csv")
if (!file.exists(panel_f))
  stop("R12: ", panel_f, " is missing.  Run code/R28_identifiability_panel.R first.")
panel <- utils::read.csv(panel_f, stringsAsFactors = FALSE)
cc <- utils::read.csv(file.path(DATA, "ms_cell_state_catchment.csv"),
                      stringsAsFactors = FALSE)
cc <- cc[!duplicated(cc$cell_id), c("cell_id", "catchment")]

nsw <- merge(panel[panel$state %in% "NSW", ], cc, by = "cell_id", all.x = TRUE)
nsw <- nsw[!is.na(nsw$catchment) & nzchar(nsw$catchment), ]
nsw$catchment <- factor(nsw$catchment)

N_CELLS <- length(unique(nsw$cell_id))
N_CY    <- nrow(nsw)
N_CATCH <- nlevels(droplevels(nsw$catchment))
YR0 <- min(nsw$year); YR1 <- max(nsw$year)

cat("=== NEW SOUTH WALES IDENTIFIABILITY REGRESSIONS ===\n")
cat(sprintf("[NSW frame] cells %d, cell-years %s, catchments %d, years %d-%d, mean occupancy %.4f\n",
            N_CELLS, format(N_CY, big.mark = ","), N_CATCH, YR0, YR1,
            mean(nsw$occupied)))

## year_c is carried in the panel as year minus the panel mean year (2014).
stopifnot(all(abs(nsw$year_c - (nsw$year - 2014)) < 1e-9))

## ---- 2. Cell-year binomial GLMs with cluster-robust standard errors -------
m1 <- stats::glm(occupied ~ year_c,              family = binomial, data = nsw)
m2 <- stats::glm(occupied ~ year_c + log_effort, family = binomial, data = nsw)
for (m in list(m1, m2))
  if (!m$converged) stop("Cell-year GLM did not converge.")
cat(sprintf("Cell-year GLMs converged: M1 %s (%d IRLS iterations), M2 %s (%d)\n",
            m1$converged, m1$iter, m2$converged, m2$iter))

## sandwich::vcovCL defaults to HC0 with the g/(g-1) cluster adjustment for a
## glm.  statsmodels additionally multiplies by (n-1)/(n-k).  Both are
## computed so the choice of small-sample correction cannot be mistaken for a
## substantive difference; the HC0 form is reported as the R value.
clus <- function(m, small = FALSE) {
  V <- sandwich::vcovCL(m, cluster = nsw$catchment)
  if (small) V <- V * (nrow(nsw) - 1) / (nrow(nsw) - length(coef(m)))
  V
}
ct1  <- lmtest::coeftest(m1, vcov. = clus(m1))
ct2  <- lmtest::coeftest(m2, vcov. = clus(m2))
ct1s <- lmtest::coeftest(m1, vcov. = clus(m1, TRUE))
ct2s <- lmtest::coeftest(m2, vcov. = clus(m2, TRUE))

## Coefficient rescaled to logit per decade, with a normal-quantile 95 per
## cent interval (the cell-year models are z-based, as in statsmodels).
dec_z <- function(ct, term) {
  b <- ct[term, "Estimate"]; se <- ct[term, "Std. Error"]
  c(est = 10 * b, lo = 10 * (b - 1.959963985 * se),
    hi = 10 * (b + 1.959963985 * se), p = ct[term, 4])
}

cy1 <- dec_z(ct1, "year_c")
cy2 <- dec_z(ct2, "year_c")
cye <- dec_z(ct2, "log_effort")
cy1s <- dec_z(ct1s, "year_c"); cy2s <- dec_z(ct2s, "year_c")
cyes <- dec_z(ct2s, "log_effort")

cat(sprintf("cell-year, year only        %+.3f [%+.3f, %+.3f] p %.3g\n", cy1["est"], cy1["lo"], cy1["hi"], cy1["p"]))
cat(sprintf("cell-year, + effort         %+.3f [%+.3f, %+.3f] p %.3g\n", cy2["est"], cy2["lo"], cy2["hi"], cy2["p"]))
cat(sprintf("cell-year, effort coef/dec  %+.3f [%+.3f, %+.3f] p %.3g\n", cye["est"], cye["lo"], cye["hi"], cye["p"]))
cat(sprintf("  (with the additional (n-1)/(n-k) correction: year only %+.4f, + effort %+.4f)\n",
            cy1s["est"], cy2s["est"]))
cat(sprintf("  cell-year attenuation %.1f per cent\n",
            100 * (cy1["est"] - cy2["est"]) / cy1["est"]))

## ---- 3. Annual-index scale ------------------------------------------------
ann <- stats::aggregate(cbind(occ = nsw$occupied, le = nsw$log_effort),
                        by = list(year = nsw$year), FUN = mean)
ann$logit  <- log(ann$occ / (1 - ann$occ))
ann$year_c <- ann$year - mean(ann$year)

am1 <- stats::lm(logit ~ year_c,      data = ann)
am2 <- stats::lm(logit ~ year_c + le, data = ann)

dec_t <- function(m, term) {
  s <- summary(m)$coefficients
  ci <- stats::confint(m, term, level = 0.95)
  c(est = 10 * s[term, "Estimate"], lo = 10 * ci[1], hi = 10 * ci[2],
    p = s[term, 4])
}
ay1 <- dec_t(am1, "year_c")
ay2 <- dec_t(am2, "year_c")
aye <- dec_t(am2, "le")
attenuation <- 100 * (ay1["est"] - ay2["est"]) / ay1["est"]

cat(sprintf("annual, year only           %+.3f [%+.3f, %+.3f] p %.3g\n", ay1["est"], ay1["lo"], ay1["hi"], ay1["p"]))
cat(sprintf("annual, + effort            %+.3f [%+.3f, %+.3f] p %.3g\n", ay2["est"], ay2["lo"], ay2["hi"], ay2["p"]))
cat(sprintf("annual attenuation          %.1f per cent\n", attenuation))

r_ye <- stats::cor(ann$year, ann$le)
r_oe <- stats::cor(ann$occ,  ann$le)
vif  <- 1 / (1 - r_ye^2)
cat(sprintf("annual r(year, log-effort) %.3f (VIF %.2f); r(occupancy index, log-effort) %.3f\n",
            r_ye, vif, r_oe))

## ---- 4. Assemble and write ------------------------------------------------
coefs <- data.frame(
  scale = c("cell-year", "cell-year", "cell-year", "annual-index",
            "annual-index", "annual-index"),
  model = c("year only", "year and effort", "year and effort",
            "year only", "year and effort", "year and effort"),
  term  = c("year", "year", "log effort", "year", "year", "log effort"),
  est_logit_per_decade = c(cy1["est"], cy2["est"], cye["est"],
                           ay1["est"], ay2["est"], aye["est"]),
  ci_lo = c(cy1["lo"], cy2["lo"], cye["lo"], ay1["lo"], ay2["lo"], aye["lo"]),
  ci_hi = c(cy1["hi"], cy2["hi"], cye["hi"], ay1["hi"], ay2["hi"], aye["hi"]),
  p_value = c(cy1["p"], cy2["p"], cye["p"], ay1["p"], ay2["p"], aye["p"]),
  se_type = c(rep("cluster-robust on catchment (sandwich HC0, g/(g-1))", 3),
              rep("ordinary least squares", 3)),
  ## the same interval under the additional (n-1)/(n-k) small-sample factor
  ## that statsmodels applies; NA for the ordinary-least-squares rows
  ci_lo_smallsample = c(cy1s["lo"], cy2s["lo"], cyes["lo"], NA, NA, NA),
  ci_hi_smallsample = c(cy1s["hi"], cy2s["hi"], cyes["hi"], NA, NA, NA),
  p_value_smallsample = c(cy1s["p"], cy2s["p"], cyes["p"], NA, NA, NA),
  stringsAsFactors = FALSE)
rownames(coefs) <- NULL

dims <- data.frame(
  quantity = c("cells", "cell_years", "catchments", "year_first", "year_last",
               "mean_occupancy", "annual_attenuation_pct",
               "cellyear_attenuation_pct", "r_year_logeffort_annual",
               "vif_annual", "r_index_logeffort_annual"),
  value = c(N_CELLS, N_CY, N_CATCH, YR0, YR1, mean(nsw$occupied),
            attenuation, 100 * (cy1["est"] - cy2["est"]) / cy1["est"],
            r_ye, vif, r_oe))

utils::write.csv(coefs, file.path(OUT, "S5_identifiability_nsw_coefficients.csv"), row.names = FALSE)
utils::write.csv(ann[, c("year", "occ", "le", "logit", "year_c")],
                 file.path(OUT, "S5_identifiability_nsw_annual_series.csv"), row.names = FALSE)
utils::write.csv(dims, file.path(OUT, "S5_identifiability_nsw_panel_dimensions.csv"), row.names = FALSE)

cat("\n-- Coefficient table (logit per decade) --\n")
print(coefs[, 1:7], row.names = FALSE, digits = 5)

## ---- 5. Comparison --------------------------------------------------------
py <- utils::read.csv(file.path(REF, "identifiability_python_R1.csv"),
                      stringsAsFactors = FALSE)
P <- function(k) py$python_value[py$quantity == k]

## Helper reused across scripts; sourced lazily so R12 can run standalone.
if (!exists("cmp_row")) source(file.path("code", "R07_colext_helpers.R"))

LOC <- "Figure 2 and Supplementary Table S5.4"
cmp <- rbind(
  cmp_row("NSW identifiability panel: cells", LOC, P("n_cells"), N_CELLS, 0),
  cmp_row("NSW identifiability panel: cell-years", LOC, P("n_cell_years"), N_CY, 0),
  cmp_row("NSW identifiability panel: catchments", LOC, P("n_catchments"), N_CATCH, 0),
  cmp_row("NSW identifiability panel: mean occupancy", LOC, P("mean_occupancy"), mean(nsw$occupied), 4),
  cmp_row("Cell-year year slope, no effort (logit per decade)", LOC, P("cellyear_year_only_per_decade"), cy1["est"], 3),
  cmp_row("Cell-year year slope, no effort: lower bound", LOC, P("cellyear_year_only_lo"), cy1["lo"], 3),
  cmp_row("Cell-year year slope, no effort: upper bound", LOC, P("cellyear_year_only_hi"), cy1["hi"], 3),
  cmp_row("Cell-year year slope, no effort: p-value", LOC, P("cellyear_year_only_p"), cy1["p"], sig = 3),
  cmp_row("Cell-year year slope, no effort: p-value (small-sample correction)",
          LOC, P("cellyear_year_only_p"), cy1s["p"], sig = 3),
  cmp_row("Cell-year year slope, with effort (logit per decade)", LOC, P("cellyear_with_effort_per_decade"), cy2["est"], 3),
  cmp_row("Cell-year year slope, with effort: lower bound", LOC, P("cellyear_with_effort_lo"), cy2["lo"], 3),
  cmp_row("Cell-year year slope, with effort: upper bound", LOC, P("cellyear_with_effort_hi"), cy2["hi"], 3),
  cmp_row("Cell-year year slope, with effort: p-value", LOC, P("cellyear_with_effort_p"), cy2["p"], sig = 3),
  cmp_row("Cell-year year slope, with effort: p-value (small-sample correction)",
          LOC, P("cellyear_with_effort_p"), cy2s["p"], sig = 3),
  cmp_row("Cell-year effort slope (logit per decade)", LOC, P("cellyear_effort_per_decade"), cye["est"], 3),
  cmp_row("Cell-year effort slope p-value", LOC, P("cellyear_effort_p"), cye["p"], sig = 3),
  cmp_row("Annual year slope, no effort (logit per decade)", LOC, P("annual_year_only_per_decade"), ay1["est"], 3),
  cmp_row("Annual year slope, no effort: lower bound", LOC, P("annual_year_only_lo"), ay1["lo"], 3),
  cmp_row("Annual year slope, no effort: upper bound", LOC, P("annual_year_only_hi"), ay1["hi"], 3),
  cmp_row("Annual year slope, no effort: p-value", LOC, P("annual_year_only_p"), ay1["p"], sig = 2),
  cmp_row("Annual year slope, with effort (logit per decade)", LOC, P("annual_with_effort_per_decade"), ay2["est"], 3),
  cmp_row("Annual year slope, with effort: lower bound", LOC, P("annual_with_effort_lo"), ay2["lo"], 3),
  cmp_row("Annual year slope, with effort: upper bound", LOC, P("annual_with_effort_hi"), ay2["hi"], 3),
  cmp_row("Annual year slope, with effort: p-value", LOC, P("annual_with_effort_p"), ay2["p"], sig = 2),
  cmp_row("Annual attenuation (per cent)", LOC, P("annual_attenuation_pct"), attenuation, 1),
  cmp_row("Annual r(year, log effort)", LOC, P("annual_r_year_logeffort"), r_ye, 3),
  cmp_row("Annual variance inflation factor", LOC, P("annual_vif"), vif, 2),
  cmp_row("Annual r(occupancy index, log effort)", LOC, P("annual_r_index_logeffort"), r_oe, 3),
  ## The same two cell-year quantities under the statsmodels small-sample
  ## cluster correction, which is the only reason they differ at all.
  cmp_row("Cell-year year slope with effort: upper bound (small-sample correction)",
          LOC, P("cellyear_with_effort_hi"), cy2s["hi"], 3),
  cmp_row("Cell-year effort slope p-value (small-sample correction)",
          LOC, P("cellyear_effort_p"), cyes["p"], sig = 3))
cmp$script <- "R12_identifiability.R"
rownames(cmp) <- NULL

cat("\n-- Comparison with the Python implementation --\n")
print(cmp[, c("quantity", "python_value", "r_value", "abs_diff", "verdict")],
      row.names = FALSE, digits = 6)

utils::write.csv(cmp, file.path(OUT, "CMP_B_identifiability.csv"), row.names = FALSE)

cat(sprintf("\nRun time %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
cat("R12 complete.\n")
