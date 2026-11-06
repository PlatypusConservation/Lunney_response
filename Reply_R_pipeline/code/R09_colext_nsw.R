## ---------------------------------------------------------------------------
## R09_colext_nsw.R
##
## WHAT IT DOES
##   Fits the New South Wales multi-season (colonisation-extinction) occupancy
##   model set in unmarked::colext on the 241-cell >=2-detection-year New South
##   Wales frame, 2004-2024, with the focal-author community-survey deposits
##   excluded.  Reports the model comparison, the smoothed and marginal
##   trajectories, the percentage change and its parametric Monte Carlo 95 per
##   cent interval.  This model had never been fitted in R; it is the highest-
##   risk item of the port, so the multi-start diagnostics are printed in full.
##
## READS   data/records_with_cells_allyears.csv
##         data/effort_cellyear.csv
##         data/nsw_cells.csv
##         ref/nsw_model_summary.csv, ref/nsw_colext_trajectory.csv  (Python)
##         code/R07_colext_helpers.R
## WRITES  outputs/S9_nsw_colext_summary.csv
##         outputs/S9_nsw_colext_trajectory.csv
##         outputs/S9_nsw_colext_convergence.csv
##         outputs/CMP_B_nsw.csv
## SUPPORTS  Supplementary S9 New South Wales colext fit.
## RUNTIME  about 15 seconds.
##
## PATHS   Working directory must be the package root.  No setwd(), no
##         absolute paths.
## SEED    42 for the parametric Monte Carlo (4,000 draws), matching the
##         Python implementation in analysis/fit_nsw.py.
## ---------------------------------------------------------------------------

source(file.path("code", "R07_colext_helpers.R"))

DATA <- "data"; OUT <- "outputs"; REF <- "ref"
dir.create(OUT, showWarnings = FALSE)

t_start <- Sys.time()

## ---- 1. Panel -------------------------------------------------------------
nsw_cells <- utils::read.csv(file.path(DATA, "nsw_cells.csv"))$cell_id
B <- build_panel(file.path(DATA, "records_with_cells_allyears.csv"),
                 file.path(DATA, "effort_cellyear.csv"),
                 scope = "nsw", nsw_cells = nsw_cells, rule = "ge2")

cat("=== NEW SOUTH WALES COLEXT (unmarked::colext) ===\n")
cat(sprintf("Candidate New South Wales cells: %d\n", length(nsw_cells)))
cat(sprintf("Modelling frame (detected in >=2 distinct years): %d cells x %d primary periods\n",
            length(B$frame), NPRIM))
cat(sprintf("Naive occupancy: 2004 %.4f, 2024 %.4f\n", B$naive[1], B$naive[NPRIM]))
cat(sprintf("Detections: %d cell-years of %d (%.1f per cent)\n",
            sum(B$y), length(B$y), 100 * mean(B$y)))

umf <- make_umf(B)

## ---- 2. Fit the model set -------------------------------------------------
fits <- list()
for (m in c("M0", "M2")) fits[[m]] <- fit_colext_ms(umf, m)

conv <- do.call(rbind, lapply(names(fits), function(m) {
  d <- fits[[m]]$diag; d$model <- m; d$is_best <- d$start == fits[[m]]$best_start
  d[, c("model", "start", "nll", "convergence", "se_ok", "is_best", "error")]
}))
cat("\n-- Convergence diagnostics (all multi-starts) --\n"); print(conv, row.names = FALSE)

for (m in c("M0", "M2")) {
  f <- fits[[m]]
  cat(sprintf("%s: converged=%s  SEs finite=%s  best start=%d  nll=%.6f  spread over converged starts=%.2e\n",
              m, f$converged, f$se_ok, f$best_start, f$nll, f$nll_spread))
  if (!f$converged) warning("Model ", m, " did NOT converge; estimate is not reportable.")
  if (f$nll_spread > 1e-4)
    warning("Model ", m, ": multi-start log-likelihoods disagree by ",
            signif(f$nll_spread, 3), " - possible multimodality.")
}

npar <- c(M0 = 4L, M2 = 5L)
tj <- lapply(fits, function(f) traj(f$fm))
ci <- lapply(fits, function(f) mc_change_ci(f$fm))

## ---- 2b. How much of any R-vs-Python gap in the interval is simulation
## noise?  The 95 per cent interval on the percentage change is obtained by
## drawing 4,000 parameter vectors from the asymptotic multivariate normal.
## R and Python use unrelated random number generators, so the two intervals
## cannot agree beyond Monte Carlo error even when the fits are identical.
## Re-running the draw under 20 further seeds measures that error, and a
## 200,000-draw run gives the value the protocol is converging on.
mc_seeds <- 101:120
mc_rep <- t(vapply(mc_seeds, function(s) {
  z <- mc_change_ci(fits$M2$fm, nsim = 4000L, seed = s)
  c(z$chg_lo, z$chg_hi)
}, numeric(2)))
mc_big <- mc_change_ci(fits$M2$fm, nsim = 200000L, seed = 42L)
cat(sprintf("\n-- Monte Carlo interval precision (M2, 4,000 draws) --\n"))
cat(sprintf("  lower bound over 20 seeds: mean %+.2f, sd %.2f, range [%+.2f, %+.2f]\n",
            mean(mc_rep[, 1]), sd(mc_rep[, 1]), min(mc_rep[, 1]), max(mc_rep[, 1])))
cat(sprintf("  upper bound over 20 seeds: mean %+.2f, sd %.2f, range [%+.2f, %+.2f]\n",
            mean(mc_rep[, 2]), sd(mc_rep[, 2]), min(mc_rep[, 2]), max(mc_rep[, 2])))
cat(sprintf("  200,000-draw interval: [%+.2f, %+.2f]  (Monte Carlo limit)\n",
            mc_big$chg_lo, mc_big$chg_hi))
mc_prec <- data.frame(
  bound = c("lower", "upper"),
  r_4000_seed42 = c(ci$M2$chg_lo, ci$M2$chg_hi),
  r_mean_20seeds = colMeans(mc_rep),
  r_sd_20seeds = apply(mc_rep, 2, sd),
  r_200000_draws = c(mc_big$chg_lo, mc_big$chg_hi))

summ <- data.frame(
  model = c("M0", "M2"),
  n_sites = length(B$frame),
  npar = as.integer(npar[c("M0", "M2")]),
  nll = sapply(fits[c("M0", "M2")], function(f) f$nll),
  AIC = sapply(c("M0", "M2"), function(m) fits[[m]]$fm@AIC),
  psi_2004 = sapply(tj[c("M0", "M2")], function(t) t$marg04),
  psi_2024 = sapply(tj[c("M0", "M2")], function(t) t$marg24),
  psi_2004_smoothed = sapply(tj[c("M0", "M2")], function(t) t$sm04),
  psi_2024_smoothed = sapply(tj[c("M0", "M2")], function(t) t$sm24),
  change_pct_point = sapply(tj[c("M0", "M2")], function(t) t$chg_marg),
  change_pct_mc_mean = sapply(ci[c("M0", "M2")], function(c) c$chg_mean),
  change_lo = sapply(ci[c("M0", "M2")], function(c) c$chg_lo),
  change_hi = sapply(ci[c("M0", "M2")], function(c) c$chg_hi),
  change_pct_smoothed = sapply(tj[c("M0", "M2")], function(t) t$chg_sm),
  converged = sapply(fits[c("M0", "M2")], function(f) f$converged),
  stringsAsFactors = FALSE)
summ$dAIC <- summ$AIC - min(summ$AIC)
rownames(summ) <- NULL

cat("\n-- New South Wales model set --\n")
print(summ[, c("model", "npar", "nll", "AIC", "dAIC", "psi_2004", "psi_2024",
               "psi_2004_smoothed", "psi_2024_smoothed",
               "change_pct_point", "change_pct_mc_mean", "change_lo", "change_hi",
               "converged")],
      row.names = FALSE, digits = 6)

cat("\n-- M2 coefficients (logit scale) --\n"); print(round(coef(fits$M2$fm), 6))
cat(sprintf("\nM2 marginal psi: 2004 %.5f -> 2024 %.5f   point change %+.2f per cent  95%% MC interval [%+.1f, %+.1f]\n",
            tj$M2$marg04, tj$M2$marg24, tj$M2$chg_marg, ci$M2$chg_lo, ci$M2$chg_hi))
cat(sprintf("M2 smoothed psi: 2004 %.5f -> 2024 %.5f   change %+.2f per cent\n",
            tj$M2$sm04, tj$M2$sm24, tj$M2$chg_sm))

traj_tab <- data.frame(
  year = YEARS,
  psi_M2_smoothed = tj$M2$smoothed, psi_M2_marginal = tj$M2$projected,
  psi_M0_smoothed = tj$M0$smoothed, psi_M0_marginal = tj$M0$projected,
  psi_naive = as.numeric(B$naive))

## ---- 3. Comparison against the Python engine ------------------------------
## Full-precision Python values (from analysis/nsw_fit.json).  The deposited
## nsw_model_summary.csv rounds to two decimal places, which would manufacture
## spurious differences, so the exact JSON values are used instead.
py_x <- utils::read.csv(file.path(REF, "nsw_fit_python_exact.csv"))
pyx <- function(model, q) py_x$value[py_x$model == model & py_x$quantity == q]
py_t <- utils::read.csv(file.path(REF, "nsw_colext_trajectory.csv"))
g <- function(m, f) summ[[f]][summ$model == m]

pychg <- function(m) {
  a <- pyx(m, "marg04"); b <- pyx(m, "marg24"); 100 * (b - a) / a
}
pychg_sm <- function(m) {
  a <- pyx(m, "sm04"); b <- pyx(m, "sm24"); 100 * (b - a) / a
}

LOC <- "Supplementary S9 / New South Wales colext"
cmp <- rbind(
  cmp_row("NSW frame size (cells)", LOC, 241, length(B$frame), 0),
  cmp_row("NSW M0 AIC", LOC, pyx("M0", "aic"), g("M0", "AIC"), 2),
  cmp_row("NSW M2 AIC", LOC, pyx("M2", "aic"), g("M2", "AIC"), 2),
  cmp_row("NSW dAIC (M0 - M2)", LOC, pyx("M0", "aic") - pyx("M2", "aic"),
          g("M0", "AIC") - g("M2", "AIC"), 2),
  cmp_row("NSW M0 negative log-likelihood", LOC, pyx("M0", "nll"), g("M0", "nll"), 2),
  cmp_row("NSW M2 negative log-likelihood", LOC, pyx("M2", "nll"), g("M2", "nll"), 2),
  cmp_row("NSW M2 marginal psi 2004", LOC, pyx("M2", "marg04"), tj$M2$marg04, 4),
  cmp_row("NSW M2 marginal psi 2024", LOC, pyx("M2", "marg24"), tj$M2$marg24, 4),
  cmp_row("NSW M2 smoothed psi 2004", LOC, pyx("M2", "sm04"), tj$M2$sm04, 4),
  cmp_row("NSW M2 smoothed psi 2024", LOC, pyx("M2", "sm24"), tj$M2$sm24, 4),
  cmp_row("NSW M2 marginal change, point (per cent)", LOC, pychg("M2"), tj$M2$chg_marg, 1),
  cmp_row("NSW M2 smoothed change (per cent)", LOC, pychg_sm("M2"), tj$M2$chg_sm, 1),
  cmp_row("NSW M2 marginal change, Monte Carlo mean (per cent)", LOC,
          pyx("M2", "chg_mc_mean"), g("M2", "change_pct_mc_mean"), 1),
  cmp_row("NSW M2 change 95 per cent lower bound", LOC,
          pyx("M2", "chg_lo"), g("M2", "change_lo"), 1),
  cmp_row("NSW M2 change 95 per cent upper bound", LOC,
          pyx("M2", "chg_hi"), g("M2", "change_hi"), 1),
  cmp_row("NSW M0 marginal psi 2004", LOC, pyx("M0", "marg04"), tj$M0$marg04, 4),
  cmp_row("NSW M0 marginal psi 2024", LOC, pyx("M0", "marg24"), tj$M0$marg24, 4),
  cmp_row("NSW M0 smoothed psi 2024", LOC, pyx("M0", "sm24"), tj$M0$sm24, 4),
  cmp_row("NSW M0 change, Monte Carlo mean (per cent)", LOC,
          pyx("M0", "chg_mc_mean"), g("M0", "change_pct_mc_mean"), 1),
  cmp_row("NSW M0 change 95 per cent lower bound", LOC,
          pyx("M0", "chg_lo"), g("M0", "change_lo"), 1),
  cmp_row("NSW M0 change 95 per cent upper bound", LOC,
          pyx("M0", "chg_hi"), g("M0", "change_hi"), 1),
  ## Same estimator, simulation error driven down: this is the value the
  ## 4,000-draw protocol is converging on in both languages.
  cmp_row("NSW M2 change 95 per cent lower bound (200,000 draws)", LOC,
          pyx("M2", "chg_lo"), mc_big$chg_lo, 1),
  cmp_row("NSW M2 change 95 per cent upper bound (200,000 draws)", LOC,
          pyx("M2", "chg_hi"), mc_big$chg_hi, 1))
cmp$script <- "R09_colext_nsw.R"

cat("\n-- Comparison with the Python engine --\n")
print(cmp[, c("quantity", "python_value", "r_value", "abs_diff", "verdict")],
      row.names = FALSE, digits = 8)

dev_sm <- max(abs(tj$M2$smoothed - py_t$psi_M2_smoothed))
dev_mg <- max(abs(tj$M2$projected - py_t$psi_M2_marginal))
cat(sprintf("\nMaximum absolute deviation over the whole M2 trajectory: smoothed %.3e, marginal %.3e\n",
            dev_sm, dev_mg))

## ---- 4. Write -------------------------------------------------------------
utils::write.csv(summ,     file.path(OUT, "S9_nsw_colext_summary.csv"), row.names = FALSE)
utils::write.csv(mc_prec,  file.path(OUT, "S9_nsw_mc_interval_precision.csv"), row.names = FALSE)
utils::write.csv(traj_tab, file.path(OUT, "S9_nsw_colext_trajectory.csv"), row.names = FALSE)
utils::write.csv(conv,     file.path(OUT, "S9_nsw_colext_convergence.csv"), row.names = FALSE)
utils::write.csv(cmp,      file.path(OUT, "CMP_B_nsw.csv"), row.names = FALSE)

cat(sprintf("\nRun time %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
cat("R09 complete.\n")
