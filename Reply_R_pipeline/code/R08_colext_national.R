## ---------------------------------------------------------------------------
## R08_colext_national.R
##
## WHAT IT DOES
##   Fits the national multi-season (colonisation-extinction) occupancy model
##   set in unmarked::colext on the 628-cell >=2-detection-year frame,
##   2004-2024, and reports AIC for each model, the smoothed and marginal
##   occupancy trajectories, and the percentage change.  Compares every
##   reported quantity against the Python engine (analysis/common.py +
##   analysis/fit_national.py) whose values the manuscript currently carries.
##
## READS   data/records_with_cells_allyears.csv
##         data/effort_cellyear.csv
##         ref/validation_aic.csv, ref/validation_trajectory.csv  (Python)
##         code/R07_colext_helpers.R
## WRITES  outputs/S9_national_colext_aic.csv
##         outputs/S9_national_colext_trajectory.csv
##         outputs/S9_national_colext_convergence.csv
##         outputs/CMP_B_national.csv          (comparison rows)
## SUPPORTS  Supplementary S9, the national colext validation contrast
##           (M0 AIC 14905.96, M2 AIC 14637.15, psi 0.87165 -> 0.65904,
##           -24.4 per cent).  Supplementary only; never the main text.
## RUNTIME  about 20 seconds.
##
## PATHS   Working directory must be the package root (the folder holding
##         code/, data/, outputs/, figures/, ref/).  No setwd(), no absolute
##         paths, no hard-coded separators.
## ---------------------------------------------------------------------------

source(file.path("code", "R07_colext_helpers.R"))

DATA <- "data"; OUT <- "outputs"; REF <- "ref"
dir.create(OUT, showWarnings = FALSE)

t_start <- Sys.time()

## ---- 1. Panel -------------------------------------------------------------
B <- build_panel(file.path(DATA, "records_with_cells_allyears.csv"),
                 file.path(DATA, "effort_cellyear.csv"),
                 scope = "national", rule = "ge2")

cat("=== NATIONAL COLEXT (unmarked::colext) ===\n")
cat(sprintf("Frame: %d cells x %d primary periods (%d-%d)\n",
            length(B$frame), NPRIM, min(YEARS), max(YEARS)))
cat(sprintf("Naive occupancy: 2004 %.4f, 2024 %.4f\n",
            B$naive[1], B$naive[NPRIM]))
cat(sprintf("Detections: %d cell-years of %d (%.1f per cent)\n",
            sum(B$y), length(B$y), 100 * mean(B$y)))
cat(sprintf("log-effort: min %.3f, median %.3f, max %.3f; zero-effort cell-years %d\n",
            min(B$logeff), median(B$logeff), max(B$logeff), sum(B$logeff == 0)))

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
}

npar <- c(M0 = 4L, M2 = 5L)
aic_tab <- data.frame(
  model = c("M0", "M2"),
  description = c("p constant", "p ~ log recording effort"),
  npar = as.integer(npar[c("M0", "M2")]),
  nll = sapply(fits[c("M0", "M2")], function(f) f$nll),
  AIC = sapply(c("M0", "M2"), function(m) fits[[m]]$fm@AIC),
  converged = sapply(fits[c("M0", "M2")], function(f) f$converged),
  stringsAsFactors = FALSE)
aic_tab$dAIC <- aic_tab$AIC - min(aic_tab$AIC)
rownames(aic_tab) <- NULL
cat("\n-- Model set --\n"); print(aic_tab, row.names = FALSE)

## ---- 3. Trajectories ------------------------------------------------------
tj <- lapply(fits, function(f) traj(f$fm))

traj_tab <- data.frame(
  year = YEARS,
  psi_M2_smoothed = tj$M2$smoothed, psi_M2_marginal = tj$M2$projected,
  psi_M0_smoothed = tj$M0$smoothed, psi_M0_marginal = tj$M0$projected,
  psi_naive = as.numeric(B$naive))

cat(sprintf("\nM2 smoothed psi: 2004 %.5f -> 2024 %.5f   change %+.4f per cent\n",
            tj$M2$sm04, tj$M2$sm24, tj$M2$chg_sm))
cat(sprintf("M2 marginal psi: 2004 %.5f -> 2024 %.5f   change %+.4f per cent\n",
            tj$M2$marg04, tj$M2$marg24, tj$M2$chg_marg))
cat(sprintf("M0 smoothed psi: 2004 %.5f -> 2024 %.5f   change %+.4f per cent\n",
            tj$M0$sm04, tj$M0$sm24, tj$M0$chg_sm))

cat("\n-- M2 coefficients (logit scale) --\n")
print(round(coef(fits$M2$fm), 6))

## ---- 4. Comparison against the Python engine ------------------------------
py_aic  <- utils::read.csv(file.path(REF, "validation_aic.csv"))
py_traj <- utils::read.csv(file.path(REF, "validation_trajectory.csv"))
py <- function(model, field) py_aic[[field]][py_aic$model == model]

LOC <- "Supplementary S9 / national colext validation"
cmp <- rbind(
  cmp_row("National M0 AIC", LOC, py("M0", "AIC"), aic_tab$AIC[aic_tab$model == "M0"], 2),
  cmp_row("National M2 AIC", LOC, py("M2", "AIC"), aic_tab$AIC[aic_tab$model == "M2"], 2),
  cmp_row("National dAIC (M0 - M2)", LOC,
          py("M0", "AIC") - py("M2", "AIC"),
          aic_tab$AIC[aic_tab$model == "M0"] - aic_tab$AIC[aic_tab$model == "M2"], 2),
  cmp_row("National M0 negative log-likelihood", LOC, py("M0", "nll"), fits$M0$nll, 2),
  cmp_row("National M2 negative log-likelihood", LOC, py("M2", "nll"), fits$M2$nll, 2),
  cmp_row("National M2 smoothed psi 2004", LOC, py_traj$psi_M2_smoothed[1], tj$M2$sm04, 5),
  cmp_row("National M2 smoothed psi 2024", LOC, py_traj$psi_M2_smoothed[NPRIM], tj$M2$sm24, 5),
  cmp_row("National M2 smoothed change (per cent)", LOC,
          100 * (py_traj$psi_M2_smoothed[NPRIM] - py_traj$psi_M2_smoothed[1]) /
            py_traj$psi_M2_smoothed[1], tj$M2$chg_sm, 1),
  cmp_row("National M2 marginal psi 2004", LOC, py_traj$psi_M2_marginal[1], tj$M2$marg04, 3),
  cmp_row("National M2 marginal psi 2024", LOC, py_traj$psi_M2_marginal[NPRIM], tj$M2$marg24, 3),
  cmp_row("National M2 marginal change (per cent)", LOC,
          100 * (py_traj$psi_M2_marginal[NPRIM] - py_traj$psi_M2_marginal[1]) /
            py_traj$psi_M2_marginal[1], tj$M2$chg_marg, 1),
  cmp_row("National frame size (cells)", LOC, 628, length(B$frame), 0))
cmp$script <- "R08_colext_national.R"

cat("\n-- Comparison with the Python engine --\n")
print(cmp[, c("quantity", "python_value", "r_value", "abs_diff", "verdict")],
      row.names = FALSE, digits = 8)

## Maximum absolute deviation across the whole 21-year trajectory.
dev_sm <- max(abs(tj$M2$smoothed - py_traj$psi_M2_smoothed))
dev_mg <- max(abs(tj$M2$projected - py_traj$psi_M2_marginal))
cat(sprintf("\nMaximum absolute deviation over the whole trajectory: smoothed %.3e, marginal %.3e\n",
            dev_sm, dev_mg))

## ---- 5. Write ------------------------------------------------------------
utils::write.csv(aic_tab,  file.path(OUT, "S9_national_colext_aic.csv"), row.names = FALSE)
utils::write.csv(traj_tab, file.path(OUT, "S9_national_colext_trajectory.csv"), row.names = FALSE)
utils::write.csv(conv,     file.path(OUT, "S9_national_colext_convergence.csv"), row.names = FALSE)
utils::write.csv(cmp,      file.path(OUT, "CMP_B_national.csv"), row.names = FALSE)

cat(sprintf("\nRun time %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
cat("R08 complete.\n")
