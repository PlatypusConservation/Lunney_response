## ---------------------------------------------------------------------------
## R10_frame_sensitivity.R
##
## WHAT IT DOES
##   Frame-rule sensitivity analysis for the colonisation-extinction model.
##   Re-fits M2 (detection ~ log recording effort, constant dynamics) for the
##   national and New South Wales scopes under four frame-definition rules:
##     ge1    cells detected in >=1 distinct year, 2004-2024
##     ge2    cells detected in >=2 distinct years  (the published rule)
##     ge3    cells detected in >=3 distinct years
##     early  cells detected in >=1 year within 2004-2010, then evaluated
##            over the full 2004-2024 window
##   Reports n cells, naive occupancy, marginal and smoothed psi at the two
##   endpoints, the percentage change and the M2 AIC, and compares every cell
##   against the deposited Python table row by row.
##
## READS   data/records_with_cells_allyears.csv
##         data/effort_cellyear.csv
##         data/nsw_cells.csv
##         ref/colext_frame_sensitivity_R2.csv  (Python)
##         code/R07_colext_helpers.R
## WRITES  outputs/T_S9_1_S9_2_frame_sensitivity.csv
##         outputs/S9_frame_sensitivity_convergence.csv
##         outputs/CMP_B_frame_sensitivity.csv
## SUPPORTS  Supplementary Tables S9.1 (national) and S9.2 (New South Wales).
## RUNTIME  about 90 seconds.
##
## PATHS   Working directory must be the package root.  No setwd().
## ---------------------------------------------------------------------------

source(file.path("code", "R07_colext_helpers.R"))

DATA <- "data"; OUT <- "outputs"; REF <- "ref"
dir.create(OUT, showWarnings = FALSE)

t_start <- Sys.time()

recs <- utils::read.csv(file.path(DATA, "records_with_cells_allyears.csv"),
                        stringsAsFactors = FALSE)
eff  <- utils::read.csv(file.path(DATA, "effort_cellyear.csv"),
                        stringsAsFactors = FALSE)
nsw_cells <- utils::read.csv(file.path(DATA, "nsw_cells.csv"))$cell_id

RULES <- data.frame(
  rule = c("ge1", "ge2", "ge3", "early"),
  desc = c(">=1 detection-year", ">=2 detection-years (current)",
           ">=3 detection-years", "early-window 2004-2010 fixed"),
  stringsAsFactors = FALSE)

cat("=== FRAME-RULE SENSITIVITY (unmarked::colext, M2) ===\n")

rows <- list(); convs <- list()
for (sc in c("national", "nsw")) {
  for (k in seq_len(nrow(RULES))) {
    rl <- RULES$rule[k]
    B <- build_panel(recs, eff, scope = sc,
                     nsw_cells = if (sc == "nsw") nsw_cells else NULL, rule = rl)
    f <- fit_colext_ms(make_umf(B), "M2")
    tj <- traj(f$fm)
    if (!f$converged) warning(sc, "/", rl, ": M2 did NOT converge.")
    rows[[paste(sc, rl)]] <- data.frame(
      scope = sc, rule = rl, desc = RULES$desc[k], n_cells = length(B$frame),
      naive04 = as.numeric(B$naive[1]), naive24 = as.numeric(B$naive[NPRIM]),
      marg_psi04 = tj$marg04, marg_psi24 = tj$marg24, chg_marg_pct = tj$chg_marg,
      sm_psi04 = tj$sm04, sm_psi24 = tj$sm24, chg_sm_pct = tj$chg_sm,
      M2_AIC = f$fm@AIC, converged = f$converged, se_ok = f$se_ok,
      nll = f$nll, stringsAsFactors = FALSE)
    d <- f$diag; d$scope <- sc; d$rule <- rl
    convs[[paste(sc, rl)]] <- d[, c("scope", "rule", "start", "stage", "nll",
                                    "convergence", "se_ok", "error")]
    cat(sprintf("[%-8s] %-6s n=%4d  marg %.3f->%.3f (%+.1f%%)  sm %.3f->%.3f (%+.1f%%)  AIC %.1f  converged=%s\n",
                sc, rl, length(B$frame), tj$marg04, tj$marg24, tj$chg_marg,
                tj$sm04, tj$sm24, tj$chg_sm, f$fm@AIC, f$converged))
  }
}
res  <- do.call(rbind, rows);  rownames(res) <- NULL
conv <- do.call(rbind, convs); rownames(conv) <- NULL

## ---- Row-by-row comparison against the Python table -----------------------
py <- utils::read.csv(file.path(REF, "colext_frame_sensitivity_R2.csv"),
                      stringsAsFactors = FALSE)

## The deposited table is rounded: 3 decimal places for psi, 1 for percentage
## change and AIC.  Compare at exactly that precision.
FIELDS <- list(
  n_cells      = list(dp = 0, lab = "n cells"),
  naive04      = list(dp = 3, lab = "naive psi 2004"),
  naive24      = list(dp = 3, lab = "naive psi 2024"),
  marg_psi04   = list(dp = 3, lab = "marginal psi 2004"),
  marg_psi24   = list(dp = 3, lab = "marginal psi 2024"),
  chg_marg_pct = list(dp = 1, lab = "marginal change (per cent)"),
  sm_psi04     = list(dp = 3, lab = "smoothed psi 2004"),
  sm_psi24     = list(dp = 3, lab = "smoothed psi 2024"),
  chg_sm_pct   = list(dp = 1, lab = "smoothed change (per cent)"),
  M2_AIC       = list(dp = 1, lab = "M2 AIC"))

cmp <- list()
for (i in seq_len(nrow(res))) {
  j <- which(py$scope == res$scope[i] & py$rule == res$rule[i])
  stopifnot(length(j) == 1L)
  for (fn in names(FIELDS)) {
    loc <- if (res$scope[i] == "national") "Supplementary Table S9.1"
           else "Supplementary Table S9.2"
    cmp[[length(cmp) + 1L]] <- cmp_row(
      sprintf("Frame sensitivity %s/%s: %s", res$scope[i], res$rule[i],
              FIELDS[[fn]]$lab),
      loc, py[[fn]][j], res[[fn]][i], FIELDS[[fn]]$dp)
  }
}
cmp <- do.call(rbind, cmp); cmp$script <- "R10_frame_sensitivity.R"

cat("\n-- Row-by-row comparison against colext_frame_sensitivity_R2.csv --\n")
cat(sprintf("Cells compared: %d.  MATCHES %d, DIFFERS-IMMATERIAL %d, DIFFERS-MATERIAL %d\n",
            nrow(cmp), sum(cmp$verdict == "MATCHES"),
            sum(cmp$verdict == "DIFFERS-IMMATERIAL"),
            sum(cmp$verdict == "DIFFERS-MATERIAL")))
bad <- cmp[cmp$verdict == "DIFFERS-MATERIAL", ]
if (nrow(bad)) {
  cat("\nCells that differ at the printed precision:\n")
  print(bad[, c("quantity", "python_value", "r_value", "abs_diff")],
        row.names = FALSE, digits = 8)
} else {
  cat("Every cell of Tables S9.1 and S9.2 reproduces at the printed precision.\n")
}

cat("\n-- R frame-sensitivity table --\n")
print(res[, c("scope", "rule", "n_cells", "marg_psi04", "marg_psi24",
              "chg_marg_pct", "sm_psi04", "sm_psi24", "chg_sm_pct", "M2_AIC",
              "converged")], row.names = FALSE, digits = 5)

utils::write.csv(res,  file.path(OUT, "T_S9_1_S9_2_frame_sensitivity.csv"), row.names = FALSE)
utils::write.csv(conv, file.path(OUT, "S9_frame_sensitivity_convergence.csv"), row.names = FALSE)
utils::write.csv(cmp,  file.path(OUT, "CMP_B_frame_sensitivity.csv"), row.names = FALSE)

cat(sprintf("\nRun time %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
cat("R10 complete.\n")
