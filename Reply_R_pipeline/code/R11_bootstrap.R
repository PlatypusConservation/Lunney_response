## ---------------------------------------------------------------------------
## R11_bootstrap.R
##
## WHAT IT DOES
##   Non-parametric block bootstrap for the colonisation-extinction fits.
##   Whole CELLS (entire 21-year detection and effort histories) are resampled
##   with replacement, M2 is refitted, and the percentage change in marginal
##   and smoothed occupancy is recomputed.  Four focal fits, all on the
##   published >=2-detection-year rule:
##     national     628 cells, all drainage divisions, focal deposits retained
##     nsw          241 cells, focal deposits excluded
##     secvic       116 cells, South East Coast (Victoria) rebuild
##                  (full national records intersected with the division)
##     secvic112    112 cells, the published South East Coast (Victoria) frame
##                  (division records file, focal deposits excluded)
##   Also recomputes the asymptotic parametric Monte Carlo interval on the
##   identical matrices, for the like-for-like contrast the table reports.
##
## READS   data/records_with_cells_allyears.csv
##         data/effort_cellyear.csv
##         data/nsw_cells.csv
##         data/national_cell_divisions.csv
##         ref/colext_bootstrap_cis_R2.csv  (Python)
##         code/R07_colext_helpers.R
## WRITES  outputs/T_S9_3_S9_4_bootstrap_cis.csv
##         outputs/S9_bootstrap_replicates.csv     (every replicate)
##         outputs/S9_bootstrap_stability.csv      (split-half Monte Carlo error)
##         outputs/CMP_B_bootstrap.csv
## SUPPORTS  Supplementary Tables S9.3 (marginal scale) and S9.4 (smoothed
##           scale).
##
## REPLICATES AND SEED
##   N_BOOT_TOTAL replicates are drawn per scope; replicate r uses
##   set.seed(BOOT_SEED_BASE + r), so the draw is deterministic and independent
##   of the order in which replicates are evaluated or of any parallelism.
##   The headline interval uses the FIRST N_BOOT_REPORT = 250 replicates, which
##   is the replicate count of the deposited Python table.  The remaining
##   replicates give a split-half estimate of the Monte Carlo error, which is
##   what separates a real R-versus-Python difference from resampling noise
##   (R and Python cannot draw the same resamples: the random number
##   generators are unrelated).
##   Both counts are overridable from the environment for a quick check:
##     REPLY_NBOOT_TOTAL, REPLY_NBOOT_REPORT, REPLY_CORES
##
##   DEPOSITED SETTING.  reproduce.R runs this script with
##     REPLY_NBOOT_TOTAL=2000  REPLY_NBOOT_REPORT=2000
##     REPLY_DEEP_SCOPES=national,nsw,secvic,secvic112  REPLY_NBOOT_DEEP=2000
##   so every one of the four scopes carries a 2,000-replicate interval and the
##   deposited tables are internally consistent.  The defaults below (500 / 250)
##   are the quick-check settings and reproduce the earlier 250-replicate,
##   Python-protocol-matched comparison.
##
##   DEEP RUN.  A 250-replicate percentile is a poor estimator in the extreme
##   tail, and for two of the four fits it is not stable enough to settle
##   whether the interval spans zero.  Setting REPLY_DEEP_SCOPES to a
##   comma-separated list of scopes re-runs those scopes to
##   REPLY_NBOOT_DEEP replicates (default 2,000) and writes the result to
##   outputs/S9_bootstrap_deep.csv.  Replicate r still uses
##   set.seed(BOOT_SEED_BASE + r), so a deep run is a strict superset of a
##   shallow one and nothing already computed changes.
##
## RUNTIME  About 16 minutes for the default 500 replicates per scope on two
##          cores (about 8 minutes for 250).  On Windows the parallel backend
##          falls back to serial evaluation, so allow roughly twice as long.
##
## PATHS   Working directory must be the package root.  No setwd().
## ---------------------------------------------------------------------------

source(file.path("code", "R07_colext_helpers.R"))

DATA <- "data"; OUT <- "outputs"; REF <- "ref"
dir.create(OUT, showWarnings = FALSE)

envint <- function(nm, default) {
  v <- Sys.getenv(nm, unset = "")
  if (nzchar(v)) as.integer(v) else default
}
N_BOOT_TOTAL  <- envint("REPLY_NBOOT_TOTAL", 500L)
N_BOOT_REPORT <- envint("REPLY_NBOOT_REPORT", 250L)
BOOT_SEED_BASE <- 10000L
DEEP_SCOPES <- Sys.getenv("REPLY_DEEP_SCOPES", unset = "")
DEEP_SCOPES <- if (nzchar(DEEP_SCOPES))
  trimws(strsplit(DEEP_SCOPES, ",", fixed = TRUE)[[1]]) else character(0)
N_BOOT_DEEP <- envint("REPLY_NBOOT_DEEP", 2000L)
CORES <- envint("REPLY_CORES",
                if (.Platform$OS.type == "unix")
                  max(1L, parallel::detectCores(logical = FALSE)) else 1L)

stopifnot(N_BOOT_REPORT <= N_BOOT_TOTAL)

t_start <- Sys.time()
cat("=== BLOCK BOOTSTRAP OF THE COLEXT PERCENTAGE CHANGE ===\n")
cat(sprintf("Replicates per scope: %d (headline interval uses the first %d)\n",
            N_BOOT_TOTAL, N_BOOT_REPORT))
cat(sprintf("Seed: replicate r uses set.seed(%d + r).  Cores: %d\n",
            BOOT_SEED_BASE, CORES))

## ---- 1. The four focal panels --------------------------------------------
recs <- utils::read.csv(file.path(DATA, "records_with_cells_allyears.csv"),
                        stringsAsFactors = FALSE)
eff  <- utils::read.csv(file.path(DATA, "effort_cellyear.csv"))
nsw_cells <- utils::read.csv(file.path(DATA, "nsw_cells.csv"))$cell_id
div  <- utils::read.csv(file.path(DATA, "national_cell_divisions.csv"),
                        stringsAsFactors = FALSE)
secvic <- div$cell_id[div$division == "South East Coast (Victoria)"]

panels <- list(
  national  = build_panel(recs, eff, "national", rule = "ge2"),
  nsw       = build_panel(recs, eff, "nsw", nsw_cells = nsw_cells, rule = "ge2"),
  secvic    = build_panel(recs, eff, "national", rule = "ge2",
                          cell_subset = secvic, drop_focal = FALSE),
  secvic112 = build_panel(recs, eff, "national", rule = "ge2",
                          cell_subset = secvic, drop_focal = TRUE))

LABELS <- c(national  = "National (628-cell, all divs)",
            nsw       = "NSW (241-cell)",
            secvic    = "South East Coast (Victoria) (116-cell)",
            secvic112 = "South East Coast (Victoria) published 112-cell frame")

for (s in names(panels))
  cat(sprintf("  %-10s %4d cells\n", s, length(panels[[s]]$frame)))

## ---- 2. One bootstrap replicate ------------------------------------------
## Only point estimates are needed, so the replicate fits ask for no standard
## errors.  Two deterministic starts are tried and the better kept.
BOOT_STARTS <- list(c(0, 0, 0, 0, 0), c(2, -2, -2, -1, 0.5))

fit_rep <- function(y, le) {
  rownames(y) <- NULL
  umf <- unmarked::unmarkedMultFrame(
    y = y, obsCovs = data.frame(log_effort = as.vector(t(le))),
    numPrimary = NPRIM)
  best <- NULL
  for (st in BOOT_STARTS) {
    fm <- try(suppressWarnings(unmarked::colext(
      ~1, ~1, ~1, ~log_effort, data = umf, starts = st, method = "BFGS",
      se = FALSE, control = CTRL)), silent = TRUE)
    if (inherits(fm, "try-error")) next
    if (fm@opt$convergence != 0L) next
    if (is.null(best) || fm@negLogLike < best@negLogLike) best <- fm
  }
  if (is.null(best)) return(NULL)
  best
}

one_rep <- function(scope, r) {
  B <- panels[[scope]]
  n <- nrow(B$y)
  set.seed(BOOT_SEED_BASE + r)
  idx <- sample.int(n, n, replace = TRUE)
  fm <- fit_rep(B$y[idx, , drop = FALSE], B$logeff[idx, , drop = FALSE])
  if (is.null(fm)) return(data.frame(scope = scope, rep = r, ok = FALSE,
                                     chg_marg = NA_real_, chg_sm = NA_real_,
                                     marg04 = NA_real_, marg24 = NA_real_,
                                     sm04 = NA_real_, sm24 = NA_real_,
                                     nll = NA_real_))
  tj <- try(traj(fm), silent = TRUE)
  if (inherits(tj, "try-error")) return(data.frame(scope = scope, rep = r,
                                                   ok = FALSE, chg_marg = NA_real_,
                                                   chg_sm = NA_real_, marg04 = NA_real_,
                                                   marg24 = NA_real_, sm04 = NA_real_,
                                                   sm24 = NA_real_, nll = NA_real_))
  data.frame(scope = scope, rep = r, ok = TRUE,
             chg_marg = tj$chg_marg, chg_sm = tj$chg_sm,
             marg04 = tj$marg04, marg24 = tj$marg24,
             sm04 = tj$sm04, sm24 = tj$sm24, nll = fm@negLogLike)
}

runner <- function(X, FUN) {
  if (.Platform$OS.type == "unix" && CORES > 1L)
    parallel::mclapply(X, FUN, mc.cores = CORES, mc.preschedule = TRUE)
  else lapply(X, FUN)
}

## ---- 3. Point fits and asymptotic intervals ------------------------------
cat("\n-- Point fits (M2) --\n")
point <- list()
for (s in names(panels)) {
  f <- fit_colext_ms(make_umf(panels[[s]]), "M2")
  tj <- traj(f$fm); ci <- mc_change_ci(f$fm)
  if (!f$converged) warning(s, ": point M2 fit did NOT converge.")
  point[[s]] <- list(fit = f, traj = tj, ci = ci)
  cat(sprintf("  %-10s n=%3d AIC %.3f  marg %.3f->%.3f (%+.1f%%)  sm chg %+.1f%%  asymptotic 95%% [%+.1f, %+.1f]  converged=%s\n",
              s, length(panels[[s]]$frame), f$fm@AIC, tj$marg04, tj$marg24,
              tj$chg_marg, tj$chg_sm, ci$chg_lo, ci$chg_hi, f$converged))
}

## ---- 4. Bootstrap ---------------------------------------------------------
cat("\n-- Bootstrap --\n")
reps <- list()
for (s in names(panels)) {
  t0 <- Sys.time()
  out <- runner(seq_len(N_BOOT_TOTAL), function(r) one_rep(s, r))
  reps[[s]] <- do.call(rbind, out)
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("  %-10s %d replicates, %d converged (%.1f per cent), %.0f s (%.2f s per replicate)\n",
              s, N_BOOT_TOTAL, sum(reps[[s]]$ok),
              100 * mean(reps[[s]]$ok), el, el / N_BOOT_TOTAL))
}
repl <- do.call(rbind, reps); rownames(repl) <- NULL

q2 <- function(v) unname(stats::quantile(v, c(0.025, 0.975), na.rm = TRUE))

## ---- 5. Table S9.3 / S9.4 -------------------------------------------------
rows <- list(); stab <- list()
for (s in names(panels)) {
  d  <- reps[[s]][reps[[s]]$ok, ]
  dh <- d[d$rep <= N_BOOT_REPORT, ]                 # protocol-matched subset
  cm <- q2(dh$chg_marg); cs <- q2(dh$chg_sm)
  p  <- point[[s]]
  rows[[s]] <- data.frame(
    fit = LABELS[[s]], scope = s, n_cells = length(panels[[s]]$frame),
    n_boot = nrow(dh),
    marg_psi04 = round(p$traj$marg04, 3), marg_psi24 = round(p$traj$marg24, 3),
    chg_marg_pct = round(p$traj$chg_marg, 1),
    asymp_chg_lo = round(p$ci$chg_lo, 1), asymp_chg_hi = round(p$ci$chg_hi, 1),
    boot_chg_lo = round(cm[1], 2), boot_chg_hi = round(cm[2], 2),
    boot_chg_median = round(stats::median(dh$chg_marg), 1),
    spans_zero_marg = (cm[1] < 0 && cm[2] > 0),
    chg_sm_pct = round(p$traj$chg_sm, 1),
    boot_chg_sm_lo = round(cs[1], 2), boot_chg_sm_hi = round(cs[2], 2),
    spans_zero_sm = (cs[1] < 0 && cs[2] > 0),
    converged_point = p$fit$converged,
    boot_convergence_pct = round(100 * mean(reps[[s]]$ok), 1),
    stringsAsFactors = FALSE)

  ## Split-half Monte Carlo error.  When the headline interval uses fewer
  ## replicates than were drawn, the halves are "the replicates the headline
  ## used" against "the rest".  When the headline uses every replicate drawn
  ## (the deposited setting, 2,000 of 2,000), split the draw down the middle
  ## instead, so the diagnostic still says something.
  if (N_BOOT_REPORT < N_BOOT_TOTAL) {
    h1 <- d[d$rep <= N_BOOT_REPORT, ]
    h2 <- d[d$rep > N_BOOT_REPORT, ]
  } else {
    .half <- N_BOOT_TOTAL %/% 2L
    h1 <- d[d$rep <= .half, ]
    h2 <- d[d$rep > .half, ]
  }
  a1 <- q2(h1$chg_marg); a2 <- if (nrow(h2) > 20) q2(h2$chg_marg) else c(NA, NA)
  aa <- q2(d$chg_marg)
  stab[[s]] <- data.frame(
    scope = s, n_half = c(nrow(h1), nrow(h2)), half = c("first", "second"),
    chg_lo = c(a1[1], a2[1]), chg_hi = c(a1[2], a2[2]),
    all_reps = nrow(d), all_chg_lo = aa[1], all_chg_hi = aa[2],
    stringsAsFactors = FALSE)
}
res  <- do.call(rbind, rows);  rownames(res) <- NULL
stab <- do.call(rbind, stab); rownames(stab) <- NULL

cat("\n-- Tables S9.3 and S9.4 (R) --\n")
print(res[, c("fit", "n_boot", "marg_psi04", "marg_psi24", "chg_marg_pct",
              "asymp_chg_lo", "asymp_chg_hi", "boot_chg_lo", "boot_chg_hi",
              "boot_chg_median", "spans_zero_marg", "chg_sm_pct",
              "boot_chg_sm_lo", "boot_chg_sm_hi", "spans_zero_sm")],
      row.names = FALSE)

cat("\n-- Split-half Monte Carlo error of the 250-replicate bootstrap interval --\n")
print(stab, row.names = FALSE, digits = 4)

## ---- 6. Optional deep run for the knife-edge scopes -----------------------
if (length(DEEP_SCOPES)) {
  ## "all" is a convenience for every fitted scope.
  if (identical(tolower(DEEP_SCOPES), "all")) DEEP_SCOPES <- names(panels)
  bad <- setdiff(DEEP_SCOPES, names(panels))
  if (length(bad)) stop("Unknown scope(s) in REPLY_DEEP_SCOPES: ",
                        paste(bad, collapse = ", "),
                        ".  Valid scopes: ", paste(names(panels), collapse = ", "),
                        ", or \"all\".")
  cat(sprintf("\n-- Deep run: %s to %d replicates --\n",
              paste(DEEP_SCOPES, collapse = ", "), N_BOOT_DEEP))
  deep <- list()
  for (s_ in DEEP_SCOPES) {
    have <- reps[[s_]]
    todo <- setdiff(seq_len(N_BOOT_DEEP), have$rep)
    t0 <- Sys.time()
    extra <- if (length(todo))
      do.call(rbind, runner(todo, function(r) one_rep(s_, r))) else NULL
    all_ <- rbind(have, extra)
    all_ <- all_[order(all_$rep), ]
    d <- all_[all_$ok, ]
    cm <- q2(d$chg_marg); cs <- q2(d$chg_sm)
    ## how stable is the interval? five disjoint 400-replicate blocks
    nb <- floor(nrow(d) / 5)
    blk <- t(vapply(0:4, function(b)
      q2(d$chg_marg[(b * nb + 1):((b + 1) * nb)]), numeric(2)))
    deep[[s_]] <- data.frame(
      scope = s_, n_boot = nrow(d),
      boot_chg_lo = cm[1], boot_chg_hi = cm[2],
      boot_chg_median = stats::median(d$chg_marg),
      spans_zero_marg = (cm[1] < 0 && cm[2] > 0),
      boot_chg_sm_lo = cs[1], boot_chg_sm_hi = cs[2],
      spans_zero_sm = (cs[1] < 0 && cs[2] > 0),
      block_lo_sd = stats::sd(blk[, 1]), block_hi_sd = stats::sd(blk[, 2]),
      block_hi_min = min(blk[, 2]), block_hi_max = max(blk[, 2]),
      stringsAsFactors = FALSE)
    cat(sprintf("  %-10s %d replicates in %.0f s: [%+.2f, %+.2f] spans zero = %s; over five disjoint %d-replicate blocks the upper bound ranges %+.2f to %+.2f\n",
                s_, nrow(d),
                as.numeric(difftime(Sys.time(), t0, units = "secs")),
                cm[1], cm[2], (cm[1] < 0 && cm[2] > 0), nb,
                min(blk[, 2]), max(blk[, 2])))
    repl <- rbind(repl[repl$scope != s_, ], all_)

    ## The reported table must not disagree with the deep run.  Where a scope
    ## has been taken to N_BOOT_DEEP, its row in Tables S9.3/S9.4 is rebuilt
    ## from the full replicate set rather than from the first N_BOOT_REPORT.
    k <- which(res$scope == s_)
    if (length(k) == 1L) {
      res$n_boot[k]            <- nrow(d)
      res$boot_chg_lo[k]       <- round(cm[1], 2)
      res$boot_chg_hi[k]       <- round(cm[2], 2)
      res$boot_chg_median[k]   <- round(stats::median(d$chg_marg), 1)
      res$spans_zero_marg[k]   <- (cm[1] < 0 && cm[2] > 0)
      res$boot_chg_sm_lo[k]    <- round(cs[1], 2)
      res$boot_chg_sm_hi[k]    <- round(cs[2], 2)
      res$spans_zero_sm[k]     <- (cs[1] < 0 && cs[2] > 0)
    }
  }
  cat("\nTables S9.3 and S9.4 rebuilt from the deep replicate sets.\n")
  deep <- do.call(rbind, deep); rownames(deep) <- NULL
  utils::write.csv(deep, file.path(OUT, "S9_bootstrap_deep.csv"), row.names = FALSE)
  cat("\n-- Deep-run table --\n"); print(deep, row.names = FALSE, digits = 4)
}

## ---- 7. Comparison --------------------------------------------------------
## Built AFTER the deep run, from the table that is written.  Built before it,
## a run with REPLY_NBOOT_REPORT below REPLY_NBOOT_DEEP would compare the
## short interval against Python and then publish the long one.
py <- utils::read.csv(file.path(REF, "colext_bootstrap_cis_R2.csv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
FIELDS <- list(
  marg_psi04      = list(dp = 3, lab = "marginal psi 2004"),
  marg_psi24      = list(dp = 3, lab = "marginal psi 2024"),
  chg_marg_pct    = list(dp = 1, lab = "marginal change (per cent)"),
  asymp_chg_lo    = list(dp = 1, lab = "asymptotic interval, lower"),
  asymp_chg_hi    = list(dp = 1, lab = "asymptotic interval, upper"),
  boot_chg_lo     = list(dp = 2, lab = "bootstrap interval, lower"),
  boot_chg_hi     = list(dp = 2, lab = "bootstrap interval, upper"),
  boot_chg_median = list(dp = 1, lab = "bootstrap median change"),
  chg_sm_pct      = list(dp = 1, lab = "smoothed change (per cent)"),
  boot_chg_sm_lo  = list(dp = 2, lab = "bootstrap smoothed interval, lower"),
  boot_chg_sm_hi  = list(dp = 2, lab = "bootstrap smoothed interval, upper"))

cmp <- list()
for (i in seq_len(nrow(res))) {
  j <- which(py$fit == res$fit[i]); stopifnot(length(j) == 1L)
  for (fn in names(FIELDS))
    cmp[[length(cmp) + 1L]] <- cmp_row(
      sprintf("Bootstrap %s: %s", res$scope[i], FIELDS[[fn]]$lab),
      "Supplementary Tables S9.3 / S9.4", py[[fn]][j], res[[fn]][i],
      FIELDS[[fn]]$dp)
  ## the logical "spans zero" verdicts, which is what the table is read for
  for (fn in c("spans_zero_marg", "spans_zero_sm"))
    cmp[[length(cmp) + 1L]] <- data.frame(
      quantity = sprintf("Bootstrap %s: %s", res$scope[i], fn),
      manuscript_location = "Supplementary Tables S9.3 / S9.4",
      python_value = as.numeric(tolower(as.character(py[[fn]][j])) == "true"),
      r_value = as.numeric(res[[fn]][i]),
      abs_diff = as.numeric(res[[fn]][i]) -
        as.numeric(tolower(as.character(py[[fn]][j])) == "true"),
      rel_diff_pct = NA_real_, printed_dp = 0L,
      verdict = if (as.numeric(res[[fn]][i]) ==
                    as.numeric(tolower(as.character(py[[fn]][j])) == "true"))
        "MATCHES" else "DIFFERS-MATERIAL",
      stringsAsFactors = FALSE)
}
cmp <- do.call(rbind, cmp); cmp$script <- "R11_bootstrap.R"

cat("\n-- Comparison against colext_bootstrap_cis_R2.csv --\n")
cat(sprintf("Cells compared: %d.  MATCHES %d, DIFFERS-IMMATERIAL %d, DIFFERS-MATERIAL %d\n",
            nrow(cmp), sum(cmp$verdict == "MATCHES"),
            sum(cmp$verdict == "DIFFERS-IMMATERIAL"),
            sum(cmp$verdict == "DIFFERS-MATERIAL")))
bad <- cmp[cmp$verdict == "DIFFERS-MATERIAL", ]
if (nrow(bad)) print(bad[, c("quantity", "python_value", "r_value", "abs_diff")],
                     row.names = FALSE, digits = 6)

utils::write.csv(res,  file.path(OUT, "T_S9_3_S9_4_bootstrap_cis.csv"), row.names = FALSE)
utils::write.csv(repl, file.path(OUT, "S9_bootstrap_replicates.csv"), row.names = FALSE)
utils::write.csv(stab, file.path(OUT, "S9_bootstrap_stability.csv"), row.names = FALSE)
utils::write.csv(cmp,  file.path(OUT, "CMP_B_bootstrap.csv"), row.names = FALSE)

cat(sprintf("\nRun time %.1f s (%.1f min)\n",
            as.numeric(difftime(Sys.time(), t_start, units = "secs")),
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
cat("R11 complete.\n")
