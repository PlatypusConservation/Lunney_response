## ---------------------------------------------------------------------------
## R07_colext_helpers.R
##
## WHAT IT DOES
##   Shared utilities for the R port of the multi-season (colonisation-
##   extinction) occupancy analyses of the AZ26036 Reply (Bino & Hawke).
##   Builds the detection and log-effort panels exactly as the Python engine
##   in analysis/common.py + analysis/rob_common.py does, and fits the same
##   two models with unmarked::colext using a deterministic multi-start.
##
## READS   nothing on its own; the build functions take file paths.
## WRITES  nothing on its own.
## SUPPORTS  Supplementary S9 (Tables S9.1-S9.4) and the national colext
##           validation contrast.
## RUNTIME  negligible (library load only).
##
## PATHS   The working directory is assumed to be the package root, i.e. the
##         folder that contains code/, data/, outputs/, figures/ and ref/.
##         Every path is built with file.path(); no absolute path, no setwd().
## ---------------------------------------------------------------------------

suppressPackageStartupMessages(library(unmarked))

YEARS  <- 2004:2024
NPRIM  <- length(YEARS)

## The two focal-author community-survey deposits that are excluded from the
## New South Wales detection history (they are retained in the national frame,
## exactly as in analysis/rob_common.py and analysis/fit_nsw.py).
FOCAL_DATASETS <- c("Dan Lunney's Community Wildlife Survey",
                    "2019-21 Community Wildlife Survey")

## --------------------------------------------------------------------------
## build_panel()
##
## Reproduces analysis/rob_common.py::build_matrices().
##
##   records_csv  records_with_cells_allyears.csv (one row per cleaned record,
##                with cell_id, yr, datasetName)
##   effort_csv   effort_cellyear.csv (cell_id, year, n_effort)
##   scope        "national" (all deposits retained) or "nsw" (focal deposits
##                dropped and cells restricted to the New South Wales set)
##   nsw_cells    integer vector of New South Wales cell ids (scope = "nsw")
##   rule         "ge1" | "ge2" | "ge3" | "early"
##   cell_subset  optional further restriction of the candidate cells
##
## Returns list(frame, y, logeff, naive).
##
## SPECIFICATION NOTES (these are the points a careless port gets wrong)
##   * One secondary occasion per primary period: y is n_cells x 21, entries
##     0/1, never NA.  A cell-year with no visit is an OBSERVED non-detection,
##     not a missing value.
##   * The effort covariate is log1p(n_effort) on the RAW count; a cell-year
##     absent from effort_cellyear.csv gets n_effort = 0, hence log_effort = 0.
##     The covariate is NOT standardised.
##   * Frame membership is decided on distinct detection-YEARS within
##     2004-2024 (or, for "early", within 2004-2010), after de-duplicating on
##     (cell_id, year).
## --------------------------------------------------------------------------
## records_csv / effort_csv may each be a file path or an already-read data
## frame (so a sensitivity loop reads the 3 MB record file only once).
build_panel <- function(records_csv, effort_csv, scope = c("national", "nsw"),
                        nsw_cells = NULL, rule = "ge2", cell_subset = NULL,
                        drop_focal = NULL) {

  scope <- match.arg(scope)
  stopifnot(rule %in% c("ge1", "ge2", "ge3", "early"))
  ## The New South Wales pipeline always drops the focal deposits; the national
  ## pipeline always keeps them.  drop_focal overrides that default, which is
  ## what the published 112-cell South East Coast (Victoria) frame needs (it
  ## comes from the drainage-division records file, which is focal-excluded).
  if (is.null(drop_focal)) drop_focal <- (scope == "nsw")

  recs <- if (is.data.frame(records_csv)) records_csv else
    utils::read.csv(records_csv, stringsAsFactors = FALSE)
  eff  <- if (is.data.frame(effort_csv)) effort_csv else
    utils::read.csv(effort_csv, stringsAsFactors = FALSE)

  ## window and valid-cell filter (mirrors rob_common.build_matrices)
  d <- recs[!is.na(recs$yr) & recs$yr >= min(YEARS) & recs$yr <= max(YEARS) &
              !is.na(recs$cell_id) & recs$cell_id > 0, , drop = FALSE]

  if (drop_focal) {
    ds <- ifelse(is.na(d$datasetName), "", d$datasetName)
    d  <- d[!(ds %in% FOCAL_DATASETS), , drop = FALSE]
  }
  if (scope == "nsw") {
    stopifnot(!is.null(nsw_cells))
    d  <- d[d$cell_id %in% nsw_cells, , drop = FALSE]
  }
  if (!is.null(cell_subset)) d <- d[d$cell_id %in% cell_subset, , drop = FALSE]

  ## one row per (cell, year) detection
  det <- unique(data.frame(cell_id = as.integer(d$cell_id),
                           yr      = as.integer(d$yr)))

  ## frame membership: distinct detection-years
  if (rule == "early") {
    de <- det[det$yr >= 2004 & det$yr <= 2010, , drop = FALSE]
    ny <- table(de$cell_id)
    thr <- 1L
  } else {
    ny  <- table(det$cell_id)
    thr <- c(ge1 = 1L, ge2 = 2L, ge3 = 3L)[[rule]]
  }
  frame <- sort(as.integer(names(ny)[ny >= thr]))

  ci <- match(det$cell_id, frame)
  yi <- match(det$yr, YEARS)
  keep <- !is.na(ci) & !is.na(yi)

  n <- length(frame)
  y <- matrix(0L, nrow = n, ncol = NPRIM,
              dimnames = list(as.character(frame), as.character(YEARS)))
  y[cbind(ci[keep], yi[keep])] <- 1L

  ## effort
  eff <- eff[!is.na(eff$cell_id) & !is.na(eff$year), , drop = FALSE]
  ec <- match(eff$cell_id, frame); ey <- match(eff$year, YEARS)
  kp <- !is.na(ec) & !is.na(ey)
  e <- matrix(0, nrow = n, ncol = NPRIM)
  e[cbind(ec[kp], ey[kp])] <- eff$n_effort[kp]

  list(frame = frame, y = y, logeff = log1p(e),
       naive = colMeans(y))
}

## --------------------------------------------------------------------------
## subset_panel() -- restrict an existing panel to a set of cells, preserving
## the frame rule that produced it (used for the drainage-division fits).
## --------------------------------------------------------------------------
subset_panel <- function(B, cells) {
  k <- B$frame %in% cells
  list(frame = B$frame[k],
       y = B$y[k, , drop = FALSE],
       logeff = B$logeff[k, , drop = FALSE],
       naive = colMeans(B$y[k, , drop = FALSE]))
}

## --------------------------------------------------------------------------
## make_umf() -- unmarkedMultFrame with one secondary occasion per primary.
##   obsCovs must be in site-major order (site 1 years 1..T, site 2 ...),
##   hence as.vector(t(.)).
## --------------------------------------------------------------------------
make_umf <- function(B) {
  unmarked::unmarkedMultFrame(
    y = B$y,
    obsCovs = data.frame(log_effort = as.vector(t(B$logeff))),
    numPrimary = NPRIM)
}

## --------------------------------------------------------------------------
## colext_starts() -- deterministic multi-start seeds.
##
##   Parameter order in unmarked::colext is
##       psi (logit), colonisation gamma (logit), extinction epsilon (logit),
##       detection intercept, [detection log-effort slope]
##   which is the same order as the Python parameter vector, so the Python
##   seeds transfer directly.  Seed 1 is unmarked's own default (all zeros);
##   seed 2 is the Python base seed; seeds 3-5 are deterministic jitters of it
##   (set.seed(2024)).  Reporting which seed wins is part of the convergence
##   diagnostic.
## --------------------------------------------------------------------------
colext_starts <- function(model = c("M0", "M2"), seed = 2024L) {
  model <- match.arg(model)
  base  <- if (model == "M0") c(2, -2, -2, 0) else c(2, -2, -2, -1, 0.5)
  npar  <- length(base)
  set.seed(seed)
  jit <- lapply(1:3, function(i) base + stats::rnorm(npar, 0, 0.8))
  c(list(rep(0, npar), base), jit)
}

## --------------------------------------------------------------------------
## fit_colext_ms() -- multi-start unmarked::colext fit with explicit
## convergence reporting.  Returns the best fit plus a diagnostic data frame.
## --------------------------------------------------------------------------
## The optimiser protocol mirrors analysis/common.py::fit_colext(): a
## quasi-Newton pass from each start, then a simplex polish from the best
## quasi-Newton solution, keeping whichever has the lower negative
## log-likelihood.  This is a like-for-like optimisation protocol, NOT a
## tuning of R towards the Python answer: without the polish, unmarked's
## default BFGS stopping rule leaves the New South Wales M2 fit about 1e-5
## short of the optimum, which moves psi(2024) in the fourth decimal place.
CTRL <- list(maxit = 10000L, reltol = 1e-14)

.colext1 <- function(umf, pform, start, method = "BFGS") {
  try(suppressWarnings(
    unmarked::colext(psiformula = ~1, gammaformula = ~1,
                     epsilonformula = ~1, pformula = pform,
                     data = umf, starts = start, method = method,
                     se = TRUE, control = CTRL)), silent = TRUE)
}

fit_colext_ms <- function(umf, model = c("M0", "M2"), seed = 2024L,
                          polish = TRUE, quiet = TRUE) {
  model <- match.arg(model)
  pform <- if (model == "M0") ~1 else ~log_effort
  starts <- colext_starts(model, seed)

  fits <- vector("list", length(starts))
  diag <- data.frame(start = seq_along(starts), stage = "BFGS",
                     nll = NA_real_, convergence = NA_integer_,
                     se_ok = NA, error = "", stringsAsFactors = FALSE)

  for (i in seq_along(starts)) {
    fm <- .colext1(umf, pform, starts[[i]])
    if (inherits(fm, "try-error")) {
      diag$error[i] <- substr(as.character(fm), 1, 60); next
    }
    fits[[i]] <- fm
    diag$nll[i] <- fm@negLogLike
    diag$convergence[i] <- fm@opt$convergence
    se <- try(sqrt(diag(vcov(fm))), silent = TRUE)
    diag$se_ok[i] <- !inherits(se, "try-error") && all(is.finite(se))
  }

  ok <- which(!is.na(diag$nll) & diag$convergence == 0L)
  if (!length(ok)) ok <- which(!is.na(diag$nll))
  if (!length(ok)) stop("colext: every start failed for model ", model)
  best <- ok[which.min(diag$nll[ok])]
  bfgs_spread <- diff(range(diag$nll[ok]))

  ## simplex polish from the best quasi-Newton solution
  polished <- FALSE
  if (polish) {
    fp <- .colext1(umf, pform, unname(coef(fits[[best]])), method = "Nelder-Mead")
    if (!inherits(fp, "try-error")) {
      sep <- try(sqrt(diag(vcov(fp))), silent = TRUE)
      diag <- rbind(diag, data.frame(
        start = NA_integer_, stage = "Nelder-Mead polish",
        nll = fp@negLogLike, convergence = fp@opt$convergence,
        se_ok = !inherits(sep, "try-error") && all(is.finite(sep)),
        error = "", stringsAsFactors = FALSE))
      if (fp@negLogLike < fits[[best]]@negLogLike &&
          fp@opt$convergence == 0L) {
        fits[[length(fits) + 1L]] <- fp
        best <- length(fits); polished <- TRUE
      }
    }
  }

  fmb <- fits[[best]]
  seb <- try(sqrt(diag(vcov(fmb))), silent = TRUE)
  if (!quiet) print(diag)
  list(fm = fmb, best_start = best, polished = polished, diag = diag,
       nll = fmb@negLogLike,
       converged = isTRUE(fmb@opt$convergence == 0L),
       se_ok = !inherits(seb, "try-error") && all(is.finite(seb)),
       nll_spread = bfgs_spread)
}

## --------------------------------------------------------------------------
## traj() -- smoothed (empirical-Bayes forward-backward) and projected
## (marginal recursion) occupancy trajectories, plus percentage change.
## These are the exact analogues of common.py::smoothed_trajectory() and
## common.py::psi_trajectory().
## --------------------------------------------------------------------------
traj <- function(fm) {
  sm <- unmarked::smoothed(fm)["occupied", ]
  pr <- unmarked::projected(fm)["occupied", ]
  list(smoothed = as.numeric(sm), projected = as.numeric(pr),
       sm04 = as.numeric(sm[1]), sm24 = as.numeric(sm[NPRIM]),
       marg04 = as.numeric(pr[1]), marg24 = as.numeric(pr[NPRIM]),
       chg_sm   = 100 * (sm[NPRIM] - sm[1]) / sm[1],
       chg_marg = 100 * (pr[NPRIM] - pr[1]) / pr[1])
}

## --------------------------------------------------------------------------
## marginal_from_par() -- the marginal psi recursion from a raw parameter
## vector on the logit scale (psi1, gamma, epsilon, ...).  Used by the
## parametric Monte Carlo confidence intervals.
## --------------------------------------------------------------------------
marginal_from_par <- function(par) {
  psi <- numeric(NPRIM)
  psi[1] <- stats::plogis(par[1])
  g <- stats::plogis(par[2]); e <- stats::plogis(par[3])
  for (t in 2:NPRIM) psi[t] <- psi[t - 1] * (1 - e) + (1 - psi[t - 1]) * g
  psi
}

## --------------------------------------------------------------------------
## mc_change_ci() -- parametric Monte Carlo 95% interval for the percentage
## change in the marginal trajectory, drawing from the asymptotic MVN of the
## MLE (the R analogue of the numerical-Hessian + Cholesky draw in
## analysis/fit_nsw.py).  Seed 42, 4,000 draws, matching the Python.
## --------------------------------------------------------------------------
mc_change_ci <- function(fm, nsim = 4000L, seed = 42L) {
  b <- coef(fm); V <- vcov(fm)
  set.seed(seed)
  L <- try(chol(V), silent = TRUE)
  Z <- matrix(stats::rnorm(nsim * length(b)), nsim, length(b))
  draws <- if (inherits(L, "try-error")) {
    sweep(Z * rep(sqrt(pmax(diag(V), 0)), each = nsim), 2, b, "+")
  } else {
    sweep(Z %*% L, 2, b, "+")
  }
  p1 <- stats::plogis(draws[, 1]); g <- stats::plogis(draws[, 2])
  e  <- stats::plogis(draws[, 3])
  psi <- matrix(p1, nsim, NPRIM)
  for (t in 2:NPRIM) psi[, t] <- psi[, t - 1] * (1 - e) + (1 - psi[, t - 1]) * g
  chg <- 100 * (psi[, NPRIM] - psi[, 1]) / psi[, 1]
  list(chg_lo = unname(stats::quantile(chg, 0.025)),
       chg_hi = unname(stats::quantile(chg, 0.975)),
       chg_mean = mean(chg),
       psi04_lo = unname(stats::quantile(psi[, 1], 0.025)),
       psi04_hi = unname(stats::quantile(psi[, 1], 0.975)),
       psi24_lo = unname(stats::quantile(psi[, NPRIM], 0.025)),
       psi24_hi = unname(stats::quantile(psi[, NPRIM], 0.975)))
}

## --------------------------------------------------------------------------
## verdict() -- comparison verdict at the precision the manuscript prints.
##   digits = number of decimal places the manuscript carries for the quantity.
## --------------------------------------------------------------------------
##   digits = decimal places the manuscript carries; or set sig = n to compare
##   at n significant figures instead (the right rule for a p-value).
verdict <- function(py, r, digits = NULL, sig = NULL) {
  if (is.na(py) || is.na(r)) return("NO-PYTHON-VALUE")
  if (isTRUE(all.equal(py, r, tolerance = 1e-12))) return("MATCHES")
  same <- if (!is.null(sig)) signif(py, sig) == signif(r, sig)
          else round(py, digits) == round(r, digits)
  if (same) "DIFFERS-IMMATERIAL" else "DIFFERS-MATERIAL"
}

## Append one row to the running comparison table.
cmp_row <- function(name, location, py, r, digits = NULL, sig = NULL) {
  data.frame(quantity = name, manuscript_location = location,
             python_value = py, r_value = r,
             abs_diff = if (is.na(py)) NA_real_ else r - py,
             rel_diff_pct = if (is.na(py) || py == 0) NA_real_
                            else 100 * (r - py) / abs(py),
             printed_dp = if (is.null(sig)) as.character(digits)
                          else paste0(sig, " sig. fig."),
             verdict = verdict(py, r, digits, sig),
             stringsAsFactors = FALSE)
}
