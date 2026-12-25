## ---------------------------------------------------------------------------
## R29_national_focal_excluded.R
##
## WHAT IT DOES
##   Supports the correction of 25 December 2026 (see README.md at the top of
##   the repository).
##
##   Section S1 of the Supplementary Material says that the two community
##   wildlife survey datasets deposited by the authors of the focal paper were
##   excluded from every independent reanalysis.  The national
##   colonisation-extinction fits (R08, R10, R11) and the 116-cell South East
##   Coast (Victoria) fit (R11) include them: build_panel() in R07 drops them
##   by default for the New South Wales scope only.
##
##   This script refits those models with the two datasets included, as
##   published, and excluded, as Section S1 states, and writes both side by
##   side.  It changes no published output.
##
##   Parts
##     1. Dates of the records in the two datasets.
##     2. The national M2 fit under the four frame rules, included and excluded.
##     3. Cells detected in 2004, by state, included and excluded.
##     4. A block bootstrap of the excluded national fit (>=2-year frame), with
##        the same resampling rule and seeds as R11.
##     5. The South East Coast (Victoria) fit on both frames, with the survey
##        detections included and excluded.  This separates the effect of the
##        four extra cells from the effect of the survey records.
##
## CHECK
##   The "included" rows must equal the published values in
##   outputs/T_S9_1_S9_2_frame_sensitivity.csv.  The script stops if they do
##   not.
##
## READS   data/records_with_cells_allyears.csv
##         data/effort_cellyear.csv
##         data/national_cell_divisions.csv
##         data/ms_cell_state_catchment.csv
##         outputs/T_S9_1_S9_2_frame_sensitivity.csv   (written by R10)
##         code/R07_colext_helpers.R
## WRITES  outputs/S1_focal_record_dates.csv
##         outputs/S9_national_focal_excluded.csv
##         outputs/S9_national_2004_detections_by_state.csv
##         outputs/S9_secvic_focal_decomposition.csv
## SUPPORTS  the correction to Supplementary Sections S1, S2 and S9
##           (Tables S2.1, S9.1, S9.3 and S9.4).
##
## INTERPRETATION
##   Neither national value is an estimate of change in platypus occupancy.
##   Recording effort rose steeply over 2004-2024 (Section S5).
##
## SEEDS   Bootstrap replicate r uses set.seed(10000 + r), as in R11, so the
##         result does not depend on the number of cores.  The asymptotic
##         intervals use set.seed(42), as in R07.
## REPLICATES  REPLY_NBOOT_TOTAL, default 2,000.  Cores: REPLY_CORES, default
##         the number of physical cores less two, and no more than 12.
## RUNTIME about 8 minutes on 12 cores; most of it is the bootstrap.
##
## PATHS   Working directory must be the package root.  No setwd().
## ---------------------------------------------------------------------------

source(file.path("code", "R07_colext_helpers.R"))

DATA <- "data"; OUT <- "outputs"
t_start <- Sys.time()

envint <- function(nm, default) {
  v <- Sys.getenv(nm, unset = "")
  if (nzchar(v)) as.integer(v) else default
}
N_BOOT <- envint("REPLY_NBOOT_TOTAL", 2000L)
BOOT_SEED_BASE <- 10000L
phys  <- parallel::detectCores(logical = FALSE)
CORES <- envint("REPLY_CORES",
                if (is.na(phys)) 1L else max(1L, min(12L, phys - 2L)))

recs <- utils::read.csv(file.path(DATA, "records_with_cells_allyears.csv"),
                        stringsAsFactors = FALSE)
eff  <- utils::read.csv(file.path(DATA, "effort_cellyear.csv"),
                        stringsAsFactors = FALSE)
div  <- utils::read.csv(file.path(DATA, "national_cell_divisions.csv"),
                        stringsAsFactors = FALSE)
st   <- utils::read.csv(file.path(DATA, "ms_cell_state_catchment.csv"),
                        stringsAsFactors = FALSE)
recs$ds <- ifelse(is.na(recs$datasetName), "", recs$datasetName)

## ---- 1. Dates of the records in the two datasets --------------------------
cat("=== 1. RECORDS IN THE TWO COMMUNITY WILDLIFE SURVEY DATASETS ===\n")
dates <- do.call(rbind, lapply(FOCAL_DATASETS, function(nm) {
  d <- recs[recs$ds == nm, ]
  data.frame(datasetName = nm, records = nrow(d),
             year_field_blank = sum(is.na(d$year)),
             eventDate_blank = sum(is.na(d$eventDate) | !nzchar(d$eventDate)),
             in_2004_2024_by_eventDate = sum(d$yr >= 2004 & d$yr <= 2024),
             dated_2004 = sum(d$yr == 2004),
             stringsAsFactors = FALSE)
}))
print(dates, row.names = FALSE)

## ---- helpers --------------------------------------------------------------
fit_row <- function(B, frame, rule, focal) {
  f <- fit_colext_ms(make_umf(B), "M2")
  if (!f$converged) stop("R29: M2 did not converge for ", frame, "/", rule, "/", focal)
  tj <- traj(f$fm); ci <- mc_change_ci(f$fm)
  data.frame(frame = frame, rule = rule, focal_datasets = focal,
             n_cells = nrow(B$y), detected_2004 = sum(B$y[, 1]),
             naive_2004 = as.numeric(B$naive[1]),
             naive_2024 = as.numeric(B$naive[NPRIM]),
             marg_psi04 = tj$marg04, marg_psi24 = tj$marg24,
             chg_marg_pct = tj$chg_marg,
             asymp_marg_lo = ci$chg_lo, asymp_marg_hi = ci$chg_hi,
             sm_psi04 = tj$sm04, sm_psi24 = tj$sm24, chg_sm_pct = tj$chg_sm,
             M2_AIC = f$fm@AIC, stringsAsFactors = FALSE)
}

## ---- 2. National fits, four frame rules -----------------------------------
cat("\n=== 2. NATIONAL M2 FIT, DATASETS INCLUDED (PUBLISHED) AND EXCLUDED ===\n")
RULES <- c("ge1", "ge2", "ge3", "early")
nat <- list(); panels <- list()
for (rl in RULES) for (fc in c("included", "excluded")) {
  B <- build_panel(recs, eff, "national", rule = rl,
                   drop_focal = (fc == "excluded"))
  panels[[paste(rl, fc)]] <- B
  nat[[paste(rl, fc)]] <- fit_row(B, "national", rl, fc)
}
nat <- do.call(rbind, nat); rownames(nat) <- NULL
show <- c("rule", "focal_datasets", "n_cells", "detected_2004", "chg_marg_pct",
          "asymp_marg_lo", "asymp_marg_hi", "chg_sm_pct", "M2_AIC")
print(nat[, show], row.names = FALSE, digits = 5)

pub <- utils::read.csv(file.path(OUT, "T_S9_1_S9_2_frame_sensitivity.csv"),
                       stringsAsFactors = FALSE)
pub <- pub[pub$scope == "national", ]
inc <- nat[nat$focal_datasets == "included", ]
pub <- pub[match(inc$rule, pub$rule), ]
gap <- c(max(abs(inc$n_cells - pub$n_cells)),
         max(abs(inc$chg_marg_pct - pub$chg_marg_pct)),
         max(abs(inc$chg_sm_pct - pub$chg_sm_pct)),
         max(abs(inc$M2_AIC - pub$M2_AIC)))
if (anyNA(gap) || any(gap > c(0, 0.005, 0.005, 0.005)))
  stop("R29: the 'included' fits do not reproduce the published national rows.")
cat(sprintf("CHECK: 'included' rows equal the published rows (largest gaps: cells %g, marginal %.1e, smoothed %.1e, AIC %.1e)\n",
            gap[1], gap[2], gap[3], gap[4]))

## ---- 3. Cells detected in 2004, by state ----------------------------------
cat("\n=== 3. CELLS DETECTED IN 2004, BY STATE (>=2-YEAR FRAME) ===\n")
state_of <- function(cells) {
  s <- st$state[match(cells, st$cell_id)]
  ifelse(is.na(s) | !nzchar(s), "cell centre outside every state", s)
}
by_state <- function(B) table(state_of(B$frame[B$y[, 1] == 1]))
a <- by_state(panels[["ge2 included"]]); b <- by_state(panels[["ge2 excluded"]])
k <- union(names(a), names(b))
get0n <- function(x) { v <- as.integer(x[k]); v[is.na(v)] <- 0L; v }
states <- data.frame(state = k, included = get0n(a), excluded = get0n(b),
                     stringsAsFactors = FALSE)
states <- states[order(-states$included), ]
states <- rbind(states, data.frame(state = "total", included = sum(states$included),
                                   excluded = sum(states$excluded)))
print(states, row.names = FALSE)

## ---- 4. Block bootstrap of the excluded national fit ----------------------
cat(sprintf("\n=== 4. BLOCK BOOTSTRAP, NATIONAL, DATASETS EXCLUDED (%d replicates, %d cores) ===\n",
            N_BOOT, CORES))
B <- panels[["ge2 excluded"]]
one_rep <- function(r) {
  n <- nrow(B$y)
  set.seed(BOOT_SEED_BASE + r)
  idx <- sample.int(n, n, replace = TRUE)
  y <- B$y[idx, , drop = FALSE]; rownames(y) <- NULL
  umf <- unmarked::unmarkedMultFrame(
    y = y, numPrimary = NPRIM,
    obsCovs = data.frame(log_effort = as.vector(t(B$logeff[idx, , drop = FALSE]))))
  fm <- try(suppressWarnings(unmarked::colext(
    ~1, ~1, ~1, ~log_effort, data = umf, method = "BFGS", se = FALSE,
    control = CTRL)), silent = TRUE)
  if (inherits(fm, "try-error") || fm@opt$convergence != 0L)
    return(c(NA_real_, NA_real_))
  tj <- traj(fm)
  c(tj$chg_marg, tj$chg_sm)
}
cl <- parallel::makeCluster(CORES)
invisible(parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(unmarked))))
parallel::clusterExport(cl, c("B", "BOOT_SEED_BASE", "NPRIM", "CTRL", "traj"))
boot <- do.call(rbind, parallel::parLapplyLB(cl, seq_len(N_BOOT), one_rep))
parallel::stopCluster(cl)
ok <- stats::complete.cases(boot)
q2 <- function(v) unname(stats::quantile(v, c(0.025, 0.975)))
bm <- q2(boot[ok, 1]); bs <- q2(boot[ok, 2])
cat(sprintf("converged %d of %d; marginal 95%% [%+.2f, %+.2f]; smoothed 95%% [%+.2f, %+.2f]\n",
            sum(ok), N_BOOT, bm[1], bm[2], bs[1], bs[2]))

nat$n_boot <- NA_integer_
nat$boot_marg_lo <- nat$boot_marg_hi <- nat$boot_sm_lo <- nat$boot_sm_hi <- NA_real_
i <- which(nat$rule == "ge2" & nat$focal_datasets == "excluded")
nat$n_boot[i] <- sum(ok)
nat[i, c("boot_marg_lo", "boot_marg_hi", "boot_sm_lo", "boot_sm_hi")] <- c(bm, bs)
## The published interval for the included fit is in T_S9_3_S9_4_bootstrap_cis.csv.

## ---- 5. South East Coast (Victoria) ---------------------------------------
cat("\n=== 5. SOUTH EAST COAST (VICTORIA): FOUR EXTRA CELLS OR THE SURVEY RECORDS? ===\n")
sv   <- div$cell_id[div$division == "South East Coast (Victoria)"]
P116 <- build_panel(recs, eff, "national", rule = "ge2", cell_subset = sv,
                    drop_focal = FALSE)
P112 <- build_panel(recs, eff, "national", rule = "ge2", cell_subset = sv,
                    drop_focal = TRUE)
stopifnot(all(P112$frame %in% P116$frame))
extra <- setdiff(P116$frame, P112$frame)

## The 116-cell frame with only the detections that are not survey records.
d1 <- build_panel(recs, eff, "national", rule = "ge1", cell_subset = P116$frame,
                  drop_focal = TRUE)
P116x <- P116
P116x$y[] <- 0L
P116x$y[match(d1$frame, P116$frame), ] <- d1$y
P116x$naive <- colMeans(P116x$y)

sec <- rbind(fit_row(P112, "112 cells", "ge2", "excluded"),
             fit_row(P116x, "116 cells", "ge2", "excluded"),
             fit_row(subset_panel(P116, P112$frame), "112 cells", "ge2", "included"),
             fit_row(P116, "116 cells", "ge2", "included"))
sec$published_row <- c("Tables S9.3 and S9.4, 112 cells", "", "",
                       "Tables S9.3 and S9.4, 116 cells")
print(sec[, c("frame", show[-1])], row.names = FALSE, digits = 4)
cat("States of the four extra cells: ",
    paste(sprintf("%s (%d)", names(table(state_of(extra))), table(state_of(extra))),
          collapse = ", "), "\n", sep = "")

## ---- 6. Write -------------------------------------------------------------
utils::write.csv(dates, file.path(OUT, "S1_focal_record_dates.csv"), row.names = FALSE)
utils::write.csv(nat, file.path(OUT, "S9_national_focal_excluded.csv"), row.names = FALSE)
utils::write.csv(states, file.path(OUT, "S9_national_2004_detections_by_state.csv"),
                 row.names = FALSE)
utils::write.csv(sec, file.path(OUT, "S9_secvic_focal_decomposition.csv"),
                 row.names = FALSE)
cat(sprintf("\nRun time %.1f min\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
cat("R29 complete.\n")
