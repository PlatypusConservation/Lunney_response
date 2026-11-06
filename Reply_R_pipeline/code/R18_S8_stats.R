## =====================================================================
## R18_S8_stats.R
##
## What it does : the Section S8 test statistics on the corrected,
##                2006-only selection -- the cell-coverage chi-square
##                tests and their east:inland ratios, the record-share
##                chi-square, the frame-wide coverage, and the range-mask
##                class counts.  Port of
##                analysis/coverage_2006_S8_stats_R2.py.
##
## Reads  : data/records_with_cells_allyears.csv
##          data/ms_cell_state_catchment.csv
##          data/nsw_cells.csv
##          data/range_mask_cells.csv
## Writes : outputs/S8_stats.csv          (one row per quantity)
##          outputs/S8_stats_chisq_conventions.csv
## Supports: Supplementary Section S8 (the two chi-square tests, the
##           coverage ratios, the mask class counts).
## Run time: a few seconds.
## Determinism: nothing stochastic; no seed required.
##
## PATH ASSUMPTION: the working directory is the package root.
##
## ---------------------------------------------------------------------
## CONTINUITY CORRECTION -- a defect in the Python, and the convention
## adopted here
## ---------------------------------------------------------------------
## Verification of the Python found the two families of 2x2 test being
## reported on different conventions: the cell-coverage tests (288.3 and
## 316.8) carry Yates' continuity correction, while the record-share
## statistic quoted in S8 (0.28) does not.  Mixing conventions inside one
## section is indefensible whichever convention is right, so R fixes it.
##
## CONVENTION ADOPTED HERE: Yates' continuity correction is applied to
## EVERY 2x2 test in Section S8.
##   Why this one and not the uncorrected alternative:
##     (a) it leaves the two coverage statistics, which are already in the
##         submitted manuscript and in the deposited Python output, at
##         288.3 and 316.8 -- so the correction of the defect moves one
##         number rather than three;
##     (b) it is the default of scipy.stats.chi2_contingency and of R's
##         own stats::chisq.test for 2x2 tables, so the deposit agrees
##         with what a reader gets by running either language's default;
##     (c) it is conservative: for the record-share test, where the whole
##         point is that no difference is detectable, the conservative
##         statistic is the honest one to quote.
## BOTH values are computed, printed and written for every test, so the
## effect of the convention is visible in the deposit and any reader can
## check it.  Where a PRINTED number moves it is flagged below.
##
## Effect on the printed numbers, at the precision Section S8 prints:
##   cell-coverage chi-square, 2006   : 288.3 corrected / 291.0 uncorrected
##   cell-coverage chi-square, pooled : 316.8 corrected / 319.5 uncorrected
##   record-share chi-square          : 0.28 corrected / 0.31 uncorrected
##                                      (p 0.60 / 0.58)
## All three printed values therefore move if the convention is flipped,
## which is why the choice is stated rather than left implicit.  Note
## that the deposited Python (coverage_2006_S8_stats_R2.py) in fact passed
## correction=True on both families, so its OUTPUT files are already
## consistent; the inconsistency lay in the earlier, undeposited
## derivation of the record-share test and in the Python docstrings, which
## claimed the correction for only one of the two.  R makes the treatment
## explicit and auditable in
## outputs/S8_stats_chisq_conventions.csv.
## British/Australian spelling throughout.
## =====================================================================

source(file.path("code", "R15_coverage_common.R"))

led <- new_ledger()
cat("\n=== R18  Section S8 test statistics (2006 survey) ===\n")

## The convention this deposit adopts. Change to FALSE only deliberately.
YATES <- TRUE

chi2 <- function(m) {
  a <- suppressWarnings(stats::chisq.test(m, correct = TRUE))
  b <- suppressWarnings(stats::chisq.test(m, correct = FALSE))
  list(stat = if (YATES) unname(a$statistic) else unname(b$statistic),
       p    = if (YATES) a$p.value else b$p.value,
       stat_yates = unname(a$statistic), p_yates = a$p.value,
       stat_plain = unname(b$statistic), p_plain = b$p.value)
}
conv <- list()
record_conv <- function(name, k, printed_dp) {
  conv[[length(conv) + 1]] <<- data.frame(
    test = name,
    chisq_yates = round(k$stat_yates, 4), p_yates = signif(k$p_yates, 4),
    chisq_uncorrected = round(k$stat_plain, 4),
    p_uncorrected = signif(k$p_plain, 4),
    convention_adopted = if (YATES) "Yates" else "uncorrected",
    printed_dp = printed_dp,
    printed_value_moves_if_convention_flipped =
      sprintf(paste0("%.", printed_dp, "f"), k$stat_yates) !=
      sprintf(paste0("%.", printed_dp, "f"), k$stat_plain),
    stringsAsFactors = FALSE)
}

## ---------------------------------------------------------------- inputs
recs       <- load_records()
cells      <- load_cells()
nsw_cells  <- load_nsw_cells()
cell_class <- load_range_mask()

inframe <- cells[cells$cell_id %in% nsw_cells, ]
cell_region <- stats::setNames(classify_region(inframe$lon, inframe$lat),
                               inframe$cell_id)
ids <- as.integer(names(cell_region))

r <- recs[!is.na(recs$lon) & !is.na(recs$lat), ]
r$reg <- classify_region(r$lon, r$lat)

## ---- 1. cell-coverage chi-square ---------------------------------------
cat("\n1. CELL COVERAGE BY REGION\n")
for (i in 1:2) {
  label <- c("2006 survey only", "pooled (both surveys)")[i]
  sel <- if (i == 1) r[r$datasetName == SURVEY_2006, ] else r[r$datasetName %in% FOCAL_ALL, ]
  tag <- if (i == 1) "2006" else "pooled"
  covered <- unique(as.integer(sel$cell_id[sel$cell_id %in% nsw_cells]))
  cnt <- function(keep) {
    sapply(c("coastal_east", "inland_west"), function(reg) {
      cl <- ids[keep & cell_region == reg]
      c(covered = sum(cl %in% covered), total = length(cl))
    })
  }
  allnsw <- cnt(rep(TRUE, length(ids)))
  core   <- cnt(cell_class[as.character(ids)] == "core")
  m <- matrix(c(allnsw["covered", "coastal_east"],
                allnsw["total", "coastal_east"] - allnsw["covered", "coastal_east"],
                allnsw["covered", "inland_west"],
                allnsw["total", "inland_west"] - allnsw["covered", "inland_west"]),
              nrow = 2, byrow = TRUE)
  k <- chi2(m); record_conv(sprintf("cell coverage, %s", tag), k, 1L)
  pe  <- 100 * allnsw["covered", "coastal_east"] / allnsw["total", "coastal_east"]
  pi_ <- 100 * allnsw["covered", "inland_west"] / allnsw["total", "inland_west"]
  pic <- 100 * core["covered", "inland_west"] / core["total", "inland_west"]
  ledger_add(led, sprintf("cells covered, %s / all NSW frame", tag),
             sprintf("%d of 957", length(covered)),
             sprintf("%.1f per cent", 100 * length(covered) / 957))
  ledger_add(led, sprintf("contingency east covered/not, %s", tag),
             sprintf("%d/%d", m[1, 1], m[1, 2]),
             sprintf("%.1f per cent covered", pe))
  ledger_add(led, sprintf("contingency inland covered/not, %s", tag),
             sprintf("%d/%d", m[2, 1], m[2, 2]),
             sprintf("%.1f per cent covered", pi_))
  ledger_add(led, sprintf("cell-coverage chi-square (df 1), %s", tag),
             sprintf("%.1f", k$stat),
             sprintf("p = %.3g; Yates' correction applied", k$p))
  ledger_add(led, sprintf("cell-coverage chi-square, uncorrected, %s", tag),
             sprintf("%.1f", k$stat_plain),
             sprintf("p = %.3g; reported for transparency, not quoted", k$p_plain))
  ledger_add(led, sprintf("east:inland coverage ratio, all-NSW, %s", tag),
             sprintf("%.2f", pe / pi_), "")
  ledger_add(led, sprintf("east:inland coverage ratio, in-range core only, %s", tag),
             sprintf("%.2f", pe / pic),
             sprintf("inland core-only coverage %.1f per cent", pic))
}

## ---- 2. record-share chi-square ----------------------------------------
## Selection, stated explicitly because it was documented nowhere: the
## 2006 survey records that are EITHER labelled stateProvince "New South
## Wales" OR fall inside the 957-cell frame; the comparison pool is the
## non-focal Atlas records inside the 957-cell frame.
cat("\n2. RECORD SHARE, 2006 SURVEY AGAINST THE BROADER ATLAS POOL\n")
sel06 <- r[r$datasetName == SURVEY_2006 &
           (r$stateProvince %in% "New South Wales" | r$cell_id %in% nsw_cells), ]
pool  <- r[!(r$datasetName %in% FOCAL_ALL) & r$cell_id %in% nsw_cells, ]
m <- matrix(c(sum(sel06$reg == "coastal_east"), sum(sel06$reg == "inland_west"),
              sum(pool$reg  == "coastal_east"), sum(pool$reg  == "inland_west")),
            nrow = 2, byrow = TRUE)
k <- chi2(m); record_conv("record share, 2006 survey vs Atlas pool", k, 2L)
ledger_add(led, "2006 survey NSW records", nrow(sel06),
           sprintf("eastern share %.1f per cent", 100 * m[1, 1] / nrow(sel06)))
ledger_add(led, "non-focal Atlas pool, 957-cell frame", nrow(pool),
           sprintf("eastern share %.1f per cent", 100 * m[2, 1] / nrow(pool)))
ledger_add(led, "record-share chi-square (df 1)", sprintf("%.2f", k$stat),
           sprintf("p = %.2f; Yates' correction applied", k$p))
ledger_add(led, "record-share chi-square, uncorrected",
           sprintf("%.2f", k$stat_plain),
           sprintf("p = %.2f; reported for transparency, not quoted", k$p_plain))

## ---- 3. the range mask --------------------------------------------------
cat("\n3. THE RANGE MASK\n")
n_inland_all  <- sum(cell_region == "inland_west")
n_inland_core <- sum(cell_region == "inland_west" &
                     cell_class[as.character(ids)] == "core")
n_east <- sum(cell_region == "coastal_east")
ledger_add(led, "inland cells removed by the core-only mask",
           n_inland_all - n_inland_core,
           sprintf("%d -> %d", n_inland_all, n_inland_core))
ledger_add(led, "inland share of in-range (core-only) NSW cells",
           sprintf("%.1f per cent", 100 * n_inland_core / (n_inland_core + n_east)),
           sprintf("%d of %d", n_inland_core, n_inland_core + n_east))
tabcls <- table(cell_class[as.character(ids)])
ledger_add(led, "range-mask classes over the 957-cell frame",
           paste(sprintf("%s %d", names(tabcls), as.integer(tabcls)), collapse = ", "),
           "core / excluded / marginal")

## ------------------------------------------------------------------ write
convdf <- do.call(rbind, conv)
cat("\nCONTINUITY-CORRECTION AUDIT (both conventions, every 2x2 test)\n")
print(convdf, row.names = FALSE)
utils::write.csv(ledger_df(led), p_out("S8_stats.csv"), row.names = FALSE)
utils::write.csv(convdf, p_out("S8_stats_chisq_conventions.csv"), row.names = FALSE)
cat("\nwrote outputs/S8_stats.csv, outputs/S8_stats_chisq_conventions.csv\n")
cat("R18 done.\n")
