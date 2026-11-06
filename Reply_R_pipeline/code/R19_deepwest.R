## =====================================================================
## R19_deepwest.R
##
## What it does : counts the 2006 community wildlife survey records in the
##                deep inland west (west of 146 degrees E) that fall
##                inside the in-range New South Wales frame -- the "eight
##                records" of Supplementary Section S8 -- and lists them
##                one by one so the count can be inspected.
##                Port of analysis/coverage_2006_deepwest_R2.py.
##
## Reads  : data/records_with_cells_allyears.csv
##          data/nsw_cells.csv
##          data/range_mask_cells.csv
## Writes : outputs/S8_deepwest_146E.csv       (one row per selection x
##                                              threshold x frame stage)
##          outputs/S8_deepwest_records.csv    (the records themselves)
## Supports: Supplementary Section S8, the deep-inland-west sentence.
## Run time: a few seconds.
## Determinism: nothing stochastic; no seed required.
##
## PATH ASSUMPTION: the working directory is the package root.
##
## DEFINITION (unchanged from the Python, which recovered it from
## analysis/RANGEMASK_RESULTS.md).  A record counts if all three hold:
##   1. it belongs to the 2006 community wildlife survey deposit, i.e.
##        datasetName == "Dan Lunney's Community Wildlife Survey"
##      -- the corrected, 2006-only selection of R17, which drops the 810
##      records of the 2019-21 Community Wildlife Survey that postdate the
##      1987-2006 comparison entirely;
##   2. its longitude is west of 146 degrees E (lon < 146.0);
##   3. its cell falls inside the 957-cell New South Wales modelling frame
##      AND that cell is in range, i.e. its class in range_mask_cells.csv
##      is not "excluded".
## The published pooled two-survey selection is computed alongside,
## because the figure that appeared in the submitted Supplementary -- nine
## records -- was computed on it.  A 145 degrees E variant is reported as
## a sensitivity only; it is quoted nowhere in the manuscript.
##
## British/Australian spelling throughout.
## =====================================================================

source(file.path("code", "R15_coverage_common.R"))

cat("\n=== R19  Deep inland west (< 146 deg E), 2006 survey ===\n\n")

recs       <- load_records()
nsw_cells  <- load_nsw_cells()
cell_class <- load_range_mask()

cat(sprintf("frame cells in nsw_cells.csv      : %d\n", length(nsw_cells)))
cat(sprintf("cells classified in range_mask    : %d (core %d, marginal %d, excluded %d)\n",
            length(cell_class), sum(cell_class == "core"),
            sum(cell_class == "marginal"), sum(cell_class == "excluded")))

THRESHOLDS <- c(146.0, 145.0)
selections <- list(
  list(label = "2006 survey only (corrected)",
       sel = recs[recs$datasetName == SURVEY_2006, ]),
  list(label = "published pooled (both surveys)",
       sel = recs[recs$datasetName %in% FOCAL_ALL, ]))

rows <- list(); kept <- NULL
for (s in selections) {
  sel <- s$sel[!is.na(s$sel$lon) & !is.na(s$sel$lat), ]
  for (thr in THRESHOLDS) {
    west    <- sel[sel$lon < thr, ]
    inframe <- west[west$cell_id %in% nsw_cells, ]
    cls     <- cell_class[as.character(inframe$cell_id)]
    inrange <- inframe[!is.na(cls) & cls != "excluded", ]
    core    <- inframe[!is.na(cls) & cls == "core", ]
    stages <- list("all NSW records" = west,
                   "in the 957-cell frame" = inframe,
                   "in frame AND in range (S8 definition)" = inrange,
                   "in frame AND core only" = core)
    for (nm in names(stages)) {
      d <- stages[[nm]]
      rows[[length(rows) + 1]] <- data.frame(
        selection = s$label, lon_threshold_degE = thr, frame_stage = nm,
        n_records = nrow(d), n_cells = length(unique(d$cell_id)),
        stringsAsFactors = FALSE)
    }
    if (startsWith(s$label, "2006") && thr == 146.0) kept <- inrange
  }
}
out <- do.call(rbind, rows)
cat("\nDEEP INLAND WEST RECORD COUNTS\n")
print(out, row.names = FALSE)

n06  <- out$n_records[startsWith(out$selection, "2006") &
                      out$lon_threshold_degE == 146 &
                      startsWith(out$frame_stage, "in frame AND in range")]
npub <- out$n_records[startsWith(out$selection, "published") &
                      out$lon_threshold_degE == 146 &
                      startsWith(out$frame_stage, "in frame AND in range")]
ncore06 <- out$n_records[startsWith(out$selection, "2006") &
                         out$lon_threshold_degE == 146 &
                         out$frame_stage == "in frame AND core only"]
cat(sprintf("\nS8 HEADLINE: the deep inland west (< 146 deg E) holds %d 2006 survey records ",
            n06))
cat("within the in-range frame.\n")
cat(sprintf("             all %d are in CORE range: %s\n", n06,
            if (ncore06 == n06) "YES" else "NO"))
cat(sprintf("             (published pooled selection gave %d; the difference is the %d records of the 2019-21 deposit.)\n",
            npub, npub - n06))
cat(sprintf("             S8 says 'eight': %s\n",
            if (n06 == 8) "MATCHES" else "DOES NOT MATCH"))

kept <- kept[order(kept$lon), c("datasetName", "eventDate", "year",
                                "stateProvince", "lat", "lon", "cell_id")]
kept$mask_class <- cell_class[as.character(kept$cell_id)]
cat(sprintf("\nTHE %d RECORDS\n", nrow(kept)))
print(kept, row.names = FALSE)

utils::write.csv(out,  p_out("S8_deepwest_146E.csv"), row.names = FALSE)
utils::write.csv(kept, p_out("S8_deepwest_records.csv"), row.names = FALSE)
cat("\nwrote outputs/S8_deepwest_146E.csv, outputs/S8_deepwest_records.csv\n")
cat("R19 done.\n")
