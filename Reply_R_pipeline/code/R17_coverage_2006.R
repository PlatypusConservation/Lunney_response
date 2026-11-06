## =====================================================================
## R17_coverage_2006.R
##
## What it does : the CORRECTED coverage build for Supplementary Section
##                S8 -- the replacement Tables S8.1 (cell coverage by
##                region) and S8.2 (per-catchment effort and 2006-survey
##                coverage), the northern Murray-Darling zone table, and
##                the coastal vs Murray-Darling group summary.
##                Port of analysis/coverage_2006_build_R2.py.
##
## Reads  : data/nsw_catchments_simplified.geojson   (deposited geometry)
##          data/ms_cell_state_catchment.csv
##          data/nsw_cells.csv
##          data/range_mask_cells.csv
##          data/records_with_cells_allyears.csv
##          data/effort_cellyear.csv
##          data/catchment_mask_class.csv
## Writes : outputs/T_S8_1_region_summary_2006.csv
##          outputs/T_S8_2_catchment_classes_2006.csv
##          outputs/S8_northern_mdb_2006.csv
##          outputs/S8_catchment_group_2006.csv
##          outputs/S8_coverage_2006_headline.csv
##          outputs/R20_console.txt  (via the caller, or read the CSVs)
## Supports: Supplementary Section S8, Tables S8.1 and S8.2; Figure 3
##           (which reads T_S8_2_catchment_classes_2006.csv).
## Run time: about 40 seconds, dominated by the point-in-polygon assignment.
## Determinism: nothing stochastic; no seed required.
##
## PATH ASSUMPTION: the working directory is the package root.  See
## code/R15_coverage_common.R.  No absolute paths, no setwd().
##
## ---------------------------------------------------------------------
## THE SELECTION RULE, AND WHY IT FILTERS ON THE SURVEY AND NOT ON THE
## SIGHTING DATE  (carried over verbatim in substance from
## analysis/coverage_2006_build_R2.py; the reasoning is the point of the
## correction and must travel with the code)
## ---------------------------------------------------------------------
## The published scripts selected the focal deposits as
##     {"Dan Lunney's Community Wildlife Survey",
##      "2019-21 Community Wildlife Survey"}
## over ALL years.  That pools two different surveys: 810 of the 3,433
## focal records (23.6 per cent) belong to the 2019-21 Community Wildlife
## Survey, which postdates the 1987-2006 comparison entirely.  Section S8
## and Figure 3 describe the coverage of the 2006 survey, so the 2019-21
## deposit must be dropped.
##
## SELECTION ADOPTED (filter on the SURVEY, not on the sighting date):
##     datasetName == "Dan Lunney's Community Wildlife Survey"
##     (equivalently, in the raw Atlas download,
##      dataResourceUid == "dr368" (NSW BioNet Atlas) AND datasetID == 65)
## In the raw download the two deposits separate cleanly on datasetID:
##     datasetID 65   -> Dan Lunney's Community Wildlife Survey  n = 2,623
##     datasetID 3504 -> 2019-21 Community Wildlife Survey       n =   810
##
## Within datasetID 65 every record shares the same provenance metadata
## (recordedBy 'UNK', catalogNumber 'WS-nnnnn', recordNumber 'Form: nnnnn',
## coordinateUncertaintyInMeters 10,000, one bibliographic-citation
## timestamp), and eventDate takes only nine values, dominated by two
## placeholders:
##     2004-07-01  n = 1,649   (Lunney et al. 2026: the paper "reports
##                              specifically on the Platypus for the 2
##                              years leading to 2006")
##     1980-01-01  n =   963   (sightings respondents dated to earlier years)
## 195 survey form numbers occur in BOTH date bins, and paired records
## sharing a form number lie a median of 1.4 km apart (random 1980/2004
## pairs: 347 km; 76 per cent of paired records within 25 km against 3 per
## cent at random).  The two date bins are therefore the same respondent
## forms reporting sightings of different vintages, not two surveys.
## Filtering on eventDate would split a single survey's coverage; the
## quantity of interest is where the 2006 survey obtained coverage, so the
## filter is on the deposit.  A sighting-date variant is reported as a
## sensitivity only.
## =====================================================================

suppressMessages(library(sf))
source(file.path("code", "R15_coverage_common.R"))
sf::sf_use_s2(FALSE)   # planar lon/lat predicates, as in the Python shapely

led <- new_ledger()
cat("\n=== R17  Coverage of the 2006 community wildlife survey (Section S8) ===\n\n")

## ---------------------------------------------------------------- inputs
cells      <- load_cells()
cells$catchment[cells$catchment == ""] <- NA_character_
nsw        <- cells[!is.na(cells$state) & cells$state == "NSW", ]
nsw_cells  <- load_nsw_cells()
cell_class <- load_range_mask()
recs       <- load_records()
effort     <- load_effort()
maskcls    <- load_mask_class()
cat_sf     <- load_catchments()

inframe <- cells[cells$cell_id %in% nsw_cells, ]
cell_region <- stats::setNames(classify_region(inframe$lon, inframe$lat),
                               inframe$cell_id)
cell_cat <- stats::setNames(cells$catchment, cells$cell_id)

## ---------------------------------------------------------------- selection
has_xy  <- !is.na(recs$lon) & !is.na(recs$lat)
sel_all <- recs[has_xy & recs$datasetName %in% FOCAL_ALL, ]
sel_06  <- recs[has_xy & recs$datasetName == SURVEY_2006, ]
sel_06_recent <- sel_06[substr(sel_06$eventDate, 1, 10) >= "2003-01-01", ]

cat("RECORD COUNTS\n")
ledger_add(led, "focal deposits, both surveys (published selection)",
           nrow(sel_all), "superseded")
ledger_add(led, "2006 survey deposit only", nrow(sel_06),
           "the corrected selection")
ledger_add(led, "2019-21 deposit (now dropped)", nrow(sel_all) - nrow(sel_06),
           sprintf("%.1f per cent of the old pool",
                   100 * (nrow(sel_all) - nrow(sel_06)) / nrow(sel_all)))
ledger_add(led, "2006 deposit, sighting date >= 2003 (sensitivity)",
           nrow(sel_06_recent), "not used for any reported number")

## ------------------------------------------------- Table S8.1: cell coverage
region_table <- function(sel, label) {
  fr <- sel[sel$cell_id %in% nsw_cells, ]
  covered <- unique(as.integer(fr$cell_id))
  defs <- list(
    all_nsw_old            = function(cid) rep(TRUE, length(cid)),
    in_range_incl_marginal = function(cid) cell_class[as.character(cid)] != "excluded",
    in_range_core_only     = function(cid) cell_class[as.character(cid)] == "core")
  out <- list()
  ids <- as.integer(names(cell_region))
  for (vn in names(defs)) {
    keep <- defs[[vn]](ids)
    for (reg in c("coastal_east", "inland_west")) {
      cl <- ids[keep & cell_region == reg]
      cv <- sum(cl %in% covered)
      out[[length(out) + 1]] <- data.frame(selection = label, version = vn,
        region = reg, n_cells = length(cl), covered = cv,
        pct = round(100 * cv / length(cl), 1), stringsAsFactors = FALSE)
    }
  }
  list(tab = do.call(rbind, out), covered = covered, frame = fr)
}

for (i in seq_len(3)) {
  s   <- list(sel_all, sel_06, sel_06_recent)[[i]]
  lab <- c("published (both surveys)", "2006 survey only",
           "2006 survey, sighting date >=2003")[i]
  rt <- region_table(s, lab)
  cat(sprintf("\n%s\n%s | records %d | in 957-cell NSW frame %d | cells covered %d\n",
              strrep("=", 88), lab, nrow(s), nrow(rt$frame), length(rt$covered)))
  print(rt$tab, row.names = FALSE)
  if (i == 2) rt06 <- rt
}
region_2006 <- rt06$tab
region_2006$selection <- "2006 survey only"

## ------------------------------------------- Table S8.2: per-catchment table
## The 2006-survey records are assigned to catchments by their OWN
## longitude and latitude (that is what "coverage" means here), using the
## deposited simplified boundaries.  Effort, platypus records and cell
## counts are assigned through the cell grid, as in ms_04_catchment.py.
win_of <- function(y) {
  out <- rep(NA_character_, length(y))
  for (w in EFFORT_WINDOWS)
    out[y >= as.numeric(w[2]) & y <= as.numeric(w[3])] <- w[1]
  out
}
eff <- effort[effort$year >= 2004 & effort$year <= 2024, ]
eff$catchment <- cell_cat[as.character(eff$cell_id)]
eff <- eff[!is.na(eff$catchment), ]
eff$win <- win_of(eff$year)

pl <- recs[recs$year >= 2004 & recs$year <= 2024, ]
pl$catchment <- cell_cat[as.character(pl$cell_id)]
pl <- pl[!is.na(pl$catchment) & !(pl$datasetName %in% FOCAL_ALL), ]

catchment_table <- function(sel, label) {
  lun <- sel[!is.na(sel$lon) & !is.na(sel$lat), ]
  lun$catchment <- assign_catchment(cat_sf, lun$lon, lun$lat)
  lun <- lun[!is.na(lun$catchment), ]
  covered_cells <- unique(as.integer(sel$cell_id[sel$cell_id %in% nsw_cells]))
  tags <- sort(unique(nsw$catchment))
  rows <- lapply(tags, function(tg) {
    sube <- eff[eff$catchment == tg, ]
    fcells <- inframe$cell_id[!is.na(inframe$catchment) & inframe$catchment == tg]
    lr <- sum(lun$catchment == tg)
    data.frame(
      catchment = tg, group = catchment_group(tg),
      n_cells = length(unique(nsw$cell_id[nsw$catchment == tg])),
      total_effort   = sum(sube$n_effort),
      eff_2004_2010  = sum(sube$n_effort[sube$win == "eff_2004_2010"]),
      eff_2011_2017  = sum(sube$n_effort[sube$win == "eff_2011_2017"]),
      eff_2018_2024  = sum(sube$n_effort[sube$win == "eff_2018_2024"]),
      lunney_records = lr, covered = as.integer(lr >= 1),
      platypus_records = sum(pl$catchment == tg),
      mask_class = maskcls$mask_class[match(tg, maskcls$catchment)],
      frame_cells = length(fcells),
      lunney_covered_cells = sum(fcells %in% covered_cells),
      pct_cells_covered = if (length(fcells))
        round(100 * sum(fcells %in% covered_cells) / length(fcells), 1) else NA_real_,
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

ct_all <- catchment_table(sel_all, "published")
ct_06  <- catchment_table(sel_06,  "2006")

cat(sprintf("\n%s\nREPRODUCTION CHECK on the published (pooled) selection\n",
            strrep("=", 88)))
ledger_add(led, "pooled focal records inside a NSW catchment",
           sum(ct_all$lunney_records), "published selection, geometry-assigned")
ledger_add(led, "2006 survey records inside a NSW catchment",
           sum(ct_06$lunney_records), "corrected selection, geometry-assigned")
ledger_add(led, "total recording effort, 2004-2024, NSW catchments",
           sum(ct_all$total_effort), "recomputed in R from effort_cellyear.csv")

## ---------------------------------------------- northern Murray-Darling zone
n06 <- ct_06[match(NMDB_TAGS, ct_06$catchment),
             c("catchment", "mask_class", "frame_cells", "total_effort",
               "lunney_records", "lunney_covered_cells", "pct_cells_covered",
               "platypus_records")]
cat("\nNORTHERN MURRAY-DARLING (Khurana et al. 2024 zone) -- 2006 survey only\n")
print(n06, row.names = FALSE)
nall <- ct_all[match(NMDB_TAGS, ct_all$catchment), ]
ledger_add(led, "northern MDB frame cells", sum(n06$frame_cells), "")
ledger_add(led, "northern MDB 2006 survey records", sum(n06$lunney_records), "")
ledger_add(led, "northern MDB cells covered, 2006 survey",
           sprintf("%d of %d", sum(n06$lunney_covered_cells), sum(n06$frame_cells)),
           sprintf("%.1f per cent",
                   100 * sum(n06$lunney_covered_cells) / sum(n06$frame_cells)))
ledger_add(led, "northern MDB cells covered, pooled selection",
           sprintf("%d of %d", sum(nall$lunney_covered_cells),
                   sum(nall$frame_cells)),
           sprintf("%.1f per cent (superseded)",
                   100 * sum(nall$lunney_covered_cells) / sum(nall$frame_cells)))
ledger_add(led, "Castlereagh cells covered, 2006 survey",
           sprintf("%.1f per cent",
                   n06$pct_cells_covered[n06$catchment == "CASTLEREAGH"]),
           sprintf("%d of %d cells",
                   n06$lunney_covered_cells[n06$catchment == "CASTLEREAGH"],
                   n06$frame_cells[n06$catchment == "CASTLEREAGH"]))
ledger_add(led, "Condamine-Culgoa 2006 survey records",
           n06$lunney_records[n06$catchment == "CONDAMINE/CULGOA(NOT_NOTIFIED)"],
           "marginal range; nil coverage")

inr <- ct_06[ct_06$mask_class != "excluded", ]
cat("\nIN-RANGE CATCHMENTS WITH ZERO 2006 SURVEY RECORDS\n")
cat("  any class :", paste(inr$catchment[inr$lunney_records == 0], collapse = ", "), "\n")
cat("  core only :", paste(inr$catchment[inr$lunney_records == 0 &
                                          inr$mask_class == "core"],
                            collapse = ", "), "\n")

## --------------------------------------------- coastal vs MDB group summary
group_summary <- function(ct) {
  defs <- list(all_nsw_old = function(d) rep(TRUE, nrow(d)),
               in_range_incl_marginal = function(d) d$mask_class != "excluded",
               in_range_core_only = function(d) d$mask_class == "core")
  out <- list()
  for (vn in names(defs)) {
    s <- ct[defs[[vn]](ct), ]
    g <- do.call(rbind, lapply(sort(unique(s$group)), function(gr) {
      z <- s[s$group == gr, ]
      data.frame(group = gr, n_catchments = nrow(z), n_cells = sum(z$n_cells),
                 total_effort = sum(z$total_effort),
                 lunney_records = sum(z$lunney_records),
                 covered = sum(z$covered),
                 platypus_records = sum(z$platypus_records),
                 stringsAsFactors = FALSE)
    }))
    g$version <- vn
    g$pct_effort <- round(100 * g$total_effort / sum(g$total_effort), 1)
    g$pct_lunney <- round(100 * g$lunney_records / sum(g$lunney_records), 1)
    g$pct_catchments_covered <- round(100 * g$covered / g$n_catchments, 1)
    out[[length(out) + 1]] <- g
  }
  do.call(rbind, out)
}
gs <- group_summary(ct_06)
cat("\nCOASTAL vs MURRAY-DARLING SUMMARY -- 2006 survey only\n")
print(gs, row.names = FALSE)

## ------------------------------------------------ the S8 headline numbers
r06 <- region_2006
getpct <- function(v, reg) r06$pct[r06$version == v & r06$region == reg]
getn   <- function(v, reg) sprintf("%d/%d",
  r06$covered[r06$version == v & r06$region == reg],
  r06$n_cells[r06$version == v & r06$region == reg])
cat("\nHEADLINE NUMBERS FOR SECTION S8\n")
ledger_add(led, "eastern cell coverage, 2006 survey",
           sprintf("%.1f per cent", getpct("all_nsw_old", "coastal_east")),
           getn("all_nsw_old", "coastal_east"))
ledger_add(led, "inland cell coverage, in range incl. marginal",
           sprintf("%.1f per cent", getpct("in_range_incl_marginal", "inland_west")),
           getn("in_range_incl_marginal", "inland_west"))
ledger_add(led, "inland cell coverage, in-range core only",
           sprintf("%.1f per cent", getpct("in_range_core_only", "inland_west")),
           getn("in_range_core_only", "inland_west"))
ledger_add(led, "inland cell coverage, all-NSW frame",
           sprintf("%.1f per cent", getpct("all_nsw_old", "inland_west")),
           getn("all_nsw_old", "inland_west"))
ledger_add(led, "east:inland coverage ratio, in range incl. marginal",
           sprintf("%.2f", getpct("all_nsw_old", "coastal_east") /
                           getpct("in_range_incl_marginal", "inland_west")),
           "eastern cells are this many times more likely to be covered")
ledger_add(led, "cells covered by the 2006 survey, 957-cell frame",
           sprintf("%d of 957", length(rt06$covered)),
           sprintf("%.1f per cent", 100 * length(rt06$covered) / 957))

## ------------------------------------------------------------------ write
utils::write.csv(region_2006, p_out("T_S8_1_region_summary_2006.csv"), row.names = FALSE)
utils::write.csv(ct_06,       p_out("T_S8_2_catchment_classes_2006.csv"), row.names = FALSE)
utils::write.csv(ct_all,      p_out("S8_catchment_classes_pooled_superseded.csv"), row.names = FALSE)
utils::write.csv(n06,         p_out("S8_northern_mdb_2006.csv"), row.names = FALSE)
utils::write.csv(gs,          p_out("S8_catchment_group_2006.csv"), row.names = FALSE)
utils::write.csv(ledger_df(led), p_out("S8_coverage_2006_headline.csv"), row.names = FALSE)
cat("\nwrote outputs/T_S8_1_region_summary_2006.csv,",
    "outputs/T_S8_2_catchment_classes_2006.csv,",
    "outputs/S8_northern_mdb_2006.csv,",
    "outputs/S8_catchment_group_2006.csv,",
    "outputs/S8_coverage_2006_headline.csv\n")
cat("R17 done.\n")
