## ---------------------------------------------------------------------------
## R28_identifiability_panel.R
##
## WHAT IT DOES
##   Builds the national cell-year identifiability panel that Supplementary
##   Section S5 and Figure 2 are fitted on, from the deposited records, and
##   writes it to outputs/.  R12 (New South Wales, Figure 2 and Table S5.4),
##   R26 (Tables S5.1 to S5.3) and R27 (the cell random-intercept models) read
##   the panel this script writes.
##
##   The rule is the one the original Python build used
##   (analysis/ms_08_identifiability.py):
##     - records 2004-2024;
##     - Community Wildlife Survey deposits excluded;
##     - a cell is in the frame if it carries a record in at least two
##       distinct years;
##     - the panel is every frame cell by every year;
##     - a cell-year is occupied if it carries at least one retained record;
##     - effort from data/effort_cellyear.csv, 0 where absent, and
##       log_effort = log(1 + n_effort);
##     - drainage division and state from the deposited lookups;
##     - year_c = year minus the panel mean year (2014).
##
##   ONE CHANGE FROM THE PYTHON BUILD.  The analysis year is the column `yr`,
##   which is what the colonisation-extinction code uses (R07, build_panel).
##   `yr` agrees with the year of eventDate wherever eventDate is present.  The
##   column `year` is blank on 3,812 records; the Python build filtered on it,
##   so records with a blank `year` were dropped, and ten real cell-years inside
##   the frame were coded unoccupied.  Missing years are removed BEFORE the
##   2004-2024 subset: in R, df[x >= 2004, ] keeps a row of NAs where x is NA.
##
## DRAINAGE DIVISION.  data/national_cell_divisions.csv gives each cell the
##   gazetted drainage division whose polygon holds the cell centre.  A cell
##   whose centre falls outside every division polygon (mostly a coastal cell
##   whose centre lies offshore) carries "Unassigned", which is not a division.
##   Section S5 clusters standard errors on division, so each such cell takes
##   the division of the nearest assigned cell centre (great-circle distance;
##   an exact tie would go to the division name that sorts first).  The frame
##   then has 7 division clusters, not 8.  The deposited lookup is not changed,
##   and the check below uses it as it is.  The assignment for every cell of
##   the lookup is written out, and R26 reads it for the full national panel.
##   Other sections (S9, SFig1) use the deposited lookup unchanged.
##
## CHECK
##   The same build run on `year` must reproduce the deposited Python panel,
##   data/identifiability_panel.csv, in every column of every row; the script
##   stops if it does not.  Every cell-year that differs between the `year`
##   build and the `yr` build is then written out, so the change is visible.
##
## READS   data/records_with_cells_allyears.csv
##         data/effort_cellyear.csv
##         data/national_cell_divisions.csv
##         data/ms_cell_state_catchment.csv
##         data/identifiability_panel.csv   (the Python-built panel; used only
##                                           for the check above)
## WRITES  outputs/S5_identifiability_panel.csv          the panel, built on yr
##         outputs/S5_identifiability_panel_changes.csv  cell-years whose
##                                                       occupancy differs from
##                                                       the Python build
##         outputs/S5_cell_divisions.csv                 the division of every
##                                                       cell of the lookup, as
##                                                       Section S5 uses it
##
## SUPPORTS  Supplementary Section S5 (Tables S5.1 to S5.4 and the mixed-model
##           sentence) and Figure 2.
##
## ASSUMES the working directory is the package root.  Portable paths only.
## DETERMINISTIC: no random numbers.
## RUN TIME  about 5 seconds.
## ---------------------------------------------------------------------------

DATA <- file.path("data")
OUT  <- file.path("outputs")
YR0  <- 2004L
YR1  <- 2024L
dir.create(OUT, showWarnings = FALSE)

say <- function(...) cat(..., "\n", sep = "")

rec  <- utils::read.csv(file.path(DATA, "records_with_cells_allyears.csv"),
                        stringsAsFactors = FALSE)
eff  <- utils::read.csv(file.path(DATA, "effort_cellyear.csv"),
                        stringsAsFactors = FALSE)
divs <- utils::read.csv(file.path(DATA, "national_cell_divisions.csv"),
                        stringsAsFactors = FALSE)[, c("cell_id", "division")]
st   <- utils::read.csv(file.path(DATA, "ms_cell_state_catchment.csv"),
                        stringsAsFactors = FALSE)[, c("cell_id", "state")]
divs <- divs[!duplicated(divs$cell_id), ]
st   <- st[!duplicated(st$cell_id), ]

## ---- 0. The two year columns ---------------------------------------------
both <- !is.na(rec$year) & !is.na(rec$yr)
say("=== YEAR COLUMNS IN records_with_cells_allyears.csv ===")
say("  records                       ", nrow(rec))
say("  `year` blank                  ", sum(is.na(rec$year)))
say("  `yr` blank                    ", sum(is.na(rec$yr)))
say("  both present, and disagreeing ", sum(rec$year[both] != rec$yr[both]))
if (any(rec$year[both] != rec$yr[both]))
  stop("R28: `year` and `yr` disagree where both are present; stop and inspect.")

## ---- 1. The build ----------------------------------------------------------
build <- function(ycol) {
  ds <- ifelse(is.na(rec$datasetName), "", as.character(rec$datasetName))
  r  <- rec[!grepl("community wildlife survey", tolower(ds), fixed = TRUE), ]
  y  <- r[[ycol]]
  r  <- r[!is.na(y) & y >= YR0 & y <= YR1 & !is.na(r$cell_id), ]
  det <- unique(data.frame(cell_id = as.integer(r$cell_id),
                           year    = as.integer(r[[ycol]])))
  ndy   <- table(det$cell_id)
  frame <- sort(as.integer(names(ndy)[ndy >= 2]))

  p <- expand.grid(year = YR0:YR1, cell_id = frame, KEEP.OUT.ATTRS = FALSE)
  p <- p[, c("cell_id", "year")]
  n0 <- nrow(p)
  det$occupied <- 1L
  p <- merge(p, det, by = c("cell_id", "year"), all.x = TRUE)
  p$occupied[is.na(p$occupied)] <- 0L
  e2 <- eff[!is.na(eff$year) & eff$year >= YR0 & eff$year <= YR1,
            c("cell_id", "year", "n_effort")]
  p <- merge(p, e2, by = c("cell_id", "year"), all.x = TRUE)
  p$n_effort[is.na(p$n_effort)] <- 0
  p$log_effort <- log1p(p$n_effort)
  p <- merge(p, divs, by = "cell_id", all.x = TRUE)
  p <- merge(p, st,   by = "cell_id", all.x = TRUE)
  if (nrow(p) != n0)
    stop("R28: a merge changed the panel from ", n0, " to ", nrow(p), " rows.")
  p$division[!is.na(p$division) & p$division == ""] <- NA_character_
  p$state[!is.na(p$state) & p$state == ""]          <- NA_character_
  p$year_c <- p$year - mean(p$year)
  p <- p[order(p$cell_id, p$year), c("cell_id", "year", "occupied", "n_effort",
                                     "log_effort", "division", "state", "year_c")]
  rownames(p) <- NULL
  p
}

p_year <- build("year")
p_yr   <- build("yr")

## ---- 2. CHECK: the `year` build reproduces the deposited Python panel -------
dep <- utils::read.csv(file.path(DATA, "identifiability_panel.csv"),
                       stringsAsFactors = FALSE)
dep$division[dep$division == ""] <- NA_character_
dep$state[dep$state == ""]       <- NA_character_
dep <- dep[order(dep$cell_id, dep$year), names(p_year)]
rownames(dep) <- NULL

same_chr <- function(a, b) all((is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b))
chk <- nrow(dep) == nrow(p_year) &&
  all(dep$cell_id == p_year$cell_id) && all(dep$year == p_year$year) &&
  all(dep$occupied == p_year$occupied) &&
  all(abs(dep$n_effort - p_year$n_effort) < 1e-9) &&
  all(abs(dep$log_effort - p_year$log_effort) < 1e-12) &&
  same_chr(dep$division, p_year$division) && same_chr(dep$state, p_year$state) &&
  all(abs(dep$year_c - p_year$year_c) < 1e-12)
say("")
say("=== CHECK: the build on `year` against data/identifiability_panel.csv ===")
say("  rows ", nrow(p_year), " against ", nrow(dep), "   identical in every column: ", chk)
if (!chk) stop("R28: the `year` build does not reproduce the deposited panel.")

## ---- 3. What the `yr` build changes ---------------------------------------
say("")
say("=== THE PANEL, BUILT ON `yr` ===")
say("  frame cells   ", length(unique(p_yr$cell_id)),
    "   (on `year`: ", length(unique(p_year$cell_id)), ")")
say("  cell-years    ", nrow(p_yr), "   (on `year`: ", nrow(p_year), ")")
say(sprintf("  mean occupancy %.4f   (on `year`: %.4f)",
            mean(p_yr$occupied), mean(p_year$occupied)))

k  <- c("cell_id", "year")
mm <- merge(p_year[, c(k, "occupied", "division", "state")],
            p_yr[, c(k, "occupied", "division", "state")],
            by = k, all = TRUE, suffixes = c("_year", "_yr"))
chg <- mm[is.na(mm$occupied_year) | is.na(mm$occupied_yr) |
            mm$occupied_year != mm$occupied_yr, ]
chg$division <- ifelse(is.na(chg$division_yr), chg$division_year, chg$division_yr)
chg$state    <- ifelse(is.na(chg$state_yr), chg$state_year, chg$state_yr)
chg <- chg[order(chg$cell_id, chg$year),
           c("cell_id", "year", "division", "state", "occupied_year", "occupied_yr")]
rownames(chg) <- NULL
say("  cell-years whose occupancy differs from the Python build: ", nrow(chg))
if (nrow(chg)) print(chg, row.names = FALSE)

## ---- 4. Cells whose centre falls outside every division polygon ------------
## See DRAINAGE DIVISION in the header.  The rule is applied to every cell of
## the lookup, so the frame (here) and the full national panel (R26) agree.
UNASSIGNED <- "Unassigned"
lk <- utils::read.csv(file.path(DATA, "national_cell_divisions.csv"),
                      stringsAsFactors = FALSE)
if (anyNA(lk$division) || any(lk$division == "") || anyDuplicated(lk$cell_id))
  stop("R28: national_cell_divisions.csv has a blank division or a repeated cell.")
gc_km <- function(lon1, lat1, lon2, lat2) {   # haversine, mean Earth radius
  rad  <- pi / 180
  dlat <- (lat2 - lat1) * rad
  dlon <- (lon2 - lon1) * rad
  a <- sin(dlat / 2)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin(dlon / 2)^2
  2 * 6371.0088 * asin(pmin(1, sqrt(a)))
}
asg <- lk[lk$division != UNASSIGNED, ]
cdv <- data.frame(cell_id = lk$cell_id, lon = lk$lon, lat = lk$lat,
                  division_gazetted = lk$division, division = lk$division,
                  rule = "centre in division polygon",
                  nearest_km = NA_real_, runner_up = NA_character_,
                  runner_up_km = NA_real_, stringsAsFactors = FALSE)
for (i in which(lk$division == UNASSIGNED)) {
  d    <- gc_km(lk$lon[i], lk$lat[i], asg$lon, asg$lat)
  best <- tapply(d, asg$division, min)        # nearest cell of each division
  o    <- order(as.numeric(best), names(best))
  cdv$division[i]     <- names(best)[o[1]]
  cdv$nearest_km[i]   <- as.numeric(best[o[1]])
  cdv$runner_up[i]    <- names(best)[o[2]]
  cdv$runner_up_km[i] <- as.numeric(best[o[2]])
  cdv$rule[i]         <- "nearest assigned cell centre"
}
moved <- cdv[cdv$rule != "centre in division polygon", ]
say("")
say("=== DIVISION: cells whose centre falls outside every division polygon ===")
say("  gazetted divisions                  ", length(unique(asg$division)))
say("  cells in the lookup                 ", nrow(cdv))
say("  of them outside every polygon       ", nrow(moved))
say(sprintf("  distance to the nearest assigned cell centre: median %.1f km, max %.1f km",
            stats::median(moved$nearest_km), max(moved$nearest_km)))
say("  margin to the next division under 1 km: ",
    sum(moved$runner_up_km - moved$nearest_km < 1), " cells")
say("  assigned to:")
print(table(moved$division))

in_frame <- p_yr$division == UNASSIGNED & !is.na(p_yr$division)
fm <- moved[moved$cell_id %in% p_yr$cell_id[in_frame], ]
say("  frame cells moved: ", nrow(fm), " (", sum(in_frame), " cell-years)")
if (nrow(fm)) print(fm[, c("cell_id", "lon", "lat", "division", "nearest_km",
                           "runner_up", "runner_up_km")], row.names = FALSE)
p_yr$division <- cdv$division[match(p_yr$cell_id, cdv$cell_id)]
if (anyNA(p_yr$division) || any(p_yr$division == UNASSIGNED))
  stop("R28: a frame cell has no division after the assignment.")
say("  frame division clusters now ", length(unique(p_yr$division)))

utils::write.csv(p_yr, file.path(OUT, "S5_identifiability_panel.csv"),
                 row.names = FALSE, na = "")
utils::write.csv(chg, file.path(OUT, "S5_identifiability_panel_changes.csv"),
                 row.names = FALSE, na = "")
utils::write.csv(cdv, file.path(OUT, "S5_cell_divisions.csv"),
                 row.names = FALSE, na = "")
say("")
say("Wrote outputs/S5_identifiability_panel.csv, outputs/S5_identifiability_panel_changes.csv")
say("  and outputs/S5_cell_divisions.csv")
