# ---------------------------------------------------------------------------
# R03_20km_replication.R
#
# WHAT IT DOES
#   Replicates, in R, Lunney et al.'s (2026) presence/absence occupied-grid-cell
#   method on Atlas of Living Australia New South Wales platypus records:
#   a regular 20 x 20 km Albers equal-area tiling (EPSG:3577), a cell counting
#   as occupied if >= 1 NSW platypus record falls in it, over five windows and
#   two dataset panels.  Port of analysis/a3_20km.py and
#   analysis/a3_window_duration_table_R1.py.
#
# THE THREE SELECTION RULES, exactly as the Python applies them
#   1. NSW membership.  A record is in the New South Wales frame if
#      stateProvince is "New South Wales" or "Australian Capital Territory",
#      OR the record's unprojected (lon, lat) point falls inside the union of
#      the New South Wales and Australian Capital Territory state polygons.
#      The polygon test is applied only to records failing the stateProvince
#      test, and boundary points count as inside (shapely `covers`; here
#      sf::st_intersects, which is the same predicate for a point).
#   2. Focal-deposit exclusion.  A record is focal if its datasetName is one of
#      "Dan Lunney's Community Wildlife Survey" or
#      "2019-21 Community Wildlife Survey".  The focal-excluded panel drops
#      those records; the focal-included panel keeps them.  Exclusion is by
#      dataset name only -- not by recordedBy, and not by year.
#   3. Cell assignment.  Every retained NSW record is projected from EPSG:4326
#      to EPSG:3577 (Albers equal area) and assigned to the cell
#      (floor(x/20000), floor(y/20000)).  The pre-computed `cell_id` column in
#      the input file is NOT used: the 20 km grid is rebuilt from the
#      coordinates, as the Python does.
#
# WINDOWS  1986-1988 ("1987"), 2005-2007 ("2006"), 2018-2024 (recent, 7 yr),
#          and the two duration-matched three-year recent windows 2018-2020
#          and 2022-2024.  Window membership is on the `yr` column, inclusive.
#
# READS   data/records_with_cells_allyears.csv
#         data/states.geojson
#         data/records_cleaned_allyears.csv   (cross-check of the record base only)
#         data/nsw_cells.csv                  (cross-check only)
#         ref/nsw_20km_replication.csv, ref/a3_20km_window_duration_S4_3_R1.csv
# WRITES  outputs/S4_1_nsw_20km_replication.csv
#         outputs/S4_3_20km_window_duration.csv
#         outputs/S4_20km_python_comparison.csv
#
# SUPPORTS  Supplementary S4; Tables S4.1 and S4.3.
#
# ASSUMES the working directory is the package root.  No absolute paths.
# DETERMINISTIC: no random numbers, no seed required.
# RUN TIME  about 10 seconds (dominated by reading the records file and the
#           point-in-polygon test).
# ---------------------------------------------------------------------------

t_start <- Sys.time()

suppressPackageStartupMessages(library(sf))

OUT  <- "outputs"
DATA <- "data"
REF  <- "ref"

say <- function(...) cat(..., "\n", sep = "")

FOCAL <- c("Dan Lunney's Community Wildlife Survey",
           "2019-21 Community Wildlife Survey")
NSW_STATES <- c("New South Wales", "Australian Capital Territory")
CELL <- 20000            # metres
EPSG_ALBERS <- 3577

WINDOWS <- list(
  "1986-1988 (Lunney '1987')" = c(1986, 1988),
  "2005-2007 (Lunney '2006')" = c(2005, 2007),
  "2018-2024 (recent)"        = c(2018, 2024),
  "2018-2020 (recent, 3 yr)"  = c(2018, 2020),
  "2022-2024 (recent, 3 yr)"  = c(2022, 2024)
)
DURATION <- c(3, 3, 7, 3, 3)
names(DURATION) <- names(WINDOWS)

## ---- read the records ------------------------------------------------------
df <- read.csv(file.path(DATA, "records_with_cells_allyears.csv"),
               stringsAsFactors = FALSE)
say(sprintf("Records read (all states, all years): %d", nrow(df)))

df$is_focal <- df$datasetName %in% FOCAL

## ---- rule 1: NSW membership -----------------------------------------------
state_nsw <- df$stateProvince %in% NSW_STATES
say(sprintf("  NSW/ACT by stateProvince            : %d", sum(state_nsw)))

states <- st_read(file.path(DATA, "states.geojson"), quiet = TRUE)
nsw_poly <- st_union(states[states$STATE_NAME %in% NSW_STATES, ])

need <- which(!state_nsw)
pin <- rep(FALSE, nrow(df))
if (length(need)) {
  pts <- st_as_sf(df[need, c("lon", "lat")], coords = c("lon", "lat"),
                  crs = 4326)
  hit <- lengths(st_intersects(pts, nsw_poly)) > 0
  pin[need] <- hit
}
say(sprintf("  added by point-in-NSW/ACT polygon   : %d", sum(pin)))

df$nsw <- state_nsw | pin
nsw <- df[df$nsw, , drop = FALSE]
say(sprintf("NSW records all years (incl focal): %d", nrow(nsw)))
say(sprintf("NSW records all years (excl focal): %d", sum(!nsw$is_focal)))
write.csv(data.frame(panel = c("all ALA (incl focal)", "ALA excl. Lunney surveys"),
                     n_records = c(nrow(nsw), sum(!nsw$is_focal)),
                     stringsAsFactors = FALSE),
          file.path(OUT, "S4_nsw_record_totals.csv"), row.names = FALSE)

## ---- rule 3: project and assign to the 20 km grid --------------------------
pts <- st_as_sf(nsw[, c("lon", "lat")], coords = c("lon", "lat"), crs = 4326)
xy  <- st_coordinates(st_transform(pts, EPSG_ALBERS))
nsw$x <- xy[, 1]
nsw$y <- xy[, 2]
nsw$gx <- floor(nsw$x / CELL)
nsw$gy <- floor(nsw$y / CELL)
nsw$g20 <- paste0(nsw$gx, "_", nsw$gy)

## ---- counts per window and panel -------------------------------------------
counts <- function(data, label) {
  do.call(rbind, lapply(names(WINDOWS), function(lab) {
    ab <- WINDOWS[[lab]]
    w <- data[data$yr >= ab[1] & data$yr <= ab[2], , drop = FALSE]
    data.frame(window = lab,
               occupied_20km_cells = length(unique(w$g20)),
               n_records = nrow(w),
               dataset = label, stringsAsFactors = FALSE)
  }))
}

allrec  <- counts(nsw, "all ALA (incl focal)")
noluney <- counts(nsw[!nsw$is_focal, , drop = FALSE], "ALA excl. Lunney surveys")
res <- rbind(allrec, noluney)
write.csv(res, file.path(OUT, "S4_1_nsw_20km_replication.csv"), row.names = FALSE)

say("")
say("--- Supplementary Table S4.1 source: occupied cells and records ---")
print(res, row.names = FALSE)

## per-window change relative to the first window, first three windows only
say("")
for (i in seq_len(2)) {
  sub <- if (i == 1) allrec else noluney
  lbl <- if (i == 1) "all ALA" else "excl Lunney"
  cc <- sub$occupied_20km_cells[1:3]
  say(sprintf("%s: occupied cells %s; '87->'06 %+.0f%%; '06->recent %+.0f%%; overall '87->recent %+.0f%%",
              lbl, paste(cc, collapse = ", "),
              100 * (cc[2] - cc[1]) / cc[1],
              100 * (cc[3] - cc[2]) / cc[2],
              100 * (cc[3] - cc[1]) / cc[1]))
}

## ---- Table S4.3: window durations ------------------------------------------
DATASET_ORDER <- c("ALA excl. Lunney surveys", "all ALA (incl focal)")
src <- res
src$duration_years <- DURATION[src$window]
src$records_per_year <- round(src$n_records / src$duration_years, 1)
src$cells_per_year_of_window <-
  round(src$occupied_20km_cells / src$duration_years, 1)
src$records_per_cell <- round(src$n_records / src$occupied_20km_cells, 2)
ord <- order(match(src$dataset, DATASET_ORDER),
             match(src$window, names(WINDOWS)))
S4_3 <- src[ord, c("dataset", "window", "duration_years", "n_records",
                   "records_per_year", "occupied_20km_cells",
                   "cells_per_year_of_window", "records_per_cell")]
rownames(S4_3) <- NULL
write.csv(S4_3, file.path(OUT, "S4_3_20km_window_duration.csv"), row.names = FALSE)
say("")
say("--- Supplementary Table S4.3: three-year recent windows of equal duration ---")
print(S4_3, row.names = FALSE)

## ---- cross-check of the record base ----------------------------------------
cln <- read.csv(file.path(DATA, "records_cleaned_allyears.csv"),
                stringsAsFactors = FALSE)
say("")
say(sprintf("Cross-check: records_cleaned_allyears.csv has %d rows against %d in records_with_cells_allyears.csv (%s)",
            nrow(cln), nrow(df),
            if (nrow(cln) == nrow(df)) "same record base" else "DIFFERENT -- inspect"))
nswc <- read.csv(file.path(DATA, "nsw_cells.csv"), stringsAsFactors = FALSE)
say(sprintf("Cross-check: data/nsw_cells.csv lists %d NSW cell ids of the national modelling grid; it is not used by this replication, which rebuilds its own 20 km tiling from the coordinates.",
            nrow(nswc)))

## ---- comparison with the Python outputs ------------------------------------
cmp_rows <- list()
ref1 <- file.path(REF, "nsw_20km_replication.csv")
if (file.exists(ref1)) {
  py <- read.csv(ref1, stringsAsFactors = FALSE)
  k_py <- paste(py$dataset, py$window)
  k_r  <- paste(res$dataset, res$window)
  m <- match(k_py, k_r)
  for (i in seq_len(nrow(py))) {
    for (v in c("occupied_20km_cells", "n_records")) {
      cmp_rows[[length(cmp_rows) + 1]] <- data.frame(
        source = "nsw_20km_replication.csv",
        quantity = paste(py$dataset[i], "|", py$window[i], "|", v),
        python_value = py[[v]][i], r_value = res[[v]][m[i]],
        stringsAsFactors = FALSE)
    }
  }
}
ref2 <- file.path(REF, "a3_20km_window_duration_S4_3_R1.csv")
if (file.exists(ref2)) {
  py2 <- read.csv(ref2, stringsAsFactors = FALSE)
  k_py <- paste(py2$dataset, py2$window)
  k_r  <- paste(S4_3$dataset, S4_3$window)
  m <- match(k_py, k_r)
  for (i in seq_len(nrow(py2))) {
    for (v in c("duration_years", "n_records", "records_per_year",
                "occupied_20km_cells", "cells_per_year_of_window",
                "records_per_cell")) {
      cmp_rows[[length(cmp_rows) + 1]] <- data.frame(
        source = "a3_20km_window_duration_S4_3_R1.csv",
        quantity = paste(py2$dataset[i], "|", py2$window[i], "|", v),
        python_value = py2[[v]][i], r_value = S4_3[[v]][m[i]],
        stringsAsFactors = FALSE)
    }
  }
}
if (length(cmp_rows)) {
  cmp <- do.call(rbind, cmp_rows)
  cmp$abs_diff <- abs(cmp$python_value - cmp$r_value)
  cmp$status <- ifelse(is.na(cmp$abs_diff), "UNMATCHED",
                       ifelse(cmp$abs_diff < 1e-9, "PASS", "DIFFERS"))
  write.csv(cmp, file.path(OUT, "S4_20km_python_comparison.csv"), row.names = FALSE)
  say("")
  say("=== COMPARISON WITH THE PYTHON OUTPUTS ===")
  say(sprintf("  quantities compared: %d;  PASS: %d;  DIFFERS: %d;  UNMATCHED: %d",
              nrow(cmp), sum(cmp$status == "PASS"),
              sum(cmp$status == "DIFFERS"), sum(cmp$status == "UNMATCHED")))
  if (any(cmp$status != "PASS")) print(cmp[cmp$status != "PASS", ], row.names = FALSE)
} else {
  say("  no Python reference files found; comparison skipped.")
}

say(sprintf("\nR03 complete in %.1f s",
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
