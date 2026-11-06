## =====================================================================
## R15_coverage_common.R -- shared definitions for the Section S8 coverage
##                        analyses (scripts R16-R20).
##
## What it does : defines the paths helper, the east/inland dividing-
##                longitude rule, the Murray-Darling catchment set, the
##                survey selection strings, and the loaders for the
##                staged inputs.  Computes nothing on its own.
## Reads        : nothing at source time.
## Writes       : nothing.
## Supports     : Supplementary Section S8, Tables S8.1 and S8.2, Figure 3.
## Run time     : instantaneous.
##
## PATH ASSUMPTION -- the working directory is the package root (the
## directory that contains code/, data/, outputs/, figures/).  Every path
## is built with file.path() from that root, so the scripts run unchanged
## on Windows and on Linux.  Set the environment variable REPLY_ROOT to
## override.  No setwd(), no absolute paths.
##
## British/Australian spelling throughout.
## =====================================================================

ROOT <- Sys.getenv("REPLY_ROOT", unset = ".")
p_data <- function(...) file.path(ROOT, "data", ...)
p_out  <- function(...) file.path(ROOT, "outputs", ...)
p_fig  <- function(...) file.path(ROOT, "figures", ...)
p_ref  <- function(...) file.path(ROOT, "ref", ...)

## ---- survey selection -----------------------------------------------
## The corrected, 2006-only rule (see R17 header for the justification):
SURVEY_2006 <- "Dan Lunney's Community Wildlife Survey"
SURVEY_2019 <- "2019-21 Community Wildlife Survey"
FOCAL_ALL   <- c(SURVEY_2006, SURVEY_2019)

## ---- east / inland split, verbatim from spatial_coverage.py ----------
## Piecewise-linear dividing longitude, clamped outside the node range
## (numpy.interp clamps; approx(rule = 2) is the R equivalent).
.ALAT <- c(-37.0, -35.5, -33.5, -31.5, -28.5)
.ALON <- c(148.2, 149.0, 149.8, 151.3, 152.0)
divide_lon <- function(lat) approx(.ALAT, .ALON, xout = lat, rule = 2)$y
classify_region <- function(lon, lat) {
  ifelse(lon >= divide_lon(lat), "coastal_east", "inland_west")
}

## ---- coastal vs Murray-Darling grouping (documented in ms_04) --------
MDB_TAGS <- c('MACINTYRE','MOONIE(NOT_NOTIFIED)','CONDAMINE/CULGOA(NOT_NOTIFIED)',
  'WARREGO(NOT_NOTIFIED)','PAROO(NOT_NOTIFIED)','LAKE.FROME(NOT_NOTIFIED)',
  'COOPER(NOT_NOTIFIED)','BULLOO(NOT_NOTIFIED)','GWYDIR.RIVER.C.A.',
  'LAKE.BANCANNIA(NOT_NOTIFIED)','NAMOI','MACQUARIE','DARLING(NOT_NOTIFIED)',
  'CASTLEREAGH','LAKE.VICTORIA(NOT_NOTIFIED)','LACHLAN','MURRUMBIDGEE',
  'MURRAY','A.C.T.','SNOWY','LAKE GEORGE','PEACOCK.CREEK(NOT_NOTIFIED)')
catchment_group <- function(tag) ifelse(is.na(tag), NA_character_,
                                        ifelse(tag %in% MDB_TAGS, "MDB", "Coastal"))

## Northern Murray-Darling zone of Khurana et al. (2024), in report order.
NMDB_TAGS <- c('NAMOI','GWYDIR.RIVER.C.A.','MACQUARIE','MACINTYRE','CASTLEREAGH',
               'CONDAMINE/CULGOA(NOT_NOTIFIED)')

## Effort windows used by the per-catchment effort table.
EFFORT_WINDOWS <- list(c("eff_2004_2010", 2004, 2010),
                       c("eff_2011_2017", 2011, 2017),
                       c("eff_2018_2024", 2018, 2024))

## ---- loaders ---------------------------------------------------------
load_cells <- function() {
  x <- utils::read.csv(p_data("ms_cell_state_catchment.csv"),
                       stringsAsFactors = FALSE)
  x$cell_id <- as.integer(x$cell_id); x
}
load_nsw_cells <- function()
  as.integer(utils::read.csv(p_data("nsw_cells.csv"))$cell_id)
load_range_mask <- function() {
  x <- utils::read.csv(p_data("range_mask_cells.csv"), stringsAsFactors = FALSE)
  stats::setNames(as.character(x$class), as.integer(x$cell_id))
}
load_records <- function() {
  x <- utils::read.csv(p_data("records_with_cells_allyears.csv"),
                       stringsAsFactors = FALSE)
  x$cell_id <- suppressWarnings(as.integer(x$cell_id))
  x$datasetName[is.na(x$datasetName)] <- ""
  x
}
load_effort <- function()
  utils::read.csv(p_data("effort_cellyear.csv"))
load_mask_class <- function()
  utils::read.csv(p_data("catchment_mask_class.csv"), stringsAsFactors = FALSE)

## Catchment polygons -- the DEPOSITED simplified GeoJSON, never the
## original shapefile.  Built once by R16; see that script's header.
load_catchments <- function(path = p_data("nsw_catchments_simplified.geojson")) {
  if (!file.exists(path))
    stop("Missing ", path, " -- run code/R16_build_catchments_geojson.R once, ",
         "or restore the deposited GeoJSON.")
  suppressMessages(sf::st_read(path, quiet = TRUE))
}

## Assign points to catchments by their own longitude/latitude.
## Mirrors the Python `assign()`: a point counts if the polygon covers it
## (boundary included); where two polygons share the point the first in
## feature order wins.  Returns a character vector, NA outside New South
## Wales.
assign_catchment <- function(cat_sf, lon, lat) {
  pts <- sf::st_as_sf(data.frame(lon = lon, lat = lat),
                      coords = c("lon", "lat"), crs = sf::st_crs(cat_sf))
  hit <- suppressMessages(sf::st_intersects(pts, cat_sf))
  idx <- vapply(hit, function(z) if (length(z)) z[1] else NA_integer_, integer(1))
  cat_sf$TAG[idx]
}

## Console + file reporting helper: every number a script prints is also
## written to a CSV, so nothing lives only in a log.
new_ledger <- function() new.env(parent = emptyenv())
ledger_add <- function(led, quantity, value, note = "") {
  led$rows <- c(led$rows, list(data.frame(quantity = quantity,
                                          value = as.character(value),
                                          note = note,
                                          stringsAsFactors = FALSE)))
  cat(sprintf("%-58s %-16s %s\n", quantity, as.character(value), note))
  invisible(NULL)
}
ledger_df <- function(led) do.call(rbind, led$rows)
