## =====================================================================
## R16_build_catchments_geojson.R
##
## What it does : converts the NSW catchment boundary shapefile to a
##                simplified GeoJSON that is DEPOSITED INSIDE THE PACKAGE,
##                so that Figure 3 and the Section S8 coverage tables
##                rebuild with no external GIS file.  The simplification
##                tolerance is CHOSEN BY TEST, not by eye: every candidate
##                tolerance is used to re-assign all 22,958 Atlas records
##                and all 2,623 records of the 2006 survey to catchments,
##                and a tolerance is admissible only if every catchment's
##                record count is byte-identical to the count obtained
##                from the unsimplified boundaries.
##
## Reads  : ref/source_shapefile/Catchments.shp  (+ .dbf .shx .prj)
##            -- provenance only.  Override the stem with the environment
##               variable CATCHMENTS_SHP.  IF THE SHAPEFILE IS ABSENT THE
##               SCRIPT STOPS WITH A MESSAGE AND THE REST OF THE PIPELINE
##               STILL RUNS, because it reads the deposited GeoJSON.
##          data/records_with_cells_allyears.csv
## Writes : data/nsw_catchments_simplified.geojson   (the deposited file)
##          outputs/S8_geometry_simplification_test.csv
##          outputs/S8_geometry_record_counts_by_tolerance.csv
##          outputs/S8_geometry_provenance.csv
## Supports: Supplementary Section S8 (Tables S8.1, S8.2), Figure 3.
## Run time: about 1-2 minutes (the point-in-polygon sweep dominates).
##
## Determinism: nothing stochastic; no seed required.
##
## SOURCE AND ATTRIBUTION (recorded from the supplied metadata, see the
## REPORT for the full finding):
##   Title      : Catchment Boundaries of New South Wales
##   Custodian  : NSW Office of Environment and Heritage (OEH) -
##                Office of Water
##   Lineage    : digitised from 1:100,000 topographic base maps by the
##                Soil Conservation Service of New South Wales, from the
##                Atlas of New South Wales; boundaries east of the
##                Lachlan gazetted about 1986, western boundaries not
##                notified.
##   Scale      : 1:100,000.  Reference system: GDA94 (EPSG:4283).
##   Metadata   : ANZLIC / AS-NZS ISO 19115:2005 profile, dated
##                2013-02-26; reference http://mapdata.environment.nsw.gov.au/
##   Constraints: the metadata supplied WITH THE FILES carries the ISO
##                restriction code "license" but leaves the Access
##                constraints, Use constraints, Use limitation and Other
##                constraints fields ALL EMPTY, so no licence text travels
##                with the data itself.  The licence was therefore taken
##                from the publisher's own catalogue record
##                (data.nsw.gov.au, dataset
##                catchment-boundaries-of-new-south-wales7d60c), which
##                lists the dataset as Creative Commons Attribution and
##                names the current publisher as the NSW Department of
##                Climate Change, Energy, the Environment and Water
##                (successor to the Office of Environment and Heritage).
##                Attribution is therefore required and is carried on
##                every feature of the deposited GeoJSON and in
##                outputs/S8_geometry_provenance.csv.  See REPORT_C.md.
##
## British/Australian spelling throughout.
## =====================================================================

suppressMessages(library(sf))
source(file.path("code", "R15_coverage_common.R"))

SHP <- Sys.getenv("CATCHMENTS_SHP",
                  unset = p_ref("source_shapefile", "Catchments.shp"))
GEOJSON <- p_data("nsw_catchments_simplified.geojson")

## rmapshaper is needed ONLY by this one-off provenance step; the
## reproduction path (R17-R21) never loads it.  If either the source
## shapefile or rmapshaper is missing this script says so and stops
## WITHOUT an error: the deposited GeoJSON is what the rest of the pipeline
## reads, and R21 tolerates the absence of the provenance tables.
.have_shp <- file.exists(SHP)
.have_ms  <- requireNamespace("rmapshaper", quietly = TRUE)
if (!.have_shp || !.have_ms) {
  if (!.have_shp)
    message("R16: source shapefile not found at ", SHP, ".")
  if (!.have_ms)
    message("R16: the rmapshaper package is not installed.")
  message("R16: nothing to do -- the deposited GeoJSON at ", GEOJSON,
          " is what the rest of the pipeline reads.")
  message("R16: this script is a one-off provenance step for the depositors; ",
          "skipping it changes no reported number.")
} else {

suppressMessages(library(rmapshaper))

sf::sf_use_s2(FALSE)   # planar lon/lat predicates, matching the Python shapely

cat("\n=== R16  NSW catchment boundaries -> deposited simplified GeoJSON ===\n")

## ---- 1. read and dissolve to one polygon per TAG ---------------------
raw <- sf::st_read(SHP, quiet = TRUE)
cat(sprintf("source features %d, unique TAG %d, CRS %s\n",
            nrow(raw), length(unique(raw$TAG)), sf::st_crs(raw)$input))

## Union the multi-part features by TAG, keeping the order of first
## appearance in the shapefile (the Python dictionary insertion order).
tags <- unique(raw$TAG)
geoms <- lapply(tags, function(tg)
  sf::st_union(sf::st_make_valid(raw$geometry[raw$TAG == tg])))
full <- sf::st_sf(TAG = tags,
                  geometry = sf::st_sfc(do.call(c, geoms),
                                        crs = sf::st_crs(raw)))
## The attribute the analysis needs is TAG alone; carry the source
## polygon area and perimeter as provenance, aggregated by TAG.
agg <- stats::aggregate(raw[, c("SHAPE_Area", "SHAPE_Leng")],
                        by = list(TAG = raw$TAG), FUN = sum, do_union = TRUE)
full$src_area_sqdeg <- agg$SHAPE_Area[match(full$TAG, agg$TAG)]
full$src_perim_deg  <- agg$SHAPE_Leng[match(full$TAG, agg$TAG)]
full$group          <- catchment_group(full$TAG)
full <- sf::st_make_valid(full)
full <- sf::st_cast(full, "MULTIPOLYGON")

nv <- function(g) sum(vapply(sf::st_geometry(g),
                             function(x) nrow(sf::st_coordinates(x)), integer(1)))
cat(sprintf("dissolved to %d catchments; %d boundary vertices\n",
            nrow(full), nv(full)))

## ---- 2. reference assignment on the UNSIMPLIFIED geometry ------------
recs <- load_records()
recs <- recs[!is.na(recs$lon) & !is.na(recs$lat), ]
sel06 <- recs$datasetName == SURVEY_2006
selpool <- recs$datasetName %in% FOCAL_ALL
cat(sprintf("records with coordinates %d; 2006 survey %d; pooled focal %d\n",
            nrow(recs), sum(sel06), sum(selpool)))

ref_tag <- assign_catchment(full, recs$lon, recs$lat)
tab <- function(tg, keep) table(factor(tg[keep], levels = sort(tags)))
ref_all  <- tab(ref_tag, rep(TRUE, nrow(recs)))
ref_06   <- tab(ref_tag, sel06)
ref_pool <- tab(ref_tag, selpool)
cat(sprintf("reference: %d of %d records fall in a NSW catchment; ",
            sum(!is.na(ref_tag)), nrow(recs)))
cat(sprintf("2006 survey %d\n", sum(!is.na(ref_tag) & sel06)))

tmp_full <- tempfile(fileext = ".geojson")
sf::st_write(full, tmp_full, quiet = TRUE, delete_dsn = TRUE)
size_full <- file.info(tmp_full)$size

## ---- 3. the tolerance sweep ------------------------------------------
## Two simplification families and three coordinate precisions are tested,
## and each candidate is tested ON THE FILE AS IT WOULD BE DEPOSITED: the
## geometry is written to GeoJSON at the candidate precision, read back,
## and the point-in-polygon assignment is repeated on what came back.
##
##   ms_simplify  -- Visvalingam simplification on a SHARED topology: an
##                   internal boundary is simplified once and stays shared,
##                   so no sliver or gap opens between neighbours and a
##                   point cannot fall through a crack.  Controlled by
##                   `keep`, the proportion of vertices retained.
##   st_simplify  -- Douglas-Peucker applied to each feature
##                   INDEPENDENTLY.  Shared boundaries are simplified
##                   twice and differently, so gaps and overlaps open
##                   along every internal border.  Controlled by
##                   dTolerance, in degrees.
##
## rmapshaper preserves topology far better in principle, and that is why
## it is tested first; whether it also preserves the NUMBERS at a useful
## file size is what the sweep decides, not an assumption.
##
## Coordinate precision is a second, independent lever.  The source is a
## 1:100,000 digitisation, so its own positional accuracy is of order tens
## of metres; six decimal places (about 0.1 m) is already far finer than
## the data, and five (about 1 m) and four (about 10 m) are still finer
## than the source.  Dropping precision shrinks the file without moving a
## boundary in any way the source could resolve.
candidates <- rbind(
  expand.grid(method = "none", param = 0,
              precision = c(4L, 5L, 6L), stringsAsFactors = FALSE),
  expand.grid(method = "ms_simplify",
              param = c(0.995, 0.99, 0.98, 0.95, 0.90, 0.80, 0.50, 0.30, 0.10),
              precision = c(5L, 6L), stringsAsFactors = FALSE),
  expand.grid(method = "st_simplify",
              param = c(0.00002, 0.0001, 0.0005, 0.002),
              precision = 6L, stringsAsFactors = FALSE))

simplify_one <- function(method, param) {
  g <- if (method == "none") full
       else if (method == "ms_simplify")
         rmapshaper::ms_simplify(full, keep = param, keep_shapes = TRUE,
                                 explode = FALSE, method = "vis",
                                 snap = FALSE, sys = FALSE)
       else sf::st_simplify(full, dTolerance = param, preserveTopology = TRUE)
  g <- sf::st_make_valid(g)
  ## st_make_valid can hand back a GEOMETRYCOLLECTION; keep the polygons.
  if (any(sf::st_geometry_type(g) == "GEOMETRYCOLLECTION"))
    g <- suppressWarnings(sf::st_collection_extract(g, "POLYGON"))
  sf::st_cast(g, "MULTIPOLYGON")
}

## Greatest distance any boundary moves, in metres (Hausdorff distance
## between the simplified and the source outline of each catchment).
max_shift_m <- function(g) {
  d <- suppressMessages(mapply(function(i)
        sf::st_distance(sf::st_geometry(g)[i], sf::st_geometry(full)[i],
                        which = "Hausdorff"),
        seq_len(nrow(g))))
  ## degrees -> metres at the latitude of New South Wales (about 33 S)
  round(max(as.numeric(d)) * 111320 * cos(33 * pi / 180), 1)
}

write_read <- function(g, precision, path = tempfile(fileext = ".geojson")) {
  if (file.exists(path)) unlink(path)
  suppressWarnings(sf::st_write(g, path, quiet = TRUE, delete_dsn = TRUE,
    layer_options = c("RFC7946=NO",
                      paste0("COORDINATE_PRECISION=", precision),
                      "WRITE_NAME=NO")))
  list(path = path, bytes = file.info(path)$size,
       g = suppressMessages(sf::st_read(path, quiet = TRUE)))
}

rows <- list(); percat <- list()
for (i in seq_len(nrow(candidates))) {
  m <- candidates$method[i]; a <- candidates$param[i]
  pr <- candidates$precision[i]
  g <- try(simplify_one(m, a), silent = TRUE)
  if (inherits(g, "try-error")) { cat("  ", m, a, "FAILED\n"); next }
  wr <- write_read(g, pr)
  gg <- wr$g
  tg <- assign_catchment(gg, recs$lon, recs$lat)
  reassigned <- sum(!(is.na(ref_tag) & is.na(tg)) &
                    (is.na(ref_tag) | is.na(tg) | ref_tag != tg))
  d06   <- sum(tab(tg, sel06)   != ref_06)
  dpool <- sum(tab(tg, selpool) != ref_pool)
  dall  <- sum(tab(tg, rep(TRUE, nrow(recs))) != ref_all)
  rows[[length(rows) + 1]] <- data.frame(
    method = m, param = a, coordinate_precision_dp = pr,
    n_vertices = nv(gg),
    max_boundary_shift_m = max_shift_m(gg),
    geojson_bytes = wr$bytes,
    pct_of_unsimplified_size = round(100 * wr$bytes / size_full, 1),
    all_valid = all(sf::st_is_valid(gg)),
    records_reassigned = reassigned,
    catchments_changed_2006 = d06,
    catchments_changed_pooled = dpool,
    catchments_changed_all_records = dall,
    admissible_strict = (reassigned == 0),
    admissible_reported = (d06 == 0 && dpool == 0 && dall == 0),
    stringsAsFactors = FALSE)
  percat[[sprintf("%s_%s_%ddp", m, format(a), pr)]] <- as.integer(tab(tg, sel06))
  cat(sprintf("  %-12s %-9s %ddp  vert %6d  %6.0f kB  shift<=%8.1f m  reassigned %4d  ",
              m, format(a), pr, nv(gg), wr$bytes / 1024,
              rows[[length(rows)]]$max_boundary_shift_m, reassigned))
  cat(sprintf("catchments changed (2006/pooled/all) %d/%d/%d\n", d06, dpool, dall))
  unlink(wr$path)
}
sweep <- do.call(rbind, rows)

## ---- 4. choose the tolerance -----------------------------------------
## Admissibility is the STRICT test: not one of the 22,958 Atlas records
## may change catchment, which is strictly stronger than the required
## "no catchment's record count moves" and also protects the counts of
## every selection nobody has thought of yet.  Among admissible
## candidates take the smallest file; then step ONE level back towards the
## source geometry, so the deposited file sits inside the safe region
## rather than on its edge.
adm <- sweep[sweep$admissible_strict, ]
if (!nrow(adm)) stop("no admissible tolerance found -- widen the sweep")
adm <- adm[order(adm$geojson_bytes), ]
best <- adm[1, ]
fam <- sweep[sweep$method == best$method &
             sweep$coordinate_precision_dp == best$coordinate_precision_dp, ]
fam <- fam[order(fam$geojson_bytes), ]
k <- which(fam$param == best$param)
margin <- fam[min(k + 1L, nrow(fam)), ]
CHOSEN_METHOD <- as.character(margin$method)
CHOSEN_PARAM  <- margin$param
CHOSEN_PREC   <- margin$coordinate_precision_dp
cat(sprintf("\nsmallest admissible: %s param %s at %d dp (%.0f kB)\n",
            best$method, format(best$param), best$coordinate_precision_dp,
            best$geojson_bytes / 1024))
cat(sprintf("one step of margin -> DEPOSITED: %s param %s at %d dp (%.0f kB)\n",
            CHOSEN_METHOD, format(CHOSEN_PARAM), CHOSEN_PREC,
            margin$geojson_bytes / 1024))
if (!margin$admissible_strict)
  stop("the margin candidate is not admissible -- check the sweep")

final <- simplify_one(CHOSEN_METHOD, CHOSEN_PARAM)
final <- final[, c("TAG", "group", "src_area_sqdeg", "src_perim_deg")]
final$simplify_method <- CHOSEN_METHOD
final$simplify_param <- CHOSEN_PARAM
final$source_dataset <- "Catchment Boundaries of New South Wales"
final$source_custodian <- paste("NSW Department of Climate Change, Energy, the",
                               "Environment and Water (formerly Office of",
                               "Environment and Heritage - Office of Water)")
final$source_scale <- "1:100000"
final$source_licence <- "Creative Commons Attribution"

if (!identical(sf::st_crs(final), sf::st_crs(raw)))
  sf::st_crs(final) <- sf::st_crs(raw)

wr <- write_read(final, CHOSEN_PREC, GEOJSON)
cat(sprintf("wrote %s  (%.0f kB, %d catchments, %d vertices)\n",
            GEOJSON, file.info(GEOJSON)$size / 1024, nrow(final), nv(wr$g)))

## ---- 5. final proof on the file actually deposited --------------------
back <- load_catchments(GEOJSON)
tg <- assign_catchment(back, recs$lon, recs$lat)
same_rec <- sum(!(is.na(ref_tag) & is.na(tg)) &
                (is.na(ref_tag) | is.na(tg) | ref_tag != tg))
proof <- data.frame(
  check = c("records reassigned by the deposited geometry",
            "catchments whose 2006-survey record count moved",
            "catchments whose pooled record count moved",
            "catchments whose all-record count moved",
            "2006-survey records inside a NSW catchment, source geometry",
            "2006-survey records inside a NSW catchment, deposited geometry",
            "geometries valid", "CRS preserved",
            "source GeoJSON bytes (unsimplified)",
            "deposited GeoJSON bytes",
            "source shapefile bytes (.shp + .dbf + .shx + .prj)"),
  value = c(same_rec,
            sum(tab(tg, sel06) != ref_06),
            sum(tab(tg, selpool) != ref_pool),
            sum(tab(tg, rep(TRUE, nrow(recs))) != ref_all),
            sum(!is.na(ref_tag) & sel06),
            sum(!is.na(tg) & sel06),
            as.integer(all(sf::st_is_valid(back))),
            as.integer(identical(sf::st_crs(back)$epsg, sf::st_crs(raw)$epsg) ||
                       identical(sf::st_crs(back)$input, sf::st_crs(raw)$input)),
            size_full, file.info(GEOJSON)$size,
            sum(file.info(list.files(dirname(SHP), full.names = TRUE,
                pattern = "^Catchments\\.(shp|dbf|shx|prj)$"))$size)),
  stringsAsFactors = FALSE)
cat("\nPROOF THAT NO NUMBER MOVED\n"); print(proof, row.names = FALSE)
if (same_rec != 0) stop("deposited geometry reassigns records -- refusing")

prov <- data.frame(
  field = c("source_dataset", "custodian", "lineage", "scale",
            "reference_system", "metadata_standard", "metadata_date",
            "metadata_reference", "licence_from_publisher_catalogue",
            "licence_catalogue_record", "restriction_code",
            "access_constraints", "use_constraints", "use_limitation",
            "other_constraints", "attribution_statement",
            "simplification_method", "simplification_param", "coordinate_precision_dp"),
  value = c("Catchment Boundaries of New South Wales",
            paste("NSW Department of Climate Change, Energy, the Environment",
                  "and Water; the metadata shipped with the files names the",
                  "predecessor agency, Office of Environment and Heritage",
                  "(OEH) - Office of Water"),
            paste("digitised from 1:100,000 topographic base maps by the Soil",
                  "Conservation Service of New South Wales, from the Atlas of",
                  "New South Wales"),
            "1:100000", "GDA94 (EPSG:4283)",
            "ANZLIC / AS-NZS ISO 19115:2005 profile v1.1", "2013-02-26",
            "http://mapdata.environment.nsw.gov.au/",
            "Creative Commons Attribution",
            paste0("https://data.nsw.gov.au/data/dataset/",
                   "catchment-boundaries-of-new-south-wales7d60c"),
            "license (ISO MD_RestrictionCode)",
            "EMPTY in the file metadata", "EMPTY in the file metadata",
            "EMPTY in the file metadata", "EMPTY in the file metadata",
            paste("Catchment boundaries derived from 'Catchment Boundaries of",
                  "New South Wales', NSW Department of Climate Change, Energy,",
                  "the Environment and Water (formerly Office of Environment",
                  "and Heritage), licensed Creative Commons Attribution;",
                  "dissolved by catchment TAG and simplified for deposit."),
            CHOSEN_METHOD, CHOSEN_PARAM, CHOSEN_PREC),
  stringsAsFactors = FALSE)

utils::write.csv(sweep, p_out("S8_geometry_simplification_test.csv"), row.names = FALSE)
utils::write.csv(proof, p_out("S8_geometry_proof.csv"), row.names = FALSE)
utils::write.csv(prov,  p_out("S8_geometry_provenance.csv"), row.names = FALSE)
pc <- data.frame(catchment = sort(tags), reference_2006_records = as.integer(ref_06))
for (nm in names(percat)) pc[[gsub("[^A-Za-z0-9]", "_", nm)]] <- percat[[nm]]
utils::write.csv(pc, p_out("S8_geometry_record_counts_by_tolerance.csv"),
                 row.names = FALSE)
unlink(tmp_full)
cat("\nR16 done.\n")
}
