# ---------------------------------------------------------------------------
# R04_grid_origin_sweep.R
#
# WHAT IT DOES
#   Generalises the 20 km replication of R03 from a single grid at the
#   projection origin to a full sweep over grid cell sizes and grid origin
#   offsets, for the windows of Supplementary Section S4.
#   Port of analysis/a3_grid_window_sensitivity_R1.py.
#
#     cell sizes  : 10, 20, 25, 30 and 40 km
#     origins     : the Albers projection origin plus five offsets, expressed
#                   as a fraction of the cell size in each axis
#     windows     : 1986-1988, 2005-2007, 2018-2024, 2018-2020, 2022-2024
#     panels      : all ALA records, and ALA excluding the focal-author
#                   deposits (the same focal rule as R03)
#
#   That is 2 x 5 x 6 x 5 = 300 long-form rows, and 2 x 5 x 6 = 60
#   dataset x grid x origin combinations for each of the three three-window
#   sequences (180 combinations in total) over which monotonicity is assessed.
#
# THE ORIGIN CONVENTION -- the subtlety this port has to get right
#   An origin offset (ox, oy) shifts the grid by that fraction of a cell in
#   EACH axis independently:
#       gx = floor((x - ox * cell) / cell),  gy = floor((y - oy * cell) / cell)
#   "origin_half (shifted)" -- the origin reported in Table S4.2 -- is a
#   HALF-CELL SHIFT IN BOTH AXES SIMULTANEOUSLY, (0.5, 0.5).  A half-cell shift
#   in x only, (0.5, 0.0), and in y only, (0.0, 0.5), are different grids and
#   give different occupied-cell counts; both are reported here as separate
#   origins so the difference is visible rather than silently conflated.
#
# READS   data/records_with_cells_allyears.csv, data/states.geojson
#         ref/a3_grid_window_sensitivity_R1.csv
#         ref/a3_grid_window_direction_summary_R1.csv
# WRITES  outputs/S4_2_grid_origin_sweep.csv            300 long-form rows
#         outputs/S4_2_grid_origin_direction_summary.csv 180 monotonicity rows
#         outputs/S4_2_attenuation_by_resolution.csv     fold change by grid
#         outputs/S4_2_origin_deviation.csv              deviation from origin0
#         outputs/S4_2_python_comparison.csv             cell-by-cell comparison
#
# SUPPORTS  Supplementary S4; Table S4.2; the "180 of 180 combinations" and
#           "largest single deviation from the default origin is 13.0 per cent"
#           statements of the Direction-invariance paragraph.
#
# ASSUMES the working directory is the package root.  No absolute paths.
# DETERMINISTIC: no random numbers, no seed required.
# RUN TIME  about 10 seconds.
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
EPSG_ALBERS <- 3577

CELL_SIZES_M <- c(10000, 20000, 25000, 30000, 40000)

ORIGINS <- data.frame(
  origin = c("origin0", "origin_half (shifted)", "origin_half_x",
             "origin_half_y", "origin_quarter (diagonal)",
             "origin_threequarter (diag)"),
  ox = c(0.00, 0.50, 0.50, 0.00, 0.25, 0.75),
  oy = c(0.00, 0.50, 0.00, 0.50, 0.25, 0.75),
  stringsAsFactors = FALSE)

WINDOWS <- list(
  "1986-1988 (Lunney '1987')" = c(1986, 1988),
  "2005-2007 (Lunney '2006')" = c(2005, 2007),
  "2018-2024 (recent)"        = c(2018, 2024),
  "2018-2020 (recent, 3 yr)"  = c(2018, 2020),
  "2022-2024 (recent, 3 yr)"  = c(2022, 2024)
)

TRIPLES <- list(
  "original (3/3/7 yr)" = c("1986-1988 (Lunney '1987')",
                            "2005-2007 (Lunney '2006')",
                            "2018-2024 (recent)"),
  "recent 2018-2020 (3/3/3 yr)" = c("1986-1988 (Lunney '1987')",
                                    "2005-2007 (Lunney '2006')",
                                    "2018-2020 (recent, 3 yr)"),
  "recent 2022-2024 (3/3/3 yr)" = c("1986-1988 (Lunney '1987')",
                                    "2005-2007 (Lunney '2006')",
                                    "2022-2024 (recent, 3 yr)")
)

## ---- NSW records with Albers coordinates (identical rule to R03) ----------
load_nsw_records <- function() {
  df <- read.csv(file.path(DATA, "records_with_cells_allyears.csv"),
                 stringsAsFactors = FALSE)
  df$is_focal <- df$datasetName %in% FOCAL
  state_nsw <- df$stateProvince %in% NSW_STATES
  states <- st_read(file.path(DATA, "states.geojson"), quiet = TRUE)
  nsw_poly <- st_union(states[states$STATE_NAME %in% NSW_STATES, ])
  need <- which(!state_nsw)
  pin <- rep(FALSE, nrow(df))
  if (length(need)) {
    pts <- st_as_sf(df[need, c("lon", "lat")], coords = c("lon", "lat"),
                    crs = 4326)
    pin[need] <- lengths(st_intersects(pts, nsw_poly)) > 0
  }
  nsw <- df[state_nsw | pin, , drop = FALSE]
  pts <- st_as_sf(nsw[, c("lon", "lat")], coords = c("lon", "lat"), crs = 4326)
  xy <- st_coordinates(st_transform(pts, EPSG_ALBERS))
  nsw$x <- xy[, 1]
  nsw$y <- xy[, 2]
  nsw
}

## Number of distinct occupied cells at `cell_m` metres with the grid origin
## shifted by (off_x, off_y) cell fractions in the two axes independently.
occupied_cells <- function(x, y, cell_m, off_x, off_y) {
  if (!length(x)) return(0L)
  gx <- floor((x - off_x * cell_m) / cell_m)
  gy <- floor((y - off_y * cell_m) / cell_m)
  length(unique(paste0(gx, "_", gy)))
}

nsw <- load_nsw_records()
say(sprintf("NSW records all years (incl focal): %d", nrow(nsw)))
say(sprintf("NSW records all years (excl focal): %d", sum(!nsw$is_focal)))

## ---- the sweep -------------------------------------------------------------
panels <- list("all ALA (incl focal)" = nsw,
               "ALA excl. Lunney surveys" = nsw[!nsw$is_focal, , drop = FALSE])

rows <- list()
for (ds_label in names(panels)) {
  data <- panels[[ds_label]]
  for (cell_m in CELL_SIZES_M) {
    km <- as.integer(round(cell_m / 1000))
    grid_label <- if (km == 20L) "20km (current)" else sprintf("%dkm", km)
    for (j in seq_len(nrow(ORIGINS))) {
      ox <- ORIGINS$ox[j]; oy <- ORIGINS$oy[j]
      for (w_label in names(WINDOWS)) {
        ab <- WINDOWS[[w_label]]
        sel <- data$yr >= ab[1] & data$yr <= ab[2]
        rows[[length(rows) + 1]] <- data.frame(
          dataset = ds_label, grid = grid_label, grid_km = km,
          origin = ORIGINS$origin[j],
          origin_offset_x_cells = ox, origin_offset_y_cells = oy,
          window = w_label, window_start = ab[1], window_end = ab[2],
          duration_years = ab[2] - ab[1] + 1,
          occupied_cells = occupied_cells(data$x[sel], data$y[sel],
                                          cell_m, ox, oy),
          n_records = sum(sel), stringsAsFactors = FALSE)
      }
    }
  }
}
long_df <- do.call(rbind, rows)
write.csv(long_df, file.path(OUT, "S4_2_grid_origin_sweep.csv"), row.names = FALSE)
say(sprintf("\nWrote S4_2_grid_origin_sweep.csv (%d rows: %d datasets x %d cell sizes x %d origins x %d windows)",
            nrow(long_df), length(panels), length(CELL_SIZES_M),
            nrow(ORIGINS), length(WINDOWS)))

## ---- direction summary -----------------------------------------------------
direction_summary <- function(df, triple, tag) {
  keys <- unique(df[, c("dataset", "grid", "grid_km", "origin")])
  out <- lapply(seq_len(nrow(keys)), function(i) {
    g <- df[df$dataset == keys$dataset[i] & df$grid == keys$grid[i] &
            df$origin == keys$origin[i], , drop = FALSE]
    m <- match(triple, g$window)
    if (anyNA(m)) return(NULL)
    occ <- g$occupied_cells[m]; rec <- g$n_records[m]
    data.frame(keys[i, , drop = FALSE], window_set = tag,
               w1 = triple[1], w2 = triple[2], w3 = triple[3],
               occ_w1 = occ[1], occ_w2 = occ[2], occ_w3 = occ[3],
               occ_monotonic_up = occ[1] < occ[2] & occ[2] < occ[3],
               rec_w1 = rec[1], rec_w2 = rec[2], rec_w3 = rec[3],
               rec_monotonic_up = rec[1] < rec[2] & rec[2] < rec[3],
               occ_fold_w1_w3 = round(occ[3] / occ[1], 2),
               occ_fold_w2_w3 = round(occ[3] / occ[2], 2),
               rec_fold_w1_w3 = round(rec[3] / rec[1], 2),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

summ <- do.call(rbind, lapply(names(TRIPLES), function(tag)
  direction_summary(long_df, TRIPLES[[tag]], tag)))
rownames(summ) <- NULL
write.csv(summ, file.path(OUT, "S4_2_grid_origin_direction_summary.csv"),
          row.names = FALSE)
say(sprintf("Wrote S4_2_grid_origin_direction_summary.csv (%d rows)", nrow(summ)))

say("")
tot_up <- 0; tot_n <- 0
for (tag in names(TRIPLES)) {
  g <- summ[summ$window_set == tag, , drop = FALSE]
  n_up <- sum(g$occ_monotonic_up)
  tot_up <- tot_up + n_up; tot_n <- tot_n + nrow(g)
  say(sprintf("=== %s ===", tag))
  say(sprintf("  occupied-cell counts rise monotonically in %d of %d grid x origin x dataset combinations",
              n_up, nrow(g)))
  say(sprintf("  record counts rise monotonically in %d of %d",
              sum(g$rec_monotonic_up), nrow(g)))
  say(sprintf("  fold w1->w3 range: %.2f to %.2f", min(g$occ_fold_w1_w3),
              max(g$occ_fold_w1_w3)))
  say(sprintf("  fold w2->w3 range: %.2f to %.2f", min(g$occ_fold_w2_w3),
              max(g$occ_fold_w2_w3)))
  if (n_up < nrow(g))
    print(g[!g$occ_monotonic_up, c("dataset", "grid", "origin",
                                   "occ_w1", "occ_w2", "occ_w3")],
          row.names = FALSE)
}
say(sprintf("\nMONOTONIC IN %d OF %d COMBINATIONS ACROSS THE THREE WINDOW SETS",
            tot_up, tot_n))

## ---- attenuation of the apparent expansion as the grid coarsens ------------
## Quoted in Supplementary S4 for the focal-excluded panel at the default
## origin, original three-window sequence.
att <- summ[summ$window_set == "original (3/3/7 yr)" &
            summ$dataset == "ALA excl. Lunney surveys" &
            summ$origin == "origin0",
            c("grid_km", "occ_w1", "occ_w2", "occ_w3", "occ_fold_w1_w3",
              "occ_fold_w2_w3")]
att <- att[order(att$grid_km), ]
rownames(att) <- NULL
write.csv(att, file.path(OUT, "S4_2_attenuation_by_resolution.csv"), row.names = FALSE)
say("")
say("--- Attenuation of the fold change as the grid coarsens (excl. focal, origin0) ---")
print(att, row.names = FALSE)

## ---- deviation of each origin from the default origin ----------------------
base <- long_df[long_df$origin == "origin0",
                c("dataset", "grid_km", "window", "occupied_cells")]
names(base)[4] <- "occ_origin0"
dev <- merge(long_df[, c("dataset", "grid", "grid_km", "origin", "window",
                         "occupied_cells")],
             base, by = c("dataset", "grid_km", "window"))
dev <- dev[dev$origin != "origin0", ]
dev$pct_deviation_from_origin0 <-
  100 * (dev$occupied_cells - dev$occ_origin0) / dev$occ_origin0
dev <- dev[order(-abs(dev$pct_deviation_from_origin0)), ]
rownames(dev) <- NULL
write.csv(dev, file.path(OUT, "S4_2_origin_deviation.csv"), row.names = FALSE)
say("")
say(sprintf("--- Largest single deviation from the default origin: %.1f per cent ---",
            max(abs(dev$pct_deviation_from_origin0))))
print(head(dev[, c("dataset", "grid", "origin", "window", "occ_origin0",
                   "occupied_cells", "pct_deviation_from_origin0")], 5),
      row.names = FALSE)

## ---- cell-by-cell comparison with the Python outputs -----------------------
ref1 <- file.path(REF, "a3_grid_window_sensitivity_R1.csv")
if (file.exists(ref1)) {
  py <- read.csv(ref1, stringsAsFactors = FALSE)
  keys <- c("dataset", "grid", "origin", "window")
  k_py <- do.call(paste, c(py[keys], sep = "|"))
  k_r  <- do.call(paste, c(long_df[keys], sep = "|"))
  m <- match(k_py, k_r)
  cmp <- data.frame(py[keys],
                    python_occupied_cells = py$occupied_cells,
                    r_occupied_cells = long_df$occupied_cells[m],
                    python_n_records = py$n_records,
                    r_n_records = long_df$n_records[m],
                    stringsAsFactors = FALSE)
  cmp$occupied_match <- !is.na(cmp$r_occupied_cells) &
    cmp$python_occupied_cells == cmp$r_occupied_cells
  cmp$records_match <- !is.na(cmp$r_n_records) &
    cmp$python_n_records == cmp$r_n_records
  cmp$status <- ifelse(cmp$occupied_match & cmp$records_match, "PASS", "DIFFERS")
  write.csv(cmp, file.path(OUT, "S4_2_python_comparison.csv"), row.names = FALSE)
  say("")
  say("=== CELL-BY-CELL COMPARISON WITH ref/a3_grid_window_sensitivity_R1.csv ===")
  say(sprintf("  rows compared                    : %d", nrow(cmp)))
  say(sprintf("  occupied-cell counts identical   : %d / %d",
              sum(cmp$occupied_match), nrow(cmp)))
  say(sprintf("  record counts identical          : %d / %d",
              sum(cmp$records_match), nrow(cmp)))
  if (any(cmp$status != "PASS"))
    print(cmp[cmp$status != "PASS", ], row.names = FALSE)
  else say("  EXACT REPRODUCTION on every shared cell.")
}

ref2 <- file.path(REF, "a3_grid_window_direction_summary_R1.csv")
if (file.exists(ref2)) {
  py2 <- read.csv(ref2, stringsAsFactors = FALSE)
  keys <- c("dataset", "grid", "origin", "window_set")
  k_py <- do.call(paste, c(py2[keys], sep = "|"))
  k_r  <- do.call(paste, c(summ[keys], sep = "|"))
  m <- match(k_py, k_r)
  vv <- c("occ_w1", "occ_w2", "occ_w3", "rec_w1", "rec_w2", "rec_w3",
          "occ_fold_w1_w3", "occ_fold_w2_w3", "rec_fold_w1_w3")
  ok <- rep(TRUE, nrow(py2))
  for (v in vv) ok <- ok & abs(py2[[v]] - summ[[v]][m]) < 1e-9
  mono_ok <- (tolower(as.character(py2$occ_monotonic_up)) == "true") ==
             summ$occ_monotonic_up[m]
  say("")
  say("=== COMPARISON WITH ref/a3_grid_window_direction_summary_R1.csv ===")
  say(sprintf("  rows: %d;  all numeric fields identical in %d;  monotonicity flag identical in %d",
              nrow(py2), sum(ok), sum(mono_ok)))
  say(sprintf("  Python monotonic rows: %d of %d;  R monotonic rows: %d of %d",
              sum(tolower(as.character(py2$occ_monotonic_up)) == "true"), nrow(py2),
              sum(summ$occ_monotonic_up), nrow(summ)))
}

say(sprintf("\nR04 complete in %.1f s",
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
