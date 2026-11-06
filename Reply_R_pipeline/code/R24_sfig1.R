# ---------------------------------------------------------------------------
# R24_sfig1.R
#
# WHAT IT DOES
#   Draws SFig1 of the Supplementary -- recording effort and apparent platypus
#   occupancy, 2004-2024 -- from the deposited data.
#
#   SFig1 (figures/effort_occupancy_timecourse.png) is the ONE manuscript figure
#   with no producing script anywhere in the project: the README of
#   Dryad_package_Reply_R2 states this explicitly.  This module reconstructs it.
#   The plotting recipe was reverse-engineered from the deposited PNG and then
#   verified numerically against it (see REPRODUCTION below).
#
#   Four panels, on a shared three-window x axis (2004-10, 2011-17, 2018-24):
#     top row    recording effort, indexed to the 2004-10 window (= 1)
#     bottom row apparent occupied 25 km cells, indexed to 2004-10 (= 1)
#     left column   the four well-recorded states (NSW, VIC, QLD, TAS)
#     right column  the gazetted drainage divisions (Murray-Darling Basin,
#                   North East Coast, South East Coast (NSW), South East Coast
#                   (Victoria), Tasmania division).  The two data-poor divisions
#                   -- Carpentaria Coast and South Australian Gulf -- and cells
#                   with no division are omitted, as the caption states.
#
# DEFINITIONS (both verified against the deposited PNG, see REPRODUCTION)
#   recording effort   sum of n_effort (target-group records) over all cell-years
#                      of the unit that fall in the window;
#   apparent occupied  number of DISTINCT 25 km cells of the unit with at least
#     cells            one retained platypus record in the window, the focal
#                      authors' Community Wildlife Survey deposits excluded
#                      (the same exclusion the multi-scale analyses use).
#   Both are then divided by their own 2004-2010 value.
#
#   The frame is the 25 km MODELLING grid (3,018 cells; national_cell_divisions.
#   csv), not the 20 km replication grid -- as the SFig1 caption requires
#   ("apparent occupied 25 km cells").
#
# READS   data/national_cell_divisions.csv   cell_id, lon, lat, division
#         data/states.geojson                ABS state and territory outlines
#         data/effort_cellyear.csv           cell_id, year, n_effort
#         data/records_with_cells_allyears.csv  the grid-joined platypus records
#         data/cell_state.csv                cell_id -> state, the DEPOSITED
#                                            3,018-row lookup (see below)
#         data/identifiability_panel.csv     (optional) used only as a check on
#                                            the state column
# WRITES  figures/SFig1_R.png        300 dpi raster
#         figures/SFig1_R.pdf        vector  (the deposit has no PDF for SFig1)
#         figures/SFig1_R_grey.png   greyscale proof (mono-print check)
#         outputs/SFig1_effort_occupancy_timecourse.csv  every plotted value
#         outputs/SFig1_state_assignment_check.csv       the check described below
#
# REPRODUCTION -- what matches and what cannot
#   Drainage divisions (right column) reproduce the deposited PNG EXACTLY, to
#   every digit readable off it, because the cell -> division lookup is
#   deposited (national_cell_divisions.csv).
#   States (left column) now reproduce EXACTLY as well, because the 3,018-row
#   cell -> state lookup is deposited as data/cell_state.csv.  The original
#   state column was built by ms_01_assign.py from a GIS layer
#   "StateOutline.shp" that was never deposited; data/cell_state.csv is the
#   `state` column of that step's output (analysis/ms_cell_state_catchment.csv),
#   deposited here so the figure no longer depends on an absent shapefile.
#   Before it was deposited this module rebuilt the state column by a
#   centroid-in-polygon join against data/states.geojson; the two coastlines
#   differ slightly, a few coastal centroids fell outside the ABS polygons, and
#   the state indices came out right only to about three significant figures
#   (TAS effort index 3.100 rebuilt against 3.150 deposited).  That rebuild is
#   retained as a fallback and as a check; the difference it would make is
#   quantified in outputs/SFig1_state_assignment_check.csv.
#
# SUPPORTS  SFig1 of the Supplementary.
#
# ASSUMES the working directory is the package root.  Portable paths only.
# DETERMINISTIC: no random numbers, no seed required.
# RUN TIME  about 15 seconds (the spatial join dominates).
# ---------------------------------------------------------------------------

t_start <- Sys.time()
suppressPackageStartupMessages(library(sf))   # centroid-in-polygon state join

DATA <- "data"
OUT  <- "outputs"
FIG  <- "figures"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

say <- function(...) cat(..., "\n", sep = "")

YR0 <- 2004; YR1 <- 2024
WINDOWS <- data.frame(
  label = c("2004-10", "2011-17", "2018-24"),
  from  = c(2004, 2011, 2018),
  to    = c(2010, 2017, 2024), stringsAsFactors = FALSE)
win_of <- function(y) {
  out <- rep(NA_character_, length(y))
  for (i in seq_len(nrow(WINDOWS)))
    out[!is.na(y) & y >= WINDOWS$from[i] & y <= WINDOWS$to[i]] <- WINDOWS$label[i]
  factor(out, levels = WINDOWS$label)
}

## ---- cells, divisions and the deposited state column -----------------------
## The cell -> state lookup is now DEPOSITED as data/cell_state.csv (3,018
## rows, one per cell of the 25 km modelling grid).  It is the state column of
## the original pipeline's ms_cell_state_catchment.csv, which ms_01_assign.py
## built from the GIS layer "StateOutline.shp".  That shapefile was never
## deposited, so before this file existed SFig1 could only be reproduced to
## about three significant figures by rebuilding the state column from the ABS
## outlines in data/states.geojson (a few coastal centroids fall on the other
## side of a slightly different coastline).  With cell_state.csv deposited the
## figure reproduces exactly.
##
## The centroid-in-polygon rebuild is retained as a FALLBACK, used only if the
## lookup is missing, and -- when the lookup is present -- as a check that
## quantifies how far the fallback would have been out.
cells <- read.csv(file.path(DATA, "national_cell_divisions.csv"),
                  stringsAsFactors = FALSE)
say(sprintf("Cells on the 25 km modelling grid: %d", nrow(cells)))

rebuild_state <- function(cells) {
  suppressPackageStartupMessages(requireNamespace("sf", quietly = TRUE))
  states <- sf::st_make_valid(sf::st_read(file.path(DATA, "states.geojson"),
                                          quiet = TRUE))
  pts <- sf::st_as_sf(cells, coords = c("lon", "lat"),
                      crs = sf::st_crs(states), remove = FALSE)
  hit <- sf::st_within(pts, states)
  nm  <- vapply(hit, function(k)
    if (length(k)) as.character(states$STATE_NAME[k[1]]) else NA_character_,
    character(1))
  ## ACT merged into NSW, exactly as analysis/ms_01_assign.py did
  ABBR <- c("New South Wales" = "NSW", "Australian Capital Territory" = "NSW",
            "Victoria" = "VIC", "Queensland" = "QLD", "Tasmania" = "TAS",
            "South Australia" = "SA", "Western Australia" = "WA",
            "Northern Territory" = "NT")
  unname(ABBR[nm])
}

lookup_path <- file.path(DATA, "cell_state.csv")
if (file.exists(lookup_path)) {
  lk <- read.csv(lookup_path, stringsAsFactors = FALSE, colClasses =
                   c(cell_id = "integer", state = "character"))
  lk$state[is.na(lk$state) | lk$state == ""] <- NA_character_
  if (!all(cells$cell_id %in% lk$cell_id))
    stop("R24: data/cell_state.csv does not cover every cell of the 25 km grid.")
  cells$state <- lk$state[match(cells$cell_id, lk$cell_id)]
  state_source <- "deposited lookup (data/cell_state.csv)"
} else {
  message("R24: data/cell_state.csv is absent; falling back to the ",
          "centroid-in-polygon rebuild from data/states.geojson.  SFig1 will ",
          "then reproduce only to about three significant figures.")
  cells$state <- rebuild_state(cells)
  state_source <- "centroid-in-polygon rebuild (fallback)"
}
say("State column taken from: ", state_source)
say("State assignment of the 25 km cells:")
print(table(cells$state, useNA = "ifany"))

## CHECK 1 -- the deposited lookup against the state labels the original
## pipeline wrote into the deposited identifiability panel (555 frame cells).
chk_rows <- list()
chk_path <- file.path(DATA, "identifiability_panel.csv")
if (file.exists(chk_path)) {
  pn <- unique(read.csv(chk_path, stringsAsFactors = FALSE)[, c("cell_id", "state")])
  pn$state[pn$state == ""] <- NA
  m <- merge(pn, cells[, c("cell_id", "state")], by = "cell_id",
             suffixes = c(".deposited", ".used"))
  agree <- !is.na(m$state.deposited) & !is.na(m$state.used) &
    m$state.deposited == m$state.used
  disagree <- !is.na(m$state.deposited) & !is.na(m$state.used) &
    m$state.deposited != m$state.used
  lost <- !is.na(m$state.deposited) & is.na(m$state.used)
  gained <- is.na(m$state.deposited) & !is.na(m$state.used)
  say(sprintf("CHECK on the %d frame cells with a deposited state label: %d agree, %d differ, %d lost, %d gained",
              nrow(m), sum(agree), sum(disagree), sum(lost), sum(gained)))
  chk_rows[[length(chk_rows) + 1L]] <- data.frame(
    check = c("frame_cells_compared", "agree", "differ", "lost", "gained"),
    n = c(nrow(m), sum(agree), sum(disagree), sum(lost), sum(gained)),
    comparison = "state column used vs identifiability_panel.csv",
    stringsAsFactors = FALSE)
} else {
  say("NOTE: ", chk_path, " absent; check 1 was skipped.")
}

## CHECK 2 -- how far the geojson fallback would have been out.  Run only when
## the deposited lookup is in use and sf is available; it is a provenance
## statement, not a dependency of any plotted number.
if (file.exists(lookup_path) && requireNamespace("sf", quietly = TRUE)) {
  fb <- rebuild_state(cells[, c("cell_id", "lon", "lat")])
  a <- cells$state; b <- fb
  same <- (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
  say(sprintf("CHECK the deposited lookup against the centroid-in-polygon rebuild over all %d cells: %d agree, %d differ",
              length(a), sum(same), sum(!same)))
  chk_rows[[length(chk_rows) + 1L]] <- data.frame(
    check = c("grid_cells_compared", "agree", "differ",
              "deposited_only", "rebuild_only"),
    n = c(length(a), sum(same), sum(!same & !is.na(a) & !is.na(b)),
          sum(!is.na(a) & is.na(b)), sum(is.na(a) & !is.na(b))),
    comparison = "deposited cell_state.csv vs states.geojson rebuild",
    stringsAsFactors = FALSE)
}
if (length(chk_rows))
  write.csv(do.call(rbind, chk_rows),
            file.path(OUT, "SFig1_state_assignment_check.csv"), row.names = FALSE)

## ---- effort and apparent occupancy per unit x window ----------------------
eff <- read.csv(file.path(DATA, "effort_cellyear.csv"), stringsAsFactors = FALSE)
eff <- eff[!is.na(eff$year) & eff$year >= YR0 & eff$year <= YR1, ]
eff$window <- win_of(eff$year)

rec <- read.csv(file.path(DATA, "records_with_cells_allyears.csv"),
                stringsAsFactors = FALSE)
n_all <- nrow(rec)
rec <- rec[!grepl("Community Wildlife Survey", rec$datasetName,
                  ignore.case = TRUE), ]
say(sprintf("Records: %d retained of %d after excluding the Community Wildlife Survey deposits",
            nrow(rec), n_all))
rec <- rec[!is.na(rec$yr) & rec$yr >= YR0 & rec$yr <= YR1 & !is.na(rec$cell_id), ]
rec$window <- win_of(rec$yr)

STATE_UNITS <- c("NSW", "VIC", "QLD", "TAS")
DIV_UNITS   <- c("Murray-Darling Basin", "North East Coast",
                 "South East Coast (NSW)", "South East Coast (Victoria)",
                 "Tasmania")
DIV_LABELS  <- c("Murray-Darling Basin", "North East Coast",
                 "South East Coast (NSW)", "South East Coast (Vic.)",
                 "Tasmania (division)")

tabulate_units <- function(key, units) {
  lk <- cells[, c("cell_id", key)]; names(lk)[2] <- "unit"
  e <- merge(eff, lk, by = "cell_id")
  r <- merge(rec, lk, by = "cell_id")
  do.call(rbind, lapply(units, function(u) {
    ee <- vapply(WINDOWS$label, function(w)
      sum(e$n_effort[which(e$unit == u & e$window == w)]), numeric(1))
    oo <- vapply(WINDOWS$label, function(w)
      length(unique(r$cell_id[which(r$unit == u & r$window == w)])),
      numeric(1))
    data.frame(panel = key, unit = u, window = WINDOWS$label,
               effort = ee, effort_index = ee / ee[1],
               occupied_cells = oo, occupied_index = oo / oo[1],
               stringsAsFactors = FALSE)
  }))
}

tab <- rbind(tabulate_units("state", STATE_UNITS),
             tabulate_units("division", DIV_UNITS))
rownames(tab) <- NULL
write.csv(tab, file.path(OUT, "SFig1_effort_occupancy_timecourse.csv"),
          row.names = FALSE)

say("")
say("=== SFig1: RECORDING EFFORT AND APPARENT OCCUPANCY, INDEXED TO 2004-10 ===")
for (k in c("state", "division")) {
  say(sprintf("-- %s --", k))
  for (u in unique(tab$unit[tab$panel == k])) {
    s <- tab[tab$panel == k & tab$unit == u, ]
    say(sprintf("  %-28s effort %8.0f %8.0f %8.0f  index %.3f %.3f %.3f | occupied cells %4.0f %4.0f %4.0f  index %.3f %.3f %.3f",
                u, s$effort[1], s$effort[2], s$effort[3],
                s$effort_index[1], s$effort_index[2], s$effort_index[3],
                s$occupied_cells[1], s$occupied_cells[2], s$occupied_cells[3],
                s$occupied_index[1], s$occupied_index[2], s$occupied_index[3]))
  }
}
say("")
say("Wrote ", file.path(OUT, "SFig1_effort_occupancy_timecourse.csv"))

# ===========================================================================
# FIGURE
# ---------------------------------------------------------------------------
# Okabe-Ito colours (colour-blind safe) AND a distinct line type and plotting
# symbol for every unit, so the figure is readable in mono.  The deposited
# Python version distinguishes the units by colour alone.
# ===========================================================================

## ---- typography and devices ----------------------------------------------
## The proper glyphs are written as \u escapes, so the source file itself stays
## pure ASCII and is safe on any locale (the container that first ran this had
## LC_CTYPE=C).  They are rendered by the cairo devices, which handle UTF-8 on
## Windows and on Linux alike; if cairo is unavailable the script degrades to
## ASCII equivalents rather than dropping the characters silently.
CAIRO  <- isTRUE(capabilities("cairo"))
TIMES  <- if (CAIRO) "\u00d7" else "x"      # multiplication sign
MINUS  <- if (CAIRO) "\u2212" else "-"      # true minus
TO     <- if (CAIRO) "\u2192" else "->"     # rightwards arrow
APPROX <- if (CAIRO) "\u2248" else "about"  # almost equal to
ENDASH <- if (CAIRO) "\u2013" else "-"      # en dash
open_png <- function(f, w, h) {
  if (CAIRO) png(f, width = w, height = h, units = "in", res = 300, type = "cairo")
  else       png(f, width = w, height = h, units = "in", res = 300)
}
open_pdf <- function(f, w, h) {
  if (CAIRO) cairo_pdf(f, width = w, height = h)
  else       pdf(f, width = w, height = h, useDingbats = FALSE)
}

to_grey <- function(col) {
  m <- grDevices::col2rgb(col) / 255
  g <- 0.299 * m[1, ] + 0.587 * m[2, ] + 0.114 * m[3, ]
  grDevices::rgb(g, g, g)
}

## display labels: en dashes in the figure, plain hyphens in the CSV
WIN_LAB  <- gsub("-", ENDASH, WINDOWS$label, fixed = TRUE)
DIV_DISP <- sub("Murray-Darling", paste0("Murray", ENDASH, "Darling"), DIV_LABELS,
                fixed = TRUE)

PAL_STATE <- c(NSW = "#0072B2", VIC = "#CC79A7", QLD = "#D55E00", TAS = "#009E73")
PAL_DIV   <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#666666")
LTY <- c(1, 2, 4, 5, 3)
PCH <- c(21, 22, 24, 23, 25)

draw_sfig1 <- function(mono = FALSE) {
  cc <- function(x) if (mono) to_grey(x) else x
  par(mfrow = c(2, 2), oma = c(2.6, 1.0, 1.4, 0.6),
      mar = c(1.6, 4.6, 2.4, 0.8), mgp = c(3.0, 0.6, 0),
      cex.axis = 0.92, tcl = -0.3, family = "sans")

  panels <- list(
    list(key = "state",    var = "effort_index",   row = 1,
         units = STATE_UNITS, labs = STATE_UNITS, col = unname(PAL_STATE),
         title = "States",
         ylab = paste0("recording effort\n(indexed to 2004", ENDASH, "10)")),
    list(key = "division", var = "effort_index",   row = 1,
         units = DIV_UNITS, labs = DIV_DISP, col = PAL_DIV,
         title = "Drainage divisions", ylab = NA),
    list(key = "state",    var = "occupied_index", row = 2,
         units = STATE_UNITS, labs = STATE_UNITS, col = unname(PAL_STATE),
         title = NA,
         ylab = paste0("apparent occupied cells\n(indexed to 2004", ENDASH, "10)")),
    list(key = "division", var = "occupied_index", row = 2,
         units = DIV_UNITS, labs = DIV_DISP, col = PAL_DIV,
         title = NA, ylab = NA))

  for (p in panels) {
    sub <- tab[tab$panel == p$key & tab$unit %in% p$units, ]
    yv <- sub[[p$var]]
    yr <- range(c(yv, 1)); pad <- 0.09 * diff(yr)
    par(mar = c(if (p$row == 2) 3.0 else 1.6, 4.6,
                if (p$row == 1) 2.4 else 1.2, 0.8))
    plot(NA, xlim = c(0.82, 3.18), ylim = c(yr[1] - pad, yr[2] + pad),
         xlab = "", ylab = "", axes = FALSE)
    abline(h = 1, col = "#CCCCCC", lwd = 1)
    for (j in seq_along(p$units)) {
      s <- sub[sub$unit == p$units[j], ]
      s <- s[match(WINDOWS$label, s$window), ]
      lines(1:3, s[[p$var]], col = cc(p$col[j]), lwd = 2.0, lty = LTY[j])
      points(1:3, s[[p$var]], pch = PCH[j], bg = cc(p$col[j]),
             col = cc(p$col[j]), cex = 1.15)
    }
    box(bty = "l", lwd = 1)
    ## finer ticks than the base default, closer to the deposited figure
    us <- par("usr")[3:4]
    tk <- pretty(us, n = 7); tk <- tk[tk >= us[1] & tk <= us[2]]
    axis(2, at = tk, las = 1, lwd = 0, lwd.ticks = 1)
    if (p$row == 2) {
      axis(1, at = 1:3, labels = WIN_LAB, lwd = 0, lwd.ticks = 1,
           cex.axis = 1.0)
    } else {
      axis(1, at = 1:3, labels = FALSE, lwd = 0, lwd.ticks = 1)
    }
    if (!is.na(p$ylab)) {
      ll <- strsplit(p$ylab, "\n", fixed = TRUE)[[1]]
      mtext(ll[1], side = 2, line = 3.5, cex = 0.82)
      mtext(ll[2], side = 2, line = 2.6, cex = 0.82)
    }
    if (!is.na(p$title)) mtext(p$title, side = 3, line = 0.8, cex = 1.05)
    if (p$row == 1)
      legend("topleft", inset = c(0.015, 0.02), legend = p$labs,
             col = cc(p$col), lty = LTY[seq_along(p$units)], lwd = 2.0,
             pch = PCH[seq_along(p$units)], pt.bg = cc(p$col), pt.cex = 1.0,
             bty = "n", cex = 0.8, seg.len = 2.4, y.intersp = 1.12)
  }
  invisible(NULL)
}

W <- 9.6; H <- 7.1
open_png(file.path(FIG, "SFig1_R.png"), W, H);      draw_sfig1(FALSE); dev.off()
open_pdf(file.path(FIG, "SFig1_R.pdf"), W, H);      draw_sfig1(FALSE); dev.off()
open_png(file.path(FIG, "SFig1_R_grey.png"), W, H); draw_sfig1(TRUE);  dev.off()

say("Wrote ", file.path(FIG, "SFig1_R.png"))
say("Wrote ", file.path(FIG, "SFig1_R.pdf"), "   (the deposit has no PDF for SFig1)")
say("Wrote ", file.path(FIG, "SFig1_R_grey.png"), "  (greyscale proof)")
say(sprintf("R24 complete in %.1f s",
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
