## =====================================================================
## R20_figure3.R
##
## What it does : draws Figure 3 in ggplot2 -- New South Wales catchments
##                within the plausible platypus range, panel (a) recording
##                effort from the broader Atlas pool 2004-2024 and panel
##                (b) coverage of the 2006 community wildlife survey of
##                Lunney et al. (2026).  Port of
##                analysis/rangemask_02_figure_R2.py.
##
## Reads  : data/nsw_catchments_simplified.geojson  (DEPOSITED geometry --
##            the original shapefile is never touched)
##          outputs/T_S8_2_catchment_classes_2006.csv  (written by R20)
## Writes : figures/Figure3_R.png   (300 dpi)
##          figures/Figure3_R.pdf   (vector)
##          figures/Figure3_R_grey.png (greyscale proof)
##          outputs/F3_figure_values.csv  (every number the figure carries)
## Supports: Figure 3 of the Reply, and Supplementary Section S8.
## Run time: about 20 seconds.
## Determinism: nothing stochastic; no seed required.
##
## PATH ASSUMPTION: the working directory is the package root.
##
## DESIGN, carried over from the corrected Python figure:
##   * panel labels "(a)" and "(b)", matching Figures 1 and 2;
##   * "Lunney et al. (2026)" named in full in panel (b) -- bare surnames
##     are banned by the revision style brief;
##   * the range mask is shown with its three classes distinguished:
##     grey "no record", hatched "marginal range, episodic dispersal",
##     white "masked, outside plausible range";
##   * logarithmic colour scales, each on ITS OWN range and ITS OWN colour
##     map (YlOrRd for effort, PuBu for survey coverage), so the two
##     panels cannot be misread as sharing a scale;
##   * "New South Wales" spelled out; en dash in "2004-2024";
##   * 300 dpi PNG, vector PDF, and a greyscale proof.
##   * catchments with no 25 km grid-cell centroid at all (Paroo, Warrego,
##     Bulloo, Cooper, Lake Frome, Lake Bancannia, Lake George) are
##     off-range and drawn white, so the state outline stays whole.
##
## Hatching: ggplot2 3.4.4 has no pattern fill, and adding ggpattern for
## one hatch is not worth a dependency.  The hatch is drawn as real
## diagonal line segments clipped to the marginal catchments, which is
## what the matplotlib hatch is; the legend key that matches it is a small
## custom grid grob.  British/Australian spelling throughout.
## =====================================================================

suppressMessages({library(sf); library(ggplot2); library(patchwork); library(grid)})
## ragg gives a text-shaping engine that renders the en dash and the
## degree sign correctly on every platform; it is already a dependency of
## the tidyverse graphics stack, so nothing new is added.
source(file.path("code", "R15_coverage_common.R"))
sf::sf_use_s2(FALSE)

NORECS   <- "#bdbdbd"   # in the table, but zero records on this panel's measure
EDGE     <- "#555555"
OFFRANGE <- "white"     # masked: outside the plausible range
XLIM <- c(140.5, 154); YLIM <- c(-38, -28.2)

cat("\n=== R20  Figure 3 (ggplot2, from the deposited GeoJSON) ===\n")

cat_sf <- load_catchments()
ct <- utils::read.csv(p_out("T_S8_2_catchment_classes_2006.csv"),
                      stringsAsFactors = FALSE)

## Class of every polygon: catchments absent from the grid table are
## outside the plausible range and are masked.
cat_sf$mask_class <- ct$mask_class[match(cat_sf$TAG, ct$catchment)]
cat_sf$mask_class[is.na(cat_sf$mask_class)] <- "excluded"
cat_sf$total_effort   <- ct$total_effort[match(cat_sf$TAG, ct$catchment)]
cat_sf$lunney_records <- ct$lunney_records[match(cat_sf$TAG, ct$catchment)]

inr_tbl <- ct[ct$mask_class != "excluded", ]

## ---- the hatch, as real diagonal segments clipped to the marginals -----
hatch_lines <- function(g, spacing = 0.32) {
  bb <- sf::st_bbox(g)
  ## family of lines y = x + b at 45 degrees, b chosen so the family
  ## sweeps the whole bounding box
  cs <- seq(unname(bb["ymin"] - bb["xmax"]), unname(bb["ymax"] - bb["xmin"]),
            by = spacing)
  segs <- lapply(cs, function(b0)
    sf::st_linestring(cbind(c(bb["xmin"], bb["xmax"]),
                            c(bb["xmin"] + b0, bb["xmax"] + b0))))
  ln <- sf::st_sfc(segs, crs = sf::st_crs(g))
  suppressWarnings(sf::st_intersection(ln, sf::st_union(sf::st_geometry(g))))
}
marg <- cat_sf[cat_sf$mask_class == "marginal", ]
hatch <- if (nrow(marg)) sf::st_sf(geometry = hatch_lines(marg)) else NULL

## ---- legend key that draws a swatch, hatched when asked ---------------
## The hatch flag rides on the `shape` aesthetic (1 = hatched), which
## nothing else in this figure uses.
draw_key_maskclass <- function(data, params, size) {
  gl <- list(grid::rectGrob(gp = grid::gpar(fill = data$colour, col = EDGE,
                                            lwd = 0.6)))
  if (isTRUE(data$shape == 1)) {
    o <- seq(-1, 1, by = 0.28)
    gl <- c(gl, list(grid::clipGrob(), grid::segmentsGrob(
      x0 = grid::unit(o, "npc"), y0 = grid::unit(0, "npc"),
      x1 = grid::unit(o + 1, "npc"), y1 = grid::unit(1, "npc"),
      gp = grid::gpar(col = EDGE, lwd = 0.6))))
  }
  do.call(grid::grobTree, gl)
}

## Three off-canvas dummy squares carry the class legend; coord_sf clips
## them out of the map.  They exist only so the legend can be built with
## the colour scale, leaving the fill scale free for the colourbar.
dummy_sf <- function(labs) {
  sq <- lapply(seq_along(labs), function(i)
    sf::st_polygon(list(cbind(c(200, 201, 201, 200, 200) + i,
                              c(0, 0, 1, 1, 0)))))
  sf::st_sf(class = factor(labs, levels = labs),
            geometry = sf::st_sfc(sq, crs = sf::st_crs(cat_sf)))
}

panel <- function(column, palette, title, bar_label, norec_label) {
  d <- cat_sf
  v <- d[[column]]
  d$val <- ifelse(!is.na(v) & v >= 1 & d$mask_class != "excluded", v, NA_real_)
  inr <- d[d$mask_class != "excluded", ]
  exc <- d[d$mask_class == "excluded", ]
  vv <- inr_tbl[[column]]
  lims <- if (column == "total_effort") c(max(1, min(vv[vv > 0])), max(vv))
          else c(1, max(vv))
  labs <- c(norec_label,
            "Hatched: marginal range, episodic dispersal",
            "Masked: outside plausible range (arid far west)")
  dm <- dummy_sf(labs)

  p <- ggplot() +
    geom_sf(data = exc, fill = OFFRANGE, colour = EDGE, linewidth = 0.18) +
    geom_sf(data = inr, aes(fill = val), colour = EDGE, linewidth = 0.18)
  if (!is.null(hatch))
    p <- p + geom_sf(data = hatch, colour = EDGE, linewidth = 0.16)
  p <- p +
    geom_sf(data = dm, aes(colour = class), fill = NA, linewidth = 0.18,
            show.legend = "point", key_glyph = draw_key_maskclass) +
    scale_fill_distiller(palette = palette, direction = 1,
                         trans = "log10", limits = lims,
                         na.value = NORECS, name = bar_label,
                         guide = guide_colourbar(order = 1, barheight = unit(46, "mm"),
                                                 barwidth = unit(3.6, "mm"),
                                                 ticks.colour = "grey30",
                                                 frame.colour = "grey30")) +
    scale_colour_manual(values = stats::setNames(c(NORECS, OFFRANGE, OFFRANGE), labs),
                        name = NULL, drop = FALSE,
                        guide = guide_legend(order = 2, byrow = TRUE,
                          override.aes = list(shape = c(0, 1, 0)))) +
    coord_sf(xlim = XLIM, ylim = YLIM, expand = FALSE,
             default_crs = sf::st_crs(cat_sf)) +
    scale_x_continuous(breaks = seq(142, 154, 2),
                       labels = function(b) paste0(b, "\u00b0E")) +
    scale_y_continuous(breaks = seq(-38, -28, 2),
                       labels = function(b) paste0(abs(b), "\u00b0S")) +
    labs(title = title, x = "Longitude", y = "Latitude") +
    theme_bw(base_size = 10) +
    theme(plot.title = element_text(size = 10.5, hjust = 0.5, lineheight = 1.15,
                                    margin = margin(b = 5)),
          panel.grid = element_line(colour = "grey92", linewidth = 0.2),
          legend.position = "right", legend.box = "vertical",
          legend.box.just = "left",
          legend.margin = margin(2, 2, 2, 2),
          legend.key.size = unit(4.2, "mm"),
          legend.text = element_text(size = 6.4),
          legend.title = element_text(size = 8),
          legend.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(3, 3, 3, 3))
  p
}

pa <- panel("total_effort", "YlOrRd",
            "(a) Recording effort\n(target-group records 2004\u20132024, log; in-range only)",
            "Effort records\n(log)", "No effort records")
pb <- panel("lunney_records", "PuBu",
            "(b) Coverage of the 2006 survey of Lunney et al. (2026)\n(2006 survey records per catchment, log; in-range only)",
            "2006 survey\nrecords (log)", "No 2006 survey record")

fig <- (pa | pb) +
  plot_annotation(
    title = paste0("New South Wales catchments within the plausible platypus ",
                   "range: recording effort and coverage of the 2006 survey of ",
                   "Lunney et al. (2026)\n(arid, largely endorheic far west ",
                   "masked out)"),
    theme = theme(plot.title = element_text(size = 11, hjust = 0.5,
                                            lineheight = 1.2,
                                            margin = margin(t = 2, b = 4)),
                  plot.margin = margin(4, 4, 2, 4)))

png_path  <- p_fig("Figure3_R.png")
pdf_path  <- p_fig("Figure3_R.pdf")
grey_path <- p_fig("Figure3_R_grey.png")

FIG_W <- 13.0; FIG_H <- 4.85
## ragg shapes the en dash and the degree sign correctly on every
## platform; fall back to the cairo PNG device if it is not installed.
png_device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else NULL
if (is.null(png_device)) {
  message("ragg not installed -- using the default PNG device; check the ",
          "en dash in the panel (a) title.")
  ggsave(png_path, fig, width = FIG_W, height = FIG_H, dpi = 300, units = "in",
         bg = "white")
} else {
  ggsave(png_path, fig, width = FIG_W, height = FIG_H, dpi = 300, units = "in",
         bg = "white", device = png_device)
}
ggsave(pdf_path, fig, width = FIG_W, height = FIG_H, units = "in",
       device = grDevices::cairo_pdf, bg = "white")

## greyscale proof (the journal may print mono); ITU-R BT.601 luminance
if (requireNamespace("png", quietly = TRUE)) {
  im <- png::readPNG(png_path)
  lum <- 0.299 * im[, , 1] + 0.587 * im[, , 2] + 0.114 * im[, , 3]
  png::writePNG(array(lum, c(dim(lum), 1)), grey_path)
} else {
  message("package 'png' not installed -- greyscale proof skipped.")
}

## ---- console + file cross-check of the numbers the figure carries -----
led <- new_ledger()
ledger_add(led, "in-range catchments drawn", nrow(inr_tbl),
           sprintf("core %d, marginal %d; excluded %d",
                   sum(ct$mask_class == "core"), sum(ct$mask_class == "marginal"),
                   sum(ct$mask_class == "excluded")))
ledger_add(led, "in-range catchments with 0 2006 survey records",
           paste(inr_tbl$catchment[inr_tbl$lunney_records == 0], collapse = "; "),
           "drawn grey")
ledger_add(led, "in-range CORE catchments with 0 2006 survey records",
           if (any(inr_tbl$lunney_records == 0 & inr_tbl$mask_class == "core"))
             paste(inr_tbl$catchment[inr_tbl$lunney_records == 0 &
                                     inr_tbl$mask_class == "core"], collapse = "; ")
           else "none", "")
ledger_add(led, "panel (a) effort colour range",
           sprintf("%.0f to %.0f", min(inr_tbl$total_effort[inr_tbl$total_effort > 0]),
                   max(inr_tbl$total_effort)), "YlOrRd, log10")
ledger_add(led, "panel (b) survey-record colour range",
           sprintf("1 to %d", max(inr_tbl$lunney_records)), "PuBu, log10")
ledger_add(led, "polygons drawn from the deposited GeoJSON", nrow(cat_sf),
           "no reference to the original shapefile")
utils::write.csv(ledger_df(led), p_out("F3_figure_values.csv"), row.names = FALSE)

cat("\nsaved", png_path, "\nsaved", pdf_path, "\nsaved", grey_path, "\n")
cat("R20 done.\n")
