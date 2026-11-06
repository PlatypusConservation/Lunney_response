## ---------------------------------------------------------------------------
## R13_figure2.R
##
## WHAT IT DOES
##   Regenerates Figure 2 of the Reply in ggplot2 from the R fits of
##   R12_identifiability.R.  Two panels:
##     (a) the estimated effect of year on occupancy, in logit per decade,
##         without and with recording effort, at the cell-year and the
##         annual-index scale, with 95 per cent intervals;
##     (b) the annual occupancy index and the annual mean log recording
##         effort, on twin axes, showing that the two series track each other.
##   Scope (New South Wales) and the panel dimensions are stated on the figure.
##
##   Design: colour-blind safe (a blue / vermillion / grey set drawn from the
##   Okabe-Ito palette, which is distinguishable under deuteranopia,
##   protanopia and tritanopia), and legible in greyscale because every series
##   is also separated by marker shape, fill (open versus solid) and line type,
##   and the two lightnesses differ.  A greyscale proof is written alongside.
##
## READS   outputs/S5_identifiability_panel.csv  (through R12; written by R28)
##         data/ms_cell_state_catchment.csv
##         code/R12_identifiability.R  (sourced for the fits, so the figure
##                                      cannot drift from the reported numbers)
## WRITES  figures/Figure2_identifiability_nsw.png   (300 dpi)
##         figures/Figure2_identifiability_nsw.pdf
##         figures/Figure2_identifiability_nsw_grey.png (greyscale proof)
##         outputs/F2_panel_a_estimates.csv
## SUPPORTS  Figure 2 (main text).
## RUNTIME  about 10 seconds.
##
## PATHS   Working directory must be the package root.  No setwd().
## NOTE    ggplot2 3.4.4; nothing added in 3.5 or later is used.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

OUT <- "outputs"; FIG <- "figures"
dir.create(FIG, showWarnings = FALSE)

t_start <- Sys.time()

## Re-run the regressions so the figure and the reported numbers cannot drift.
cat("-- sourcing R12_identifiability.R for the fitted values --\n")
src <- new.env()
sink(tempfile()); on.exit(sink(), add = TRUE)
sys.source(file.path("code", "R12_identifiability.R"), envir = src)
sink(); on.exit(NULL)

cy1 <- src$cy1; cy2 <- src$cy2; ay1 <- src$ay1; ay2 <- src$ay2
ann <- src$ann; r_oe <- src$r_oe
N_CELLS <- src$N_CELLS; N_CY <- src$N_CY; N_CATCH <- src$N_CATCH
YR0 <- src$YR0; YR1 <- src$YR1

cat(sprintf("New South Wales: %d cells, %s cell-years, %d catchments, %d-%d\n",
            N_CELLS, format(N_CY, big.mark = ","), N_CATCH, YR0, YR1))

## ---- Colours --------------------------------------------------------------
## Okabe-Ito: blue #0072B2, vermillion #D55E00, orange #E69F00, grey #595959.
COL_PLAIN <- "#595959"   # models without effort
COL_EFF   <- "#D55E00"   # models with effort
COL_OCC   <- "#0072B2"   # annual occupancy index
COL_LE    <- "#C87F0A"   # annual mean log effort (darkened Okabe-Ito
                         # orange, for contrast on white while staying
                         # distinguishable from the blue under all three
                         # common forms of colour-vision deficiency)

## ---- Panel (a) ------------------------------------------------------------
pa_dat <- data.frame(
  label = factor(
    c("Cell-year scale\nyear only",
      "Cell-year scale\nyear and recording effort",
      "Annual-index scale\nyear only",
      "Annual-index scale\nyear and recording effort"),
    levels = rev(c("Cell-year scale\nyear only",
                   "Cell-year scale\nyear and recording effort",
                   "Annual-index scale\nyear only",
                   "Annual-index scale\nyear and recording effort"))),
  model = factor(c("Year only", "Year and recording effort",
                   "Year only", "Year and recording effort"),
                 levels = c("Year only", "Year and recording effort")),
  est = c(cy1["est"], cy2["est"], ay1["est"], ay2["est"]),
  lo  = c(cy1["lo"],  cy2["lo"],  ay1["lo"],  ay2["lo"]),
  hi  = c(cy1["hi"],  cy2["hi"],  ay1["hi"],  ay2["hi"]),
  stringsAsFactors = FALSE)
utils::write.csv(pa_dat, file.path(OUT, "F2_panel_a_estimates.csv"), row.names = FALSE)

make_a <- function(grey = FALSE) {
  cols <- if (grey) c("Year only" = "#7A7A7A",
                      "Year and recording effort" = "#101010")
          else c("Year only" = COL_PLAIN,
                 "Year and recording effort" = COL_EFF)
  ggplot(pa_dat, aes(x = est, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey20",
               linewidth = 0.45) +
    geom_errorbarh(aes(xmin = lo, xmax = hi, colour = model),
                   height = 0.16, linewidth = 0.85) +
    geom_point(aes(colour = model, shape = model, fill = model), size = 3.1,
               stroke = 0.9) +
    ## the annotation points at the annual-index row, whose interval crosses 0
    annotate("segment", x = ay2["est"] + 0.30, xend = ay2["est"] + 0.05,
             y = 1.35, yend = 1.06, colour = cols[["Year and recording effort"]],
             linewidth = 0.5, arrow = arrow(length = unit(0.07, "in"),
                                            type = "closed")) +
    annotate("text", x = ay2["est"] + 0.33, y = 1.44,
             label = "interval includes zero\nonce effort is included",
             hjust = 0, vjust = 0.5, size = 2.85, lineheight = 0.98,
             colour = cols[["Year and recording effort"]]) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_fill_manual(values = c("Year only" = "white",
                                 "Year and recording effort" =
                                   cols[["Year and recording effort"]]),
                      name = NULL) +
    scale_shape_manual(values = c("Year only" = 21,
                                  "Year and recording effort" = 22),
                       name = NULL) +
    scale_x_continuous(limits = c(-0.45, 1.90),
                       breaks = seq(0, 1.5, by = 0.5)) +
    coord_cartesian(clip = "off") +
    labs(x = "Estimated effect of year on occupancy\n(logit per decade, with 95 per cent confidence interval)",
         y = NULL,
         title = "(a) Year effect, without and with recording effort",
         subtitle = sprintf("New South Wales; %d cells, %s cell-years,\n%d catchments, %d to %d",
                            N_CELLS, format(N_CY, big.mark = ","), N_CATCH,
                            YR0, YR1)) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.35),
          axis.text.y = element_text(size = 8.4, lineheight = 0.95),
          plot.title = element_text(size = 11, face = "plain"),
          plot.subtitle = element_text(size = 8.8, colour = "grey25",
                                       lineheight = 1.05),
          legend.position = "none",
          plot.margin = margin(6, 10, 6, 6))
}

## ---- Panel (b) ------------------------------------------------------------
## Twin axes: the log-effort series is linearly rescaled onto the occupancy
## axis, and the secondary axis inverts that transformation.
rng_o <- range(ann$occ); rng_l <- range(ann$le)
pad <- function(r, f = 0.10) c(r[1] - diff(r) * f, r[2] + diff(r) * f)
lim_o <- pad(rng_o); lim_l <- pad(rng_l)
to_occ   <- function(x) (x - lim_l[1]) / diff(lim_l) * diff(lim_o) + lim_o[1]
from_occ <- function(x) (x - lim_o[1]) / diff(lim_o) * diff(lim_l) + lim_l[1]

pb_dat <- rbind(
  data.frame(year = ann$year, value = ann$occ,          series = "occ"),
  data.frame(year = ann$year, value = to_occ(ann$le),   series = "le"))
pb_dat$series <- factor(pb_dat$series, levels = c("occ", "le"),
                        labels = c("Annual occupancy index (left axis)",
                                   "Annual mean log recording effort (right axis)"))

make_b <- function(grey = FALSE) {
  cols <- if (grey) stats::setNames(c("#101010", "#6E6E6E"), levels(pb_dat$series))
          else stats::setNames(c(COL_OCC, COL_LE), levels(pb_dat$series))
  ggplot(pb_dat, aes(x = year, y = value, colour = series, shape = series,
                     linetype = series, fill = series)) +
    geom_line(linewidth = 0.85) +
    geom_point(size = 2.2, stroke = 0.8) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_fill_manual(values = stats::setNames(c(cols[[1]], "white"),
                                               levels(pb_dat$series)), name = NULL) +
    scale_shape_manual(values = stats::setNames(c(21, 22), levels(pb_dat$series)),
                       name = NULL) +
    scale_linetype_manual(values = stats::setNames(c("solid", "22"),
                                                   levels(pb_dat$series)),
                          name = NULL) +
    scale_x_continuous(breaks = seq(2004, 2024, by = 4),
                       limits = c(YR0 - 0.6, YR1 + 0.6)) +
    scale_y_continuous(
      name = "Annual occupancy index\n(proportion of frame cells recorded)",
      limits = lim_o,
      sec.axis = sec_axis(~ from_occ(.),
                          name = "Annual mean log recording effort")) +
    labs(x = "Year",
         title = "(b) Apparent occupancy tracks recording effort",
         subtitle = sprintf("New South Wales; r = %.2f between the two annual series\n",
                            r_oe)) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey90", linewidth = 0.35),
          plot.title = element_text(size = 11, face = "plain"),
          plot.subtitle = element_text(size = 8.8, colour = "grey25"),
          axis.title.y.left  = element_text(colour = if (grey) "grey15" else COL_OCC,
                                            size = 9),
          axis.text.y.left   = element_text(colour = if (grey) "grey15" else COL_OCC),
          axis.title.y.right = element_text(colour = if (grey) "grey35" else COL_LE,
                                            size = 9, angle = 90),
          axis.text.y.right  = element_text(colour = if (grey) "grey35" else COL_LE),
          legend.position = c(0.02, 0.985),
          legend.justification = c(0, 1),
          legend.background = element_rect(fill = "white", colour = "grey70",
                                           linewidth = 0.3),
          legend.key = element_blank(),
          legend.text = element_text(size = 7.8),
          legend.key.width = unit(0.34, "in"),
          legend.margin = margin(3, 5, 3, 4),
          plot.margin = margin(6, 6, 6, 10))
}

build <- function(grey = FALSE)
  make_a(grey) + make_b(grey) + plot_layout(ncol = 2, widths = c(1.02, 1))

## ---- Save -----------------------------------------------------------------
W <- 11.0; H <- 4.6
png_path  <- file.path(FIG, "Figure2_identifiability_nsw.png")
pdf_path  <- file.path(FIG, "Figure2_identifiability_nsw.pdf")
grey_path <- file.path(FIG, "Figure2_identifiability_nsw_grey.png")

ggsave(png_path,  build(FALSE), width = W, height = H, dpi = 300, units = "in")
ggsave(pdf_path,  build(FALSE), width = W, height = H, units = "in",
       device = grDevices::cairo_pdf)
ggsave(grey_path, build(TRUE),  width = W, height = H, dpi = 150, units = "in")

cat("saved", png_path, "\n")
cat("saved", pdf_path, "\n")
cat("saved", grey_path, "\n")
cat(sprintf("Run time %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
cat("R13 complete.\n")
