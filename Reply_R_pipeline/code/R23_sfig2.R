# ---------------------------------------------------------------------------
# R23_sfig2.R
#
# WHAT IT DOES
#   Draws SFig2 of the Reply to Lunney et al. (2026) in R: the binomial
#   symmetry illustration, in BOTH directions.  Port of the figure half of
#   analysis/a5_symmetry_R1.py.
#
#     (a) TRUE occupancy falls 40 per cent (280 -> 168 of 400 cells) while the
#         expected OBSERVED occupied-cell count rises 28 -> 167 (about +495%):
#         growing effort can hide a real decline.
#     (b) TRUE occupancy rises 40 per cent (200 -> 280 cells) while the expected
#         observed count rises 20 -> 278 (about +1,288%): growing effort can
#         also grossly overstate a real increase.
#
#   The growth in observation is IDENTICAL in the two panels -- per-visit
#   detection 0.10 -> 0.55 and visits per cell 1 -> 6 over 2004-2024 -- so the
#   only difference between the panels is the direction of the true trajectory.
#   Neither panel is evidence about which happened; the point is that the
#   observed series is nearly uninformative about the sign or the size of the
#   true change once effort is free to vary.
#
# MODEL
#   E[observed occupied cells] = psi * N * (1 - (1 - p)^k)
#     psi = true occupancy probability, p = per-visit detection probability,
#     k = visits per cell, N = 400 cells.
#   psi, p and k follow straight lines in year; p and k are identical in the two
#   panels.  One stochastic realisation per panel is drawn as
#   rbinom(N, psi * (1 - (1 - p)^k)) for illustration only.
#
# READS   outputs/SFig2_binomial_symmetry_series.csv  written by
#           code/R05_binomial_symmetry.R: the series, including the one
#           stochastic realisation, is taken from there and plotted.  This
#           script no longer generates or writes the series itself, so there
#           is one series file and one realisation in the deposit.
#         outputs/SFig2_headline_values.csv  (also R05).  Its six headline
#           quantities are CHECKED against the ones recomputed here from the
#           series, and the script stops if they disagree.
# WRITES  figures/SFig2_R.png        300 dpi raster
#         figures/SFig2_R.pdf        vector
#         figures/SFig2_R_grey.png   greyscale proof (mono-print check)
#         outputs/SFig2_summary.csv  the headline percentages
#
# SUPPORTS  SFig2 of the Supplementary.
#
# ASSUMES the working directory is the package root.  Portable paths only.
# DETERMINISTIC: no random numbers here.  The realisation is R05's, drawn with
#   set.seed(7).  NOTE the realised points cannot be identical to the
#   Python's, which used numpy's PCG64 generator (np.random.default_rng(7));
#   R's Mersenne-Twister draws a different sequence from the same nominal
#   seed.  The expectation curves -- which carry every number in the caption
#   -- are identical.
# RUN TIME  about 2 seconds.
# ---------------------------------------------------------------------------

t_start <- Sys.time()

OUT <- "outputs"
FIG <- "figures"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

say <- function(...) cat(..., "\n", sep = "")

## ---- the two scenarios, read from R05's series ------------------------------
ser_path <- file.path(OUT, "SFig2_binomial_symmetry_series.csv")
if (!file.exists(ser_path))
  stop("R23: ", ser_path, " is missing.  Run code/R05_binomial_symmetry.R first.")
ser <- read.csv(ser_path, stringsAsFactors = FALSE)

years   <- sort(unique(ser$year))
T       <- length(years)
N       <- unique(ser$n_cells)
stopifnot(length(N) == 1L)
p_visit <- ser$p_visit[ser$panel == "decline"][order(ser$year[ser$panel == "decline"])]
visits  <- ser$visits[ser$panel == "decline"][order(ser$year[ser$panel == "decline"])]
## the effort trajectory must be identical in the two panels
stopifnot(isTRUE(all.equal(p_visit,
  ser$p_visit[ser$panel == "increase"][order(ser$year[ser$panel == "increase"])])))

SCEN <- list(
  list(key = "decline",
       tag = "(a) True occupancy falls 40 per cent",
       note = c("Growing effort can HIDE a real decline:",
                "the observed count rises while true occupancy falls.")),
  list(key = "increase",
       tag = "(b) True occupancy rises 40 per cent",
       note = c("Growing effort can also OVERSTATE a real increase:",
                "the observed rise is far larger than the true one."))
)

summ <- list()
for (i in seq_along(SCEN)) {
  d <- ser[ser$panel == SCEN[[i]]$key, ]
  d <- d[order(d$year), ]
  stopifnot(nrow(d) == T)
  true_occ <- d$true_occupied_cells
  obs_occ  <- d$expected_observed_cells
  d_true <- 100 * (true_occ[T] - true_occ[1]) / true_occ[1]
  d_obs  <- 100 * (obs_occ[T]  - obs_occ[1])  / obs_occ[1]
  SCEN[[i]]$psi      <- d$psi_true
  SCEN[[i]]$true_occ <- true_occ
  SCEN[[i]]$obs_occ  <- obs_occ
  SCEN[[i]]$real     <- d$observed_realisation_R
  SCEN[[i]]$d_true   <- d_true
  SCEN[[i]]$d_obs    <- d_obs
  summ[[i]] <- data.frame(panel = SCEN[[i]]$key,
                          true_start = true_occ[1], true_end = true_occ[T],
                          true_change_pct = d_true,
                          observed_start = obs_occ[1], observed_end = obs_occ[T],
                          observed_change_pct = d_obs)
}
summ <- do.call(rbind, summ)
write.csv(summ, file.path(OUT, "SFig2_summary.csv"), row.names = FALSE)

say("=== BINOMIAL SYMMETRY, BOTH DIRECTIONS (SFig2) ===")
for (i in seq_len(nrow(summ)))
  say(sprintf("  %-9s: true %6.0f -> %6.0f (%+6.1f%%)   observed %6.1f -> %6.1f (%+8.1f%%)",
              summ$panel[i], summ$true_start[i], summ$true_end[i], summ$true_change_pct[i],
              summ$observed_start[i], summ$observed_end[i], summ$observed_change_pct[i]))
say(sprintf("  identical in both panels: per-visit detection %.2f -> %.2f, visits %.0f -> %.0f, N = %d",
            p_visit[1], p_visit[T], visits[1], visits[T], N))
say("Read  ", ser_path, " (written by R05)")
say("Wrote ", file.path(OUT, "SFig2_summary.csv"))

## ---- CHECK against R05's headline file, if it has been run ----------------
hv_path <- file.path(OUT, "SFig2_headline_values.csv")
if (file.exists(hv_path)) {
  hv <- read.csv(hv_path, stringsAsFactors = FALSE)
  hv <- hv[match(summ$panel, hv$panel), ]
  d <- max(abs(c(hv$true_start_cells      - summ$true_start,
                 hv$true_end_cells        - summ$true_end,
                 hv$true_change_pct       - summ$true_change_pct,
                 hv$observed_start_cells  - summ$observed_start,
                 hv$observed_end_cells    - summ$observed_end,
                 hv$observed_change_pct   - summ$observed_change_pct)))
  say(sprintf("CHECK vs %s: max |difference| across the six headline quantities in both panels = %.3e",
              hv_path, d))
  if (d > 1e-6) stop("R23: the plotted series disagree with ", hv_path)
} else {
  say("NOTE: ", hv_path, " not present (code/R05_binomial_symmetry.R has not been run); check skipped.")
}

# ===========================================================================
# FIGURE
# ---------------------------------------------------------------------------
# Colour-blind-safe pair at equal salience; every series is ALSO separated by
# line style (true = solid, expected observed = dashed, detection = dotted,
# realisation = open circles) so the figure survives mono printing.
# ===========================================================================
to_grey <- function(col) {
  m <- grDevices::col2rgb(col) / 255
  g <- 0.299 * m[1, ] + 0.587 * m[2, ] + 0.114 * m[3, ]
  grDevices::rgb(g, g, g)
}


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

pct <- function(v) sprintf("%s%.0f%%", if (v >= 0) "+" else MINUS, abs(v))

draw_sfig2 <- function(mono = FALSE) {
  cc <- function(x) if (mono) to_grey(x) else x
  C_TRUE <- cc("#1B3F73")
  C_OBS  <- cc("#CC6677")
  C_DET  <- cc("#6E6E6E")

  par(mfrow = c(1, 2), oma = c(2.6, 0, 0, 0), mgp = c(2.7, 0.65, 0),
      cex.axis = 0.88, cex.lab = 0.95, tcl = -0.32, family = "sans")

  ## mirrored margins: the y label sits left of panel (a) and the detection
  ## label right of panel (b), and the two plot regions stay the same width
  ## (4.4 + 1.6 lines of margin either way).
  MAR <- list(c(4.0, 4.4, 3.8, 1.6), c(4.0, 1.6, 3.8, 4.4))

  for (i in seq_along(SCEN)) {
    par(mar = MAR[[i]])
    sc <- SCEN[[i]]
    plot(NA, xlim = c(years[1] - 0.6, years[T] + 0.6), ylim = c(0, N),
         xlab = "", ylab = "", axes = FALSE, xaxs = "i", yaxs = "i")

    ## per-visit detection, plotted on the shared 0-1 right-hand scale
    lines(years, p_visit * N, col = C_DET, lwd = 1.7, lty = 3)
    lines(years, sc$true_occ, col = C_TRUE, lwd = 2.6, lty = 1)
    lines(years, sc$obs_occ,  col = C_OBS,  lwd = 2.6, lty = 2)
    points(years, sc$real, pch = 21, bg = "white", col = C_OBS, cex = 0.95, lwd = 1.2)

    axis(1, at = seq(2004, 2024, 4), lwd = 0, lwd.ticks = 1)
    if (i == 1) {
      axis(2, at = seq(0, 400, 50), las = 1, lwd = 0, lwd.ticks = 1)
      title(ylab = sprintf("Occupied cells (of %d)", N), line = 2.9)
    }
    if (i == 2) {
      axis(4, at = seq(0, N, N / 5), labels = sprintf("%.1f", seq(0, 1, 0.2)),
           las = 1, lwd = 0, lwd.ticks = 1, col.axis = C_DET)
      mtext("Per-visit detection probability (identical in both panels)",
            side = 4, line = 2.9, cex = 0.8, col = C_DET)
    }
    title(xlab = "Year", line = 2.2)
    ## left and bottom spines only (top and right suppressed, as in the Python)
    box(bty = if (i == 2) "u" else "l", lwd = 1)

    mtext(sc$tag, side = 3, line = 1.9, cex = 0.94)
    mtext(sprintf("true %.0f %s %.0f cells (%s);  observed %.0f %s %.0f cells (%s)",
                  sc$true_occ[1], TO, sc$true_occ[T], pct(sc$d_true),
                  sc$obs_occ[1], TO, sc$obs_occ[T], pct(sc$d_obs)),
          side = 3, line = 0.7, cex = 0.94)

    ## the interpretive note, inside the panel, on a white plate
    usr <- par("usr"); cx <- 0.8
    w <- max(strwidth(sc$note, cex = cx))
    lh <- strheight("Mg", cex = cx) * 1.5
    x0 <- usr[1] + 0.035 * (usr[2] - usr[1])
    y1 <- usr[4] - 0.035 * (usr[4] - usr[3])
    px <- strwidth("n", cex = cx) * 0.9; py <- strheight("n", cex = cx) * 0.9
    rect(x0 - px, y1 - 2 * lh - py, x0 + w + px, y1 + py,
         col = grDevices::adjustcolor("white", 0.94), border = "#BBBBBB", lwd = 0.7)
    for (j in seq_along(sc$note))
      text(x0, y1 - (j - 0.5) * lh, sc$note[j], adj = c(0, 0.5),
           cex = cx, col = "#333333")
  }

  ## ---- one shared legend beneath both panels ------------------------------
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", horiz = TRUE, bty = "n", inset = c(0, 0.005), cex = 0.78,
         legend = c("True occupied cells", "Expected observed occupied cells",
                    "Observed, one stochastic realisation",
                    "Per-visit detection probability (right axis)"),
         lty = c(1, 2, NA, 3), lwd = c(2.6, 2.6, NA, 1.7),
         pch = c(NA, NA, 21, NA), pt.bg = c(NA, NA, "white", NA),
         pt.lwd = c(NA, NA, 1.2, NA), pt.cex = c(NA, NA, 1.0, NA),
         col = c(C_TRUE, C_OBS, C_OBS, C_DET), seg.len = 2.6, x.intersp = 0.9,
         text.width = NA)
  invisible(NULL)
}

W <- 12.6; H <- 5.6
open_png(file.path(FIG, "SFig2_R.png"), W, H);      draw_sfig2(FALSE); dev.off()
open_pdf(file.path(FIG, "SFig2_R.pdf"), W, H);      draw_sfig2(FALSE); dev.off()
open_png(file.path(FIG, "SFig2_R_grey.png"), W, H); draw_sfig2(TRUE);  dev.off()

say("")
say("Wrote ", file.path(FIG, "SFig2_R.png"))
say("Wrote ", file.path(FIG, "SFig2_R.pdf"))
say("Wrote ", file.path(FIG, "SFig2_R_grey.png"), "  (greyscale proof)")
say(sprintf("R23 complete in %.1f s",
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
