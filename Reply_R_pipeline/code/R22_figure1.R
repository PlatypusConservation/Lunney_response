# ---------------------------------------------------------------------------
# R22_figure1.R
#
# WHAT IT DOES
#   Draws Figure 1 of the Reply to Lunney et al. (2026) in R: the symmetric
#   feasibility envelope for the 1987 vs 2006 comparison.  Port of the figure
#   half of analysis/window_identifiability_R1.py.
#
#     (a) implied true occupied 20 x 20 km cells behind the observed counts of
#         302 (1987) and 494 (2006), as a function of the unidentified 1987
#         detection rate, at the headline records:sightings effort ratio;
#         the feasibility envelope is shaded on BOTH sides with equal visual
#         weight -- the region in which true occupancy declined and the region
#         in which it rose.
#     (b) implied true change 1987 -> 2006 against the 1987 detection rate at
#         three effort ratios (5x, 11.2x, 22.9x), with 5x visually primary
#         because the main text quotes the conservative -57 per cent lower edge.
#
#   Marked on the figure: the break-even line (about 0.61, labelled neutrally as
#   "break-even: true occupancy unchanged"); the +64 per cent ceiling, described
#   as OUR OWN limiting case of complete 1987 detection and NOT attributed to
#   Lunney et al.'s Appendix 2; and the upward mirror point at 1987 detection
#   0.90, which implies a true increase of only about +47 per cent -- so an
#   observed rise can only overstate a true increase.
#
# MODEL (unchanged from R01/R02)
#   C_y = N * psi_y * phi_y with N = 2,144 cells,
#   phi_y = P(at least one detection | occupied), psi_y = true occupancy,
#   phi_2006 = 1 - (1 - phi_1987)^R for effort ratio R.
#
# READS   outputs/Fig1_window_identifiability_sweep.csv   (R02; sweep at R = 11.17)
#         outputs/Fig1_headline_values.csv                (R02; annotated scalars)
#   Both are produced by code/R02_window_identifiability_sweep.R.  If either is
#   absent the script falls back to computing the same quantities in-line from
#   the closed form above; the fallback is checked against the CSV whenever the
#   CSV is present (see CHECK below), so the two routes cannot silently diverge.
#
# WRITES  figures/Figure1_R.png        300 dpi raster
#         figures/Figure1_R.pdf        vector
#         figures/Figure1_R_grey.png   greyscale proof (mono-print check)
#         outputs/Fig1_annotation_values.csv   every number printed on the figure
#
# SUPPORTS  Figure 1 of the Reply (main text); Supplementary S3.
#
# ASSUMES the working directory is the package root.  Portable paths only
#   (file.path throughout); runs on Windows and Linux.  Base graphics only --
#   the same convention as the deposited R modules 05 and 07, and base
#   polygon() gives true hatching, which ggplot2 3.4.4 does not.
# DETERMINISTIC: no random numbers, no seed required.
# RUN TIME  about 3 seconds.
# ---------------------------------------------------------------------------

t_start <- Sys.time()

OUT <- "outputs"
FIG <- "figures"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

say <- function(...) cat(..., "\n", sep = "")

## ---- Lunney et al. (2026) reported numbers --------------------------------
N        <- 2144
C1987    <- 302
C2006    <- 494
S1987    <- 723
REC2006  <- 8077
RESP2006 <- 16526

R_head <- REC2006 / S1987      # 11.17x records:sightings
R_CONS <- 5.0                  # conservative ratio quoted in the main text
R_HIGH <- 22.9                 # respondents:sightings
RATIOS <- c(R_CONS, R_head, R_HIGH)

phi87_floor <- C1987 / N
MIRROR_PHI  <- 0.90

phi06_from_phi87 <- function(phi87, R) 1 - (1 - phi87)^R

sweep_one <- function(R, n = 900L) {
  ph87 <- seq(phi87_floor + 1e-4, 1, length.out = n)
  ph06 <- phi06_from_phi87(ph87, R)
  ps87 <- C1987 / (N * ph87)
  ps06 <- C2006 / (N * ph06)
  keep <- ps06 <= 1 & ps87 <= 1
  data.frame(phi1987 = ph87[keep], phi2006 = ph06[keep],
             psi1987 = ps87[keep], psi2006 = ps06[keep],
             rel_dpsi = ((ps06 - ps87) / ps87)[keep])
}

## ---- prefer R02's deposited sweep; fall back to the closed form ------------
sw_path  <- file.path(OUT, "Fig1_window_identifiability_sweep.csv")
hv_path  <- file.path(OUT, "Fig1_headline_values.csv")
sw_head  <- sweep_one(R_head)
src_sweep <- "computed in-line from the closed form"

if (file.exists(sw_path)) {
  csv <- read.csv(sw_path, stringsAsFactors = FALSE)
  ## CHECK: the CSV is written at 4 decimal places, so agreement to 5e-4 in
  ## phi/psi (and 0.5 in the rounded cell counts) is the tightest test possible.
  if (nrow(csv) == nrow(sw_head)) {
    d_phi <- max(abs(csv$phi1987 - sw_head$phi1987))
    d_rel <- max(abs(csv$rel_dpsi - sw_head$rel_dpsi))
    say(sprintf("CHECK vs %s: max |dphi1987| = %.2e, max |drel_dpsi| = %.2e (tolerance 5e-4, the file's printed precision)",
                sw_path, d_phi, d_rel))
    if (d_phi > 5e-4 || d_rel > 5e-4)
      stop("R22: the sweep in ", sw_path, " disagrees with the closed form.")
    ## plot the deposited values, at full precision where the CSV rounds
    sw_head$phi1987 <- csv$phi1987
    sw_head$psi1987 <- csv$psi1987
    sw_head$psi2006 <- csv$psi2006
    sw_head$rel_dpsi <- csv$rel_dpsi
    src_sweep <- sw_path
  } else {
    say("NOTE: ", sw_path, " has ", nrow(csv), " rows, expected ",
        nrow(sw_head), "; using the in-line closed form instead.")
  }
} else {
  say("NOTE: ", sw_path, " not found; computing the sweep in-line.")
}
say("Panel (a) sweep source: ", src_sweep)

## ---- annotated scalars: prefer R02's headline file -------------------------
target <- C2006 / C1987
phi_zero <- vapply(RATIOS, function(R)
  uniroot(function(x) phi06_from_phi87(x, R) / x - target,
          c(phi87_floor + 1e-6, 1 - 1e-9), tol = 1e-12)$root, numeric(1))
ceiling_pct <- 100 * ((C2006 / N) - (C1987 / N)) / (C1987 / N)
mirror_pct <- vapply(RATIOS, function(R) {
  p6 <- phi06_from_phi87(MIRROR_PHI, R)
  100 * ((C2006 / (N * p6)) - (C1987 / (N * MIRROR_PHI))) / (C1987 / (N * MIRROR_PHI))
}, numeric(1))
lower_edge_pct <- vapply(RATIOS, function(R) 100 * min(sweep_one(R)$rel_dpsi), numeric(1))
lower_edge_phi <- vapply(RATIOS, function(R) {
  a <- sweep_one(R); a$phi1987[which.min(a$rel_dpsi)] }, numeric(1))

src_head <- "computed in-line"
if (file.exists(hv_path)) {
  hv <- read.csv(hv_path, stringsAsFactors = FALSE)
  gv <- function(k) { i <- match(k, hv$quantity); if (is.na(i)) NA_real_ else hv$value[i] }
  chk <- c(breakeven_R5   = gv(sprintf("breakeven_phi1987_R%.4f", R_CONS)) - phi_zero[1],
           breakeven_Rh   = gv(sprintf("breakeven_phi1987_R%.4f", R_head)) - phi_zero[2],
           breakeven_R23  = gv(sprintf("breakeven_phi1987_R%.4f", R_HIGH)) - phi_zero[3],
           ceiling        = gv("ceiling_pct_phi1987_eq_1") - ceiling_pct,
           mirror_R5      = gv(sprintf("mirror_pct_phi0.90_R%.4f", R_CONS)) - mirror_pct[1],
           lower_edge_R5  = gv(sprintf("envelope_lower_edge_pct_R%.4f", R_CONS)) - lower_edge_pct[1])
  chk <- chk[!is.na(chk)]
  say(sprintf("CHECK vs %s: max |difference| in the annotated scalars = %.2e",
              hv_path, if (length(chk)) max(abs(chk)) else NA_real_))
  if (length(chk) && max(abs(chk)) > 1e-6)
    stop("R22: the annotated scalars disagree with ", hv_path)
  src_head <- hv_path
} else {
  say("NOTE: ", hv_path, " not found; annotated scalars computed in-line.")
}
say("Annotated-scalar source: ", src_head)
say("")

say("=== VALUES PRINTED ON FIGURE 1 ===")
say(sprintf("  observed counts                : 302 -> 494 (+%.1f%%)",
            100 * (C2006 - C1987) / C1987))
say(sprintf("  feasibility floor phi_1987     : %.4f  (= 302/2144)", phi87_floor))
for (i in seq_along(RATIOS))
  say(sprintf("  break-even phi_1987 at R=%5.2fx: %.4f", RATIOS[i], phi_zero[i]))
say(sprintf("  break-even bounded above by     : 302/494 = %.4f", C1987 / C2006))
for (i in seq_along(RATIOS))
  say(sprintf("  lower edge at R=%5.2fx          : %+.2f%% (at phi_1987 = %.4f)",
              RATIOS[i], lower_edge_pct[i], lower_edge_phi[i]))
say(sprintf("  ceiling (OUR limiting case, complete 1987 detection, phi_1987 = 1): %+.2f%%",
            ceiling_pct))
for (i in seq_along(RATIOS))
  say(sprintf("  upward mirror at phi = 0.90, R=%5.2fx: %+.2f%%", RATIOS[i], mirror_pct[i]))
say("")

ann <- data.frame(
  quantity = c("observed_rise_pct", "phi1987_floor_302_over_2144",
               sprintf("breakeven_phi1987_R%.4f", RATIOS),
               "breakeven_analytic_bound_302_over_494",
               sprintf("lower_edge_pct_R%.4f", RATIOS),
               sprintf("lower_edge_at_phi1987_R%.4f", RATIOS),
               "ceiling_pct_our_limiting_case_phi1987_eq_1",
               sprintf("upward_mirror_pct_phi0.90_R%.4f", RATIOS)),
  value = c(100 * (C2006 - C1987) / C1987, phi87_floor, phi_zero,
            C1987 / C2006, lower_edge_pct, lower_edge_phi,
            ceiling_pct, mirror_pct),
  stringsAsFactors = FALSE)
write.csv(ann, file.path(OUT, "Fig1_annotation_values.csv"), row.names = FALSE)
say("Wrote ", file.path(OUT, "Fig1_annotation_values.csv"))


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

# ===========================================================================
# PALETTE
# ---------------------------------------------------------------------------
# Two hues of equal salience from Paul Tol's colour-blind-safe qualitative set,
# drawn at identical alpha and separated by OPPOSING hatch directions so that
# the two halves of the envelope are equally salient in colour and in mono.
# Neither direction is alarm-coloured, and the warm hue is on the INCREASE
# side, so the figure does not lean towards decline (Reviewer 2, Major 3).
# ===========================================================================
to_grey <- function(col) {
  m <- grDevices::col2rgb(col) / 255
  g <- 0.299 * m[1, ] + 0.587 * m[2, ] + 0.114 * m[3, ]
  grDevices::rgb(g, g, g)
}

draw_figure1 <- function(mono = FALSE) {
  cc <- function(x) if (mono) to_grey(x) else x
  C_DOWN <- cc("#4477AA")   # cool -> true occupancy declined
  C_UP   <- cc("#CC6677")   # warm -> true occupancy rose
  C_1987 <- cc("#1B3F73")   # solid
  C_2006 <- cc("#8C3A46")   # dashed (greyscale-separable by line style)
  C_RULE <- "#3A3A3A"
  C_DTXT <- cc("#26456B")
  C_UTXT <- cc("#7A3A44")
  C_DPT  <- cc("#22405F")
  C_UPT  <- cc("#5E2A32")
  A_FILL <- 0.26
  A_HATCH <- 0.55

  ## helper: text on a translucent white plate, so annotations stay legible
  ## over the hatching
  boxtext <- function(x, y, labels, adj = c(0, 1), cex = 0.78, col = "black",
                      font = 1, pad = 0.35) {
    lines_ <- strsplit(labels, "\n", fixed = TRUE)[[1]]
    w <- max(strwidth(lines_, cex = cex, font = font))
    lh <- strheight("Mg", cex = cex, font = font) * 1.32
    h <- lh * length(lines_)
    x0 <- x - adj[1] * w; x1 <- x0 + w
    y1 <- y + (1 - adj[2]) * h; y0 <- y1 - h
    px <- strwidth("m", cex = cex) * pad
    py <- strheight("m", cex = cex) * pad
    rect(x0 - px, y0 - py, x1 + px, y1 + py,
         col = grDevices::adjustcolor("white", 0.86), border = NA)
    for (i in seq_along(lines_))
      text(x0, y1 - (i - 0.5) * lh, lines_[i], adj = c(0, 0.5),
           cex = cex, col = col, font = font)
    invisible(c(x0, y0, x1, y1))
  }

  ## helper: legend with mixed line and hatched-fill keys.  base legend()
  ## cannot mix the two cleanly, so the box is drawn by hand.
  keylegend <- function(pos, labels, kind, col, lty = NA, lwd = NA,
                        angle = NA, cex = 0.7, inset = c(0.012, 0.014)) {
    usr <- par("usr")
    lab_w <- max(strwidth(labels, cex = cex))
    key_w <- strwidth("MMMMM", cex = cex)
    gap   <- strwidth("nn", cex = cex)
    pad   <- strwidth("nn", cex = cex)
    row_h <- strheight("Mg", cex = cex) * 2.0
    tot_w <- pad + key_w + gap + lab_w + pad
    tot_h <- pad + length(labels) * row_h + pad
    ix <- inset[1] * (usr[2] - usr[1]); iy <- inset[2] * (usr[4] - usr[3])
    if (pos == "topright")    { x1 <- usr[2] - ix; y1 <- usr[4] - iy }
    if (pos == "bottomright") { x1 <- usr[2] - ix; y1 <- usr[3] + iy + tot_h }
    x0 <- x1 - tot_w; y0 <- y1 - tot_h
    rect(x0, y0, x1, y1, col = grDevices::adjustcolor("white", 0.94),
         border = "#BBBBBB", lwd = 0.8)
    kh <- row_h * 0.52
    for (i in seq_along(labels)) {
      yc <- y1 - pad - (i - 0.5) * row_h
      kx0 <- x0 + pad; kx1 <- kx0 + key_w
      if (kind[i] == "line") {
        segments(kx0, yc, kx1, yc, col = col[i], lty = lty[i], lwd = lwd[i])
      } else {
        rect(kx0, yc - kh / 2, kx1, yc + kh / 2,
             col = grDevices::adjustcolor(col[i], A_FILL), border = NA)
        rect(kx0, yc - kh / 2, kx1, yc + kh / 2, density = 26, angle = angle[i],
             lwd = 0.6, col = grDevices::adjustcolor(col[i], A_HATCH), border = NA)
        rect(kx0, yc - kh / 2, kx1, yc + kh / 2, col = NA, border = col[i],
             lwd = 0.7)
      }
      text(kx1 + gap, yc, labels[i], adj = c(0, 0.5), cex = cex)
    }
    invisible(NULL)
  }

  ## helper: shade a band with a flat fill plus an opposing hatch
  shade <- function(xs, ylo, yhi, col, angle) {
    if (length(xs) < 2) return(invisible(NULL))
    px <- c(xs, rev(xs)); py <- c(ylo, rev(yhi))
    polygon(px, py, col = grDevices::adjustcolor(col, A_FILL), border = NA)
    polygon(px, py, density = 13, angle = angle, lwd = 0.6,
            col = grDevices::adjustcolor(col, A_HATCH), border = NA)
  }

  par(mfrow = c(1, 2), mar = c(4.6, 4.6, 3.6, 1.1), mgp = c(2.9, 0.7, 0),
      cex.axis = 0.86, cex.lab = 0.92, tcl = -0.32, xaxs = "i", yaxs = "i",
      family = "sans")

  ## ------------------------------------------------------------- panel (a) --
  x   <- sw_head$phi1987
  y87 <- sw_head$psi1987 * N
  y06 <- sw_head$psi2006 * N
  z   <- phi_zero[2]

  plot(NA, xlim = c(phi87_floor, 1), ylim = c(0, N), xlab = "", ylab = "",
       axes = FALSE)
  ## declined side (x <= z) and risen side (x >= z), meeting exactly at z
  yz87 <- approx(x, y87, z)$y; yz06 <- approx(x, y06, z)$y
  md <- x <= z; mu <- x >= z
  shade(c(x[md], z), c(y87[md], yz87), c(y06[md], yz06), C_DOWN, 45)
  shade(c(z, x[mu]), c(yz87, y87[mu]), c(yz06, y06[mu]), C_UP, 135)

  abline(h = C1987, col = C_1987, lty = 3, lwd = 1.0)
  abline(h = C2006, col = C_2006, lty = 3, lwd = 1.0)
  abline(v = z, col = C_RULE, lty = 2, lwd = 1.3)
  lines(x, y87, col = C_1987, lwd = 2.6, lty = 1)
  lines(x, y06, col = C_2006, lwd = 2.6, lty = 2)

  box(bty = "l", lwd = 1)
  axis(1, at = seq(0.2, 1.0, 0.1), lwd = 0, lwd.ticks = 1)
  axis(2, at = seq(0, 2000, 250), labels = format(seq(0, 2000, 250), big.mark = ","),
       las = 1, lwd = 0, lwd.ticks = 1)
  title(xlab = "1987 detection rate  =  P(detect | occupied) in the low-effort 1987 survey",
        line = 2.5)
  title(ylab = expression("Implied true occupied 20 " %*% " 20 km cells (of 2,144)"),
        line = 3.1)
  mtext("(a) True occupancy consistent with the observed counts of 302 and 494",
        side = 3, line = 1.75, cex = 0.95)
  mtext(sprintf("(effort ratio 2006:1987 = %.1f%s, records:sightings)", R_head, TIMES),
        side = 3, line = 0.6, cex = 0.95)

  boxtext(0.995, C1987 - 34, "observed 302", adj = c(1, 1), cex = 0.72, col = C_1987)
  boxtext(0.995, C2006 + 96, "observed 494", adj = c(1, 1), cex = 0.72, col = C_2006)
  boxtext(z + 0.013, 1560,
          sprintf("break-even:\ntrue occupancy unchanged\n(1987 detection rate = %.2f)", z),
          adj = c(0, 1), cex = 0.75, col = C_RULE)
  text(0.30, 1450, "true occupancy\ndeclined", cex = 0.82, col = C_DTXT)
  text(0.855, 890, "true occupancy rose\n(the observed rise\noverstates it)",
       cex = 0.82, col = C_UTXT)
  segments(0.855, 760, 0.878, 430, col = C_UTXT, lwd = 0.9)
  text(0.995, 130,
       sprintf("The break-even rate is bounded above by\n302/494 = %.3f for any effort ratio",
               C1987 / C2006),
       adj = c(1, 1), cex = 0.68, col = "#555555", font = 3)

  keylegend("topright",
            labels = c("Implied true occupied cells, 1987 (behind 302)",
                       "Implied true occupied cells, 2006 (behind 494)",
                       "Feasibility envelope: true occupancy declined",
                       "Feasibility envelope: true occupancy rose"),
            kind = c("line", "line", "fill", "fill"),
            col  = c(C_1987, C_2006, C_DOWN, C_UP),
            lty  = c(1, 2, NA, NA), lwd = c(2.6, 2.6, NA, NA),
            angle = c(NA, NA, 45, 135), cex = 0.7)

  ## ------------------------------------------------------------- panel (b) --
  curves <- lapply(RATIOS, sweep_one)
  xg <- curves[[1]]$phi1987
  M  <- sapply(curves, function(a) 100 * a$rel_dpsi)
  lo_env <- apply(M, 1, min); hi_env <- apply(M, 1, max)

  plot(NA, xlim = c(phi87_floor, 1), ylim = c(-84, 78), xlab = "", ylab = "",
       axes = FALSE)
  ## both halves of the envelope, equal weight: below zero (declined) and
  ## above zero (rose)
  dn <- lo_env < 0
  shade(xg[dn], pmin(lo_env[dn], 0), rep(0, sum(dn)), C_DOWN, 45)
  up <- hi_env > 0
  shade(xg[up], rep(0, sum(up)), pmax(hi_env[up], 0), C_UP, 135)

  abline(h = 0, col = "#888888", lwd = 1.0)
  abline(h = ceiling_pct, col = C_RULE, lty = 3, lwd = 1.3)
  abline(v = phi_zero[2], col = C_RULE, lty = 2, lwd = 1.3)

  sty_col <- c(cc("#1A1A1A"), cc("#6E6E6E"), cc("#6E6E6E"))
  sty_lwd <- c(3.2, 1.5, 1.5)
  sty_lty <- c(1, 2, 3)
  for (i in c(2, 3, 1))     # 5x drawn last so it sits on top
    lines(curves[[i]]$phi1987, 100 * curves[[i]]$rel_dpsi,
          col = sty_col[i], lwd = sty_lwd[i], lty = sty_lty[i])

  box(bty = "l", lwd = 1)
  axis(1, at = seq(0.2, 1.0, 0.1), lwd = 0, lwd.ticks = 1)
  axis(2, at = seq(-80, 60, 20), las = 1, lwd = 0, lwd.ticks = 1)
  title(xlab = "1987 detection rate  =  P(detect | occupied) in 1987", line = 2.5)
  title(ylab = paste0("Implied true change in occupancy, 1987 ", TO, " 2006 (%)"), line = 3.1)
  mtext("(b) The same counts are consistent with true change from",
        side = 3, line = 1.75, cex = 0.95)
  mtext(sprintf("%s57%% (conservative effort ratio) to +%.0f%%", MINUS, ceiling_pct),
        side = 3, line = 0.6, cex = 0.95)

  text(phi87_floor + 0.008, ceiling_pct + 4.2,
       sprintf("ceiling +%.0f%%: our limiting case, complete 1987 detection", ceiling_pct),
       adj = c(0, 0), cex = 0.74, col = C_RULE)

  boxtext(phi_zero[2] + 0.013, -20,
          sprintf("break-even:\ntrue occupancy unchanged\n(%s %.2f for every effort ratio,\nbounded above by 302/494 = %.3f)",
                  APPROX, phi_zero[2], C1987 / C2006),
          adj = c(0, 1), cex = 0.72, col = C_RULE)

  ## upward mirror case, at the conservative ratio
  mv <- mirror_pct[1]
  boxtext(0.705, 40,
          sprintf("1987 detection rate 0.90\n%s true increase of only +%.0f%%\n(an observed rise can only\noverstate a true increase)", TO, mv),
          adj = c(1, 1), cex = 0.72, col = C_UPT)
  arrows(0.712, 30, MIRROR_PHI - 0.012, mv - 1.5, length = 0.07, angle = 22,
         col = C_UPT, lwd = 1.0)
  points(MIRROR_PHI, mv, pch = 21, cex = 1.35, bg = C_UP, col = C_UPT, lwd = 1.2)

  ## conservative lower edge
  le <- lower_edge_pct[1]; lp <- lower_edge_phi[1]
  boxtext(0.205, -73,
          sprintf("conservative lower edge %s%.0f%%\n(effort ratio 5%s)", MINUS, abs(le), TIMES),
          adj = c(0, 0.5), cex = 0.72, col = C_DPT)
  arrows(0.200, -73, lp + 0.006, le - 1.2, length = 0.07, angle = 22,
         col = C_DPT, lwd = 1.0)
  points(lp, le, pch = 21, cex = 1.35, bg = C_DOWN, col = C_DPT, lwd = 1.2)

  keylegend("bottomright",
            labels = c("Feasibility envelope: true occupancy declined",
                       "Feasibility envelope: true occupancy rose",
                       paste0("effort ratio 5", TIMES, " (conservative; quoted in the text)"),
                       sprintf("effort ratio %.1f%s (records:sightings)", R_head, TIMES),
                       paste0("effort ratio 22.9", TIMES, " (respondents:sightings)")),
            kind = c("fill", "fill", "line", "line", "line"),
            col  = c(C_DOWN, C_UP, sty_col),
            lty  = c(NA, NA, sty_lty), lwd = c(NA, NA, sty_lwd),
            angle = c(45, 135, NA, NA, NA), cex = 0.66)

  invisible(NULL)
}

## ---- render ---------------------------------------------------------------
W <- 13.2; H <- 6.0

open_png(file.path(FIG, "Figure1_R.png"), W, H);      draw_figure1(FALSE); dev.off()
open_pdf(file.path(FIG, "Figure1_R.pdf"), W, H);      draw_figure1(FALSE); dev.off()
open_png(file.path(FIG, "Figure1_R_grey.png"), W, H); draw_figure1(TRUE);  dev.off()

say("")
say("Wrote ", file.path(FIG, "Figure1_R.png"))
say("Wrote ", file.path(FIG, "Figure1_R.pdf"))
say("Wrote ", file.path(FIG, "Figure1_R_grey.png"), "  (greyscale proof)")
say(sprintf("R22 complete in %.1f s",
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
