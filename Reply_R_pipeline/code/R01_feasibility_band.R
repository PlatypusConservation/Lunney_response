# ---------------------------------------------------------------------------
# R01_feasibility_band.R
#
# WHAT IT DOES
#   Re-derives, in R, the detection-occupancy feasibility band behind
#   Supplementary Section S3 of the Reply to Lunney et al. (2026) (AZ26036):
#   the break-even 1987 detection rate, its analytic upper bound 302/494, the
#   two edges of the feasibility envelope, the masked-decline threshold R_feas,
#   and the upward mirror value at a 1987 detection rate of 0.90.
#   This is a port of analysis/verify_band_R1.py and analysis/supp_threshold_recheck.py.
#
# MODEL
#   Observed occupied-cell count   C = psi * N * phi
#     psi  true occupancy fraction of the 20 x 20 km grid
#     N    2,144 cells
#     phi  P(survey detects >= 1 platypus | cell occupied)
#   Lunney et al. (2026) Appendix 2, Fig. A5:  C_1987 = 302, C_2006 = 494.
#   A single per-unit detection probability with the 2006 survey receiving R
#   units of observation to the 1987 canvass's one gives
#     phi_2006 = 1 - (1 - phi_1987)^R
#   Implied true change  D(phi_1987, R) = (C_2006/C_1987) * phi_1987/phi_2006 - 1.
#   Feasibility: psi_1987 <= 1 forces phi_1987 >= C_1987/N = 302/2144.
#
# READS   nothing (self-contained: only Lunney et al.'s two published counts)
#         ref/verify_band_R1_output.csv   (Python reference, for comparison only)
# WRITES  outputs/S3_1_feasibility_sweep.csv       Supplementary Table S3.1
#         outputs/S3_2_band_by_effort_ratio.csv    Supplementary Table S3.2
#         outputs/S3_feasibility_band.csv          full band/break-even/mirror table
#         outputs/S3_headline_values.csv           the scalars quoted in the text
#         outputs/S3_python_comparison.csv         R vs Python, row by row
#
# SUPPORTS  Supplementary S3; Tables S3.1 and S3.2; Figure 1 annotations;
#           the main Reply's "-57 per cent to +64 per cent" envelope.
#
# ASSUMES the working directory is the package root (the directory holding
#   code/, data/, outputs/, ref/).  No absolute paths, no setwd().
#
# DETERMINISTIC: no random numbers are used, so no seed is required.
#
# RUN TIME  about 5 seconds.
# ---------------------------------------------------------------------------

t_start <- Sys.time()

OUT <- "outputs"
REF <- "ref"

## ---- Lunney et al. (2026) published counts -------------------------------
C87 <- 302
C06 <- 494
N   <- 2144

RATIO     <- C06 / C87          # 1.6358 observed rise in occupied cells
INV_RATIO <- C87 / C06          # 0.611336 asymptotic break-even detection rate
PHI_MIN   <- C87 / N            # 0.140858 psi_1987 <= 1 binds here

R_MATH <- RATIO                                        # unconstrained threshold
R_FEAS <- log(1 - C06 / N) / log(1 - C87 / N)          # with psi_1987 <= 1

## ---- core relations -------------------------------------------------------
phi06 <- function(phi87, R) 1 - (1 - phi87)^R
psi   <- function(C, phi)   C / (N * phi)
true_change <- function(phi87, R) RATIO * (phi87 / phi06(phi87, R)) - 1

## Break-even: g(phi) = (1 - (1 - phi)^R)/phi = C06/C87.
## g is strictly decreasing on (0, 1], g(phi) -> R as phi -> 0+ and g(1) = 1,
## so a root exists if and only if R >= C06/C87.  Solved by uniroot to a
## tolerance of 1e-12 on phi, then confirmed against a dense sweep below.
breakeven <- function(R, tol = 1e-12) {
  if (R < RATIO) return(NA_real_)
  g <- function(phi) (1 - (1 - phi)^R) / phi - RATIO
  lo <- 1e-12; hi <- 1
  if (g(lo) < 0 || g(hi) > 0) return(NA_real_)
  uniroot(g, lower = lo, upper = hi, tol = tol)$root
}

## Dense sweep confirmation of the break-even, matching the Python bisection's
## brute-force check: locate the sign change of D on a fine grid.
breakeven_sweep <- function(R, n = 2000001L) {
  if (R < RATIO) return(NA_real_)
  phi <- seq(1e-9, 1, length.out = n)
  d   <- true_change(phi, R)
  i   <- which(d[-n] * d[-1L] <= 0)[1L]
  if (is.na(i)) return(NA_real_)
  ## linear interpolation across the bracketing pair
  phi[i] + (phi[i + 1L] - phi[i]) * (0 - d[i]) / (d[i + 1L] - d[i])
}

## Feasibility band: minimum and maximum implied true change over the feasible
## interval phi_1987 in [PHI_MIN, 1].  D is monotone increasing in phi, so the
## edges sit at the ends; the dense sweep is a brute-force confirmation of
## that, not an assumption (identical to the Python band()).
band <- function(R, n_grid = 200001L) {
  phi <- seq(PHI_MIN, 1, length.out = n_grid)
  d   <- true_change(phi, R)
  imn <- which.min(d); imx <- which.max(d)
  list(min = d[imn], argmin = phi[imn], max = d[imx], argmax = phi[imx],
       monotone = all(diff(d) >= -1e-12),
       endpoint_lo = d[1L], endpoint_hi = d[n_grid])
}

W <- 78
say <- function(...) cat(..., "\n", sep = "")
say(strrep("=", W))
say("R01 FEASIBILITY BAND -- Supplementary S3 (R port of verify_band_R1.py)")
say(strrep("=", W))
say(sprintf("C_1987 = %.0f   C_2006 = %.0f   N = %.0f", C87, C06, N))
say(sprintf("C_2006 / C_1987 = %.4f   (observed rise in occupied cells)", RATIO))
say(sprintf("C_1987 / C_2006 = %.6f   (asymptotic break-even detection rate)", INV_RATIO))
say(sprintf("phi_1987 floor from psi_1987 <= 1: 302/2144 = %.6f", PHI_MIN))
say(sprintf("R_math = C_2006/C_1987            = %.10f", R_MATH))
say(sprintf("R_feas = log(1-494/2144)/log(1-302/2144) = %.10f", R_FEAS))
say("")

RS_HEAD <- c(5, 11.2, 22.9)   # the three effort ratios quoted in the text

## ---- 1. break-even at the quoted ratios -----------------------------------
say(strrep("-", W))
say("1. BREAK-EVEN phi_1987 AT THE QUOTED EFFORT RATIOS")
say(strrep("-", W))
be_head <- vapply(RS_HEAD, breakeven, numeric(1))
be_sw   <- vapply(RS_HEAD, breakeven_sweep, numeric(1))
for (i in seq_along(RS_HEAD)) {
  say(sprintf("   R = %5.1f  ->  break-even phi_1987 = %.6f (printed %.3f); dense-sweep check %.6f (diff %.2e)",
              RS_HEAD[i], be_head[i], be_head[i], be_sw[i], abs(be_head[i] - be_sw[i])))
}
say(sprintf("   Analytic upper bound 302/494 = %.6f; every break-even below it: %s",
            INV_RATIO, all(be_head <= INV_RATIO + 1e-12)))
say("")

## ---- 2. the feasibility band ----------------------------------------------
say(strrep("-", W))
say("2. FEASIBILITY BAND AT THE QUOTED EFFORT RATIOS")
say(strrep("-", W))
bands_head <- lapply(RS_HEAD, band)
for (i in seq_along(RS_HEAD)) {
  b <- bands_head[[i]]
  say(sprintf("   R = %5.1f  ->  lower edge %+.4f%% at phi_1987 = %.6f; upper edge %+.4f%% at phi_1987 = %.6f; monotone %s",
              RS_HEAD[i], 100 * b$min, b$argmin, 100 * b$max, b$argmax, b$monotone))
}
say(sprintf("   Upper edge, every R: %+.4f%%  = (494-302)/302", 100 * (RATIO - 1)))
say("")

## ---- 3. the masked-decline threshold --------------------------------------
say(strrep("-", W))
say("3. MASKED-DECLINE THRESHOLD")
say(strrep("-", W))
## zero crossing of D(PHI_MIN, R) in R, solved the same way the Python does
r_zero <- uniroot(function(R) true_change(PHI_MIN, R), c(1.6, 1.9),
                  tol = 1e-12)$root
say(sprintf("   R_feas (closed form)  = %.10f", R_FEAS))
say(sprintf("   R at which D(floor,R) = 0 (root-found) = %.10f (diff %.2e)",
            r_zero, abs(r_zero - R_FEAS)))
say(sprintf("   R_math (unconstrained) = %.10f", R_MATH))
say("")

## ---- 4. upward mirror ------------------------------------------------------
say(strrep("-", W))
say("4. UPWARD MIRROR: 1987 detection rate 0.90")
say(strrep("-", W))
mirror_90 <- vapply(c(5, 11.2), function(R) 100 * true_change(0.90, R), numeric(1))
say(sprintf("   phi_1987 = 0.90, R =  5.0  ->  implied true change %+.4f%%", mirror_90[1]))
say(sprintf("   phi_1987 = 0.90, R = 11.2  ->  implied true change %+.4f%%", mirror_90[2]))
say("")

## ---- Table S3.1 ------------------------------------------------------------
## Sweep of the single unknown phi_1987 at the assumed effort ratio R = 11.2,
## exactly the rows the supplementary prints.  The "zero-change boundary" row
## is the break-even value itself, not the rounded 0.611 label.
R_S31  <- 11.2
be_112 <- breakeven(R_S31)
s31_phi <- c(1.00, 0.80, be_112, 0.40, 0.35, 0.30, 0.20, 0.15)
s31_lab <- c("1.00 (saturation -- our limiting case)", "0.80",
             "0.611 (zero-change boundary)", "0.40",
             "0.35 (illustrative point)", "0.30", "0.20", "0.15")
S3_1 <- data.frame(
  row_label      = s31_lab,
  phi_1987       = s31_phi,
  phi_2006       = phi06(s31_phi, R_S31),
  true_psi_1987  = psi(C87, s31_phi),
  true_psi_2006  = psi(C06, phi06(s31_phi, R_S31)),
  true_change_pct = 100 * true_change(s31_phi, R_S31),
  effort_ratio_R = R_S31,
  stringsAsFactors = FALSE
)
say(strrep("-", W))
say("SUPPLEMENTARY TABLE S3.1 (effort ratio R = 11.2)")
say(strrep("-", W))
print(transform(S3_1,
                phi_1987 = round(phi_1987, 3), phi_2006 = round(phi_2006, 3),
                true_psi_1987 = round(true_psi_1987, 3),
                true_psi_2006 = round(true_psi_2006, 3),
                true_change_pct = round(true_change_pct, 1))[, 1:6],
      row.names = FALSE)
write.csv(S3_1, file.path(OUT, "S3_1_feasibility_sweep.csv"), row.names = FALSE)
say("")

## ---- Table S3.2 ------------------------------------------------------------
## Dependence of the three edges of the envelope on the assumed effort ratio.
s32_R   <- c(1.7, R_FEAS, 2.0, 2.3, 3.0, 5.0, 7.0, 11.2, 22.9)
s32_lab <- c("1.7 (below the threshold)", "1.725 (= threshold)", "2.0",
             "2.3 (ALA cross-check)", "3.0", "5.0 (conservative)", "7.0",
             "11.2 (records:sightings)", "22.9 (respondents:sightings)")
s32_bands <- lapply(s32_R, band)
S3_2 <- data.frame(
  row_label            = s32_lab,
  effort_ratio_R       = s32_R,
  breakeven_phi_1987   = vapply(s32_R, breakeven, numeric(1)),
  breakeven_in_band    = vapply(s32_R, function(R) {
                            b <- breakeven(R); !is.na(b) && b >= PHI_MIN
                          }, logical(1)),
  max_maskable_decline_pct = vapply(s32_bands, function(b) 100 * b$min, numeric(1)),
  upper_edge_pct       = vapply(s32_bands, function(b) 100 * b$max, numeric(1)),
  lower_edge_at_phi    = vapply(s32_bands, function(b) b$argmin, numeric(1)),
  upper_edge_at_phi    = vapply(s32_bands, function(b) b$argmax, numeric(1)),
  monotone_in_phi      = vapply(s32_bands, function(b) b$monotone, logical(1)),
  stringsAsFactors = FALSE
)
say(strrep("-", W))
say("SUPPLEMENTARY TABLE S3.2")
say(strrep("-", W))
print(transform(S3_2,
                breakeven_phi_1987 = round(breakeven_phi_1987, 3),
                max_maskable_decline_pct = round(max_maskable_decline_pct, 1),
                upper_edge_pct = round(upper_edge_pct, 1))[,
      c("row_label", "breakeven_phi_1987", "breakeven_in_band",
        "max_maskable_decline_pct", "upper_edge_pct")], row.names = FALSE)
write.csv(S3_2, file.path(OUT, "S3_2_band_by_effort_ratio.csv"), row.names = FALSE)
say("")

## ---- full band table, in the layout of verify_band_R1_output.csv ----------
band_Rs <- c(1.7, 2.0, 2.3, 3.0, 5.0, 7.0, 11.2, 22.9, 100.0)
rows <- list()
for (R in band_Rs) {
  be <- breakeven(R); b <- band(R)
  rows[[length(rows) + 1]] <- data.frame(
    table = "breakeven", R = R, phi_1987 = be, phi_2006 = phi06(be, R),
    implied_true_change_pct = 0, note = "zero-change boundary",
    stringsAsFactors = FALSE)
  rows[[length(rows) + 1]] <- data.frame(
    table = "band_lower", R = R, phi_1987 = b$argmin,
    phi_2006 = phi06(b$argmin, R), implied_true_change_pct = 100 * b$min,
    note = "maximum true decline consistent with 302 -> 494",
    stringsAsFactors = FALSE)
  rows[[length(rows) + 1]] <- data.frame(
    table = "band_upper", R = R, phi_1987 = b$argmax,
    phi_2006 = phi06(b$argmax, R), implied_true_change_pct = 100 * b$max,
    note = "maximum true increase; independent of R",
    stringsAsFactors = FALSE)
}
mirror_phi <- c(0.30, 0.50, 0.61, 0.70, 0.80, 0.90, 1.00)
for (ph in mirror_phi) {
  for (R in c(5.0, 11.2)) {
    rows[[length(rows) + 1]] <- data.frame(
      table = "mirror", R = R, phi_1987 = ph, phi_2006 = phi06(ph, R),
      implied_true_change_pct = 100 * true_change(ph, R), note = "",
      stringsAsFactors = FALSE)
  }
}
S3_full <- do.call(rbind, rows)
write.csv(S3_full, file.path(OUT, "S3_feasibility_band.csv"), row.names = FALSE)

## ---- headline scalars ------------------------------------------------------
headline <- data.frame(
  quantity = c(
    "breakeven_phi1987_R5", "breakeven_phi1987_R11.2", "breakeven_phi1987_R22.9",
    "breakeven_analytic_bound_302_over_494",
    "band_lower_edge_pct_R5", "band_lower_edge_pct_R11.2", "band_lower_edge_pct_R22.9",
    "band_upper_edge_pct_any_R", "phi1987_floor_302_over_2144",
    "R_feas_masked_decline_threshold", "R_math_unconstrained_threshold",
    "upward_mirror_pct_phi0.90_R5", "upward_mirror_pct_phi0.90_R11.2"),
  value = c(
    be_head[1], be_head[2], be_head[3], INV_RATIO,
    100 * bands_head[[1]]$min, 100 * bands_head[[2]]$min, 100 * bands_head[[3]]$min,
    100 * (RATIO - 1), PHI_MIN, R_FEAS, R_MATH, mirror_90[1], mirror_90[2]),
  stringsAsFactors = FALSE)
write.csv(headline, file.path(OUT, "S3_headline_values.csv"), row.names = FALSE)
say(strrep("-", W))
say("HEADLINE VALUES")
say(strrep("-", W))
print(headline, row.names = FALSE, digits = 10)
say("")

## ---- comparison against the Python reference -------------------------------
ref_path <- file.path(REF, "verify_band_R1_output.csv")
if (file.exists(ref_path)) {
  py <- read.csv(ref_path, stringsAsFactors = FALSE)
  key_r <- paste(S3_full$table, sprintf("%.4f", S3_full$R),
                 sprintf("%.4f", S3_full$phi_1987))
  ## the Python file rounds the mirror phi to 2 dp and the rest to 6 dp
  key_p <- paste(py$table, sprintf("%.4f", py$R), sprintf("%.4f", py$phi_1987))
  m <- match(key_p, key_r)
  cmp <- data.frame(
    table = py$table, R = py$R, phi_1987 = py$phi_1987,
    python_phi_2006 = py$phi_2006,
    r_phi_2006 = S3_full$phi_2006[m],
    abs_diff_phi_2006 = abs(py$phi_2006 - S3_full$phi_2006[m]),
    python_change_pct = py$implied_true_change_pct,
    r_change_pct = S3_full$implied_true_change_pct[m],
    abs_diff_change_pct = abs(py$implied_true_change_pct -
                              S3_full$implied_true_change_pct[m]),
    stringsAsFactors = FALSE)
  cmp$status <- ifelse(is.na(cmp$r_change_pct), "UNMATCHED",
                ifelse(cmp$abs_diff_phi_2006 <= 5e-7 &
                       cmp$abs_diff_change_pct <= 5e-5, "PASS", "DIFFERS"))
  write.csv(cmp, file.path(OUT, "S3_python_comparison.csv"), row.names = FALSE)
  say(strrep("-", W))
  say("COMPARISON WITH THE PYTHON REFERENCE (ref/verify_band_R1_output.csv)")
  say(strrep("-", W))
  say(sprintf("   rows compared            : %d", nrow(cmp)))
  say(sprintf("   max |diff| phi_2006      : %.3e", max(cmp$abs_diff_phi_2006, na.rm = TRUE)))
  say(sprintf("   max |diff| change (pct pt): %.3e", max(cmp$abs_diff_change_pct, na.rm = TRUE)))
  say(sprintf("   PASS rows                : %d of %d", sum(cmp$status == "PASS"), nrow(cmp)))
  if (any(cmp$status != "PASS")) print(cmp[cmp$status != "PASS", ], row.names = FALSE)
} else {
  say("   ref/verify_band_R1_output.csv not present; Python comparison skipped.")
}
say("")

## ---- internal sanity checks -------------------------------------------------
say(strrep("-", W))
say("SANITY CHECKS")
say(strrep("-", W))
chk <- function(name, cond) say(sprintf("   [%s] %s", if (isTRUE(cond)) "PASS" else "FAIL", name))
chk("psi_1987 = 1 exactly at phi_1987 = 302/2144", abs(psi(C87, PHI_MIN) - 1) < 1e-12)
chk("break-even gives zero implied change at R = 5, 11.2, 22.9",
    all(abs(true_change(be_head, RS_HEAD)) < 1e-9))
chk("break-even <= 302/494 for every finite R",
    all(vapply(c(2, 5, 11.2, 22.9, 1e6), breakeven, numeric(1)) <= INV_RATIO + 1e-12))
chk("no break-even below R = 1.636", is.na(breakeven(1.6)) && is.na(breakeven(1.5)))
chk("upper edge equals (494-302)/302",
    abs(true_change(1, 11.2) - (C06 - C87) / C87) < 1e-12)
chk("band lower edge sits at the floor for every quoted R",
    all(abs(vapply(bands_head, function(b) b$argmin, numeric(1)) - PHI_MIN) < 1e-12))
chk("psi_2006 <= 1 at every band lower edge",
    all(vapply(seq_along(RS_HEAD), function(i)
      psi(C06, phi06(bands_head[[i]]$argmin, RS_HEAD[i])) <= 1 + 1e-9, logical(1))))
say("")
say(sprintf("R01 complete in %.1f s", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
