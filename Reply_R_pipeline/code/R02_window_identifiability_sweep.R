# ---------------------------------------------------------------------------
# R02_window_identifiability_sweep.R
#
# WHAT IT DOES
#   Regenerates, in R, the sweep of the unidentified 1987 detection rate that
#   underlies Figure 1 of the Reply to Lunney et al. (2026): for the
#   records:sightings effort ratio R = 8,077/723 it walks phi_1987 across its
#   feasible range and reports the implied 2006 detection rate, the implied
#   true occupancy fractions in both years, and the absolute and relative
#   change between them.  Port of analysis/window_identifiability_R1.py
#   (the sweep table only; the figure itself is drawn by the figure agent).
#
# MODEL   as in R01: C_y = N * psi_y * phi_y, phi_2006 = 1 - (1 - phi_1987)^R.
#
# GRID    900 points, equally spaced from 302/2144 + 1e-4 to 1.0, exactly the
#         np.linspace(phi87_floor + 1e-4, 1.0, 900) of the Python.  Points at
#         which psi_1987 > 1 or psi_2006 > 1 would be dropped; none are.
#
# READS   nothing (self-contained)
#         ref/window_identifiability_sweep_R1.csv   (Python reference)
# WRITES  outputs/Fig1_window_identifiability_sweep.csv   the sweep, same columns
#         outputs/Fig1_sweep_python_comparison.csv        column-wise differences
#         outputs/Fig1_headline_values.csv                scalars annotated on Fig. 1
#
# SUPPORTS  Figure 1 of the Reply; Supplementary S3.
#
# ASSUMES the working directory is the package root.  No absolute paths.
# DETERMINISTIC: no random numbers, no seed required.
# RUN TIME  under 2 seconds.
# ---------------------------------------------------------------------------

t_start <- Sys.time()

OUT <- "outputs"
REF <- "ref"

## ---- Lunney et al. (2026) reported numbers --------------------------------
N        <- 2144
C1987    <- 302
C2006    <- 494
S1987    <- 723        # 1987 sightings
REC2006  <- 8077       # 2006 records
RESP2006 <- 16526      # 2006 respondents

R_head <- REC2006 / S1987   # 11.17x records:sightings -- the sweep's ratio
R_CONS <- 5.0               # conservative ratio quoted in the main text
R_HIGH <- 22.9              # respondents:sightings
RATIOS <- c(R_CONS, R_head, R_HIGH)

phi87_floor <- C1987 / N
R_MATH <- C2006 / C1987
R_FEAS <- log(1 - C2006 / N) / log(1 - C1987 / N)

phi06_from_phi87 <- function(phi87, R) 1 - (1 - phi87)^R

say <- function(...) cat(..., "\n", sep = "")
say("=== LUNNEY ET AL. (2026) REPORTED NUMBERS ===")
say(sprintf("N cells=%d  C1987=%d  C2006=%d  observed rise=+%d (+%.1f%%)",
            N, C1987, C2006, C2006 - C1987, 100 * (C2006 - C1987) / C1987))
say(sprintf("1987 sightings=%d  2006 records=%d  2006 respondents=%d",
            S1987, REC2006, RESP2006))
say(sprintf("effort ratios swept: %.0fx, %.2fx, %.1fx", R_CONS, R_head, R_HIGH))
say(sprintf("R_math = %.6f   R_feas = %.6f", R_MATH, R_FEAS))
say(sprintf("Feasibility floor: phi_1987 >= C1987/N = %.6f", phi87_floor))
say("")

## ---- the sweep -------------------------------------------------------------
sweep_one <- function(R, n = 900L) {
  ph87 <- seq(phi87_floor + 1e-4, 1, length.out = n)
  ph06 <- phi06_from_phi87(ph87, R)
  ps87 <- C1987 / (N * ph87)
  ps06 <- C2006 / (N * ph06)
  keep <- ps06 <= 1 & ps87 <= 1
  data.frame(phi1987 = ph87[keep], phi2006 = ph06[keep],
             psi1987 = ps87[keep], psi2006 = ps06[keep],
             abs_dpsi = (ps06 - ps87)[keep],
             rel_dpsi = ((ps06 - ps87) / ps87)[keep],
             stringsAsFactors = FALSE)
}

sw <- sweep_one(R_head)
sw$occ1987_cells <- sw$psi1987 * N
sw$occ2006_cells <- sw$psi2006 * N
say(sprintf("Sweep at R = %.6f: %d retained points of 900 (none dropped means "
            , R_head, nrow(sw)),
    "psi <= 1 throughout).")

## Written at the printed precision of the deposited file: 4 decimal places for
## the probabilities and changes, integers for the implied cell counts.
sw_out <- data.frame(
  phi1987 = sprintf("%.4f", sw$phi1987),
  phi2006 = sprintf("%.4f", sw$phi2006),
  psi1987 = sprintf("%.4f", sw$psi1987),
  psi2006 = sprintf("%.4f", sw$psi2006),
  abs_dpsi = sprintf("%.4f", sw$abs_dpsi),
  rel_dpsi = sprintf("%.4f", sw$rel_dpsi),
  occ1987_cells = sprintf("%.0f", sw$occ1987_cells),
  occ2006_cells = sprintf("%.0f", sw$occ2006_cells),
  stringsAsFactors = FALSE)
write.csv(sw_out, file.path(OUT, "Fig1_window_identifiability_sweep.csv"),
          row.names = FALSE, quote = FALSE)
say(sprintf("Wrote %s (%d rows)",
            file.path(OUT, "Fig1_window_identifiability_sweep.csv"), nrow(sw_out)))
say("")

## ---- break-even, envelope edges and the mirror, at all three ratios --------
target <- C2006 / C1987
phi_zero <- vapply(RATIOS, function(R)
  uniroot(function(x) phi06_from_phi87(x, R) / x - target,
          c(phi87_floor + 1e-6, 1 - 1e-9), tol = 1e-12)$root, numeric(1))

say("=== BREAK-EVEN: true occupancy unchanged (observed rise is purely effort) ===")
for (i in seq_along(RATIOS)) {
  z <- phi_zero[i]
  say(sprintf("  R=%5.2fx : 1987 detection rate = %.4f (2006 = %.3f) -> true occupancy flat at %.0f cells",
              RATIOS[i], z, phi06_from_phi87(z, RATIOS[i]),
              C1987 / (N * z) * N))
}
say(sprintf("  Bounded above by C1987/C2006 = %.4f for ANY effort ratio.", C1987 / C2006))
say("")

say("=== FEASIBILITY ENVELOPE: both edges ===")
env <- do.call(rbind, lapply(RATIOS, function(R) {
  a <- sweep_one(R)
  data.frame(R = R,
             lower_edge_pct = 100 * min(a$rel_dpsi),
             lower_at_phi   = a$phi1987[which.min(a$rel_dpsi)],
             upper_edge_pct = 100 * max(a$rel_dpsi),
             upper_at_phi   = a$phi1987[which.max(a$rel_dpsi)])
}))
for (i in seq_len(nrow(env))) {
  say(sprintf("  R=%5.2fx : lower edge %+6.1f%% (1987 detection %.3f)   upper edge %+6.1f%% (1987 detection %.3f)",
              env$R[i], env$lower_edge_pct[i], env$lower_at_phi[i],
              env$upper_edge_pct[i], env$upper_at_phi[i]))
}
ceiling_pct <- 100 * ((C2006 / N) - (C1987 / N)) / (C1987 / N)
say(sprintf("\n  Ceiling (complete 1987 detection, phi_1987 = 1): %+.1f%%", ceiling_pct))

MIRROR_PHI <- 0.90
say("\n=== UPWARD MIRROR CASE (1987 detection rate 0.90) ===")
mirror <- vapply(RATIOS, function(R) {
  p6 <- phi06_from_phi87(MIRROR_PHI, R)
  100 * ((C2006 / (N * p6)) - (C1987 / (N * MIRROR_PHI))) / (C1987 / (N * MIRROR_PHI))
}, numeric(1))
for (i in seq_along(RATIOS))
  say(sprintf("  R=%5.2fx : true change %+.4f%%", RATIOS[i], mirror[i]))
say("")

headline <- data.frame(
  quantity = c("R_head_records_over_sightings",
               sprintf("breakeven_phi1987_R%.4f", RATIOS),
               sprintf("envelope_lower_edge_pct_R%.4f", RATIOS),
               sprintf("envelope_upper_edge_pct_R%.4f", RATIOS),
               "ceiling_pct_phi1987_eq_1",
               sprintf("mirror_pct_phi0.90_R%.4f", RATIOS)),
  value = c(R_head, phi_zero, env$lower_edge_pct, env$upper_edge_pct,
            ceiling_pct, mirror),
  stringsAsFactors = FALSE)
write.csv(headline, file.path(OUT, "Fig1_headline_values.csv"), row.names = FALSE)
print(headline, row.names = FALSE, digits = 10)
say("")

## ---- row-by-row comparison against the Python reference --------------------
ref_path <- file.path(REF, "window_identifiability_sweep_R1.csv")
if (file.exists(ref_path)) {
  py <- read.csv(ref_path, stringsAsFactors = FALSE)
  rr <- data.frame(lapply(sw_out, as.numeric), stringsAsFactors = FALSE)
  say("=== ROW-BY-ROW COMPARISON WITH ref/window_identifiability_sweep_R1.csv ===")
  say(sprintf("  rows: R %d, Python %d", nrow(rr), nrow(py)))
  cols <- names(py)
  cmp <- data.frame(column = cols,
                    max_abs_diff = NA_real_,
                    n_rows_differing = NA_integer_,
                    stringsAsFactors = FALSE)
  stopifnot(nrow(rr) == nrow(py))
  for (k in seq_along(cols)) {
    d <- abs(rr[[cols[k]]] - py[[cols[k]]])
    cmp$max_abs_diff[k] <- max(d)
    cmp$n_rows_differing[k] <- sum(d > 0)
  }
  print(cmp, row.names = FALSE)
  ## also compare the underlying unrounded values against the 4 dp reference
  raw <- data.frame(phi1987 = sw$phi1987, phi2006 = sw$phi2006,
                    psi1987 = sw$psi1987, psi2006 = sw$psi2006,
                    abs_dpsi = sw$abs_dpsi, rel_dpsi = sw$rel_dpsi,
                    occ1987_cells = sw$occ1987_cells,
                    occ2006_cells = sw$occ2006_cells)
  cmp$max_abs_diff_unrounded_vs_python <-
    vapply(cols, function(k) max(abs(raw[[k]] - py[[k]])), numeric(1))
  cmp$status <- ifelse(cmp$max_abs_diff == 0, "PASS (exact at printed precision)",
                       "DIFFERS")
  write.csv(cmp, file.path(OUT, "Fig1_sweep_python_comparison.csv"), row.names = FALSE)
  say(sprintf("\n  columns identical at the printed precision: %d of %d",
              sum(cmp$max_abs_diff == 0), nrow(cmp)))
} else {
  say("  ref/window_identifiability_sweep_R1.csv not present; comparison skipped.")
}

say(sprintf("\nR02 complete in %.1f s",
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
