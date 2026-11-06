# ---------------------------------------------------------------------------
# R05_binomial_symmetry.R
#
# WHAT IT DOES
#   Produces the two-panel binomial detection-occupancy simulation behind
#   Supplementary Figure SFig2 of the Reply to Lunney et al. (2026), and writes
#   the full series to CSV so that the figure can be plotted from the data
#   rather than recomputed.  Port of analysis/a5_symmetry_R1.py.
#
#     (a) TRUE occupancy FALLS 40 per cent, 280 -> 168 cells, while the
#         expected OBSERVED occupied-cell count RISES 28 -> 167.
#     (b) TRUE occupancy RISES 40 per cent, 200 -> 280 cells, while the
#         expected OBSERVED count rises 20 -> 278, an order of magnitude more.
#
#   Growing observational reach is identical in the two panels; only the
#   direction of the true trajectory differs.  Neither panel is evidence about
#   which happened: the point is that the observed series is nearly
#   uninformative about the sign or the size of the true change once effort is
#   free to vary.
#
# MODEL   P(cell recorded occupied) = psi * [1 - (1 - p)^k]
#           psi  true occupancy fraction
#           p    per-visit detection probability, rising 0.10 -> 0.55
#           k    visits per cell, rising 1 -> 6
#         N = 400 cells; 21 years, 2004-2024; all three trajectories linear.
#
# RELATION TO THE EXISTING R MODULE
#   Dryad_package_Reply_R2/code/05_binomial_symmetry.R does NOT produce this
#   simulation.  That module sweeps phi_1987 to draw the PRE-REVISION Figure 1
#   (the detection-occupancy identifiability curves), which in this port is
#   R02_window_identifiability_sweep.R.  Its binomial_sweep.csv is therefore
#   superseded by outputs/Fig1_window_identifiability_sweep.csv, and this
#   script supplies what SFig2 actually needs, which that module never wrote.
#
# READS   nothing (self-contained simulation)
# WRITES  outputs/SFig2_binomial_symmetry_series.csv   full per-year series
#         outputs/SFig2_headline_values.csv            the endpoints and changes
#
# SUPPORTS  Supplementary Figure SFig2.
#
# STOCHASTIC ELEMENT AND SEED
#   Everything the figure's caption and the supplementary text quote -- the
#   true series, the expected observed series and their percentage changes --
#   is deterministic.  SFig2 also plots one stochastic realisation as open
#   points; that realisation is drawn here with set.seed(7) and rbinom(), and
#   R23 plots it from the series file this script writes, so the deposit
#   holds one series and one realisation.  Seed 7, drawn in panel order, is
#   the draw SFig2 shows.  It is reproducible in R but is NOT identical
#   to the NumPy PCG64 draw of the Python original, because the two
#   generators differ.  It is illustrative scatter only and no reported
#   number depends on it.
#
# ASSUMES the working directory is the package root.  No absolute paths.
# RUN TIME  under 1 second.
# ---------------------------------------------------------------------------

t_start <- Sys.time()

OUT <- "outputs"
say <- function(...) cat(..., "\n", sep = "")

set.seed(7)   # for the illustrative stochastic realisation only (SFig2)

N      <- 400                              # grid cells
years  <- 2004:2024
Tn     <- length(years)                    # 21
p_visit <- seq(0.10, 0.55, length.out = Tn)   # per-visit detection rises
visits  <- seq(1, 6, length.out = Tn)         # visits per cell rise 1 -> 6

SCEN <- list(
  list(key = "decline",
       psi = seq(0.70, 0.42, length.out = Tn),
       tag = "(a) True occupancy falls 40 per cent"),
  list(key = "increase",
       psi = seq(0.50, 0.70, length.out = Tn),
       tag = "(b) True occupancy rises 40 per cent")
)

series <- list()
summ   <- list()
for (sc in SCEN) {
  psi_true <- sc$psi
  phi      <- 1 - (1 - p_visit)^visits        # P(detect | occupied)
  p_record <- psi_true * phi
  true_occ <- psi_true * N
  obs_occ  <- p_record * N
  realisation <- rbinom(Tn, N, p_record)

  series[[length(series) + 1]] <- data.frame(
    panel = sc$key, panel_label = sc$tag, year = years,
    psi_true = psi_true, p_visit = p_visit, visits = visits,
    phi_detect_given_occupied = phi, p_record = p_record,
    true_occupied_cells = true_occ,
    expected_observed_cells = obs_occ,
    observed_realisation_R = realisation,
    n_cells = N, stringsAsFactors = FALSE)

  d_true <- 100 * (true_occ[Tn] - true_occ[1]) / true_occ[1]
  d_obs  <- 100 * (obs_occ[Tn]  - obs_occ[1])  / obs_occ[1]
  summ[[length(summ) + 1]] <- data.frame(
    panel = sc$key, panel_label = sc$tag,
    true_start_cells = true_occ[1], true_end_cells = true_occ[Tn],
    true_change_pct = d_true,
    observed_start_cells = obs_occ[1], observed_end_cells = obs_occ[Tn],
    observed_change_pct = d_obs, stringsAsFactors = FALSE)
}
series <- do.call(rbind, series)
summ   <- do.call(rbind, summ)

write.csv(series, file.path(OUT, "SFig2_binomial_symmetry_series.csv"),
          row.names = FALSE)
write.csv(summ, file.path(OUT, "SFig2_headline_values.csv"), row.names = FALSE)

say("=== BINOMIAL SYMMETRY, BOTH DIRECTIONS (SFig2) ===")
for (i in seq_len(nrow(summ))) {
  say(sprintf("  %-9s: true %6.0f -> %6.0f (%+6.1f%%)   observed %6.1f -> %6.1f (%+8.1f%%)",
              summ$panel[i], summ$true_start_cells[i], summ$true_end_cells[i],
              summ$true_change_pct[i], summ$observed_start_cells[i],
              summ$observed_end_cells[i], summ$observed_change_pct[i]))
}
say("")
say(sprintf("Effort trajectories (identical in both panels): per-visit detection %.2f -> %.2f; visits per cell %.0f -> %.0f; N = %d cells; %d years %d-%d",
            p_visit[1], p_visit[Tn], visits[1], visits[Tn], N, Tn,
            years[1], years[Tn]))
say(sprintf("Wrote %s (%d rows) and %s",
            file.path(OUT, "SFig2_binomial_symmetry_series.csv"), nrow(series),
            file.path(OUT, "SFig2_headline_values.csv")))
say("")
say("Note: observed_realisation_R is an illustrative binomial draw (R RNG,")
say("      seed 7), plotted by R23.  It differs from the NumPy PCG64 draw of the Python")
say("      original by construction; no reported quantity depends on it.")

## ---- comparison against the Python console values --------------------------
## From Dryad_package_Reply_R2/outputs/a5_symmetry_R1_console.txt:
py <- data.frame(
  panel = c("decline", "increase"),
  true_start_cells = c(280, 200), true_end_cells = c(168, 280),
  true_change_pct = c(-40.0, 40.0),
  observed_start_cells = c(28.0, 20.0), observed_end_cells = c(166.6, 277.7),
  observed_change_pct = c(495.0, 1288.4), stringsAsFactors = FALSE)
vv <- c("true_start_cells", "true_end_cells", "true_change_pct",
        "observed_start_cells", "observed_end_cells", "observed_change_pct")
tolv <- c(0.5, 0.5, 0.05, 0.05, 0.05, 0.05)   # the console prints to 1 dp
cmp <- do.call(rbind, lapply(seq_along(vv), function(k)
  data.frame(quantity = paste(py$panel, vv[k], sep = "_"),
             python_value = py[[vv[k]]], r_value = summ[[vv[k]]],
             abs_diff = abs(py[[vv[k]]] - summ[[vv[k]]]),
             status = ifelse(abs(py[[vv[k]]] - summ[[vv[k]]]) <= tolv[k],
                             "PASS", "DIFFERS"), stringsAsFactors = FALSE)))
say("")
say("=== COMPARISON WITH THE PYTHON CONSOLE (a5_symmetry_R1_console.txt) ===")
print(cmp, row.names = FALSE, digits = 8)
say(sprintf("  PASS %d of %d at the printed precision",
            sum(cmp$status == "PASS"), nrow(cmp)))
write.csv(cmp, file.path(OUT, "SFig2_python_comparison.csv"), row.names = FALSE)

say(sprintf("\nR05 complete in %.1f s",
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
