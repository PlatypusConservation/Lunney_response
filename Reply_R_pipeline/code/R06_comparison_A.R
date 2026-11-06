# ---------------------------------------------------------------------------
# R06_comparison_A.R
#
# WHAT IT DOES
#   Assembles the master comparison table for the deterministic analyses ported
#   in R01-R05: one row per reported quantity, giving the Python value, the R
#   value, the absolute difference, the precision at which the manuscript
#   prints the quantity, and a PASS/DIFFERS verdict at that precision.
#
#   Python values are taken from the deposited Python outputs in ref/ wherever
#   a machine-readable file carries them, and otherwise from the Python console
#   logs quoted in the header of each block below, so that every value in the
#   "python_value" column has a stated provenance.
#
# READS   outputs/ (written by R01-R05) and ref/ (the Python outputs)
# WRITES  outputs/COMPARISON_A.csv
#
# SUPPORTS  the reproducibility statement of Supplementary S11.
#
# ASSUMES the working directory is the package root, and that R01-R05 have
#   already been run.  No absolute paths.  Deterministic; no seed required.
# RUN TIME  under 2 seconds.
# ---------------------------------------------------------------------------

t_start <- Sys.time()

OUT <- "outputs"
REF <- "ref"
say <- function(...) cat(..., "\n", sep = "")

rows <- list()
add <- function(quantity, section, python_value, r_value, precision,
                tol, python_source) {
  d <- abs(python_value - r_value)
  rows[[length(rows) + 1]] <<- data.frame(
    quantity = quantity, manuscript_section = section,
    python_value = python_value, r_value = r_value,
    abs_difference = d, printed_precision = precision,
    status = ifelse(is.na(d), "UNMATCHED", ifelse(d <= tol, "PASS", "DIFFERS")),
    python_source = python_source, stringsAsFactors = FALSE)
  invisible(NULL)
}

## ===========================================================================
## S3 -- feasibility band (R01)
## Python values from analysis/verify_band_R1_output.csv (ref/) and from
## Dryad_package_Reply_R2/outputs/supp_threshold_recheck_console.txt.
## ===========================================================================
h <- read.csv(file.path(OUT, "S3_headline_values.csv"), stringsAsFactors = FALSE)
hv <- setNames(h$value, h$quantity)
pv <- read.csv(file.path(REF, "verify_band_R1_output.csv"), stringsAsFactors = FALSE)
pick <- function(tab, R) pv$phi_1987[pv$table == tab & abs(pv$R - R) < 1e-9][1]
pickc <- function(tab, R) pv$implied_true_change_pct[pv$table == tab &
                                                     abs(pv$R - R) < 1e-9][1]
SRC_BAND <- "verify_band_R1_output.csv"
SRC_THR  <- "supp_threshold_recheck_console.txt"

add("Break-even 1987 detection rate, R = 5", "S3, Table S3.2 / main text",
    pick("breakeven", 5), hv["breakeven_phi1987_R5"], "3 dp (0.605)", 5e-4, SRC_BAND)
add("Break-even 1987 detection rate, R = 11.2", "S3, Table S3.2 / main text",
    pick("breakeven", 11.2), hv["breakeven_phi1987_R11.2"], "3 dp (0.611)", 5e-4, SRC_BAND)
add("Break-even 1987 detection rate, R = 22.9", "S3, Table S3.2 / main text",
    pick("breakeven", 22.9), hv["breakeven_phi1987_R22.9"], "3 dp (0.611)", 5e-4, SRC_BAND)
add("Analytic bound on the break-even, 302/494", "S3 text",
    0.611336032388664, hv["breakeven_analytic_bound_302_over_494"],
    "6 dp (0.611336)", 5e-7, SRC_THR)
add("Feasibility band lower edge (%), R = 5", "S3, Table S3.2 / main text",
    pickc("band_lower", 5), hv["band_lower_edge_pct_R5"], "4 dp (-56.6829)", 5e-4, SRC_BAND)
add("Feasibility band lower edge (%), R = 11.2", "S3, Table S3.2",
    pickc("band_lower", 11.2), hv["band_lower_edge_pct_R11.2"], "4 dp (-71.8114)", 5e-4, SRC_BAND)
add("Feasibility band lower edge (%), R = 22.9", "S3, Table S3.2",
    pickc("band_lower", 22.9), hv["band_lower_edge_pct_R22.9"], "4 dp (-76.2241)", 5e-4, SRC_BAND)
add("Feasibility band upper edge (%), any R", "S3, Table S3.2 / main text",
    pickc("band_upper", 11.2), hv["band_upper_edge_pct_any_R"], "4 dp (+63.5762)", 5e-4, SRC_BAND)
add("Feasibility floor phi_1987 = 302/2144", "S3 text",
    0.14085820895522388, hv["phi1987_floor_302_over_2144"], "6 dp (0.140858)", 5e-7, SRC_THR)
add("Masked-decline threshold R_feas", "S3 text / Table S3.2 caption",
    1.7250408606909027, hv["R_feas_masked_decline_threshold"], "7 dp (1.7250409)", 5e-8, SRC_THR)
add("Unconstrained threshold R_math = 494/302", "S3 text",
    1.6357615894039734, hv["R_math_unconstrained_threshold"], "4 dp (1.6358)", 5e-5, SRC_THR)
add("Upward mirror, phi_1987 = 0.90, R = 5 (%)", "S3 text / Figure 1",
    pv$implied_true_change_pct[pv$table == "mirror" & pv$R == 5 &
                               abs(pv$phi_1987 - 0.90) < 1e-9],
    hv["upward_mirror_pct_phi0.90_R5"], "2 dp (+47.22)", 5e-3, SRC_BAND)
add("Upward mirror, phi_1987 = 0.90, R = 11.2 (%)", "S3 text / Figure 1",
    pv$implied_true_change_pct[pv$table == "mirror" & pv$R == 11.2 &
                               abs(pv$phi_1987 - 0.90) < 1e-9],
    hv["upward_mirror_pct_phi0.90_R11.2"], "2 dp (+47.22)", 5e-3, SRC_BAND)

## every row of the reproduced verify_band table
c3 <- read.csv(file.path(OUT, "S3_python_comparison.csv"), stringsAsFactors = FALSE)
add("Table S3.2 / band table: rows reproduced from verify_band_R1_output.csv",
    "S3, Tables S3.1 and S3.2", nrow(c3), sum(c3$status == "PASS"),
    "exact row count", 0, SRC_BAND)

## Table S3.1: implied true change at each swept phi_1987 (R = 11.2), against
## the manuscript's printed column.
s31 <- read.csv(file.path(OUT, "S3_1_feasibility_sweep.csv"), stringsAsFactors = FALSE)
ms_s31 <- c(63.6, 30.9, 0.0, -34.4, -42.3, -50.0, -64.4, -70.7)
for (i in seq_len(nrow(s31)))
  add(sprintf("Table S3.1 true change at phi_1987 = %s (%%)", s31$row_label[i]),
      "S3, Table S3.1", ms_s31[i], round(s31$true_change_pct[i], 1),
      "1 dp", 5e-9, "FINAL_supplementary.md Table S3.1")

## ===========================================================================
## Figure 1 sweep (R02)
## Python values from Dryad_package_Reply_R2/outputs/window_identifiability_sweep_R1.csv
## ===========================================================================
f1 <- read.csv(file.path(OUT, "Fig1_sweep_python_comparison.csv"), stringsAsFactors = FALSE)
SRC_SW <- "window_identifiability_sweep_R1.csv"
for (i in seq_len(nrow(f1)))
  add(sprintf("Figure 1 sweep, column %s: max |R - Python| over 900 rows",
              f1$column[i]), "Figure 1 (data)",
      0, f1$max_abs_diff[i], "4 dp as deposited", 0, SRC_SW)
fh <- read.csv(file.path(OUT, "Fig1_headline_values.csv"), stringsAsFactors = FALSE)
fhv <- setNames(fh$value, fh$quantity)
add("Effort ratio R_head = 8,077/723", "Figure 1 / S3 text",
    8077 / 723, fhv["R_head_records_over_sightings"], "2 dp (11.17)", 5e-3,
    "window_identifiability_R1.py")

## ===========================================================================
## S4 -- 20 km replication (R03) and grid/origin sweep (R04)
## Python values from ref/nsw_20km_replication.csv,
## ref/a3_20km_window_duration_S4_3_R1.csv, ref/a3_grid_window_sensitivity_R1.csv
## and a3_grid_window_sensitivity_R1_console.txt.
## ===========================================================================
c4 <- read.csv(file.path(OUT, "S4_20km_python_comparison.csv"), stringsAsFactors = FALSE)
for (i in seq_len(nrow(c4)))
  add(paste("S4:", c4$quantity[i]),
      ifelse(c4$source[i] == "nsw_20km_replication.csv",
             "S4, Table S4.1", "S4, Table S4.3"),
      c4$python_value[i], c4$r_value[i], "integer / 1-2 dp", 1e-9, c4$source[i])

## All-years NSW record totals: the two panels' record bases, written by R03.
tt <- read.csv(file.path(OUT, "S4_nsw_record_totals.csv"), stringsAsFactors = FALSE)
add("NSW records all years, focal included", "S4 text / Table S4.2 preamble",
    9892, tt$n_records[tt$panel == "all ALA (incl focal)"], "integer", 0,
    "a3_grid_window_sensitivity_R1_console.txt")
add("NSW records all years, focal excluded", "S4 text",
    6467, tt$n_records[tt$panel == "ALA excl. Lunney surveys"], "integer", 0,
    "a3_grid_window_sensitivity_R1_console.txt")

c42 <- read.csv(file.path(OUT, "S4_2_python_comparison.csv"), stringsAsFactors = FALSE)
add("Table S4.2 sweep: occupied-cell counts identical to the Python",
    "S4, Table S4.2", nrow(c42), sum(c42$occupied_match), "exact cell count", 0,
    "a3_grid_window_sensitivity_R1.csv")
add("Table S4.2 sweep: record counts identical to the Python",
    "S4, Table S4.2", nrow(c42), sum(c42$records_match), "exact cell count", 0,
    "a3_grid_window_sensitivity_R1.csv")

sm <- read.csv(file.path(OUT, "S4_2_grid_origin_direction_summary.csv"),
               stringsAsFactors = FALSE)
add("Monotonically increasing grid x origin x dataset x window-set combinations",
    "S4, Direction invariance", 180, sum(sm$occ_monotonic_up), "integer of 180",
    0, "a3_grid_window_sensitivity_R1_console.txt")

att <- read.csv(file.path(OUT, "S4_2_attenuation_by_resolution.csv"),
                stringsAsFactors = FALSE)
ms_att <- c(7.6, 5.5, 4.6, 4.1, 3.2)
names(ms_att) <- c("10", "20", "25", "30", "40")
for (i in seq_len(nrow(att)))
  add(sprintf("Attenuation: fold w1->w3 at %d km (excl. focal, default origin)",
              att$grid_km[i]), "S4, Direction invariance",
      ms_att[as.character(att$grid_km[i])], round(att$occ_fold_w1_w3[i], 1),
      "1 dp", 5e-9, "FINAL_supplementary.md S4")

dv <- read.csv(file.path(OUT, "S4_2_origin_deviation.csv"), stringsAsFactors = FALSE)
add("Largest single deviation from the default origin (%)",
    "S4, Direction invariance", 13.0,
    round(max(abs(dv$pct_deviation_from_origin0)), 1), "1 dp", 5e-9,
    "FINAL_supplementary.md S4")

## ===========================================================================
## SFig2 -- binomial symmetry (R05)
## Python values from Dryad_package_Reply_R2/outputs/a5_symmetry_R1_console.txt
## ===========================================================================
c5 <- read.csv(file.path(OUT, "SFig2_python_comparison.csv"), stringsAsFactors = FALSE)
for (i in seq_len(nrow(c5)))
  add(paste("SFig2:", c5$quantity[i]), "Supplementary Figure SFig2",
      c5$python_value[i], c5$r_value[i], "1 dp as printed",
      if (grepl("cells$", c5$quantity[i]) && grepl("true_", c5$quantity[i]))
        0.5 else 0.05,
      "a5_symmetry_R1_console.txt")

## ===========================================================================
cmp <- do.call(rbind, rows)
write.csv(cmp, file.path(OUT, "COMPARISON_A.csv"), row.names = FALSE)

say("=== COMPARISON_A ===")
say(sprintf("  quantities compared : %d", nrow(cmp)))
say(sprintf("  PASS                : %d", sum(cmp$status == "PASS")))
say(sprintf("  DIFFERS             : %d", sum(cmp$status == "DIFFERS")))
say(sprintf("  UNMATCHED           : %d", sum(cmp$status == "UNMATCHED")))
if (any(cmp$status != "PASS")) {
  say("")
  say("  Quantities not passing at the printed precision:")
  print(cmp[cmp$status != "PASS",
            c("quantity", "manuscript_section", "python_value", "r_value",
              "abs_difference", "status")], row.names = FALSE)
}
say(sprintf("\n  Wrote %s", file.path(OUT, "COMPARISON_A.csv")))
say(sprintf("\nR06 complete in %.1f s",
            as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
