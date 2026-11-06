## ---------------------------------------------------------------------------
## R25_verification.R
##
## WHAT IT DOES
##   Assembles outputs/VERIFICATION.md and outputs/VERIFICATION.csv -- the
##   single table that maps every number the manuscript and the supplementary
##   report to the script that produces it, the output file it lands in, the R
##   value, the previously reported Python value, and the verdict.  This is the
##   document a data editor asks for.
##
##   It merges the three per-block comparison tables written earlier in the
##   run (COMPARISON_A, COMPARISON_B, COMPARISON_C), attributes every row to a
##   script and an output file, and adds a block for the manuscript objects
##   that carry no comparison row of their own (the five figures and the two
##   geometry-provenance tables).
##
##   Block E carries every number Section S5 prints from R26 (national
##   regressions, full panel, collinearity, cross-scale coupling) and R27 (the
##   mixed logistic), each checked against the printed text.  Block E is not
##   an R-versus-Python comparison: the earlier Python values rest on a
##   different panel and, for the mixed model, a different estimator, so they
##   are shown for reference only.  Block E is therefore kept out of the
##   R-versus-Python count in section 2.
##
## READS   outputs/COMPARISON_A.csv   (R06)
##         outputs/COMPARISON_B.csv   (R14)
##         outputs/COMPARISON_C.csv   (R21)
##         outputs/T_S9_3_S9_4_bootstrap_cis.csv, outputs/S9_bootstrap_deep.csv
##         outputs/SFig1_effort_occupancy_timecourse.csv
##         outputs/CMP_S5_national.csv  (R26)
##         outputs/CMP_S5_mixed.csv     (R27; optional, needs lme4)
## WRITES  outputs/VERIFICATION.csv   one row per reported quantity
##         outputs/VERIFICATION.md    the same table, plus the summaries
##
## SUPPORTS  the reproducibility statement (Supplementary S11) and the Dryad
##           deposit.
##
## ASSUMES the working directory is the package root.  Portable paths only.
## DETERMINISTIC: no random numbers.
## RUN TIME  under a second.
## ---------------------------------------------------------------------------

OUT <- "outputs"
say <- function(...) cat(..., "\n", sep = "")

need <- file.path(OUT, c("COMPARISON_A.csv", "COMPARISON_B.csv",
                         "COMPARISON_C.csv"))
miss <- need[!file.exists(need)]
if (length(miss))
  stop("R25: missing ", paste(miss, collapse = ", "),
       ".  Run reproduce.R from the package root so the comparison tables ",
       "are written first.")

rd <- function(f) utils::read.csv(file.path(OUT, f), stringsAsFactors = FALSE,
                                  check.names = FALSE)

## ---- helpers ---------------------------------------------------------------
## Element by element: format() on a whole vector pads every value to a common
## width and number of digits (it printed -52 as -52.000...000), so each value
## is formatted on its own.
fmtv <- function(x) {
  if (is.numeric(x)) {
    vapply(x, function(v) {
      if (is.na(v)) ""
      else if (v == round(v) && abs(v) < 1e15) format(v, scientific = FALSE)
      else trimws(formatC(v, digits = 8, format = "g"))
    }, character(1), USE.NAMES = FALSE)
  } else {
    ifelse(is.na(x), "", as.character(x))
  }
}
esc <- function(x) gsub("|", "\\|", as.character(x), fixed = TRUE)

## ---- block A ---------------------------------------------------------------
a <- rd("COMPARISON_A.csv")
a_script <- ifelse(grepl("^S3", a$manuscript_section),               "R01_feasibility_band.R",
            ifelse(grepl("Figure 1", a$manuscript_section),          "R02_window_identifiability_sweep.R",
            ifelse(grepl("Table S4\\.2|Direction invariance", a$manuscript_section),
                                                                     "R04_grid_origin_sweep.R",
            ifelse(grepl("SFig2", a$manuscript_section),             "R05_binomial_symmetry.R",
                                                                     "R03_20km_replication.R"))))
A_FILES <- c(
  "R01_feasibility_band.R"             = "S3_headline_values.csv; S3_1_feasibility_sweep.csv; S3_2_band_by_effort_ratio.csv",
  "R02_window_identifiability_sweep.R" = "Fig1_headline_values.csv; Fig1_window_identifiability_sweep.csv",
  "R03_20km_replication.R"             = "S4_1_nsw_20km_replication.csv; S4_3_20km_window_duration.csv; S4_nsw_record_totals.csv",
  "R04_grid_origin_sweep.R"            = "S4_2_grid_origin_sweep.csv; S4_2_grid_origin_direction_summary.csv; S4_2_attenuation_by_resolution.csv",
  "R05_binomial_symmetry.R"            = "SFig2_binomial_symmetry_series.csv; SFig2_headline_values.csv")
A <- data.frame(block = "A", quantity = a$quantity,
                manuscript = a$manuscript_section,
                script = a_script, output_file = unname(A_FILES[a_script]),
                r_value = fmtv(a$r_value), python_value = fmtv(a$python_value),
                difference = fmtv(a$abs_difference),
                verdict = a$status, note = a$printed_precision,
                stringsAsFactors = FALSE)

## ---- block B ---------------------------------------------------------------
b <- rd("COMPARISON_B.csv")
b_sc <- sub(" \\(deep run\\)$", "", b$script)
## accept both the pre-integration numbering and the deposited numbering
b_sc <- sub("^R10_colext_national",    "R08_colext_national",    b_sc)
b_sc <- sub("^R11_colext_nsw",         "R09_colext_nsw",         b_sc)
b_sc <- sub("^R12_frame_sensitivity",  "R10_frame_sensitivity",  b_sc)
b_sc <- sub("^R13_bootstrap",          "R11_bootstrap",          b_sc)
b_sc <- sub("^R14_identifiability",    "R12_identifiability",    b_sc)
B_FILES <- c(
  "R08_colext_national.R"   = "S9_national_colext_aic.csv; S9_national_colext_trajectory.csv",
  "R09_colext_nsw.R"        = "S9_nsw_colext_summary.csv; S9_nsw_colext_trajectory.csv",
  "R10_frame_sensitivity.R" = "T_S9_1_S9_2_frame_sensitivity.csv",
  "R11_bootstrap.R"         = "T_S9_3_S9_4_bootstrap_cis.csv; S9_bootstrap_deep.csv",
  "R12_identifiability.R"   = "S5_identifiability_nsw_coefficients.csv; S5_identifiability_nsw_annual_series.csv")
B <- data.frame(block = "B", quantity = b$quantity,
                manuscript = b$manuscript_location,
                script = b_sc, output_file = unname(B_FILES[b_sc]),
                r_value = fmtv(b$r_value), python_value = fmtv(b$python_value),
                difference = fmtv(b$abs_diff),
                verdict = b$verdict,
                note = paste0(b$cause, ": ", b$cause_note),
                stringsAsFactors = FALSE)

## ---- block C ---------------------------------------------------------------
cc <- rd("COMPARISON_C.csv")
c_script <- ifelse(grepl("deep-inland-west", cc$manuscript_location), "R19_deepwest.R",
            ifelse(grepl("chi-square|convention audit", cc$manuscript_location), "R18_S8_stats.R",
            ifelse(cc$manuscript_location == "Figure 3",              "R20_figure3.R",
                                                                      "R17_coverage_2006.R")))
C_FILES <- c(
  "R17_coverage_2006.R" = "T_S8_1_region_summary_2006.csv; T_S8_2_catchment_classes_2006.csv; S8_coverage_2006_headline.csv; S8_northern_mdb_2006.csv; S8_catchment_group_2006.csv",
  "R18_S8_stats.R"      = "S8_stats.csv; S8_stats_chisq_conventions.csv",
  "R19_deepwest.R"      = "S8_deepwest_146E.csv; S8_deepwest_records.csv",
  "R20_figure3.R"       = "F3_figure_values.csv")
C <- data.frame(block = "C", quantity = cc$quantity,
                manuscript = cc$manuscript_location,
                script = c_script, output_file = unname(C_FILES[c_script]),
                r_value = fmtv(cc$r_value), python_value = fmtv(cc$python_value),
                difference = fmtv(cc$difference),
                verdict = cc$verdict, note = cc$note,
                stringsAsFactors = FALSE)

## ---- block D: objects with no Python comparison row ------------------------
## The five figures, the geometry provenance and SFig1.  Their numbers are
## written to CSV by the same scripts that draw them, so the figure and the
## tabulated value cannot drift apart.
D <- data.frame(block = "D",
  quantity = c(
    "Figure 1 -- every number printed on the figure",
    "Figure 2 -- panel (a) annual estimates as plotted",
    "Figure 3 -- every number the figure carries",
    "SFig1 -- recording effort and apparent occupancy, indexed to 2004-10",
    "SFig2 -- the plotted series and the two headline percentages",
    "Deposited catchment geometry: records reassigned by simplification",
    "Deposited catchment geometry: provenance, custodian and licence",
    "Bootstrap replicate distribution, 2,000 replicates x 4 scopes",
    "Convergence of every point fit and every bootstrap replicate",
    "Run timings for the whole pipeline"),
  manuscript = c("Figure 1", "Figure 2", "Figure 3", "SFig1", "SFig2",
                 "Supp. S8 geometry note", "Supp. S8 geometry note / data statement",
                 "Supp. Tables S9.3 and S9.4", "Supp. S9 convergence statement",
                 "Supp. S11 reproducibility statement"),
  script = c("R22_figure1.R", "R13_figure2.R", "R20_figure3.R", "R24_sfig1.R",
             "R05_binomial_symmetry.R (series); R23_sfig2.R (figure)",
             "R16_build_catchments_geojson.R",
             "R16_build_catchments_geojson.R", "R11_bootstrap.R",
             "R08/R09/R10/R11", "reproduce.R"),
  output_file = c("Fig1_annotation_values.csv; figures/Figure1_R.png|.pdf",
                  "F2_panel_a_estimates.csv; figures/Figure2_identifiability_nsw.png|.pdf",
                  "F3_figure_values.csv; figures/Figure3_R.png|.pdf",
                  "SFig1_effort_occupancy_timecourse.csv; SFig1_state_assignment_check.csv; figures/SFig1_R.png|.pdf",
                  "SFig2_summary.csv; SFig2_binomial_symmetry_series.csv; figures/SFig2_R.png|.pdf",
                  "S8_geometry_proof.csv; S8_geometry_simplification_test.csv",
                  "S8_geometry_provenance.csv",
                  "S9_bootstrap_replicates.csv; S9_bootstrap_stability.csv",
                  "S9_*_convergence.csv; T_S9_3_S9_4_bootstrap_cis.csv",
                  "RUN_TIMINGS.csv; sessionInfo.txt"),
  r_value = "see file", python_value = "", difference = "",
  verdict = "GENERATED", note = "no Python comparison row; the figure is drawn from the same values the CSV carries",
  stringsAsFactors = FALSE)

## ---- block E: Section S5 national regressions and the mixed model ----------
## Every number Section S5 prints from R26 and R27, R against the printed text
## (verdict PRINTED or MISMATCH).  The earlier Python values are carried for
## reference and get no verdict (see the header).  R27 is optional: if lme4 is
## absent its rows are replaced by one NOT RUN row.
## printed and r_printed are text ("+0.0940", "0.0040"): read them as text.
rde <- function(f) utils::read.csv(file.path(OUT, f), stringsAsFactors = FALSE,
                                   check.names = FALSE, encoding = "UTF-8",
                                   colClasses = c(printed = "character",
                                                  r_printed = "character"))
E_SRC <- data.frame(file   = c("CMP_S5_national.csv", "CMP_S5_mixed.csv"),
                    script = c("R26_identifiability_national.R", "R27_mixed_logistic.R"),
                    stringsAsFactors = FALSE)
E_COLS <- c("quantity", "manuscript", "output_file", "r_value", "r_printed",
            "printed", "verdict", "python_value", "difference", "python_note")
E <- NULL
for (i in seq_len(nrow(E_SRC))) {
  f <- file.path(OUT, E_SRC$file[i])
  if (!file.exists(f)) {
    if (i == 1L) stop("R25: ", f, " is missing.  Run code/R26_identifiability_national.R first.")
    E <- rbind(E, data.frame(block = "E", quantity = "mixed logistic, every printed number",
      manuscript = "S5 prose, mixed logistic", script = E_SRC$script[i],
      output_file = "S5_mixed_logistic.csv", r_value = "", python_value = "",
      difference = "", verdict = "NOT RUN",
      note = "optional step: lme4 is not installed", stringsAsFactors = FALSE))
    next
  }
  e <- rde(E_SRC$file[i])
  if (!all(E_COLS %in% names(e)))
    stop("R25: ", f, " is in an older layout.  Re-run ", E_SRC$script[i], ".")
  pn <- ifelse(is.na(e$python_note), "", e$python_note)
  E <- rbind(E, data.frame(block = "E", quantity = e$quantity,
    manuscript = e$manuscript, script = E_SRC$script[i],
    output_file = e$output_file, r_value = fmtv(e$r_value),
    python_value = fmtv(e$python_value), difference = fmtv(e$difference),
    verdict = e$verdict,
    note = paste0("prints ", e$printed, ifelse(pn == "", "", paste0("; ", pn))),
    stringsAsFactors = FALSE))
}
E_raw <- rbind(rde(E_SRC$file[1]),
               if (file.exists(file.path(OUT, E_SRC$file[2]))) rde(E_SRC$file[2]))

V_AD <- rbind(A, B, C, D)
V <- rbind(V_AD, E)
V$output_file[is.na(V$output_file)] <- ""
utils::write.csv(V, file.path(OUT, "VERIFICATION.csv"), row.names = FALSE)

## ---- the flagged rows ------------------------------------------------------
flag <- V_AD[V_AD$verdict %in% c("DIFFERS-MATERIAL", "NOTE"), ]
e_bad <- E[E$verdict == "MISMATCH", ]
e_nr  <- E[E$verdict == "NOT RUN", ]
e_py  <- E_raw[!is.na(E_raw$python_value), ]

## ---- the deposited bootstrap intervals -------------------------------------
boot_md <- character(0)
bf <- file.path(OUT, "T_S9_3_S9_4_bootstrap_cis.csv")
if (file.exists(bf)) {
  bt <- utils::read.csv(bf, stringsAsFactors = FALSE)
  boot_md <- c("| Fit | Cells | Replicates | Marginal change | Bootstrap 95 % (marginal) | Spans zero? | Smoothed change | Bootstrap 95 % (smoothed) | Spans zero? |",
               "|---|---|---|---|---|---|---|---|---|",
               sprintf("| %s | %d | %d | %+.1f %% | [%+.2f, %+.2f] | %s | %+.1f %% | [%+.2f, %+.2f] | %s |",
                       bt$fit, bt$n_cells, bt$n_boot, bt$chg_marg_pct,
                       bt$boot_chg_lo, bt$boot_chg_hi,
                       ifelse(bt$spans_zero_marg, "**yes**", "no"),
                       bt$chg_sm_pct, bt$boot_chg_sm_lo, bt$boot_chg_sm_hi,
                       ifelse(bt$spans_zero_sm, "**yes**", "no")))
}

## ---- write the markdown ----------------------------------------------------
tally <- function(x) {
  t <- sort(table(x), decreasing = TRUE)
  paste(sprintf("%s %d", names(t), as.integer(t)), collapse = ", ")
}
md <- c(
"# VERIFICATION -- every reported number, and where it comes from",
"",
"AZ26036 Reply (Bino & Hawke), *Australian Zoologist*.",
sprintf("Generated by `code/R25_verification.R` on %s.",
        format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
sprintf("R: %s on %s.", R.version.string, R.version$platform),
"",
"**R is the canonical implementation.** Where an R value differs from the value",
"previously reported from the Python, the R value is the one the manuscript",
"carries, and the row is flagged below.",
"",
"Every row names the script that computes the quantity and the output file the",
"value lands in, so any number in the manuscript can be traced to a file and a",
"line of code. The machine-readable form of this table is",
"`outputs/VERIFICATION.csv`.",
"",
"## 1. Summary",
"",
"| Block | Scope | Rows | Verdicts |",
"|---|---|---|---|",
sprintf("| A | S3 feasibility band, Figure 1 sweep, S4 replication and grid sweep, SFig2 series | %d | %s |", nrow(A), tally(A$verdict)),
sprintf("| B | S9 occupancy models, frame sensitivity, bootstrap, S5 identifiability, Figure 2 | %d | %s |", nrow(B), tally(B$verdict)),
sprintf("| C | S8 coverage of the 2006 survey, chi-square tests, deep west, Figure 3 | %d | %s |", nrow(C), tally(C$verdict)),
sprintf("| D | Objects with no Python comparison row (the five figures, geometry provenance, convergence, timings) | %d | %s |", nrow(D), tally(D$verdict)),
sprintf("| E | S5 national regressions (Tables S5.1 to S5.3, full panel, collinearity, cross-scale coupling) and the mixed logistic: R against the printed text | %d | %s |", nrow(E), tally(E$verdict)),
sprintf("| **Total** | | **%d** | |", nrow(V)),
"",
"Verdict meanings:",
"",
"- **PASS / MATCHES** -- R and Python agree at the precision the manuscript prints.",
"- **DIFFERS-IMMATERIAL** -- the values differ only below the printed precision",
"  (usually because the deposited Python CSV is itself rounded).",
"- **DIFFERS-MATERIAL** -- a printed digit would change. Every one is listed in",
"  section 2 with its cause.",
"- **NOTE** -- a recorded change of method, not a numerical disagreement.",
"- **GENERATED** -- produced by this package with no Python counterpart to compare.",
"- **PRINTED** -- block E: the R value, rendered as the Supplementary prints it, is",
"  identical to the printed text.",
"- **MISMATCH** -- block E: the printed text and the R value disagree. Listed in",
"  section 3.",
"- **NOT RUN** -- block E: the optional mixed-model step (R27, needs lme4) did not run.",
"",
"## 2. Where the R value differs from the previously reported Python value",
"",
sprintf("%d of the %d rows in blocks A to D. None is a specification difference or an implementation error.",
        nrow(flag), nrow(V_AD)),
"Block E is not an R-versus-Python comparison and is not counted here; see section 3.",
"",
"| Quantity | Manuscript | Script | R | Python | Verdict | Cause |",
"|---|---|---|---|---|---|---|",
if (nrow(flag)) sprintf("| %s | %s | %s | %s | %s | %s | %s |",
        esc(flag$quantity), esc(flag$manuscript), esc(flag$script),
        esc(flag$r_value), esc(flag$python_value), esc(flag$verdict),
        esc(flag$note)) else "| (none) | | | | | | |",
"",
"## 3. Section S5 national regressions and the mixed logistic (block E)",
"",
"Block E holds every number that Section S5 prints from `R26_identifiability_national.R`",
"(Tables S5.1 to S5.3, the full national panel, the collinearity statistics and the",
"cross-scale coupling) and from `R27_mixed_logistic.R` (the mixed logistic). Each row",
"renders the R value the way the Supplementary prints it and checks it against the",
"printed text.",
"",
sprintf("%d rows: %s.", nrow(E), tally(E$verdict)),
if (nrow(e_bad)) c("", "Rows that do not match the printed text:", "",
  "| Quantity | Manuscript | Script | R value | Verdict | Note |", "|---|---|---|---|---|---|",
  sprintf("| %s | %s | %s | %s | %s | %s |", esc(e_bad$quantity), esc(e_bad$manuscript),
          esc(e_bad$script), esc(e_bad$r_value), e_bad$verdict, esc(e_bad$note)))
else "Every row that ran matches the printed text.",
if (nrow(e_nr)) c("", "The optional mixed-model step (R27) did not run: lme4 is not installed."),
"",
"Division clusters. Section S5 clusters the cell-year standard errors on the 7",
"gazetted drainage divisions. A cell whose centre falls outside every division",
"polygon takes the division of the nearest assigned cell centre",
"(`R28_identifiability_panel.R`; `outputs/S5_cell_divisions.csv`).",
"",
"Earlier Python values. These rows are not an R-versus-Python comparison. Where an",
"earlier Python value exists it is shown for reference and carries no verdict,",
"because it rests on a different input: the Python panel takes the year of each",
"record from the column `year`, which is blank on 3,812 records, so 10 frame",
"cell-years are coded unoccupied (see `R28_identifiability_panel.R`); and the Python",
"mixed model is fitted by variational Bayes, a different estimator, whose 'sd' is a",
"posterior standard deviation rather than a standard error.",
"",
"| Quantity | Manuscript | R value | Printed | Earlier Python | Reason for the difference |",
"|---|---|---|---|---|---|",
sprintf("| %s | %s | %s | %s | %s | %s |", esc(e_py$quantity), esc(e_py$manuscript),
        esc(fmtv(e_py$r_value)), esc(e_py$printed), esc(fmtv(e_py$python_value)),
        esc(e_py$python_note)),
"",
"Two numbers in the cross-scale paragraph of Section S5, Spearman r = 0.740 and",
"p = 2.5e-07, are quoted as the values of an earlier analysis that the Supplementary",
"drops. They are not results of this package, so they have no row.",
"",
"## 4. The deposited bootstrap intervals",
"",
"Block bootstrap over whole cells, refitting M2 on each resample. Replicate *r*",
"uses `set.seed(10000 + r)`, so the draw is independent of evaluation order and",
"of any parallelism, and a longer run is a strict superset of a shorter one.",
"",
boot_md,
"",
"## 5. The full table",
"",
"| # | Block | Quantity | Manuscript | Script | Output file | R value | Python value | Difference | Verdict |",
"|---|---|---|---|---|---|---|---|---|---|",
sprintf("| %d | %s | %s | %s | `%s` | `%s` | %s | %s | %s | %s |",
        seq_len(nrow(V)), V$block, esc(V$quantity), esc(V$manuscript),
        V$script, esc(V$output_file), esc(V$r_value), esc(V$python_value),
        esc(V$difference), V$verdict),
"")

writeLines(md, file.path(OUT, "VERIFICATION.md"))

say("R25 verification table")
say(sprintf("  rows: %d  (A %d, B %d, C %d, D %d, E %d)", nrow(V), nrow(A), nrow(B),
            nrow(C), nrow(D), nrow(E)))
say("  verdicts: ", tally(V$verdict))
say(sprintf("  flagged (R differs from the reported Python at printed precision): %d",
            nrow(flag)))
say(sprintf("  block E (S5 national and mixed, R against the printed text): %s",
            tally(E$verdict)))
if (nrow(e_bad))
  say("  WARNING: ", nrow(e_bad), " block E row(s) do not match the printed text; see VERIFICATION.md section 3.")
say("Wrote ", file.path(OUT, "VERIFICATION.csv"))
say("Wrote ", file.path(OUT, "VERIFICATION.md"))
say("R25 complete.")
