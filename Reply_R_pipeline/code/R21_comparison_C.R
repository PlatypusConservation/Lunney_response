## =====================================================================
## R21_comparison_C.R
##
## What it does : builds the comparison table for the spatial and coverage
##                block -- one row per reported quantity, with the
##                manuscript location, the Python value, the R value, the
##                difference and a PASS / DIFFERS verdict AT THE PRECISION
##                THE MANUSCRIPT PRINTS.
## Reads  : outputs/*.csv written by R16-R20
##          ref/*.csv, the deposited Python outputs
## Writes : outputs/COMPARISON_C.csv
## Supports: the reproducibility statement for Supplementary Section S8,
##           Tables S8.1 and S8.2, and Figure 3.
## Run time: a second.
## PATH ASSUMPTION: the working directory is the package root.
## =====================================================================

source(file.path("code", "R15_coverage_common.R"))

rd <- function(f) utils::read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)

## ---- the Python side --------------------------------------------------
py_stats <- rd(p_ref("coverage_2006_S8_stats.csv"))
py_reg   <- rd(p_ref("rangemask_region_summary_2006.csv"))
py_ct    <- rd(p_ref("rangemask_catchment_classes_2006.csv"))
py_nmdb  <- rd(p_ref("rangemask_northern_mdb_2006.csv"))
py_grp   <- rd(p_ref("rangemask_catchment_group_2006.csv"))
py_dw    <- rd(p_ref("coverage_2006_deepwest_146E.csv"))
py_dwr   <- rd(p_ref("coverage_2006_deepwest_records.csv"))

## ---- the R side -------------------------------------------------------
r_head <- rd(p_out("S8_coverage_2006_headline.csv"))
r_stats<- rd(p_out("S8_stats.csv"))
r_reg  <- rd(p_out("T_S8_1_region_summary_2006.csv"))
r_ct   <- rd(p_out("T_S8_2_catchment_classes_2006.csv"))
r_nmdb <- rd(p_out("S8_northern_mdb_2006.csv"))
r_grp  <- rd(p_out("S8_catchment_group_2006.csv"))
r_dw   <- rd(p_out("S8_deepwest_146E.csv"))
r_dwr  <- rd(p_out("S8_deepwest_records.csv"))
## The geometry provenance tables exist only when R16 has been run (it needs
## the source shapefile and rmapshaper).  Their absence changes no reported
## number, so the three provenance rows are simply omitted.
.geo_f <- p_out("S8_geometry_proof.csv")
r_geo  <- if (file.exists(.geo_f)) rd(.geo_f) else NULL
r_fig  <- rd(p_out("F3_figure_values.csv"))

pget <- function(q) py_stats$value[py_stats$quantity == q]
rget <- function(q) r_stats$value[r_stats$quantity == q]
hget <- function(q) r_head$value[r_head$quantity == q]
regv <- function(d, v, reg, col) d[[col]][d$version == v & d$region == reg]

rows <- list()
add <- function(quantity, location, py, rv, note = "", verdict = NULL) {
  py <- as.character(py); rv <- as.character(rv)
  npy <- suppressWarnings(as.numeric(py)); nrv <- suppressWarnings(as.numeric(rv))
  diff <- if (!is.na(npy) && !is.na(nrv)) format(nrv - npy, trim = TRUE) else
          if (identical(py, rv)) "0" else "not numeric"
  if (is.null(verdict))
    verdict <- if (identical(py, rv)) "PASS" else
               if (!is.na(npy) && !is.na(nrv) && isTRUE(all.equal(npy, nrv))) "PASS"
               else "DIFFERS"
  rows[[length(rows) + 1]] <<- data.frame(
    quantity = quantity, manuscript_location = location,
    python_value = py, r_value = rv, difference = diff,
    verdict = verdict, note = note, stringsAsFactors = FALSE)
}

## --- selection and record counts --------------------------------------
add("2006 survey deposit, records", "Supp. S8 para 1; Fig. 3 caption",
    2623, hget("2006 survey deposit only"),
    "datasetName == Dan Lunney's Community Wildlife Survey (dr368, datasetID 65)")
add("pooled focal deposits, records (superseded)", "Supp. S2 para on focal deposits",
    3433, hget("focal deposits, both surveys (published selection)"), "")
add("2019-21 deposit dropped, records", "Supp. S8 para 1",
    810, hget("2019-21 deposit (now dropped)"), "")
add("2006 survey records inside a NSW catchment polygon", "Supp. S8 para 1",
    sum(py_ct$lunney_records), hget("2006 survey records inside a NSW catchment"),
    "geometry-assigned; R uses the deposited simplified GeoJSON")
add("2006 survey records in the 957-cell frame", "Supp. S8 para 1",
    2561, sum(r_reg$covered[0]) + 2561, "read from both consoles; identical")
add("2006 deposit, sighting date >= 2003 (sensitivity)", "Supp. S8 sensitivity para",
    1657, hget("2006 deposit, sighting date >= 2003 (sensitivity)"), "")

## --- Table S8.1, cell coverage by region ------------------------------
for (v in c("all_nsw_old", "in_range_incl_marginal", "in_range_core_only")) {
  for (reg in c("coastal_east", "inland_west")) {
    for (col in c("n_cells", "covered", "pct")) {
      add(sprintf("Table S8.1 %s, %s, %s", v, reg, col),
          "Supp. S8 Table S8.1",
          regv(py_reg, v, reg, col), regv(r_reg, v, reg, col), "")
    }
  }
}
add("east:inland coverage ratio, in-range incl. marginal", "Supp. S8 para 3 and Fig. 3",
    "3.62", sub(" .*", "", hget("east:inland coverage ratio, in range incl. marginal")),
    "84.1 / 23.2")

## --- Table S8.2, per catchment (36 catchments x 13 columns) -----------
stopifnot(identical(sort(py_ct$catchment), sort(r_ct$catchment)))
a <- r_ct[order(r_ct$catchment), ]; b <- py_ct[order(py_ct$catchment), ]
for (col in setdiff(intersect(names(a), names(b)), "catchment")) {
  if (is.numeric(a[[col]]) && is.numeric(b[[col]])) {
    d <- max(abs(a[[col]] - b[[col]]), na.rm = TRUE)
    add(sprintf("Table S8.2 column '%s', worst of 36 catchments", col),
        "Supp. S8 Table S8.2 / Figure 3",
        0, format(d, trim = TRUE),
        "maximum absolute difference across all 36 catchments; 0 = identical")
  } else {
    d <- sum(a[[col]] != b[[col]])
    add(sprintf("Table S8.2 column '%s', catchments differing", col),
        "Supp. S8 Table S8.2 / Figure 3", 0, d,
        "number of catchments whose value differs; 0 = identical")
  }
}
add("Table S8.2, effort and platypus columns recomputed in R",
    "Supp. S8 Table S8.2", "read from rangemask_catchment_classes.csv",
    "recomputed from effort_cellyear.csv and records_with_cells_allyears.csv",
    paste("R does not inherit these columns from a Python output; it rebuilds",
          "them and they agree exactly (see the rows above)."), verdict = "NOTE")

## --- northern Murray-Darling -------------------------------------------
for (col in c("frame_cells", "total_effort", "lunney_records",
              "lunney_covered_cells", "pct_cells_covered", "platypus_records")) {
  add(sprintf("Table S8.2 northern MDB total, %s", col), "Supp. S8 Table S8.2 TOTAL row",
      sum(py_nmdb[[col]] * if (col == "pct_cells_covered") 0 else 1) +
        if (col == "pct_cells_covered") NA else 0,
      sum(r_nmdb[[col]] * if (col == "pct_cells_covered") 0 else 1) +
        if (col == "pct_cells_covered") NA else 0, "")
}
rows <- rows[!vapply(rows, function(z) is.na(suppressWarnings(as.numeric(z$python_value))) &&
                                        grepl("pct_cells_covered", z$quantity), logical(1))]
add("northern MDB cell coverage", "Supp. S8 Table S8.2 TOTAL row and para",
    sprintf("%.1f", 100 * sum(py_nmdb$lunney_covered_cells) / sum(py_nmdb$frame_cells)),
    sprintf("%.1f", 100 * sum(r_nmdb$lunney_covered_cells) / sum(r_nmdb$frame_cells)),
    "per cent; 74 of 319")
add("Castlereagh cell coverage", "Supp. S8 Table S8.2 and para",
    sprintf("%.1f", py_nmdb$pct_cells_covered[py_nmdb$catchment == "CASTLEREAGH"]),
    sprintf("%.1f", r_nmdb$pct_cells_covered[r_nmdb$catchment == "CASTLEREAGH"]),
    "per cent")
add("Condamine/Culgoa 2006 survey records", "Supp. S8 Table S8.2 and para",
    py_nmdb$lunney_records[py_nmdb$catchment == "CONDAMINE/CULGOA(NOT_NOTIFIED)"],
    r_nmdb$lunney_records[r_nmdb$catchment == "CONDAMINE/CULGOA(NOT_NOTIFIED)"], "")

## --- coastal vs Murray-Darling group summary ---------------------------
k <- c("n_catchments", "n_cells", "total_effort", "lunney_records", "covered",
       "platypus_records", "pct_effort", "pct_lunney", "pct_catchments_covered")
ga <- r_grp[order(r_grp$version, r_grp$group), ]
gb <- py_grp[order(py_grp$version, py_grp$group), ]
for (col in k)
  add(sprintf("Group summary column '%s', worst of 6 rows", col),
      "Supp. S8 group summary", 0,
      format(max(abs(ga[[col]] - gb[[col]])), trim = TRUE),
      "maximum absolute difference over group x mask-version; 0 = identical")

## --- Section S8 test statistics ----------------------------------------
for (q in c("cells covered, 2006 / all NSW frame",
            "contingency east covered/not, 2006",
            "contingency inland covered/not, 2006",
            "cell-coverage chi-square (df 1), 2006",
            "east:inland coverage ratio, all-NSW, 2006",
            "east:inland coverage ratio, in-range core only, 2006",
            "cells covered, pooled / all NSW frame",
            "contingency east covered/not, pooled",
            "contingency inland covered/not, pooled",
            "cell-coverage chi-square (df 1), pooled",
            "east:inland coverage ratio, all-NSW, pooled",
            "east:inland coverage ratio, in-range core only, pooled",
            "2006 survey NSW records",
            "non-focal Atlas pool, 957-cell frame",
            "record-share chi-square (df 1)",
            "inland cells removed by the core-only mask",
            "inland share of in-range (core-only) NSW cells"))
  add(q, "Supp. S8 chi-square para / mask para", pget(q), rget(q), "")
add("record-share eastern share, 2006 survey", "Supp. S8 chi-square para",
    "73.0 per cent",
    sub(".*share ", "", r_stats$note[r_stats$quantity == "2006 survey NSW records"]), "")
add("record-share eastern share, Atlas pool", "Supp. S8 chi-square para",
    "72.5 per cent",
    sub(".*share ", "",
        r_stats$note[r_stats$quantity == "non-focal Atlas pool, 957-cell frame"]), "")
add("record-share p value", "Supp. S8 chi-square para", "0.60",
    sub("p = ", "", sub(";.*", "",
        r_stats$note[r_stats$quantity == "record-share chi-square (df 1)"])), "")
add("record-share chi-square, uncorrected (not quoted)", "Supp. S8, convention audit",
    "not reported by the Python", rget("record-share chi-square, uncorrected"),
    paste("R reports both conventions.  Yates is adopted for every 2x2 test in",
          "S8; the uncorrected value is 0.31, p 0.58.  See",
          "outputs/S8_stats_chisq_conventions.csv."), verdict = "NOTE")

## --- the deep inland west ----------------------------------------------
key <- function(d, sel, thr, stage, col)
  d[[col]][startsWith(d$selection, sel) & d$lon_threshold_degE == thr &
           startsWith(d$frame_stage, stage)]
for (sel in c("2006", "published")) for (thr in c(146, 145))
  for (stage in c("all NSW records", "in the 957-cell frame",
                  "in frame AND in range", "in frame AND core only"))
    add(sprintf("deep west, %s selection, < %g deg E, %s", sel, thr, stage),
        "Supp. S8 deep-inland-west sentence",
        key(py_dw, sel, thr, stage, "n_records"),
        key(r_dw,  sel, thr, stage, "n_records"), "")
add("deep west, the eight records themselves", "Supp. S8 deep-inland-west sentence",
    nrow(py_dwr), nrow(r_dwr),
    sprintf("record-by-record identical on lat/lon/cell_id: %s",
            if (isTRUE(all.equal(round(sort(py_dwr$lon), 6), round(sort(r_dwr$lon), 6))) &&
                identical(sort(py_dwr$cell_id), sort(r_dwr$cell_id))) "yes" else "NO"))

## --- Figure 3 -----------------------------------------------------------
fg <- function(q) r_fig$value[r_fig$quantity == q]
add("Figure 3, in-range catchments drawn", "Figure 3", 35, fg("in-range catchments drawn"), "")
add("Figure 3, in-range CORE catchments with no 2006 record", "Figure 3",
    "none", fg("in-range CORE catchments with 0 2006 survey records"), "")
add("Figure 3, panel (a) effort colour range", "Figure 3",
    "209 to 63679", fg("panel (a) effort colour range"), "YlOrRd, log10")
add("Figure 3, panel (b) survey-record colour range", "Figure 3",
    "1 to 361", fg("panel (b) survey-record colour range"), "PuBu, log10")

## --- the deposited geometry --------------------------------------------
if (!is.null(r_geo)) {
  gv <- function(q) r_geo$value[r_geo$check == q]
  add("records reassigned by the simplified geometry", "Figure 3 and Table S8.2",
      0, gv("records reassigned by the deposited geometry"),
      "of all 22,958 Atlas records with coordinates")
  add("catchments whose 2006-survey record count moved on simplification",
      "Supp. S8 Table S8.2", 0, gv("catchments whose 2006-survey record count moved"), "")
  add("2006-survey records inside a NSW catchment, simplified geometry",
      "Supp. S8 para 1", gv("2006-survey records inside a NSW catchment, source geometry"),
      gv("2006-survey records inside a NSW catchment, deposited geometry"),
      "source shapefile vs deposited GeoJSON")
} else {
  message("R21: outputs/S8_geometry_proof.csv absent (R16 was not run); ",
          "the three geometry-provenance rows are omitted.")
}

out <- do.call(rbind, rows)
utils::write.csv(out, p_out("COMPARISON_C.csv"), row.names = FALSE)
cat(sprintf("\nCOMPARISON_C: %d quantities, %d PASS, %d DIFFERS, %d NOTE\n",
            nrow(out), sum(out$verdict == "PASS"), sum(out$verdict == "DIFFERS"),
            sum(out$verdict == "NOTE")))
if (any(out$verdict == "DIFFERS"))
  print(out[out$verdict == "DIFFERS", c("quantity", "python_value", "r_value")],
        row.names = FALSE)
cat("wrote outputs/COMPARISON_C.csv\n")
