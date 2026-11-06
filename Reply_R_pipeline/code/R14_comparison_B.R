## ---------------------------------------------------------------------------
## R14_comparison_B.R
##
## WHAT IT DOES
##   Assembles outputs/COMPARISON_B.csv: one row per reported quantity in the
##   occupancy-model and identifiability half of the pipeline, carrying the
##   manuscript location, the Python value, the R value, the absolute and
##   relative difference, a verdict, and a diagnosed cause for every row that
##   differs at the precision the manuscript prints.
##
##   Verdicts
##     MATCHES             identical to within 1e-12
##     DIFFERS-IMMATERIAL  agrees at the number of digits the manuscript prints
##     DIFFERS-MATERIAL    would change a printed digit
##
##   Cause categories (assigned by rule, see CAUSES below)
##     floating-point       agreement far beyond any printed digit
##     optimiser-tolerance  different stopping rule in the two maximisers
##     rounded-reference    the deposited Python value is itself rounded, so
##                          the apparent difference is an artefact of the
##                          comparison, not of the fit
##     monte-carlo          the quantity is a simulation percentile; R and
##                          Python cannot draw the same numbers
##     package-default      a documented difference between the R and Python
##                          package defaults
##     specification        a genuine difference in the model or the data
##     error                a mistake in one implementation
##
## READS   outputs/CMP_B_national.csv, CMP_B_nsw.csv,
##         CMP_B_frame_sensitivity.csv, CMP_B_bootstrap.csv,
##         CMP_B_identifiability.csv
##         outputs/S9_bootstrap_deep.csv (optional; adds the 2,000-replicate
##                                        rows for the two unstable fits)
##         outputs/T_S9_3_S9_4_bootstrap_cis.csv (the R replicate counts
##                                        named in the bootstrap note)
##         ref/colext_bootstrap_cis_R2.csv
## WRITES  outputs/COMPARISON_B.csv
## RUNTIME  under a second.
##
## PATHS   Working directory must be the package root.  No setwd().
## ---------------------------------------------------------------------------

OUT <- "outputs"

parts <- c("CMP_B_national.csv", "CMP_B_nsw.csv", "CMP_B_frame_sensitivity.csv",
           "CMP_B_bootstrap.csv", "CMP_B_identifiability.csv")
have <- parts[file.exists(file.path(OUT, parts))]
if (length(have) < length(parts))
  warning("Missing comparison parts: ",
          paste(setdiff(parts, have), collapse = ", "),
          ". Run the R08-R12 scripts first.")

cmp <- do.call(rbind, lapply(have, function(f)
  utils::read.csv(file.path(OUT, f), stringsAsFactors = FALSE)))

## ---- Deep-replicate rows --------------------------------------------------
## Where the 250-replicate percentile is not stable, the 2,000-replicate value
## is the one the author should carry.  It is compared against the same
## deposited Python figure so the size of the move is visible.
deep_f <- file.path(OUT, "S9_bootstrap_deep.csv")
if (file.exists(deep_f)) {
  if (!exists("cmp_row")) source(file.path("code", "R07_colext_helpers.R"))
  deep <- utils::read.csv(deep_f, stringsAsFactors = FALSE)
  pyb  <- utils::read.csv(file.path("ref", "colext_bootstrap_cis_R2.csv"),
                          stringsAsFactors = FALSE)
  ## All four scopes are now run to the deposited 2,000 replicates, so every
  ## one of them needs a label to match against the deposited Python table.
  KEY <- c(national  = "National (628-cell, all divs)",
           nsw       = "NSW (241-cell)",
           secvic    = "South East Coast (Victoria) (116-cell)",
           secvic112 = "South East Coast (Victoria) published 112-cell frame")
  drows <- list()
  for (i in seq_len(nrow(deep))) {
    sc <- deep$scope[i]
    if (!sc %in% names(KEY)) {
      message("R14: no Python row for deep scope '", sc, "'; skipped.")
      next
    }
    j <- which(pyb$fit == KEY[[sc]])
    if (length(j) != 1L) {
      message("R14: '", KEY[[sc]], "' not found in the Python table; skipped.")
      next
    }
    nb <- deep$n_boot[i]
    drows[[length(drows) + 1L]] <- cmp_row(
      sprintf("Bootstrap %s: bootstrap interval, lower (%d replicates)", sc, nb),
      "Supplementary Table S9.3", pyb$boot_chg_lo[j], deep$boot_chg_lo[i], 2)
    drows[[length(drows) + 1L]] <- cmp_row(
      sprintf("Bootstrap %s: bootstrap interval, upper (%d replicates)", sc, nb),
      "Supplementary Table S9.3", pyb$boot_chg_hi[j], deep$boot_chg_hi[i], 2)
    pz <- as.numeric(tolower(as.character(pyb$spans_zero_marg[j])) == "true")
    drows[[length(drows) + 1L]] <- data.frame(
      quantity = sprintf("Bootstrap %s: spans_zero_marg (%d replicates)", sc, nb),
      manuscript_location = "Supplementary Table S9.3",
      python_value = pz, r_value = as.numeric(deep$spans_zero_marg[i]),
      abs_diff = as.numeric(deep$spans_zero_marg[i]) - pz,
      rel_diff_pct = NA_real_, printed_dp = "0",
      verdict = if (as.numeric(deep$spans_zero_marg[i]) == pz) "MATCHES"
                else "DIFFERS-MATERIAL",
      stringsAsFactors = FALSE)
    pzs <- as.numeric(tolower(as.character(pyb$spans_zero_sm[j])) == "true")
    drows[[length(drows) + 1L]] <- data.frame(
      quantity = sprintf("Bootstrap %s: spans_zero_sm (%d replicates)", sc, nb),
      manuscript_location = "Supplementary Table S9.4",
      python_value = pzs, r_value = as.numeric(deep$spans_zero_sm[i]),
      abs_diff = as.numeric(deep$spans_zero_sm[i]) - pzs,
      rel_diff_pct = NA_real_, printed_dp = "0",
      verdict = if (as.numeric(deep$spans_zero_sm[i]) == pzs) "MATCHES"
                else "DIFFERS-MATERIAL",
      stringsAsFactors = FALSE)
  }
  drows <- do.call(rbind, drows); drows$script <- "R11_bootstrap.R (deep run)"
  cmp <- rbind(cmp, drows)
}

## --------------------------------------------------------------------------
## The data difference behind the New South Wales identifiability rows.
IDENT_NOTE <- paste(
  "The R panel takes the analysis year from the column yr, as the",
  "colonisation-extinction code does. The Python panel took it from the",
  "column year, which is blank on 3,812 records, and so coded nine New South",
  "Wales cell-years that carry a record as unoccupied. The difference is in",
  "the data, not in the estimator: R28 rebuilds the Python panel exactly from",
  "year and lists the changed cell-years in",
  "outputs/S5_identifiability_panel_changes.csv. The small-sample convention",
  "in the cluster-robust variance is a second, smaller difference.")

## --------------------------------------------------------------------------
## Cause rules, applied in order; the first match wins.  Each rule is a
## regular expression on the quantity name plus an optional verdict filter.
## --------------------------------------------------------------------------
CAUSES <- list(
  list(pat = "spans_zero",
       verdict = "MATCHES", cause = "floating-point",
       note = "Logical verdict identical."),

  list(pat = "spans_zero_marg", verdict = "DIFFERS-MATERIAL",
       cause = "monte-carlo",
       note = paste("The verdict turns on the 97.5th percentile of a",
                    "heavy-tailed bootstrap distribution whose upper bound",
                    "sits within about one percentage point of zero. The two",
                    "replicate distributions agree closely in shape (median,",
                    "minimum and maximum all within about one point), and the",
                    "verdict is decided by whether five or eight of 250",
                    "replicates land above zero. At 2,000 R replicates the",
                    "upper bound is -0.52 per cent, but across five disjoint",
                    "400-replicate blocks it ranges from -2.54 to +0.34, so",
                    "it crosses zero within its own Monte Carlo error. This",
                    "is not an R-versus-Python difference: neither replicate",
                    "count settles the question, and the manuscript should",
                    "say the upper bound is indistinguishable from zero",
                    "rather than assert either verdict.")),

  list(pat = "Monte Carlo mean|95 per cent lower bound|95 per cent upper bound",
       verdict = NA, cause = "monte-carlo",
       note = paste("Percentile of a 4,000-draw parametric Monte Carlo from the",
                    "asymptotic multivariate normal. R and Python use unrelated",
                    "random number generators, so the two cannot agree beyond",
                    "simulation error. At 4,000 draws the R upper bound has a",
                    "standard deviation of about 2.8 percentage points across",
                    "seeds (outputs/S9_nsw_mc_interval_precision.csv); the",
                    "Python value lies inside that spread. The 200,000-draw R",
                    "value is the limit both are converging on.")),

  ## %NR% and %NPY% are replaced below by the replicate counts actually
  ## behind each row, read from the two tables.  In the deposit they differ:
  ## 2,000 replicates in R, 250 in the Python table.
  list(pat = "^Bootstrap .*(bootstrap interval|bootstrap smoothed interval|bootstrap median)",
       verdict = NA, cause = "monte-carlo",
       note = paste("Percentile over resampled-cell replicates: %NR% in R",
                    "and %NPY% in the deposited Python table. The two",
                    "languages draw different resamples and the replicate",
                    "counts differ, so the intervals differ by bootstrap",
                    "Monte Carlo error; the split-half check in",
                    "outputs/S9_bootstrap_stability.csv measures that error",
                    "for the R draw directly.")),

  list(pat = "^Bootstrap .*asymptotic interval",
       verdict = NA, cause = "monte-carlo",
       note = paste("Percentile of the 4,000-draw parametric Monte Carlo, as",
                    "above.")),

  ## The New South Wales identifiability rows (R12).  The R panel is built
  ## by R28 on the analysis year `yr`; the Python panel was built on `year`.
  ## Any difference in these rows is led by that data difference, so this
  ## rule comes before the package-default rules below.
  list(pat = "^NSW identifiability panel|^Cell-year|^Annual",
       verdict = "DIFFERS-MATERIAL", cause = "specification",
       note = IDENT_NOTE),
  list(pat = "^NSW identifiability panel|^Cell-year|^Annual",
       verdict = "DIFFERS-IMMATERIAL", cause = "specification",
       note = IDENT_NOTE),

  list(pat = "small-sample correction",
       verdict = NA, cause = "package-default",
       note = paste("Same estimator, with the additional (n-1)/(n-k) factor",
                    "that statsmodels applies. Under that convention R",
                    "reproduces the deposited digit exactly.")),

  list(pat = "^Cell-year",
       verdict = "DIFFERS-MATERIAL", cause = "package-default",
       note = paste("sandwich::vcovCL defaults for a glm to HC0 with the",
                    "g/(g-1) cluster adjustment only; statsmodels multiplies",
                    "in addition by (n-1)/(n-k) = 5081/5079. With n = 5,082",
                    "and k = 3 this changes the standard error by 0.02 per",
                    "cent, which happens to straddle the rounding boundary of",
                    "the printed digit. Applying the statsmodels factor",
                    "reproduces the deposited value exactly (see the",
                    "'small-sample correction' rows).")),

  list(pat = ".", verdict = "MATCHES", cause = "floating-point",
       note = "Identical to within 1e-12."),

  list(pat = ".", verdict = "DIFFERS-IMMATERIAL", cause = "floating-point",
       note = paste("Agrees to well beyond the printed precision. The residual",
                    "difference is either the two maximisers' stopping rules or",
                    "the fact that the deposited Python value is itself",
                    "rounded.")),

  list(pat = ".", verdict = "DIFFERS-MATERIAL", cause = "unclassified",
       note = "Investigate."))

assign_cause <- function(q, v) {
  for (r in CAUSES) {
    if (!grepl(r$pat, q) ) next
    if (!is.na(r$verdict) && r$verdict != v) next
    return(c(r$cause, r$note))
  }
  c("unclassified", "")
}

cc <- t(vapply(seq_len(nrow(cmp)),
               function(i) assign_cause(cmp$quantity[i], cmp$verdict[i]),
               character(2)))
cmp$cause <- cc[, 1]
cmp$cause_note <- cc[, 2]

## Where the reference value is rounded in the deposit, say so.
rounded_ref <- grepl("Frame sensitivity|^Bootstrap", cmp$quantity) &
  cmp$verdict == "DIFFERS-IMMATERIAL"
cmp$cause_note[rounded_ref] <- paste(
  "The deposited Python table is rounded to the printed precision, so an",
  "exact comparison is not possible; R reproduces the printed cell.")

## Put the replicate counts into the bootstrap note, row by row.  A deep-run
## row names its count in the quantity; any other row takes the count from
## the written Tables S9.3/S9.4.  The Python count comes from its own table.
bn <- grepl("%NR%", cmp$cause_note, fixed = TRUE)
if (any(bn)) {
  tab_f <- file.path(OUT, "T_S9_3_S9_4_bootstrap_cis.csv")
  tab <- if (file.exists(tab_f))
    utils::read.csv(tab_f, stringsAsFactors = FALSE) else NULL
  pyt <- utils::read.csv(file.path("ref", "colext_bootstrap_cis_R2.csv"),
                         stringsAsFactors = FALSE)
  ## capture groups by regexec, so no back-reference string is needed
  grab1 <- function(x, pat) vapply(regmatches(x, regexec(pat, x)),
                                   function(m) if (length(m) > 1L) m[2] else NA_character_,
                                   character(1))
  sc    <- grab1(cmp$quantity, "^Bootstrap ([^:]+):")
  n_nm  <- grab1(cmp$quantity, "[(]([0-9]+) replicates[)]")
  has_n <- !is.na(n_nm)
  n_tab <- if (is.null(tab)) rep(NA, nrow(cmp)) else tab$n_boot[match(sc, tab$scope)]
  fit   <- if (is.null(tab)) rep(NA, nrow(cmp)) else tab$fit[match(sc, tab$scope)]
  n_r   <- ifelse(has_n, n_nm, n_tab)
  n_py  <- pyt$n_boot[match(fit, pyt$fit)]
  fmt_n <- function(x) ifelse(is.na(x), "an unrecorded number of",
                              prettyNum(as.integer(x), big.mark = ","))
  for (i in which(bn)) {
    cmp$cause_note[i] <- sub("%NR%",  fmt_n(n_r[i]),  cmp$cause_note[i], fixed = TRUE)
    cmp$cause_note[i] <- sub("%NPY%", fmt_n(n_py[i]), cmp$cause_note[i], fixed = TRUE)
  }
}

cmp <- cmp[, c("quantity", "manuscript_location", "python_value", "r_value",
               "abs_diff", "rel_diff_pct", "printed_dp", "verdict", "cause",
               "cause_note", "script")]

utils::write.csv(cmp, file.path(OUT, "COMPARISON_B.csv"), row.names = FALSE)

cat("=== COMPARISON_B.csv ===\n")
cat(sprintf("Rows: %d\n", nrow(cmp)))
print(table(cmp$verdict))
cat("\nBy cause:\n"); print(table(cmp$verdict, cmp$cause))

mat <- cmp[cmp$verdict == "DIFFERS-MATERIAL", ]
cat(sprintf("\n-- %d rows differ at the printed precision --\n", nrow(mat)))
if (nrow(mat))
  print(mat[, c("quantity", "python_value", "r_value", "abs_diff", "cause")],
        row.names = FALSE, digits = 6)

if (any(cmp$cause == "unclassified" & cmp$verdict == "DIFFERS-MATERIAL"))
  warning("Some material differences are unclassified; investigate before use.")

cat("\nR14 complete.\n")
