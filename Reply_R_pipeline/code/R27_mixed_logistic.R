## ---------------------------------------------------------------------------
## R27_mixed_logistic.R                                          (OPTIONAL step)
##
## WHAT IT DOES
##   Refits the cell random-intercept logistic models quoted in the Section S5
##   prose, in R, replacing the values previously reported from the Python
##   implementation.
##
##     M1  occupied ~ year_c              + (1 | cell_id)
##     M2  occupied ~ year_c + log_effort + (1 | cell_id)
##
##   binomial, on the >= 2-detection-year national frame (555 cells, 11,655
##   cell-years).
##
## WHY THE NUMBERS WILL MOVE, AND BY DESIGN
##   The reported values came from statsmodels' BinomialBayesMixedGLM fitted by
##   VARIATIONAL BAYES: +0.1129 (sd 0.0038), +0.1017 (sd 0.0038), log-effort
##   +0.2228 (sd 0.0088).  Those "sd" figures are posterior standard deviations
##   from a variational approximation, not frequentist standard errors.
##
##   lme4::glmer fits the same model structure by maximum likelihood with the
##   Laplace approximation, and reports standard errors.  The two estimators do
##   not agree by construction, and variational Bayes is known to understate
##   posterior spread.  Expect the coefficients to sit close and the uncertainty
##   figures to differ more.
##
##   This script therefore reports BOTH, so the change is visible rather than
##   silent, and writes a comparison row for each.
##
## DEPENDENCY -- read this before running
##   lme4 1.1-37 is pinned in renv.lock, with minqa, nloptr and boot, so
##   renv::restore() installs it.  The version matters: lme4 2.x gives the
##   same estimates but standard errors 1-2 per cent smaller, so two printed
##   digits change and block E of VERIFICATION reports MISMATCH.  The step
##   stays OPTIONAL: if lme4 is absent (the setup.R route does not install it)
##   it says so and skips the fit without calling quit(), and nothing
##   downstream fails.  The pipeline reproduces every other number without it.
##
## READS   outputs/S5_identifiability_panel.csv  (written by R28)
## WRITES  outputs/S5_mixed_logistic.csv        the R fits
##         outputs/CMP_S5_mixed.csv             every number the mixed-model
##                                              sentence prints, R against the
##                                              printed text; earlier Python kept
##
## SUPPORTS  the mixed-model sentence in Supplementary Section S5.
##
## ASSUMES the working directory is the package root.  Portable paths only.
## DETERMINISTIC: maximum likelihood, no random numbers.
## RUN TIME  about 30 seconds.
## ---------------------------------------------------------------------------

set.seed(20260903)   # not used; set for consistency with the other modules

DATA <- file.path("data")
OUT  <- file.path("outputs")
say  <- function(...) cat(..., "\n", sep = "")

## lme4 is optional.  If it is absent the step reports that and ends without
## an error.  It does NOT call quit(): under REPLY_INPROCESS=1, reproduce.R
## sources every script into one R session, and quit() there would end the
## whole run before Figure 2, the comparison tables and VERIFICATION.md are
## written.
have_lme4 <- requireNamespace("lme4", quietly = TRUE)
if (!have_lme4) {
  say("R27: lme4 is not installed.")
  say("     The mixed logistic is not refitted; nothing downstream depends on it.")
  say("     To run this step, install the pinned lme4 1.1-37: renv::restore() does,")
  say("     or remotes::install_version(\"lme4\", \"1.1-37\").")
} else {
  ## The frame built on `yr` by R28 (see R28 for why not the deposited
  ## data/identifiability_panel.csv).
  panel_f <- file.path(OUT, "S5_identifiability_panel.csv")
  if (!file.exists(panel_f))
    stop("R27: ", panel_f, " is missing.  Run code/R28_identifiability_panel.R first.")
  panel <- utils::read.csv(panel_f, stringsAsFactors = FALSE)
  say("=== FRAME ===")
  say("  cells      ", length(unique(panel$cell_id)))
  say("  cell-years ", nrow(panel))
  lv <- as.character(utils::packageVersion("lme4"))
  say("  lme4       ", lv)
  if (lv != "1.1.37")
    say("  NOTE: the printed standard errors come from lme4 1.1-37 (pinned in",
        " renv.lock);\n        this version may differ in the fourth decimal.")

  ctrl <- lme4::glmerControl(optimizer = "bobyqa",
                             optCtrl = list(maxfun = 2e5))
  m1 <- lme4::glmer(occupied ~ year_c + (1 | cell_id),
                    family = binomial, data = panel, control = ctrl)
  m2 <- lme4::glmer(occupied ~ year_c + log_effort + (1 | cell_id),
                    family = binomial, data = panel, control = ctrl)

  grab <- function(m, term, model) {
    co <- summary(m)$coefficients
    ci <- tryCatch(stats::confint(m, parm = term, method = "Wald"),
                   error = function(e) matrix(NA_real_, 1, 2))
    data.frame(model = model, term = term,
               estimate = co[term, "Estimate"],
               std_error = co[term, "Std. Error"],
               lo = ci[1, 1], hi = ci[1, 2],
               z = co[term, "z value"], p = co[term, "Pr(>|z|)"],
               cell_sd = as.numeric(attr(lme4::VarCorr(m)$cell_id, "stddev")),
               converged = is.null(m@optinfo$conv$lme4$messages))
  }

  fits <- rbind(
    grab(m1, "year_c",     "M1: occupied ~ year + (1|cell)"),
    grab(m2, "year_c",     "M2: occupied ~ year + log-effort + (1|cell)"),
    grab(m2, "log_effort", "M2: occupied ~ year + log-effort + (1|cell)"))
  rownames(fits) <- NULL
  utils::write.csv(fits, file.path(OUT, "S5_mixed_logistic.csv"), row.names = FALSE)

  say("")
  say("=== R, lme4::glmer, maximum likelihood with the Laplace approximation ===")
  for (i in seq_len(nrow(fits)))
    say(sprintf("  %-46s %-11s b=%+.4f  SE %.4f  [%+.4f, %+.4f]  p=%.3g",
                fits$model[i], fits$term[i], fits$estimate[i], fits$std_error[i],
                fits$lo[i], fits$hi[i], fits$p[i]))
  say(sprintf("  cell random-intercept sd: M1 %.4f   M2 %.4f",
              fits$cell_sd[1], fits$cell_sd[2]))
  say(sprintf("  converged: M1 %s   M2 %s", fits$converged[1], fits$converged[2]))
  say(sprintf("  year attenuation once effort enters: %.1f per cent",
              (fits$estimate[1] - fits$estimate[2]) / fits$estimate[1] * 100))

  ## Every number the mixed-model sentence of Section S5 prints, in the same
  ## layout as R26's CMP_S5_national.csv, so R25 carries both as block E.
  ## The earlier Python values are kept for reference only: they come from a
  ## different estimator (variational Bayes; its "sd" is a posterior standard
  ## deviation, not a standard error), fitted on the panel built from `year`.
  MINUS <- "-"   # ASCII, as in R26: the file reads the same under every locale
  sgn <- function(x, dp) paste0(ifelse(x < 0, MINUS, "+"),
                                formatC(abs(x), format = "f", digits = dp))
  fx  <- function(x, dp) formatC(x, format = "f", digits = dp)
  PY  <- paste("earlier Python value, statsmodels BinomialBayesMixedGLM (variational",
               "Bayes), on the panel built from `year`; not like-for-like")
  PYSD <- paste(PY, "(posterior sd, not a standard error)")
  L <- "S5 prose, mixed logistic"
  att <- (fits$estimate[1] - fits$estimate[2]) / fits$estimate[1] * 100
  cmp <- data.frame(
    quantity = c("M1 year coefficient", "M1 year standard error",
                 "M2 year coefficient", "M2 year standard error",
                 "M2 log-effort coefficient", "M2 log-effort standard error",
                 "year attenuation once effort enters (per cent)"),
    manuscript = L, output_file = "S5_mixed_logistic.csv",
    r_value = c(fits$estimate[1], fits$std_error[1], fits$estimate[2],
                fits$std_error[2], fits$estimate[3], fits$std_error[3], att),
    r_printed = c(sgn(fits$estimate[1], 4), fx(fits$std_error[1], 4),
                  sgn(fits$estimate[2], 4), fx(fits$std_error[2], 4),
                  sgn(fits$estimate[3], 4), fx(fits$std_error[3], 4), fx(att, 1)),
    ## the text Supplementary Section S5 prints
    printed = c("+0.1115", "0.0040", "+0.1003", "0.0040", "+0.2258", "0.0183", "10.1"),
    python_value = c(0.1129, 0.0038, 0.1017, 0.0038, 0.2228, 0.0088, NA),
    python_note = c(PY, PYSD, PY, PYSD, PY, PYSD, ""),
    stringsAsFactors = FALSE)
  cmp$verdict    <- ifelse(cmp$r_printed == cmp$printed, "PRINTED", "MISMATCH")
  cmp$difference <- cmp$r_value - cmp$python_value
  cmp <- cmp[, c("quantity", "manuscript", "output_file", "r_value", "r_printed",
                 "printed", "verdict", "python_value", "difference", "python_note")]
  utils::write.csv(cmp, file.path(OUT, "CMP_S5_mixed.csv"), row.names = FALSE)

  say("")
  say("=== AGAINST THE SUPPLEMENTARY, AND THE EARLIER PYTHON VALUES ===")
  say("  (Python: variational Bayes; its 'sd' is a posterior sd, not a standard error)")
  for (i in seq_len(nrow(cmp)))
    say(sprintf("  %-48s R %-9s printed %-9s %-8s Python %s",
                cmp$quantity[i], cmp$r_printed[i], cmp$printed[i], cmp$verdict[i],
                ifelse(is.na(cmp$python_value[i]), "-",
                       formatC(cmp$python_value[i], format = "f", digits = 4))))
  if (any(cmp$verdict != "PRINTED"))
    say("  MISMATCH: the Supplementary and this script disagree on the rows above.")
  say("")
  say("R is canonical: the R values are the ones Section S5 prints.")
  say("Wrote outputs/S5_mixed_logistic.csv and outputs/CMP_S5_mixed.csv")
}
