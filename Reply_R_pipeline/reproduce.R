## ===========================================================================
## reproduce.R -- the single entry point for the AZ26036 Reply R pipeline
##                Bino & Hawke, Reply to Lunney et al. (2026), Australian
##                Zoologist.
##
## WHAT IT DOES
##   Runs every analysis script in code/ in dependency order and reports
##   progress, so that one command regenerates every table, every reported
##   number and every figure the manuscript and the supplementary carry.
##
## HOW TO RUN
##   Set the working directory to the package root (the folder that contains
##   this file, code/, data/, outputs/ and figures/) and then either
##
##     RStudio :  Session > Set Working Directory > To Source File Location
##                source("reproduce.R")
##     Terminal:  Rscript reproduce.R
##
##   Nothing else needs setting.  No script uses setwd(), no script uses an
##   absolute path, and every path is built with file.path(), so the package
##   runs unchanged on Windows, macOS and Linux.
##
## RUN TIME
##   About 4 minutes for everything except the bootstrap, and about 100
##   minutes more for the bootstrap at the deposited 2,000 replicates per
##   scope on two cores.  On Windows the bootstrap runs serially (R has no
##   fork), so allow roughly twice as long for that step.  R29, the correction
##   of 25 December 2026, adds a second bootstrap: about 8 minutes
##   on 12 cores.  It uses worker processes on every platform.  For a quick check
##   that the package works, run with a small replicate count:
##
##     REPLY_QUICK=1 Rscript reproduce.R          (or, in R, before sourcing:
##     Sys.setenv(REPLY_QUICK = "1"))
##
##   which drops the bootstrap to 20 replicates per scope.  A quick run is a
##   smoke test, not a reproduction: the four bootstrap intervals it prints
##   are not the deposited ones.
##
##   One step, R16, rebuilds the deposited catchment geometry from the source
##   shapefile and writes the Section S8 provenance tables.  It is the only
##   script that writes into data/, and it needs the extra package rmapshaper.
##   It runs by default, takes about two minutes, and reproduces
##   data/nsw_catchments_simplified.geojson byte for byte UNDER sf 1.0-15.  Under
##   sf 1.1-2 and later it writes a few bytes differently with no record
##   reassigned -- see outputs/S8_geometry_proof.csv, which is the guarantee that
##   matters.  If the shapefile or rmapshaper is missing it stops politely and
##   nothing downstream fails.
##   REPLY_SKIP_GEOMETRY=1 skips it outright.
##
## WHAT IT WRITES
##   outputs/       every CSV of reported numbers, the four comparison tables,
##                  outputs/VERIFICATION.md, and outputs/logs/*.log (one
##                  console log per script)
##   figures/       Figure 1, Figure 2, Figure 3, SFig1 and SFig2, each as a
##                  300 dpi PNG, a vector PDF and a greyscale proof
##
## DETERMINISM
##   Everything except the bootstrap and two Monte Carlo interval steps is
##   deterministic and byte-reproducible.  The stochastic steps name their
##   seeds in their script headers and in README.md; with those seeds they
##   are reproducible in R to the last digit, but they cannot be identical to
##   the earlier Python because the two languages' random number generators
##   are unrelated.
##
## British/Australian spelling throughout.
## ===========================================================================

t_pipeline <- Sys.time()

## ---- 0. Where are we? -----------------------------------------------------
root <- Sys.getenv("REPLY_ROOT", unset = getwd())
if (!all(file.exists(file.path(root, c("code", "data"))))) {
  stop("reproduce.R must be run with the package root as the working ",
       "directory.\n  The package root is the folder that contains code/ ",
       "and data/.\n  Current working directory: ", getwd(),
       "\n  In RStudio: Session > Set Working Directory > To Source File ",
       "Location.")
}
dir.create(file.path(root, "outputs", "logs"), showWarnings = FALSE,
           recursive = TRUE)
dir.create(file.path(root, "figures"), showWarnings = FALSE, recursive = TRUE)

## ---- 1. Bootstrap settings ------------------------------------------------
## The deposited results use 2,000 replicates for all four scopes.  Replicate
## r uses set.seed(10000 + r), so the draw does not depend on the order in
## which replicates are evaluated or on whether they are run in parallel.
## An environment variable is "on" only if it says so.  Setting a flag to "0",
## "false", "no", "off" or "" turns it OFF, which is what a reader who types
## Sys.setenv(REPLY_QUICK = "0") plainly means.  Use Sys.unsetenv() or any of
## those values to switch a flag off.
env_flag <- function(nm) {
  v <- tolower(trimws(Sys.getenv(nm)))
  nzchar(v) && !(v %in% c("0", "false", "f", "no", "n", "off"))
}

quick <- env_flag("REPLY_QUICK")
## These are set unconditionally, NOT as defaults.  Setting them only when
## unset made them sticky: a quick run leaves REPLY_NBOOT_TOTAL = "20" in the
## session, and a full run started afterwards in the same session silently
## inherited it and bootstrapped 20 replicates while reporting otherwise.
## To use a different replicate count, run code/R11_bootstrap.R on its own with
## REPLY_NBOOT_* set; through reproduce.R the counts are fixed by REPLY_QUICK.
setenv <- function(nm, value) do.call(Sys.setenv, stats::setNames(list(value), nm))

if (quick) {
  setenv("REPLY_NBOOT_TOTAL",  "20")
  setenv("REPLY_NBOOT_REPORT", "20")
  setenv("REPLY_DEEP_SCOPES",  "")
} else {
  setenv("REPLY_NBOOT_TOTAL",  "2000")
  setenv("REPLY_NBOOT_REPORT", "2000")
  setenv("REPLY_DEEP_SCOPES",  "national,nsw,secvic,secvic112")
  setenv("REPLY_NBOOT_DEEP",   "2000")
}

## ---- 2. The pipeline, in dependency order ---------------------------------
## `optional` scripts may report that they have nothing to do and stop; that
## is not a failure.  R07 and R15 are libraries, sourced by the scripts that
## need them, and are never run on their own.
steps <- data.frame(
  script = c(
    "R01_feasibility_band.R",
    "R02_window_identifiability_sweep.R",
    "R03_20km_replication.R",
    "R04_grid_origin_sweep.R",
    "R05_binomial_symmetry.R",
    "R06_comparison_A.R",
    "R08_colext_national.R",
    "R09_colext_nsw.R",
    "R10_frame_sensitivity.R",
    "R11_bootstrap.R",
    "R29_national_focal_excluded.R",
    "R28_identifiability_panel.R",
    "R12_identifiability.R",
    "R26_identifiability_national.R",
    "R27_mixed_logistic.R",
    "R13_figure2.R",
    "R14_comparison_B.R",
    "R16_build_catchments_geojson.R",
    "R17_coverage_2006.R",
    "R18_S8_stats.R",
    "R19_deepwest.R",
    "R20_figure3.R",
    "R21_comparison_C.R",
    "R22_figure1.R",
    "R23_sfig2.R",
    "R24_sfig1.R",
    "R25_verification.R"),
  supports = c(
    "S3 feasibility band; Tables S3.1, S3.2; Figure 1 annotations",
    "Figure 1 identifiability sweep",
    "S4; Tables S4.1 and S4.3 (20 km replication)",
    "S4; Table S4.2 (grid and origin sweep)",
    "SFig2 series (binomial symmetry)",
    "COMPARISON_A",
    "S9; national colext contrast",
    "S9; New South Wales colext fit",
    "S9; Tables S9.1 and S9.2 (frame sensitivity)",
    "S9; Tables S9.3 and S9.4 (block bootstrap)  ** SLOW **",
    "correction of 25 December 2026: national fit without the two survey datasets  ** SLOW **",
    "S5; the identifiability panel on yr, and each cell's division (read by R12, R26, R27)",
    "S5; Figure 2 regressions",
    "S5; Tables S5.1, S5.2 and S5.3 (national identifiability)",
    "S5; the cell random-intercept models (needs lme4, optional)",
    "Figure 2",
    "COMPARISON_B",
    "provenance of data/nsw_catchments_simplified.geojson (one-off)",
    "S8; Tables S8.1 and S8.2 (coverage of the 2006 survey)",
    "S8; chi-square tests and region ratios",
    "S8; deep inland west (< 146 deg E)",
    "Figure 3",
    "COMPARISON_C",
    "Figure 1",
    "SFig2",
    "SFig1",
    "outputs/VERIFICATION.md"),
  stringsAsFactors = FALSE)

## `optional` is derived from the names, not from positions: an inserted script
## used to shift the flag onto its neighbour.
steps$optional <- steps$script %in% c("R16_build_catchments_geojson.R",
                                      "R27_mixed_logistic.R")

## ---- 3. Runner ------------------------------------------------------------
## Each script runs in its own R process, so no script can inherit state from
## the one before it -- the same isolation the scripts were verified under.
## Set REPLY_INPROCESS=1 to source them into the current session instead
## (slower to diagnose, but useful if spawning a process is blocked).
rscript <- file.path(R.home("bin"),
                     if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
inprocess <- nzchar(Sys.getenv("REPLY_INPROCESS")) || !file.exists(rscript)

hr <- function(ch = "-") cat(strrep(ch, 78), "\n", sep = "")
fmt_hms <- function(s) sprintf("%02d:%02d:%05.2f", as.integer(s) %/% 3600L,
                               (as.integer(s) %% 3600L) %/% 60L, s %% 60)

hr("=")
cat("AZ26036 Reply (Bino & Hawke) -- R reproduction pipeline\n")
cat("Package root : ", normalizePath(root), "\n", sep = "")
cat("R            : ", R.version.string, " on ", R.version$platform, "\n", sep = "")
cat("Started      : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n", sep = "")
cat("Bootstrap    : ", Sys.getenv("REPLY_NBOOT_TOTAL"), " replicates per scope",
    if (quick) "  (QUICK MODE -- not the deposited setting)" else "", "\n", sep = "")
cat("Steps        : ", nrow(steps), "\n", sep = "")
hr("=")

timings <- data.frame(step = integer(0), script = character(0),
                      seconds = numeric(0), status = character(0),
                      stringsAsFactors = FALSE)
failed <- character(0)

## R16 rebuilds data/nsw_catchments_simplified.geojson from the source
## shapefile in ref/source_shapefile/ and writes the provenance tables that
## Section S8 quotes.  It is the only script that writes into data/, and it
## needs the extra package rmapshaper.  It runs by default and stops POLITELY
## (no error) if either the shapefile or rmapshaper is missing -- in which case
## the deposited GeoJSON is used as it stands and R21 omits three provenance
## rows.  Set REPLY_SKIP_GEOMETRY=1 to skip it outright.
build_geom <- !env_flag("REPLY_SKIP_GEOMETRY")

for (i in seq_len(nrow(steps))) {
  sc  <- steps$script[i]
  if (sc == "R16_build_catchments_geojson.R" && !build_geom) {
    cat(sprintf("\n[%2d/%2d] %-34s %s\n", i, nrow(steps), sc, steps$supports[i]))
    cat("        skipped  REPLY_SKIP_GEOMETRY is on; the deposited",
        " data/nsw_catchments_simplified.geojson\n                 is used as",
        " it stands\n", sep = "")
    timings <- rbind(timings, data.frame(step = i, script = sc, seconds = 0,
                                         status = "not run (optional)",
                                         stringsAsFactors = FALSE))
    next
  }
  log <- file.path(root, "outputs", "logs", sub("\\.R$", ".log", sc))
  cat(sprintf("\n[%2d/%2d] %-34s %s\n", i, nrow(steps), sc, steps$supports[i]))
  flush.console()
  t0 <- Sys.time()
  if (inprocess) {
    con <- file(log, open = "wt"); sink(con, split = TRUE); sink(con, type = "message")
    ok <- tryCatch({ sys.source(file.path(root, "code", sc),
                                envir = new.env(parent = globalenv())); TRUE },
                   error = function(e) { message("ERROR: ", conditionMessage(e)); FALSE })
    sink(type = "message"); sink(); close(con)
    status <- if (ok) 0L else 1L
  } else {
    ## --no-save --no-restore, NOT --vanilla: .Rprofile must still run so that
    ## renv activates the project library in the child process.
    status <- system2(rscript,
                      c("--no-save", "--no-restore",
                        shQuote(file.path("code", sc))),
                      stdout = log, stderr = log)
  }
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  verdict <- if (identical(as.integer(status), 0L)) "ok" else
    if (steps$optional[i]) "skipped" else "FAILED"
  if (verdict == "FAILED") failed <- c(failed, sc)
  timings <- rbind(timings, data.frame(step = i, script = sc, seconds = el,
                                       status = verdict,
                                       stringsAsFactors = FALSE))
  cat(sprintf("        %-7s %8.1f s   log: %s\n", verdict, el,
              file.path("outputs", "logs", basename(log))))
  if (verdict == "FAILED") {
    cat("\n")
    hr("!")
    cat("STOPPED: ", sc, " did not complete.  The last 25 lines of its log:\n\n",
        sep = "")
    writeLines(tail(readLines(log, warn = FALSE), 25))
    hr("!")
    stop(sc, " failed; see ", log)
  }
}

## ---- 4. Summary -----------------------------------------------------------
total <- as.numeric(difftime(Sys.time(), t_pipeline, units = "secs"))
boot  <- timings$seconds[timings$script == "R11_bootstrap.R"]
fast  <- total - sum(boot)

utils::write.csv(timings, file.path(root, "outputs", "RUN_TIMINGS.csv"),
                 row.names = FALSE)

cat("\n"); hr("=")
cat("PIPELINE COMPLETE\n")
print(timings, row.names = FALSE, digits = 4)
cat("\n")
cat("Fast part (everything but the bootstrap): ", fmt_hms(fast), "\n", sep = "")
cat("Bootstrap (R11)                        : ", fmt_hms(sum(boot)), "\n", sep = "")
cat("Total                                  : ", fmt_hms(total), "\n", sep = "")
cat("\nOutputs : ", length(list.files(file.path(root, "outputs"))), " files in outputs/\n", sep = "")
cat("Figures : ", length(list.files(file.path(root, "figures"))), " files in figures/\n", sep = "")
cat("Read    : outputs/VERIFICATION.md for the number-by-number table.\n")
hr("=")

## sessionInfo() is written on every run, so the deposit always records the
## environment the deposited results were produced in.
si <- file.path(root, "outputs", "sessionInfo.txt")
writeLines(c(paste("Written by reproduce.R on",
                   format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             "", capture.output(sessionInfo()),
             "", "Packages loaded by the pipeline (see renv.lock for the pinned versions):",
             paste(" ", paste(sort(c("sf", "ggplot2", "patchwork", "unmarked",
                                     "sandwich", "lmtest", "ragg", "png",
                                     "rmapshaper (R16 only)")), collapse = ", "))),
           si)
cat("Wrote outputs/sessionInfo.txt\n")

if (length(failed)) stop("Scripts failed: ", paste(failed, collapse = ", "))
invisible(TRUE)
