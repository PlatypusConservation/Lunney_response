## ===========================================================================
## setup.R -- install the packages the pipeline needs, on any R >= 4.3.
##
## WHY THIS EXISTS
##   renv.lock pins the exact package versions the deposited results were
##   produced under (R 4.3.3 on Linux).  That is the right record for an
##   archive, but on a newer R -- and on Windows in particular -- CRAN serves
##   binaries only for the current R version, so restoring those exact older
##   versions can mean compiling from source, which needs Rtools.
##
##   This script takes the simpler route: it installs current CRAN versions of
##   the packages the pipeline actually loads.  Every reported number has been
##   checked across both routes and none of them moves; see
##   outputs/VERIFICATION.md.
##
## HOW TO USE
##   With the package root as the working directory:
##
##     source("setup.R")
##     source("reproduce.R")
##
##   If you would rather use the pinned versions, use renv instead -- but note
##   that renv::restore() RESTARTS R when it activates the project, which
##   cancels the restore.  Call it a second time in the new session:
##
##     renv::restore()   # activates, restarts R -- nothing installed yet
##     renv::restore()   # this one actually installs
##
## A NOTE ON WHERE YOU RUN IT
##   Do not run the pipeline from a OneDrive-, Dropbox- or iCloud-synced
##   folder.  The scripts write continuously to outputs/ and figures/, and a
##   sync client holding a file open produces "Permission denied".  Copy the
##   package to a local path first.
## ===========================================================================

required <- c(
  "sf",         # spatial joins and the catchment maps          (R17-R20)
  "unmarked",   # multi-season occupancy, colext                (R08-R11)
  "ggplot2",    # Figure 2 and Figure 3                         (R13, R20)
  "patchwork",  # panel assembly                                (R13, R20)
  "sandwich",   # cluster-robust standard errors                (R12)
  "lmtest"      # coefficient tests against those errors        (R12)
)

## rmapshaper is needed only by R16, which rebuilds the catchment GeoJSON from
## the original shapefile.  The GeoJSON is already in data/, so R16 is optional.
optional <- c("rmapshaper")

cat("R version:", R.version.string, "\n")
cat("Platform :", R.version$platform, "\n\n")

missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing)) {
  cat("Installing:", paste(missing, collapse = ", "), "\n\n")
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  cat("All required packages are already installed.\n\n")
}

still <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(still)) {
  stop("Could not install: ", paste(still, collapse = ", "),
       "\nOn Windows a source install needs Rtools: https://cran.r-project.org/bin/windows/Rtools/")
}

have_opt <- vapply(optional, requireNamespace, logical(1), quietly = TRUE)
if (!all(have_opt)) {
  cat("\nOptional package not installed:", paste(optional[!have_opt], collapse = ", "),
      "\n  Only R16 (rebuilding the catchment geometry) needs it.  Skip that step with",
      "\n  Sys.setenv(REPLY_SKIP_GEOMETRY = \"1\") before sourcing reproduce.R.\n")
}

cat("\nVersions in use:\n")
vers <- data.frame(
  package = c(required, optional[have_opt]),
  version = vapply(c(required, optional[have_opt]),
                   function(p) as.character(utils::packageVersion(p)), character(1)),
  row.names = NULL
)
print(vers, row.names = FALSE)

cat("\nReady.  Next:  source(\"reproduce.R\")\n")
cat("For a five-minute smoke test first:  Sys.setenv(REPLY_QUICK = \"1\")\n")

invisible(TRUE)
