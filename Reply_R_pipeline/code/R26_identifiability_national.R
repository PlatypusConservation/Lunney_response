## ---------------------------------------------------------------------------
## R26_identifiability_national.R
##
## WHAT IT DOES
##   The national identifiability regressions behind Supplementary Tables S5.1,
##   S5.2 and S5.3, and the collinearity statistics quoted beside them.  R12
##   covers the New South Wales restriction (Table S5.4); this module covers the
##   national frame, which until now had no producing script in the package.
##
##   Five things are computed:
##     S5.1  cell-year binomial GLMs, standard errors clustered on the 7
##           gazetted drainage divisions (occupied ~ year_c, and + log_effort);
##           a cell whose centre falls outside every division polygon takes
##           the nearest division, as R28 assigns it
##     S5.2  the same, clustered on the 5 states, dropping the cell-years whose
##           cell falls in no state polygon
##     S5.3  annual-index OLS on 21 years, logit(index) ~ year, and + log effort
##     --    the full national cell-year panel (every cell of the division
##           lookup, not only the >= 2-detection-year frame, with the R28
##           division), quoted in the S5 prose
##     --    collinearity: cell-year Pearson and Spearman, the VIF that follows,
##           the annual-mean correlation, the within-unit correlation and the
##           unit-permutation test
##
##   Cluster-robust standard errors follow the convention R12 uses:
##   sandwich::vcovCL at its default, HC0 with the g/(g-1) cluster adjustment.
##   Those rows are tagged "cadjust", and they are the rows printed to the
##   console and carried by the Supplementary.  The same fit without the
##   g/(g-1) adjustment (cadjust = FALSE) is also written, tagged
##   "no_cadjust", so the convention is explicit.
##
##   This is an identifiability argument, not a causal decomposition and not a
##   decline finding.
##
## READS   outputs/S5_identifiability_panel.csv  the >= 2-detection-year frame,
##                                               built on `yr` by R28
##         data/records_with_cells_allyears.csv  for the full national panel
##         data/effort_cellyear.csv              recording effort by cell-year
##         outputs/S5_cell_divisions.csv         cell -> drainage division, as
##                                               R28 assigns it
##
## WRITES  outputs/S5_national_coefficients.csv     every coefficient of S5.1-S5.3
##         outputs/S5_national_panel_dimensions.csv panel sizes and collinearity
##         outputs/S5_national_full_panel.csv       the full-panel fits
##         outputs/CMP_S5_national.csv              every number S5 prints from
##                                                  here, R against the printed text
##
## SUPPORTS  Supplementary Tables S5.1, S5.2, S5.3 and the S5 prose.
##
## ASSUMES the working directory is the package root.  Portable paths only.
## RUN TIME  about 40 seconds; the 5,000-draw permutation test dominates.
## ---------------------------------------------------------------------------

set.seed(20260902)   # only the unit-permutation test is stochastic

suppressPackageStartupMessages({
  library(sandwich)
  library(lmtest)
})

DATA <- file.path("data")
OUT  <- file.path("outputs")
YR0  <- 2004L
YR1  <- 2024L

say <- function(...) cat(..., "\n", sep = "")
line <- function() say(strrep("-", 74))

## ---- 1. The >= 2-detection-year frame, built by R28 -------------------------
## R28 builds it from the analysis year `yr`.  The deposited
## data/identifiability_panel.csv is the earlier Python build on `year`, which
## coded ten real cell-years unoccupied; nothing fits on it any more.

panel_f <- file.path(OUT, "S5_identifiability_panel.csv")
if (!file.exists(panel_f))
  stop("R26: ", panel_f, " is missing.  Run code/R28_identifiability_panel.R first.")
panel <- utils::read.csv(panel_f, stringsAsFactors = FALSE)
panel$division[is.na(panel$division)] <- ""
panel$state[is.na(panel$state)]       <- ""
panel$division[panel$division == ""] <- NA_character_
panel$state[panel$state == ""]       <- NA_character_

panel_div <- panel[!is.na(panel$division), ]
panel_st  <- panel[!is.na(panel$state), ]

say("=== PANEL ===")
say("  frame cells            ", length(unique(panel$cell_id)))
say("  cell-years             ", nrow(panel))
say("  mean occupancy         ", sprintf("%.4f", mean(panel$occupied)))
say("  division-assigned rows ", nrow(panel_div), "  clusters ",
    length(unique(panel_div$division)))
say("  state-assigned rows    ", nrow(panel_st),  "  clusters ",
    length(unique(panel_st$state)))

## ---- 2. Cell-year GLMs with cluster-robust standard errors -----------------
## sandwich::vcovCL defaults to HC0 with the g/(g-1) adjustment (cadjust =
## TRUE, tagged "cadjust"; the reported convention).  cadjust = FALSE drops
## that adjustment (tagged "no_cadjust"); both are written so the convention
## is explicit.

clus <- function(m, g, small = FALSE)
  sandwich::vcovCL(m, cluster = g, type = "HC0", cadjust = small)

fit_pair <- function(df, gvar, label) {
  g  <- df[[gvar]]
  m1 <- stats::glm(occupied ~ year_c,              family = binomial, data = df)
  m2 <- stats::glm(occupied ~ year_c + log_effort, family = binomial, data = df)
  out <- list()
  for (adj in c(FALSE, TRUE)) {
    ct1 <- lmtest::coeftest(m1, vcov. = clus(m1, g, adj))
    ct2 <- lmtest::coeftest(m2, vcov. = clus(m2, g, adj))
    ci1 <- lmtest::coefci(m1, vcov. = clus(m1, g, adj))
    ci2 <- lmtest::coefci(m2, vcov. = clus(m2, g, adj))
    tag <- if (adj) "cadjust" else "no_cadjust"
    out[[tag]] <- rbind(
      data.frame(table = label, model = "M1: occupied ~ year", term = "year_c",
                 coef = ct1["year_c", 1], se = ct1["year_c", 2],
                 lo = ci1["year_c", 1], hi = ci1["year_c", 2],
                 z = ct1["year_c", 3], p = ct1["year_c", 4],
                 or_decade = exp(ct1["year_c", 1] * 10), convention = tag),
      data.frame(table = label, model = "M2: occupied ~ year + log-effort", term = "year_c",
                 coef = ct2["year_c", 1], se = ct2["year_c", 2],
                 lo = ci2["year_c", 1], hi = ci2["year_c", 2],
                 z = ct2["year_c", 3], p = ct2["year_c", 4],
                 or_decade = exp(ct2["year_c", 1] * 10), convention = tag),
      data.frame(table = label, model = "M2: occupied ~ year + log-effort", term = "log_effort",
                 coef = ct2["log_effort", 1], se = ct2["log_effort", 2],
                 lo = ci2["log_effort", 1], hi = ci2["log_effort", 2],
                 z = ct2["log_effort", 3], p = ct2["log_effort", 4],
                 or_decade = NA_real_, convention = tag))
  }
  do.call(rbind, out)
}

s51 <- fit_pair(panel_div, "division", "S5.1 division-clustered")
s52 <- fit_pair(panel_st,  "state",    "S5.2 state-clustered")

## The console prints the reported convention: sandwich's default, with the
## g/(g-1) cluster adjustment.
report <- function(tab, label) {
  d <- tab[tab$convention == "cadjust", ]
  say("")
  say("=== ", label, " ===")
  for (i in seq_len(nrow(d)))
    say(sprintf("  %-34s %-11s b=%+.4f [%+.4f, %+.4f]  p=%.3g%s",
                d$model[i], d$term[i], d$coef[i], d$lo[i], d$hi[i], d$p[i],
                if (is.na(d$or_decade[i])) "" else sprintf("  OR/dec=%.3f", d$or_decade[i])))
  y1 <- d$coef[d$term == "year_c"][1]; y2 <- d$coef[d$term == "year_c"][2]
  say(sprintf("  year attenuation  %.1f per cent", (y1 - y2) / y1 * 100))
}
report(s51, "TABLE S5.1  cell-year, division-clustered")
report(s52, "TABLE S5.2  cell-year, state-clustered")

## ---- 3. S5.3, the annual index --------------------------------------------

ann <- stats::aggregate(cbind(occ = panel$occupied, le = panel$log_effort) ~ year,
                        data = panel, FUN = mean)
ann$logit <- log(ann$occ / (1 - ann$occ))

a1 <- stats::lm(logit ~ year, data = ann)
a2 <- stats::lm(logit ~ year + le, data = ann)
ca1 <- stats::confint(a1); ca2 <- stats::confint(a2)
s53 <- rbind(
  data.frame(table = "S5.3 annual index", model = "M1: logit(occ) ~ year", term = "year",
             coef = coef(a1)["year"], se = summary(a1)$coefficients["year", 2],
             lo = ca1["year", 1], hi = ca1["year", 2],
             z = summary(a1)$coefficients["year", 3],
             p = summary(a1)$coefficients["year", 4],
             or_decade = NA_real_, convention = "ols"),
  data.frame(table = "S5.3 annual index", model = "M2: logit(occ) ~ year + log-effort", term = "year",
             coef = coef(a2)["year"], se = summary(a2)$coefficients["year", 2],
             lo = ca2["year", 1], hi = ca2["year", 2],
             z = summary(a2)$coefficients["year", 3],
             p = summary(a2)$coefficients["year", 4],
             or_decade = NA_real_, convention = "ols"),
  data.frame(table = "S5.3 annual index", model = "M2: logit(occ) ~ year + log-effort", term = "log_effort",
             coef = coef(a2)["le"], se = summary(a2)$coefficients["le", 2],
             lo = ca2["le", 1], hi = ca2["le", 2],
             z = summary(a2)$coefficients["le", 3],
             p = summary(a2)$coefficients["le", 4],
             or_decade = NA_real_, convention = "ols"))
rownames(s53) <- NULL
say("")
say("=== TABLE S5.3  annual index, n = ", nrow(ann), " years ===")
for (i in seq_len(nrow(s53)))
  say(sprintf("  %-36s %-11s b=%+.4f [%+.4f, %+.4f]  p=%.3g",
              s53$model[i], s53$term[i], s53$coef[i], s53$lo[i], s53$hi[i], s53$p[i]))
say(sprintf("  year slope falls %.1f per cent once effort enters",
            (coef(a1)["year"] - coef(a2)["year"]) / coef(a1)["year"] * 100))

coefs <- rbind(s51, s52, s53)
rownames(coefs) <- NULL
utils::write.csv(coefs, file.path(OUT, "S5_national_coefficients.csv"), row.names = FALSE)

## ---- 4. The full national cell-year panel ---------------------------------
## Every cell of the division lookup, not only the >= 2-detection-year frame,
## with the division R28 assigns (a cell whose centre falls outside every
## division polygon takes the nearest division).  Built
## the same way the frame was: records 2004-2024, focal-author Community
## Wildlife Survey deposits excluded, a cell-year occupied if it carries at
## least one retained record.

rec  <- utils::read.csv(file.path(DATA, "records_with_cells_allyears.csv"),
                        stringsAsFactors = FALSE)
eff  <- utils::read.csv(file.path(DATA, "effort_cellyear.csv"), stringsAsFactors = FALSE)
divs_f <- file.path(OUT, "S5_cell_divisions.csv")
if (!file.exists(divs_f))
  stop("R26: ", divs_f, " is missing.  Run code/R28_identifiability_panel.R first.")
divs <- utils::read.csv(divs_f, stringsAsFactors = FALSE)[, c("cell_id", "division")]

ds  <- ifelse(is.na(rec$datasetName), "", as.character(rec$datasetName))
rec <- rec[!grepl("community wildlife survey", tolower(ds), fixed = TRUE), ]
## The analysis year is `yr`, as in R07 and R28; `year` is blank on 3,812
## records.  Missing years go first: df[x >= 2004, ] keeps a row of NAs where
## x is NA.
rec <- rec[!is.na(rec$yr) & rec$yr >= YR0 & rec$yr <= YR1 & !is.na(rec$cell_id), ]

det <- unique(data.frame(cell_id = as.integer(rec$cell_id),
                         year    = as.integer(rec$yr)))
det$occupied <- 1L

divs <- divs[!is.na(divs$division) & divs$division != "", ]
full <- expand.grid(cell_id = sort(unique(divs$cell_id)), year = YR0:YR1,
                    KEEP.OUT.ATTRS = FALSE)
## Every merge below is a left join on a key that must be unique on the right.
## A duplicated key would multiply rows silently, so the size is checked after
## each one.
n_full <- nrow(full)
check_rows <- function(d, step)
  if (nrow(d) != n_full)
    stop("R26: the full panel changed from ", n_full, " to ", nrow(d),
         " rows at the ", step, " merge; a key is duplicated.")
full <- merge(full, det, by = c("cell_id", "year"), all.x = TRUE)
check_rows(full, "detection")
full$occupied[is.na(full$occupied)] <- 0L
eff2 <- eff[!is.na(eff$year) & eff$year >= YR0 & eff$year <= YR1,
            c("cell_id", "year", "n_effort")]
full <- merge(full, eff2, by = c("cell_id", "year"), all.x = TRUE)
check_rows(full, "effort")
full$n_effort[is.na(full$n_effort)] <- 0
full$log_effort <- log1p(full$n_effort)
full <- merge(full, divs, by = "cell_id", all.x = TRUE)
check_rows(full, "division")
full$year_c <- full$year - mean(full$year)

say("")
say("=== FULL NATIONAL PANEL ===")
say("  cells      ", length(unique(full$cell_id)))
say("  cell-years ", nrow(full))
say("  mean occ   ", sprintf("%.4f", mean(full$occupied)))

fp <- fit_pair(full, "division", "full national panel, division-clustered")
report(fp, "FULL NATIONAL PANEL  cell-year, division-clustered")
utils::write.csv(fp, file.path(OUT, "S5_national_full_panel.csv"), row.names = FALSE)

## ---- 5. Collinearity -------------------------------------------------------

pr_cy <- stats::cor(panel$year_c, panel$log_effort, method = "pearson")
sp_cy <- stats::cor(panel$year_c, panel$log_effort, method = "spearman")
vif   <- 1 / (1 - pr_cy^2)
pr_an <- stats::cor(ann$year, ann$le, method = "pearson")
## how closely the annual occupancy index tracks annual mean log effort
## (quoted in the S5 collinearity bullets and beside Table S5.4)
pr_oe <- stats::cor(ann$occ, ann$le, method = "pearson")
sp_oe <- stats::cor(ann$occ, ann$le, method = "spearman")

say("")
say("=== COLLINEARITY ===")
say(sprintf("  cell-year Pearson  %.3f   Spearman %.3f   VIF %.2f", pr_cy, sp_cy, vif))
say(sprintf("  annual-mean Pearson %.3f", pr_an))
say(sprintf("  annual occupancy index against annual log effort: Pearson %.3f   Spearman %.3f",
            pr_oe, sp_oe))

## Within-unit correlation and the unit-permutation test, on the three
## seven-year windows by drainage division.
wins <- data.frame(a = c(2004L, 2011L, 2018L), b = c(2010L, 2017L, 2024L),
                   lab = c("2004-2010", "2011-2017", "2018-2024"),
                   stringsAsFactors = FALSE)
cd <- unique(panel_div[, c("cell_id", "division")])
dv <- merge(det, cd, by = "cell_id")
ev <- merge(eff2, cd, by = "cell_id")

rows <- list()
for (u in sort(unique(cd$division))) for (k in seq_len(nrow(wins))) {
  a <- wins$a[k]; b <- wins$b[k]
  occ <- length(unique(dv$cell_id[dv$division == u & dv$year >= a & dv$year <= b]))
  ef  <- sum(ev$n_effort[ev$division == u & ev$year >= a & ev$year <= b])
  rows[[length(rows) + 1]] <- data.frame(unit = u, window = wins$lab[k],
                                         occ_cells = occ, effort = ef)
}
uw <- do.call(rbind, rows)
uw <- uw[uw$effort > 0, ]
uw$log_effort <- log1p(uw$effort)
uw$occ_c <- uw$occ_cells - ave(uw$occ_cells, uw$unit, FUN = mean)
uw$le_c  <- uw$log_effort - ave(uw$log_effort, uw$unit, FUN = mean)
wc_p <- stats::cor(uw$occ_c, uw$le_c, method = "pearson")
wc_s <- stats::cor(uw$occ_c, uw$le_c, method = "spearman")

units <- sort(unique(uw$unit))
mat_o <- matrix(NA_real_, length(units), nrow(wins), dimnames = list(units, wins$lab))
mat_l <- mat_o
for (i in seq_along(units)) for (j in seq_len(nrow(wins))) {
  s <- uw[uw$unit == units[i] & uw$window == wins$lab[j], ]
  if (nrow(s) == 1) { mat_o[i, j] <- s$occ_cells; mat_l[i, j] <- s$log_effort }
}
keep  <- stats::complete.cases(mat_o) & stats::complete.cases(mat_l)
mat_o <- mat_o[keep, , drop = FALSE]; mat_l <- mat_l[keep, , drop = FALSE]
obs   <- stats::cor(as.vector(mat_o), as.vector(mat_l))
NPERM <- 5000L
cnt <- 0L
for (i in seq_len(NPERM)) {
  lp <- mat_l[sample.int(nrow(mat_l)), , drop = FALSE]
  if (abs(stats::cor(as.vector(mat_o), as.vector(lp))) >= abs(obs)) cnt <- cnt + 1L
}
p_perm <- (cnt + 1) / (NPERM + 1)
say(sprintf("  within-unit Pearson %.3f   Spearman %.3f   n %d", wc_p, wc_s, nrow(uw)))
say(sprintf("  permutation: observed %.3f, p %.3f over %d units, %d draws",
            obs, p_perm, nrow(mat_o), NPERM))

dims <- data.frame(
  quantity = c("frame cells", "frame cell-years", "frame mean occupancy",
               "division-clustered rows", "division clusters",
               "state-clustered rows", "state clusters",
               "annual index years",
               "full panel cells", "full panel cell-years", "full panel mean occupancy",
               "cell-year Pearson r(year, log effort)", "cell-year Spearman",
               "VIF from that r", "annual-mean Pearson",
               "annual VIF from that r",
               "annual index Pearson r(occupancy, log effort)",
               "annual index Spearman r(occupancy, log effort)",
               "within-unit Pearson", "within-unit Spearman",
               "permutation observed r", "permutation p", "permutation draws"),
  value = c(length(unique(panel$cell_id)), nrow(panel), mean(panel$occupied),
            nrow(panel_div), length(unique(panel_div$division)),
            nrow(panel_st), length(unique(panel_st$state)),
            nrow(ann),
            length(unique(full$cell_id)), nrow(full), mean(full$occupied),
            pr_cy, sp_cy, vif, pr_an, 1 / (1 - pr_an^2), pr_oe, sp_oe,
            wc_p, wc_s, obs, p_perm, NPERM))
utils::write.csv(dims, file.path(OUT, "S5_national_panel_dimensions.csv"), row.names = FALSE)

## ---- 6. Every number Section S5 prints from this script --------------------
## One row per printed number.  Each row holds the R value, the R value
## rendered the way the Supplementary prints it, and the printed text.  The
## verdict is PRINTED when the two strings are identical and MISMATCH when they
## are not.  R25 carries these rows as block E of VERIFICATION.
##
## Where an earlier Python value exists it is kept for reference.  Those
## values come from analysis/ms_08_identifiability.py, fitted on the panel it
## built from the column `year`, which codes 10 frame cell-years unoccupied
## (see R28).  They are not a like-for-like comparison, so they carry no
## verdict.
##
## The Supplementary prints the minus sign as U+2212.  The printed text here
## writes it as an ASCII hyphen, so the file reads the same under every
## locale; a sign or a digit that differs is still caught.

MINUS <- "-"
sgn <- function(x, dp) paste0(ifelse(x < 0, MINUS, "+"),
                              formatC(abs(x), format = "f", digits = dp))
fx  <- function(x, dp) formatC(x, format = "f", digits = dp)
big <- function(x) formatC(round(x), format = "d", big.mark = ",")
sci <- function(x, sf) formatC(x, format = "e", digits = sf - 1)
sig <- function(x, sf) formatC(x, format = "fg", digits = sf, flag = "#")
pct <- function(a, b, dp = 0) fx((a - b) / a * 100, dp)

pick <- function(tab, conv, model_key, term, col = "coef") {
  d <- tab[tab$convention == conv & grepl(model_key, tab$model) & tab$term == term, ]
  if (nrow(d) != 1) stop("R26: no unique row for ", model_key, " ", term)
  d[[col]]
}

pr  <- list()
add <- function(quantity, manuscript, output_file, r_value, r_printed, printed,
                python_value = NA_real_, python_note = "") {
  pr[[length(pr) + 1L]] <<- data.frame(
    quantity = quantity, manuscript = manuscript, output_file = output_file,
    r_value = r_value, r_printed = r_printed, printed = printed,
    python_value = python_value, python_note = python_note,
    stringsAsFactors = FALSE)
}
PY_PANEL <- paste("earlier Python value, fitted on the panel built from `year`,",
                  "which codes 10 frame cell-years unoccupied (R28)")
PY_SAME  <- "earlier Python value"
F_COEF <- "S5_national_coefficients.csv"
F_DIMS <- "S5_national_panel_dimensions.csv"
F_FULL <- "S5_national_full_panel.csv"
F_DIV  <- "S5_cell_divisions.csv"

## Panel construction
L <- "S5 panel construction"
add("frame cells", L, F_DIMS, length(unique(panel$cell_id)),
    big(length(unique(panel$cell_id))), "555")
add("frame cell-years", L, F_DIMS, nrow(panel), big(nrow(panel)), "11,655")
add("frame mean occupancy", L, F_DIMS, mean(panel$occupied),
    fx(mean(panel$occupied), 4), "0.3065")
add("year centring constant (panel mean year)", L, "S5_identifiability_panel.csv",
    mean(panel$year), fx(mean(panel$year), 1), "2014.0")
add("division clusters", L, paste(F_DIMS, F_DIV, sep = "; "),
    length(unique(panel_div$division)),
    as.character(length(unique(panel_div$division))), "7")
add("state clusters", L, F_DIMS, length(unique(panel_st$state)),
    as.character(length(unique(panel_st$state))), "5")

## Tables S5.1 and S5.2
glm_rows <- function(tab, L, py) {
  for (m in c("M1", "M2")) {
    b  <- pick(tab, "cadjust", paste0("^", m), "year_c")
    lo <- pick(tab, "cadjust", paste0("^", m), "year_c", "lo")
    hi <- pick(tab, "cadjust", paste0("^", m), "year_c", "hi")
    od <- pick(tab, "cadjust", paste0("^", m), "year_c", "or_decade")
    p  <- pick(tab, "cadjust", paste0("^", m), "year_c", "p")
    pv <- py[[m]]
    add(paste(m, "year coefficient"), L, F_COEF, b, sgn(b, 4), pv$b,
        pv$bpy, if (is.na(pv$bpy)) "" else PY_PANEL)
    add(paste(m, "year coefficient, lower 95 per cent bound"), L, F_COEF, lo, sgn(lo, 4), pv$lo)
    add(paste(m, "year coefficient, upper 95 per cent bound"), L, F_COEF, hi, sgn(hi, 4), pv$hi)
    add(paste(m, "year odds ratio per decade"), L, F_COEF, od, fx(od, 3), pv$or)
    add(paste(m, "year p-value"), L, F_COEF, p, pv$pfun(p), pv$p)
  }
  b  <- pick(tab, "cadjust", "^M2", "log_effort")
  lo <- pick(tab, "cadjust", "^M2", "log_effort", "lo")
  hi <- pick(tab, "cadjust", "^M2", "log_effort", "hi")
  p  <- pick(tab, "cadjust", "^M2", "log_effort", "p")
  pv <- py$eff
  add("M2 log-effort coefficient", L, F_COEF, b, sgn(b, 4), pv$b,
      pv$bpy, if (is.na(pv$bpy)) "" else PY_PANEL)
  add("M2 log-effort coefficient, lower 95 per cent bound", L, F_COEF, lo, sgn(lo, 4), pv$lo)
  add("M2 log-effort coefficient, upper 95 per cent bound", L, F_COEF, hi, sgn(hi, 4), pv$hi)
  add("M2 log-effort p-value", L, F_COEF, p, pv$pfun(p), pv$p)
}

L <- "Supplementary Table S5.1"
add("cell-years (n)", L, F_DIMS, nrow(panel_div), big(nrow(panel_div)), "11,655",
    11655, PY_SAME)
add("division clusters", L, F_DIMS, length(unique(panel_div$division)),
    as.character(length(unique(panel_div$division))), "7")
glm_rows(s51, L, list(
  M1  = list(b = "+0.0940", bpy = 0.0949, lo = "+0.0637", hi = "+0.1243", or = "2.561",
             p = "1.19e-09", pfun = function(x) sci(x, 3)),
  M2  = list(b = "+0.0843", bpy = 0.0853, lo = "+0.0522", hi = "+0.1164", or = "2.323",
             p = "2.55e-07", pfun = function(x) sci(x, 3)),
  eff = list(b = "+0.2343", bpy = 0.2319, lo = "+0.1565", hi = "+0.3120",
             p = "3.5e-09", pfun = function(x) sci(x, 2))))

L <- "Supplementary Table S5.2"
add("cell-years (n)", L, F_DIMS, nrow(panel_st), big(nrow(panel_st)), "11,403",
    11403, PY_SAME)
add("cell-years dropped: no state", L, F_DIMS, nrow(panel) - nrow(panel_st),
    big(nrow(panel) - nrow(panel_st)), "252")
n_nostate <- length(unique(panel$cell_id[is.na(panel$state)]))
add("cells dropped: no state", L, F_DIMS, n_nostate, big(n_nostate), "12")
add("state clusters", L, F_DIMS, length(unique(panel_st$state)),
    as.character(length(unique(panel_st$state))), "5")
glm_rows(s52, L, list(
  M1  = list(b = "+0.0945", bpy = 0.0955, lo = "+0.0505", hi = "+0.1385", or = "2.573",
             p = "2.54e-05", pfun = function(x) sci(x, 3)),
  M2  = list(b = "+0.0848", bpy = 0.0858, lo = "+0.0415", hi = "+0.1281", or = "2.335",
             p = "0.000124", pfun = function(x) sig(x, 3)),
  eff = list(b = "+0.2341", bpy = 0.2317, lo = "+0.1610", hi = "+0.3072",
             p = "3.48e-10", pfun = function(x) sci(x, 3))))

## The prose after Table S5.2: cell-year attenuation and the full panel
L <- "S5 prose, cell-year attenuation"
y1 <- pick(s51, "cadjust", "^M1", "year_c"); y2 <- pick(s51, "cadjust", "^M2", "year_c")
add("S5.1 year attenuation once effort enters (per cent, '~10')", L, F_COEF,
    (y1 - y2) / y1 * 100, pct(y1, y2), "10")

L <- "S5 prose, full national panel"
add("full panel cells", L, F_DIMS, length(unique(full$cell_id)),
    big(length(unique(full$cell_id))), "3,018")
add("full panel cell-years", L, F_DIMS, nrow(full), big(nrow(full)), "63,378",
    63378, PY_SAME)
add("full panel mean occupancy", L, F_DIMS, mean(full$occupied),
    fx(mean(full$occupied), 3), "0.060")
f1 <- pick(fp, "cadjust", "^M1", "year_c"); f2 <- pick(fp, "cadjust", "^M2", "year_c")
add("full panel year attenuation (per cent, '~18')", L, F_FULL,
    (f1 - f2) / f1 * 100, pct(f1, f2), "18")
FP <- list(
  list("M1", "year_c",     "M1 year coefficient",        c("+0.0716", "+0.0488", "+0.0944")),
  list("M2", "year_c",     "M2 year coefficient",        c("+0.0584", "+0.0341", "+0.0827")),
  list("M2", "log_effort", "M2 log-effort coefficient",  c("+0.5935", "+0.4359", "+0.7511")))
for (k in FP) {
  for (j in 1:3) {
    col <- c("coef", "lo", "hi")[j]
    v   <- pick(fp, "cadjust", paste0("^", k[[1]]), k[[2]], col)
    add(paste0(k[[3]], c("", ", lower 95 per cent bound", ", upper 95 per cent bound")[j]),
        L, F_FULL, v, sgn(v, 4), k[[4]][j])
  }
}

## Table S5.3 and the annual scale
L <- "Supplementary Table S5.3"
add("years in the annual index (n)", L, F_DIMS, nrow(ann), as.character(nrow(ann)), "21")
a1b <- pick(s53, "ols", "^M1", "year"); a2b <- pick(s53, "ols", "^M2", "year")
add("M1 year coefficient", L, F_COEF, a1b, sgn(a1b, 4), "+0.0853", 0.0862, PY_PANEL)
add("M1 year coefficient, lower 95 per cent bound", L, F_COEF,
    pick(s53, "ols", "^M1", "year", "lo"), sgn(pick(s53, "ols", "^M1", "year", "lo"), 4), "+0.0515")
add("M1 year coefficient, upper 95 per cent bound", L, F_COEF,
    pick(s53, "ols", "^M1", "year", "hi"), sgn(pick(s53, "ols", "^M1", "year", "hi"), 4), "+0.1192")
add("M1 year p-value", L, F_COEF, pick(s53, "ols", "^M1", "year", "p"),
    sci(pick(s53, "ols", "^M1", "year", "p"), 2), "4.3e-05")
add("M2 year coefficient", L, F_COEF, a2b, sgn(a2b, 4), "+0.0347", 0.0356, PY_PANEL)
add("M2 year coefficient, lower 95 per cent bound", L, F_COEF,
    pick(s53, "ols", "^M2", "year", "lo"), sgn(pick(s53, "ols", "^M2", "year", "lo"), 4),
    paste0(MINUS, "0.0194"))
add("M2 year coefficient, upper 95 per cent bound", L, F_COEF,
    pick(s53, "ols", "^M2", "year", "hi"), sgn(pick(s53, "ols", "^M2", "year", "hi"), 4), "+0.0888")
add("M2 year p-value", L, F_COEF, pick(s53, "ols", "^M2", "year", "p"),
    sig(pick(s53, "ols", "^M2", "year", "p"), 2), "0.19")
add("M2 log-effort coefficient", L, F_COEF, pick(s53, "ols", "^M2", "log_effort"),
    sgn(pick(s53, "ols", "^M2", "log_effort"), 3), "+1.026")
add("M2 log-effort p-value", L, F_COEF, pick(s53, "ols", "^M2", "log_effort", "p"),
    sig(pick(s53, "ols", "^M2", "log_effort", "p"), 2), "0.028")
add("annual year slope reduction once effort enters (per cent)", L, F_COEF,
    (a1b - a2b) / a1b * 100, pct(a1b, a2b), "59")

## Collinearity
L <- "S5 collinearity"
add("cell-year Pearson r(year, log effort)", L, F_DIMS, pr_cy, fx(pr_cy, 3), "0.181",
    0.181, PY_SAME)
add("cell-year Spearman r(year, log effort)", L, F_DIMS, sp_cy, fx(sp_cy, 3), "0.183")
add("cell-year shared r squared", L, F_DIMS, pr_cy^2, fx(pr_cy^2, 3), "0.033")
add("cell-year VIF", L, F_DIMS, vif, fx(vif, 2), "1.03", 1.03, PY_SAME)
add("annual Pearson r(year, mean log effort)", L, F_DIMS, pr_an, fx(pr_an, 3), "0.826")
add("annual VIF", L, F_DIMS, 1 / (1 - pr_an^2), fx(1 / (1 - pr_an^2), 1), "3.2")
add("annual index Pearson r(occupancy, log effort)", L, F_DIMS, pr_oe, fx(pr_oe, 2), "0.80")
add("annual index Spearman r(occupancy, log effort)", L, F_DIMS, sp_oe, fx(sp_oe, 2), "0.69")

L <- "S5 conclusion"
add("annual Pearson r between the regressors, 2 dp", L, F_DIMS, pr_an, fx(pr_an, 2), "0.83")
add("Table S5.3 M2 year interval, lower, 3 dp", L, F_COEF,
    pick(s53, "ols", "^M2", "year", "lo"), sgn(pick(s53, "ols", "^M2", "year", "lo"), 3),
    paste0(MINUS, "0.019"))
add("Table S5.3 M2 year interval, upper, 3 dp", L, F_COEF,
    pick(s53, "ols", "^M2", "year", "hi"), sgn(pick(s53, "ols", "^M2", "year", "hi"), 3), "+0.089")

## Cross-scale coupling
L <- "S5 corrected cross-scale coupling"
add("within-unit Pearson(occupied cells, log effort)", L, F_DIMS, wc_p, fx(wc_p, 3), "0.458")
add("within-unit Spearman", L, F_DIMS, wc_s, fx(wc_s, 3), "0.445")
add("division x window points (n)", L, F_DIMS, nrow(uw), as.character(nrow(uw)), "21")
add("permutation units", L, F_DIMS, nrow(mat_o), as.character(nrow(mat_o)), "7")
add("permutations", L, F_DIMS, NPERM, big(NPERM), "5,000")
add("permutation observed pooled Pearson", L, F_DIMS, obs, fx(obs, 3), "0.768")
add("permutation cluster p", L, F_DIMS, p_perm, fx(p_perm, 3), "0.027")

cmp <- do.call(rbind, pr)
cmp$verdict    <- ifelse(cmp$r_printed == cmp$printed, "PRINTED", "MISMATCH")
cmp$difference <- ifelse(is.na(cmp$python_value), NA_real_, cmp$r_value - cmp$python_value)
cmp <- cmp[, c("quantity", "manuscript", "output_file", "r_value", "r_printed",
               "printed", "verdict", "python_value", "difference", "python_note")]
utils::write.csv(cmp, file.path(OUT, "CMP_S5_national.csv"), row.names = FALSE)

say("")
line()
say("=== EVERY NUMBER SECTION S5 PRINTS FROM THIS SCRIPT ===")
bad <- cmp[cmp$verdict != "PRINTED", ]
say(sprintf("  %d numbers; %d printed as R gives them; %d MISMATCH",
            nrow(cmp), sum(cmp$verdict == "PRINTED"), nrow(bad)))
if (nrow(bad)) {
  say("  MISMATCH -- the Supplementary and this script disagree:")
  for (i in seq_len(nrow(bad)))
    say(sprintf("    %-34s %-55s R gives %-12s printed %s", bad$manuscript[i],
                bad$quantity[i], bad$r_printed[i], bad$printed[i]))
}
line()
say("")
say("Wrote outputs/S5_national_coefficients.csv, S5_national_panel_dimensions.csv,")
say("      S5_national_full_panel.csv, CMP_S5_national.csv")
