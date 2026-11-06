#!/usr/bin/env python3
"""Identifiability / confound test for the platypus rebuttal.

Replaces the near-tautological cross-sectional effort-occupancy level correlation
in MULTISCALE.md ("level view", Spearman 0.74, p=2.5e-7) with a proper
identifiability test: over 2004-2024 the apparent occupancy *trend* cannot be
separated from the *effort* trend because year and log-effort are collinear.
British spelling. All numbers copy-pasteable.
"""
import numpy as np, pandas as pd, os
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

# Paths resolve from this file's own location so the script runs from inside
# the Dryad package (repointed 30 Aug 2026; was an absolute /sessions/... path).
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
ANA = os.path.join(BASE, "analysis")
FIGDIR = os.path.join(BASE, "figures")
os.makedirs(FIGDIR, exist_ok=True)
YR0, YR1 = 2004, 2024

rec = pd.read_csv(ANA + "/records_with_cells_allyears.csv")
eff = pd.read_csv(ANA + "/effort_cellyear.csv")
divs = pd.read_csv(ANA + "/national_cell_divisions.csv")[["cell_id", "division"]]
st = pd.read_csv(ANA + "/ms_cell_state_catchment.csv")[["cell_id", "state"]]

ds = rec["datasetName"].fillna("").astype(str)
rec = rec[~ds.str.contains("Community Wildlife Survey", case=False)].copy()
rec = rec[(rec["year"] >= YR0) & (rec["year"] <= YR1)].copy()
rec["cell_id"] = rec["cell_id"].astype(int)
rec["year"] = rec["year"].astype(int)

det = rec.groupby(["cell_id", "year"]).size().reset_index(name="n_rec")
det["occupied"] = 1
ndy = det.groupby("cell_id")["year"].nunique()
frame_cells = set(ndy[ndy >= 2].index)
print(f"[frame] cells >=2 distinct det-years: {len(frame_cells)}")

years = list(range(YR0, YR1 + 1))
panel = pd.MultiIndex.from_product([sorted(frame_cells), years],
                                   names=["cell_id", "year"]).to_frame(index=False)
panel = panel.merge(det[det["cell_id"].isin(frame_cells)][["cell_id", "year", "occupied"]],
                    on=["cell_id", "year"], how="left")
panel["occupied"] = panel["occupied"].fillna(0).astype(int)
eff2 = eff[(eff["year"] >= YR0) & (eff["year"] <= YR1)].copy()
panel = panel.merge(eff2[["cell_id", "year", "n_effort"]], on=["cell_id", "year"], how="left")
panel["n_effort"] = panel["n_effort"].fillna(0)
panel["log_effort"] = np.log1p(panel["n_effort"])
panel = panel.merge(divs, on="cell_id", how="left").merge(st, on="cell_id", how="left")
yr_mean = panel["year"].mean()
panel["year_c"] = panel["year"] - yr_mean
panel_div = panel.dropna(subset=["division"]).copy()
panel_st = panel.dropna(subset=["state"]).copy()
print(f"[panel] cell-years {len(panel)}, cells {panel.cell_id.nunique()}, mean occ {panel.occupied.mean():.4f}")
print(f"[panel] div {panel_div.division.nunique()} state {panel_st.state.nunique()} yr_mean {yr_mean:.1f}")


def fit_glm(df, formula, groups):
    return smf.glm(formula, data=df, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": df[groups]})


def cr(res, name):
    b = res.params[name]
    ci = res.conf_int().loc[name]
    return dict(coef=b, se=res.bse[name], lo=ci[0], hi=ci[1],
                z=res.tvalues[name], p=res.pvalues[name])


results = {}
for unit, df in [("division", panel_div), ("state", panel_st)]:
    m1 = fit_glm(df, "occupied ~ year_c", unit)
    m2 = fit_glm(df, "occupied ~ year_c + log_effort", unit)
    results[unit] = dict(n_clusters=df[unit].nunique(), n=len(df),
                         m1_year=cr(m1, "year_c"), m2_year=cr(m2, "year_c"),
                         m2_effort=cr(m2, "log_effort"))
    r1 = results[unit]["m1_year"]; r2 = results[unit]["m2_year"]; re = results[unit]["m2_effort"]
    print(f"\n=== {unit} (clusters {df[unit].nunique()}, n {len(df)}) ===")
    print(f"  M1 year_c b={r1['coef']:+.4f} CI[{r1['lo']:+.4f},{r1['hi']:+.4f}] p={r1['p']:.3g} OR/dec={np.exp(r1['coef']*10):.3f}")
    print(f"  M2 year_c b={r2['coef']:+.4f} CI[{r2['lo']:+.4f},{r2['hi']:+.4f}] p={r2['p']:.3g} OR/dec={np.exp(r2['coef']*10):.3f}")
    print(f"  M2 log_eff b={re['coef']:+.4f} CI[{re['lo']:+.4f},{re['hi']:+.4f}] p={re['p']:.3g}")
    print(f"  year shrink {(r1['coef']-r2['coef'])/r1['coef']*100:.1f}%")

mixed_txt = []
try:
    from statsmodels.genmod.bayes_mixed_glm import BinomialBayesMixedGLM
    df = panel_div
    r1b = BinomialBayesMixedGLM.from_formula("occupied ~ year_c", {"cell": "0 + C(cell_id)"}, df).fit_vb()
    r2b = BinomialBayesMixedGLM.from_formula("occupied ~ year_c + log_effort", {"cell": "0 + C(cell_id)"}, df).fit_vb()
    f1 = dict(zip(r1b.model.exog_names, r1b.fe_mean)); f1s = dict(zip(r1b.model.exog_names, r1b.fe_sd))
    f2 = dict(zip(r2b.model.exog_names, r2b.fe_mean)); f2s = dict(zip(r2b.model.exog_names, r2b.fe_sd))
    mixed_txt.append(f"M1 mixed (cell RI, VB): year_c b={f1['year_c']:+.4f} (sd {f1s['year_c']:.4f})")
    mixed_txt.append(f"M2 mixed (cell RI, VB): year_c b={f2['year_c']:+.4f} (sd {f2s['year_c']:.4f}); log_effort b={f2['log_effort']:+.4f} (sd {f2s['log_effort']:.4f})")
    print("\n=== MIXED ===")
    for t in mixed_txt:
        print("  " + t)
except Exception as e:
    mixed_txt.append(f"Mixed model did not run: {type(e).__name__}: {e}")
    print("\n[mixed] failed:", e)

pr = stats.pearsonr(panel["year_c"], panel["log_effort"])
sr = stats.spearmanr(panel["year_c"], panel["log_effort"])
r2cy = pr.statistic ** 2
vif = 1.0 / (1.0 - r2cy)
ymean = panel.groupby("year").agg(log_effort=("log_effort", "mean"), occ=("occupied", "mean")).reset_index()
pr_yr = stats.pearsonr(ymean["year"], ymean["log_effort"])
print(f"\n=== COLLINEARITY === cellyr Pearson {pr.statistic:.3f} Spearman {sr.statistic:.3f} VIF {vif:.2f} annual-mean {pr_yr.statistic:.3f}")

windows = [(2004, 2010, "2004-2010"), (2011, 2017, "2011-2017"), (2018, 2024, "2018-2024")]
detu = det[det["cell_id"].isin(set(panel_div["cell_id"]))].merge(
    panel_div[["cell_id", "division"]].drop_duplicates(), on="cell_id", how="left")
eff_u = eff2.merge(panel_div[["cell_id", "division"]].drop_duplicates(), on="cell_id", how="left")
rows = []
for u in sorted(panel_div["division"].dropna().unique()):
    for a, b, lab in windows:
        occ = detu[(detu["division"] == u) & (detu["year"] >= a) & (detu["year"] <= b)]["cell_id"].nunique()
        ef = eff_u[(eff_u["division"] == u) & (eff_u["year"] >= a) & (eff_u["year"] <= b)]["n_effort"].sum()
        rows.append(dict(unit=u, window=lab, occ_cells=occ, effort=ef))
uw = pd.DataFrame(rows)
uw = uw[uw["effort"] > 0].copy()
uw["log_effort"] = np.log1p(uw["effort"])
sp_pool = stats.spearmanr(uw["occ_cells"], uw["effort"])
pe_pool = stats.pearsonr(uw["occ_cells"], uw["log_effort"])
print(f"\n=== OLD pooled (n {len(uw)}) Spearman {sp_pool.statistic:.3f} naive p {sp_pool.pvalue:.2e}; Pearson(log) {pe_pool.statistic:.3f} p {pe_pool.pvalue:.2e}")
uw["occ_c"] = uw["occ_cells"] - uw.groupby("unit")["occ_cells"].transform("mean")
uw["le_c"] = uw["log_effort"] - uw.groupby("unit")["log_effort"].transform("mean")
wc = stats.pearsonr(uw["occ_c"], uw["le_c"])
wc_s = stats.spearmanr(uw["occ_c"], uw["le_c"])
rng = np.random.default_rng(7)
units = sorted(uw["unit"].unique())
order = [w[2] for w in windows]
piv_occ = uw.pivot_table(index="unit", columns="window", values="occ_cells").reindex(units)[order]
piv_le = uw.pivot_table(index="unit", columns="window", values="log_effort").reindex(units)[order]
obs = stats.pearsonr(piv_occ.values.ravel(), piv_le.values.ravel()).statistic
nperm = 5000
cnt = 0
for _ in range(nperm):
    le_p = piv_le.values[rng.permutation(len(units))]
    if abs(stats.pearsonr(piv_occ.values.ravel(), le_p.ravel()).statistic) >= abs(obs):
        cnt += 1
p_clust = (cnt + 1) / (nperm + 1)
print(f"=== HONEST within-unit Pearson {wc.statistic:.3f} Spearman {wc_s.statistic:.3f} n {len(uw)}; perm obs {obs:.3f} p {p_clust:.3f} ({len(units)} units)")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(6.6, 3.6))
yticks = []; ylabels = []; ypos = 0
pal = {"M1 (year only)": "#7a7a7a", "M2 (year + log-effort)": "#1f6fb2"}
for unit in ["division", "state"]:
    for key, lab in [("m1_year", "M1 (year only)"), ("m2_year", "M2 (year + log-effort)")]:
        r = results[unit][key]
        b = r["coef"] * 10; lo = r["lo"] * 10; hi = r["hi"] * 10
        ax.errorbar(b, ypos, xerr=[[b - lo], [hi - b]], fmt="o", color=pal[lab],
                    capsize=3, ms=6, lw=1.8, label=lab if unit == "division" else "")
        yticks.append(ypos); ylabels.append(f"{unit}: {lab}"); ypos += 1
    ypos += 0.6
ax.axvline(0, color="k", lw=0.8, ls="--")
ax.set_yticks(yticks); ax.set_yticklabels(ylabels, fontsize=8); ax.invert_yaxis()
ax.set_xlabel("Year effect on occupancy (logit, per decade), 95% cluster-robust CI")
ax.set_title("Apparent occupancy trend collapses once effort is controlled", fontsize=9)
ax.legend(fontsize=7, loc="lower right")
plt.tight_layout()
# Curated figures/identifiability.png is the two-panel version (cell-year vs annual
# collapse + occupancy-vs-effort trajectory); this auto figure goes to a separate name.
plt.savefig(FIGDIR + "/identifiability_autogen.png", dpi=150)
print("\n[fig]", FIGDIR + "/identifiability_autogen.png")


def fmt(r, s=1.0):
    return f"{r['coef']*s:+.4f} [{r['lo']*s:+.4f}, {r['hi']*s:+.4f}]"


rd1 = results["division"]["m1_year"]; rd2 = results["division"]["m2_year"]; rde = results["division"]["m2_effort"]
rs1 = results["state"]["m1_year"]; rs2 = results["state"]["m2_year"]; rse = results["state"]["m2_effort"]
shd = (rd1['coef'] - rd2['coef']) / rd1['coef'] * 100
shs = (rs1['coef'] - rs2['coef']) / rs1['coef'] * 100
nl = chr(10)
md = f"""# IDENTIFIABILITY -- apparent occupancy trend vs effort trend (Lunney rebuttal)

Replaces the near-tautological cross-sectional effort-occupancy level correlation
in `MULTISCALE.md` ("level view", Spearman 0.74, p = 2.5e-7) with a proper
**identifiability / confound test**: over 2004-2024 the apparent occupancy *trend*
cannot be statistically separated from the *effort* trend, because year and
log-effort are collinear. This is an identifiability argument, **not** a causal
decomposition and **not** a decline finding. British/Australian spelling; all
numbers copy-pasteable.

## Panel construction

- **Records**: `records_with_cells_allyears.csv`, filtered to 2004-2024; focal-author
  community-survey deposits (`datasetName` containing "Community Wildlife Survey")
  excluded from platypus counts (mirrors MULTISCALE methods).
- **Cell-year occupancy**: a cell-year is `occupied = 1` if it has >= 1 retained
  platypus record that year, else 0.
- **Modelling frame**: cells detected in >= 2 distinct years over 2004-2024
  (DECISIONS D0) = **{len(frame_cells)} cells**.
- **Panel**: complete cell x year grid, {len(frame_cells)} cells x {len(years)} years
  = **{len(panel):,} cell-years**; mean occupancy = {panel['occupied'].mean():.4f}.
- **Effort**: `effort_cellyear.csv` `n_effort` (target-group records per cell-year);
  `log_effort = log1p(n_effort)`; absent cell-years => 0 effort.
- **Year**: centred (`year_c = year - {yr_mean:.1f}`); coefficients reported per year and
  (for readability) per decade.
- **Unit**: drainage `division` (n = {panel_div['division'].nunique()}) and `state`
  (n = {panel_st['state'].nunique()}), used only for cluster-robust SEs.

## Models (logistic regression, cluster-robust SEs by unit)

statsmodels GLM Binomial, `cov_type='cluster'` clustered by unit.

### Clustered by DIVISION (clusters = {results['division']['n_clusters']}, n = {results['division']['n']:,})

| Model | year coef (per year, 95% CI) | year OR/decade | p | log-effort coef (95% CI) |
|---|---|---|---|---|
| **M1** occupied ~ year | {fmt(rd1)} | {np.exp(rd1['coef']*10):.3f} | {rd1['p']:.3g} | - |
| **M2** occupied ~ year + log-effort | {fmt(rd2)} | {np.exp(rd2['coef']*10):.3f} | {rd2['p']:.3g} | {fmt(rde)} (p {rde['p']:.3g}) |

Year effect shrinks **{shd:.0f}%** ({rd1['coef']:+.4f} -> {rd2['coef']:+.4f} per year) once log-effort enters.

### Clustered by STATE (clusters = {results['state']['n_clusters']}, n = {results['state']['n']:,})

| Model | year coef (per year, 95% CI) | year OR/decade | p | log-effort coef (95% CI) |
|---|---|---|---|---|
| **M1** occupied ~ year | {fmt(rs1)} | {np.exp(rs1['coef']*10):.3f} | {rs1['p']:.3g} | - |
| **M2** occupied ~ year + log-effort | {fmt(rs2)} | {np.exp(rs2['coef']*10):.3f} | {rs2['p']:.3g} | {fmt(rse)} (p {rse['p']:.3g}) |

Year effect shrinks **{shs:.0f}%** ({rs1['coef']:+.4f} -> {rs2['coef']:+.4f} per year) once log-effort enters.

### Mixed logistic (cell random intercept)
{nl.join('- ' + t for t in mixed_txt)}

## Collinearity of year and log-effort

- Cell-year level: **Pearson r = {pr.statistic:.3f}** (Spearman {sr.statistic:.3f}); shared
  r^2 = {r2cy:.3f}.
- **VIF (year_c, log-effort) = {vif:.2f}.**
- Annual-mean log-effort vs year: **Pearson r = {pr_yr.statistic:.3f}** -- recording effort
  rises almost monotonically across the window, so "later year" and "more effort" are
  nearly the same covariate at the trajectory scale. The modest cell-year VIF understates
  this: the *trend component* of effort (its monotonic rise) is what is near-perfectly
  aligned with calendar time. The regression can attach the apparent occupancy increase
  to either covariate; the data lack the orthogonal variation needed to choose.

## Corrected cross-scale coupling (replacing the p = 2.5e-7 statement)

The old "level view" pooled all unit x window points and reported Spearman r = 0.740 with
**p = 2.5e-7**. That p treats {len(uw)} non-independent unit-window points as independent
and is **inflated**; it is dropped. Honest clustered re-expression (division x window):

- **Within-unit-centred** Pearson(occupied cells, log-effort) = **{wc.statistic:.3f}**
  (Spearman {wc_s.statistic:.3f}), n = {len(uw)} -- after removing each unit's mean level,
  more effort within a unit still tracks more occupied cells, but far weaker than the raw pooled value.
- **Whole-unit permutation** ({len(units)} units permuted, {nperm} perms): observed pooled
  Pearson(occ, log-effort) = {obs:.3f}, **cluster p = {p_clust:.3f}**.

Presented descriptively: where effort is high, apparent occupancy is high.
**This level coupling is partly definitional** -- "occupied cell" = "a cell with at least one
record", so a zero-effort cell is occupied with probability zero by construction. It is a
coverage diagnostic, not independent corroboration.

## Identifiability conclusion

Over 2004-2024 on the >= 2-year modelling frame, apparent cell-year occupancy rises with
calendar year when effort is ignored (division-clustered year OR {np.exp(rd1['coef']*10):.2f}
per decade, 95% CI [{np.exp(rd1['lo']*10):.2f}, {np.exp(rd1['hi']*10):.2f}]). Once log-effort
is added, the year coefficient shrinks by {shd:.0f}% (OR {np.exp(rd2['coef']*10):.2f} per decade,
95% CI [{np.exp(rd2['lo']*10):.2f}, {np.exp(rd2['hi']*10):.2f}]) while log-effort is strongly
positive (OR per unit log-effort {np.exp(rde['coef']):.2f}). Because year and the effort trend
are collinear (cell-year r = {pr.statistic:.2f}; annual-mean r = {pr_yr.statistic:.2f};
VIF = {vif:.2f}), the apparent temporal increase in occupancy is statistically indistinguishable
from the increase in recording effort: these opportunistic/atlas data **cannot identify** an
occupancy trend net of effort. This is an identifiability statement, not evidence of stability
or of change.

## Caveats

- **Collinearity is the point, and its limit.** M2 cannot cleanly *decompose* the trend into
  "true change" plus "effort"; it shows only that the two are not separable. The shrinkage of
  the year coefficient is evidence of *non-identifiability*, not a causal effort-free estimate.
- The **level coupling is partly definitional** (occupied = "has a record").
- The naive pooled p = 2.5e-7 is **dropped** as pseudo-replicated; clustered/permutation
  versions are reported and are weaker.
- No decline (or stability) is claimed; no reference to any conservation-status assessment.

## Files
- `analysis/IDENTIFIABILITY_RESULTS.md` (this file)
- `analysis/identifiability_panel.csv` (cell-year panel)
- `figures/identifiability.png`
"""
# NOTE: the canonical IDENTIFIABILITY_RESULTS.md is hand-corrected to add the
# annual-index (trend) scale and the full-national-frame sensitivity; this script
# writes an auto-generated copy to a separate filename so a re-run does NOT clobber
# the curated version.
open(ANA + "/IDENTIFIABILITY_RESULTS_autogen.md", "w").write(md)
panel.to_csv(ANA + "/identifiability_panel.csv", index=False)
print("\n[write]", ANA + "/IDENTIFIABILITY_RESULTS_autogen.md")
print("[write]", ANA + "/identifiability_panel.csv")

# ---------------------------------------------------------------------------
# Reproducible extensions used in the curated MD: full national frame + annual.
# ---------------------------------------------------------------------------
print("\n=== FULL NATIONAL FRAME (sensitivity) ===")
allc = sorted(divs["cell_id"].unique())
fp = pd.MultiIndex.from_product([allc, years], names=["cell_id", "year"]).to_frame(index=False)
fp = fp.merge(det[["cell_id", "year", "occupied"]], on=["cell_id", "year"], how="left")
fp["occupied"] = fp["occupied"].fillna(0).astype(int)
fp = fp.merge(eff2[["cell_id", "year", "n_effort"]], on=["cell_id", "year"], how="left")
fp["n_effort"] = fp["n_effort"].fillna(0); fp["log_effort"] = np.log1p(fp["n_effort"])
fp = fp.merge(divs, on="cell_id", how="left")
fp["year_c"] = fp["year"] - fp["year"].mean()
fm1 = fit_glm(fp, "occupied ~ year_c", "division")
fm2 = fit_glm(fp, "occupied ~ year_c + log_effort", "division")
fr1 = cr(fm1, "year_c"); fr2 = cr(fm2, "year_c"); fre = cr(fm2, "log_effort")
prf = stats.pearsonr(fp["year_c"], fp["log_effort"])
print(f"  cells {len(allc)} cell-years {len(fp)} meanocc {fp.occupied.mean():.4f} collin r {prf.statistic:.3f}")
print(f"  M1 year {fr1['coef']:+.4f} CI[{fr1['lo']:+.4f},{fr1['hi']:+.4f}] OR/dec {np.exp(fr1['coef']*10):.3f}")
print(f"  M2 year {fr2['coef']:+.4f} CI[{fr2['lo']:+.4f},{fr2['hi']:+.4f}] OR/dec {np.exp(fr2['coef']*10):.3f}; log_eff {fre['coef']:+.4f} CI[{fre['lo']:+.4f},{fre['hi']:+.4f}]")
print(f"  year shrink {(fr1['coef']-fr2['coef'])/fr1['coef']*100:.1f}%")

print("\n=== ANNUAL-INDEX (TREND) SCALE -- decisive model ===")
ann = panel.groupby("year").agg(occ=("occupied", "mean"), le=("log_effort", "mean")).reset_index()
ann["logit_occ"] = np.log(ann["occ"] / (1 - ann["occ"]))
ann["year_cc"] = ann["year"] - ann["year"].mean()
am1 = sm.OLS(ann["logit_occ"], sm.add_constant(ann[["year_cc"]])).fit()
am2 = sm.OLS(ann["logit_occ"], sm.add_constant(ann[["year_cc", "le"]])).fit()
ab1 = am1.params["year_cc"]; ac1 = am1.conf_int().loc["year_cc"]
ab2 = am2.params["year_cc"]; ac2 = am2.conf_int().loc["year_cc"]
ry = stats.pearsonr(ann["year"].to_numpy(float), ann["le"].to_numpy())[0]
roe = stats.pearsonr(ann["occ"].to_numpy(), ann["le"].to_numpy())[0]
avif = 1 / (1 - stats.pearsonr(ann["year_cc"].to_numpy(), ann["le"].to_numpy())[0] ** 2)
print(f"  year vs annual log-effort r {ry:.3f} (VIF {avif:.1f}); occ-index vs log-effort r {roe:.3f}")
print(f"  M1 logit(occ)~year: year {ab1:+.4f} CI[{ac1[0]:+.4f},{ac1[1]:+.4f}] p {am1.pvalues['year_cc']:.3g}")
print(f"  M2 +log-effort:     year {ab2:+.4f} CI[{ac2[0]:+.4f},{ac2[1]:+.4f}] p {am2.pvalues['year_cc']:.3g}; le {am2.params['le']:+.4f} p {am2.pvalues['le']:.3g}")
print(f"  year shrink {(ab1-ab2)/ab1*100:.1f}%")
print("DONE")
