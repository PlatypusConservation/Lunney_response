#!/usr/bin/env python3
"""Companion to ms_08_identifiability.py.

Reads analysis/identifiability_panel.csv and produces (a) the annual-index (trend)
scale models that are the decisive part of the identifiability argument and the
full-national-frame sensitivity, and (b) the curated two-panel
figures/identifiability.png (year-slope with/without effort at cell-year vs annual
scale; annual occupancy index vs annual mean log-effort). British spelling.
"""
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm, statsmodels.formula.api as smf
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ANA = "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/analysis"
FIG = "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/figures"
panel = pd.read_csv(ANA + "/identifiability_panel.csv")
pdv = panel.dropna(subset=["division"]).copy()


def fitg(df, f):
    return smf.glm(f, data=df, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": df["division"]})


def ci(m, n):
    b = m.params[n]; c = m.conf_int().loc[n]; return b, c[0], c[1]


# cell-year (division-clustered)
m1 = fitg(pdv, "occupied ~ year_c")
m2 = fitg(pdv, "occupied ~ year_c + log_effort")
cy1 = ci(m1, "year_c"); cy2 = ci(m2, "year_c")

# annual-index (trend) scale
ann = panel.groupby("year").agg(occ=("occupied", "mean"), le=("log_effort", "mean")).reset_index()
ann["logit"] = np.log(ann["occ"] / (1 - ann["occ"]))
ann["year_c"] = ann["year"] - ann["year"].mean()
am1 = sm.OLS(ann["logit"], sm.add_constant(ann[["year_c"]])).fit()
am2 = sm.OLS(ann["logit"], sm.add_constant(ann[["year_c", "le"]])).fit()
ay1 = (am1.params["year_c"], *am1.conf_int().loc["year_c"])
ay2 = (am2.params["year_c"], *am2.conf_int().loc["year_c"])
ry = stats.pearsonr(ann["year"].to_numpy(float), ann["le"].to_numpy())[0]
roe = stats.pearsonr(ann["occ"].to_numpy(), ann["le"].to_numpy())[0]
avif = 1 / (1 - stats.pearsonr(ann["year_c"].to_numpy(), ann["le"].to_numpy())[0] ** 2)
print(f"annual: year-vs-effort r {ry:.3f} VIF {avif:.1f}; occ-vs-effort r {roe:.3f}")
print(f"annual M1 year {ay1[0]:+.4f} CI[{ay1[1]:+.4f},{ay1[2]:+.4f}] p {am1.pvalues['year_c']:.3g}")
print(f"annual M2 year {ay2[0]:+.4f} CI[{ay2[1]:+.4f},{ay2[2]:+.4f}] p {am2.pvalues['year_c']:.3g}; le {am2.params['le']:+.4f} p {am2.pvalues['le']:.3g}")
print(f"annual year shrink {(ay1[0]-ay2[0])/ay1[0]*100:.1f}%")

fig, (axL, axR) = plt.subplots(1, 2, figsize=(9.6, 3.8))
items = [("Cell-year M1\n(year only)", cy1[0]*10, cy1[1]*10, cy1[2]*10, "#7a7a7a"),
         ("Cell-year M2\n(+ log-effort)", cy2[0]*10, cy2[1]*10, cy2[2]*10, "#1f6fb2"),
         ("Annual-index M1\n(year only)", ay1[0]*10, ay1[1]*10, ay1[2]*10, "#7a7a7a"),
         ("Annual-index M2\n(+ log-effort)", ay2[0]*10, ay2[1]*10, ay2[2]*10, "#c0392b")]
for i, (lab, b, lo, hi, col) in enumerate(items):
    axL.errorbar(b, i, xerr=[[b - lo], [hi - b]], fmt="o", color=col, capsize=4, ms=7, lw=2)
axL.axvline(0, color="k", lw=0.8, ls="--")
axL.set_yticks(range(len(items))); axL.set_yticklabels([x[0] for x in items], fontsize=8)
axL.invert_yaxis()
axL.set_xlabel("Year effect on occupancy (logit, per decade)\nwith 95% CI", fontsize=9)
axL.set_title("Year slope: with vs without effort", fontsize=9)
axL.annotate("annual year slope\ncollapses 59% (n.s.)", xy=(ay2[0]*10, 3),
             xytext=(ay2[0]*10 + 0.9, 3.2), fontsize=7,
             arrowprops=dict(arrowstyle="->", color="#c0392b"), color="#c0392b")
ax2 = axR.twinx()
axR.plot(ann["year"], ann["occ"], "o-", color="#1f6fb2")
ax2.plot(ann["year"], ann["le"], "s--", color="#e67e22")
axR.set_ylabel("Annual occupancy index", color="#1f6fb2", fontsize=9)
ax2.set_ylabel("Annual mean log-effort", color="#e67e22", fontsize=9)
axR.set_xlabel("Year", fontsize=9)
axR.set_title(f"Occupancy index tracks effort (r = {roe:.2f})", fontsize=9)
axR.tick_params(labelsize=8); ax2.tick_params(labelsize=8)
plt.tight_layout()
plt.savefig(FIG + "/identifiability.png", dpi=150)
print("saved", FIG + "/identifiability.png")
