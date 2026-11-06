#!/usr/bin/env python3
"""Figure 2 (revision R1) — New South Wales restriction.

Replaces the national two-panel figures/identifiability.png with a New South
Wales-only version, so that the retained main-text figure matches the scope of
the revised Section 3 and of Lunney et al.'s (2026) 1987-2006 New South Wales
comparison (Reviewer 2, Major Comment 2).

Frame: the Atlas of Living Australia cells falling in New South Wales that were
detected in >=2 distinct years over 2004-2024 (242 cells, 5,082 cell-years),
built by analysis/ms_08_identifiability.py and cached in
analysis/identifiability_panel.csv. Focal-author survey deposits are excluded
upstream. Cluster-robust standard errors are clustered on the 28 New South
Wales catchments of analysis/ms_cell_state_catchment.csv (the national figure
clustered on 8 drainage divisions; only 3 fall in New South Wales, so the
catchment is the defensible cluster unit here).

Outputs (300 dpi, nothing overwritten):
  figures/identifiability_R1.png
  figures/identifiability_R1.pdf
  figures/identifiability_R1_grey.png   (greyscale legibility proof)
British spelling. All numbers printed copy-pasteable.
"""
import os
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
ANA = os.path.join(BASE, "analysis")
FIG = os.path.join(BASE, "figures")

panel = pd.read_csv(os.path.join(ANA, "identifiability_panel.csv"))
cc = pd.read_csv(os.path.join(ANA, "ms_cell_state_catchment.csv"))
nsw = panel[panel["state"] == "NSW"].copy()
nsw = nsw.merge(cc[["cell_id", "catchment"]].drop_duplicates("cell_id"),
                on="cell_id", how="left")
nsw = nsw.dropna(subset=["catchment"]).copy()

N_CELLS = nsw["cell_id"].nunique()
N_CY = len(nsw)
N_CATCH = nsw["catchment"].nunique()
YR0, YR1 = int(nsw["year"].min()), int(nsw["year"].max())
print(f"[NSW frame] cells {N_CELLS}, cell-years {N_CY}, catchments {N_CATCH}, "
      f"years {YR0}-{YR1}, mean occupancy {nsw['occupied'].mean():.4f}")


def fitg(df, formula):
    return smf.glm(formula, data=df, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": df["catchment"]})


def dec(res, name):
    """Coefficient and 95% CI rescaled to logit per decade."""
    b = res.params[name]
    lo, hi = res.conf_int().loc[name]
    return b * 10, lo * 10, hi * 10, res.pvalues[name]


m1 = fitg(nsw, "occupied ~ year_c")
m2 = fitg(nsw, "occupied ~ year_c + log_effort")
cy1 = dec(m1, "year_c")
cy2 = dec(m2, "year_c")
cye = dec(m2, "log_effort")
print(f"cell-year, year only        {cy1[0]:+.3f} [{cy1[1]:+.3f}, {cy1[2]:+.3f}] p {cy1[3]:.3g}")
print(f"cell-year, + effort         {cy2[0]:+.3f} [{cy2[1]:+.3f}, {cy2[2]:+.3f}] p {cy2[3]:.3g}")
print(f"cell-year, effort coef/dec  {cye[0]:+.3f} [{cye[1]:+.3f}, {cye[2]:+.3f}] p {cye[3]:.3g}")

ann = (nsw.groupby("year")
          .agg(occ=("occupied", "mean"), le=("log_effort", "mean"))
          .reset_index())
ann["logit"] = np.log(ann["occ"] / (1 - ann["occ"]))
ann["year_c"] = ann["year"] - ann["year"].mean()
am1 = sm.OLS(ann["logit"], sm.add_constant(ann[["year_c"]])).fit()
am2 = sm.OLS(ann["logit"], sm.add_constant(ann[["year_c", "le"]])).fit()
ay1 = (am1.params["year_c"] * 10, *[x * 10 for x in am1.conf_int().loc["year_c"]],
       am1.pvalues["year_c"])
ay2 = (am2.params["year_c"] * 10, *[x * 10 for x in am2.conf_int().loc["year_c"]],
       am2.pvalues["year_c"])
shrink = (ay1[0] - ay2[0]) / ay1[0] * 100
print(f"annual, year only           {ay1[0]:+.3f} [{ay1[1]:+.3f}, {ay1[2]:+.3f}] p {ay1[3]:.3g}")
print(f"annual, + effort            {ay2[0]:+.3f} [{ay2[1]:+.3f}, {ay2[2]:+.3f}] p {ay2[3]:.3g}")
print(f"annual attenuation          {shrink:.1f} per cent")

yv = ann["year"].to_numpy(float)
lev = ann["le"].to_numpy(float)
ocv = ann["occ"].to_numpy(float)
r_ye = stats.pearsonr(yv, lev)[0]
r_oe = stats.pearsonr(ocv, lev)[0]
vif = 1.0 / (1.0 - r_ye ** 2)
print(f"annual r(year, log-effort) {r_ye:.3f} (VIF {vif:.2f}); "
      f"r(occupancy index, log-effort) {r_oe:.3f}")

# ---------------------------------------------------------------- figure ----
NAVY = "#1f3f66"
RUST = "#a03623"
GREY = "#6f6f6f"
ORANGE = "#c46a10"


def build(greyscale=False):
    if greyscale:
        c_plain, c_eff, c_occ, c_le = "#5a5a5a", "#101010", "#101010", "#5a5a5a"
    else:
        c_plain, c_eff, c_occ, c_le = GREY, RUST, NAVY, ORANGE

    fig, (axL, axR) = plt.subplots(1, 2, figsize=(11.0, 4.4))

    rows = [
        ("Cell-year scale\nyear only", cy1, c_plain, "o", "none"),
        ("Cell-year scale\nyear and recording effort", cy2, c_eff, "s", "full"),
        ("Annual-index scale\nyear only", ay1, c_plain, "o", "none"),
        ("Annual-index scale\nyear and recording effort", ay2, c_eff, "s", "full"),
    ]
    for i, (lab, v, col, mk, fill) in enumerate(rows):
        b, lo, hi = v[0], v[1], v[2]
        axL.errorbar(b, i, xerr=[[b - lo], [hi - b]], fmt=mk, color=col,
                     markerfacecolor=(col if fill == "full" else "white"),
                     markeredgecolor=col, capsize=4, ms=7.5, lw=2.0, zorder=3)
    axL.axvline(0, color="k", lw=0.9, ls="--", zorder=1)
    axL.set_yticks(range(len(rows)))
    axL.set_yticklabels([r[0] for r in rows], fontsize=8.5)
    axL.invert_yaxis()
    axL.set_ylim(len(rows) - 0.35, -0.65)
    axL.set_xlabel("Estimated effect of year on occupancy\n"
                   "(logit per decade, with 95% confidence interval)", fontsize=9.5)
    axL.set_title("(a) Year effect, without and with recording effort\n"
                  f"(New South Wales; {N_CELLS} cells, {N_CY:,} cell-years, "
                  f"{YR0}–{YR1})", fontsize=10.5)
    axL.tick_params(labelsize=8.5)
    axL.annotate("interval includes zero\nonce effort is included",
                 xy=(ay2[0], 3.0), xytext=(ay2[0] + 0.32, 3.42),
                 fontsize=8, color=c_eff, ha="left", va="center",
                 arrowprops=dict(arrowstyle="->", color=c_eff, lw=1.1))
    axL.set_xlim(-0.42, 1.95)
    axL.grid(axis="x", color="0.88", lw=0.6, zorder=0)
    axL.set_axisbelow(True)

    ax2 = axR.twinx()
    l1, = axR.plot(ann["year"], ann["occ"], marker="o", ls="-", lw=2.0, ms=5.5,
                   color=c_occ, markerfacecolor=c_occ, zorder=3)
    l2, = ax2.plot(ann["year"], ann["le"], marker="s", ls="--", lw=1.8, ms=5.0,
                   color=c_le, markerfacecolor="white", markeredgecolor=c_le,
                   zorder=3)
    axR.set_ylabel("Annual occupancy index\n(proportion of frame cells recorded)",
                   color=c_occ, fontsize=9.5)
    ax2.set_ylabel("Annual mean log recording effort", color=c_le, fontsize=9.5)
    axR.tick_params(axis="y", labelcolor=c_occ, labelsize=8.5)
    ax2.tick_params(axis="y", labelcolor=c_le, labelsize=8.5)
    axR.tick_params(axis="x", labelsize=8.5)
    axR.set_xlabel("Year", fontsize=9.5)
    axR.set_title("(b) Apparent occupancy tracks recording effort\n"
                  f"(New South Wales; r = {r_oe:.2f} between the two annual series)",
                  fontsize=10.5)
    axR.set_xticks(range(2004, 2025, 4))
    axR.set_xlim(2003.4, 2024.6)
    axR.grid(axis="y", color="0.90", lw=0.6, zorder=0)
    axR.set_axisbelow(True)
    axR.legend([l1, l2],
               ["Annual occupancy index (left axis)",
                "Annual mean log recording effort (right axis)"],
               loc="upper left", fontsize=8, framealpha=1.0,
               handlelength=2.6, borderpad=0.45)

    fig.tight_layout()
    return fig


fig = build(greyscale=False)
png = os.path.join(FIG, "identifiability_R1.png")
pdf = os.path.join(FIG, "identifiability_R1.pdf")
fig.savefig(png, dpi=300)
fig.savefig(pdf, dpi=300)
plt.close(fig)

figg = build(greyscale=True)
grey = os.path.join(FIG, "identifiability_R1_grey.png")
figg.savefig(grey, dpi=150)
plt.close(figg)
print("saved", png)
print("saved", pdf)
print("saved", grey)
