"""
Regenerate the trend-vs-effort figure with clean, non-overlapping, full labels.
Reads trend_vs_effort.csv (fold-change view) and trend_vs_effort_absolute.csv
(level view). Saves figures/trend_vs_effort.png/.pdf.
"""
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
try:
    from adjustText import adjust_text
    HAVE_ADJUST = True
except Exception:
    HAVE_ADJUST = False

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(os.path.dirname(HERE), "figures")
os.makedirs(FIG, exist_ok=True)

fold = pd.read_csv(os.path.join(HERE, "trend_vs_effort.csv"))
lev = pd.read_csv(os.path.join(HERE, "trend_vs_effort_absolute.csv"))

# marker by type
MARK = {"state": "o", "division": "s", "division(sparse)": "^"}
BLUE = "#2c6fbb"
RED = "#c0392b"

def shortlab(u):
    # keep full, but tidy long division names onto the label
    return u

fig, axes = plt.subplots(1, 2, figsize=(15, 6.6))

# ---------------- Panel (a): fold-change view (weak) ----------------
ax = axes[0]
texts = []
for _, r in fold.iterrows():
    m = MARK.get(r["type"], "o")
    x = r["eff_fold"]
    # connect occ_fold (blue) and rate_fold (red) for the same unit
    if pd.notna(r.get("occ_fold")) and pd.notna(r.get("rate_fold")):
        ax.plot([x, x], [r["occ_fold"], r["rate_fold"]], color="#bbbbbb",
                lw=0.8, zorder=1)
    if pd.notna(r.get("occ_fold")):
        ax.scatter(x, r["occ_fold"], marker=m, s=80, color=BLUE,
                   edgecolor="white", linewidth=0.6, zorder=3)
        texts.append(ax.text(x, r["occ_fold"], "  " + shortlab(r["unit"]),
                             fontsize=8.5, zorder=4))
    if pd.notna(r.get("rate_fold")):
        ax.scatter(x, r["rate_fold"], marker="x", s=55, color=RED,
                   linewidth=1.6, zorder=3)
ax.axhline(1.0, color="#888888", ls="--", lw=0.9, zorder=0)
ax.set_xlabel("Effort fold-change 2004–10 → 2018–24")
ax.set_ylabel("Apparent fold-change 2004–10 → 2018–24")
ax.set_title("(a) Fold-change view — WEAK\n"
             "occupied-cell fold vs effort fold:\n"
             "Spearman r = −0.01 (n = 10), not significant", fontsize=11)
if HAVE_ADJUST:
    adjust_text(texts, ax=ax, only_move={'text': 'xy'},
                arrowprops=dict(arrowstyle='-', color='#999999', lw=0.6))

# ---------------- Panel (b): level view (strong) ----------------
ax = axes[1]
texts = []
for _, r in lev.iterrows():
    m = MARK.get(r["type"], "o")
    ax.scatter(r["eff_1824"], r["occ_1824"], marker=m, s=90, color=BLUE,
               edgecolor="white", linewidth=0.6, zorder=3)
    texts.append(ax.text(r["eff_1824"], r["occ_1824"], "  " + shortlab(r["unit"]),
                         fontsize=8.5, zorder=4))
ax.set_xscale("log")
ax.set_xlabel("Target-group recording effort, 2018–24 (records, log scale)")
ax.set_ylabel("Apparent occupied 25 km cells, 2018–24")
ax.set_title("(b) Level view — STRONG\n"
             "apparent occupancy tracks effort:\n"
             "Spearman r = 0.95, Pearson r = 0.94 (n = 11)", fontsize=11)
if HAVE_ADJUST:
    adjust_text(texts, ax=ax, only_move={'text': 'xy'},
                arrowprops=dict(arrowstyle='-', color='#999999', lw=0.6))

# ---------------- shared legend ----------------
shape_handles = [
    Line2D([0], [0], marker='o', color='w', markerfacecolor=BLUE,
           markeredgecolor='white', markersize=9, label='State'),
    Line2D([0], [0], marker='s', color='w', markerfacecolor=BLUE,
           markeredgecolor='white', markersize=9, label='Drainage division'),
    Line2D([0], [0], marker='^', color='w', markerfacecolor=BLUE,
           markeredgecolor='white', markersize=9, label='Division (data-poor)'),
]
series_handles = [
    Line2D([0], [0], marker='o', color='w', markerfacecolor=BLUE,
           markeredgecolor='white', markersize=9, label='Occupied-cell fold (uncorrected)'),
    Line2D([0], [0], marker='x', color=RED, lw=0, markersize=9,
           markeredgewidth=1.6, label='Effort-standardised rate fold'),
]
axes[0].legend(handles=series_handles, loc='upper center', fontsize=8.5,
               framealpha=0.95)
axes[1].legend(handles=shape_handles, loc='upper left', fontsize=8.5,
               framealpha=0.95)

fig.suptitle("Apparent platypus occupancy is governed by recording effort "
             "(states + drainage divisions pooled)", fontsize=13, y=1.02)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(FIG, f"trend_vs_effort.{ext}"),
                dpi=160, bbox_inches="tight")
print("saved trend_vs_effort.png/.pdf | adjustText:", HAVE_ADJUST)
