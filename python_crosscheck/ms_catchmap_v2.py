"""
NSW catchment figure, v2 — two clean panels:
  (a) recording effort (shaded, log)
  (b) Lunney survey coverage (categorical: covered / not covered / no grid cells),
      with dot size ~ number of survey records.
Reads nsw_catchment_effort_coverage.csv + the NSW catchments shapefile.
"""
import numpy as np, pandas as pd, shapefile, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.cm as cm

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(os.path.dirname(HERE), "figures")
SHP = "/sessions/vibrant-optimistic-tesla/mnt/GIS DATA/Catchment_Boundaries_NSW/Data/Catchments"

ct = pd.read_csv(os.path.join(HERE, "nsw_catchment_effort_coverage.csv")).set_index("catchment")
rc = shapefile.Reader(shp=open(SHP+".shp","rb"), dbf=open(SHP+".dbf","rb"), shx=open(SHP+".shx","rb"))
recs = rc.records(); shps = rc.shapes()

COV = "#2c7fb8"      # covered (>=1 survey record)
UNCOV = "#e34a33"    # has grid cells but 0 survey records
NOGRID = "#e0e0e0"   # not in dataset (no 25km cell centroid; far west)
EDGE = "#555555"

def rings(sh):
    parts = list(sh.parts) + [len(sh.points)]
    return [sh.points[parts[i]:parts[i+1]] for i in range(len(parts)-1) if parts[i+1]-parts[i] >= 3]

fig, axes = plt.subplots(1, 2, figsize=(16, 8))

# ---- Panel (a): effort ----
ax = axes[0]
eff = ct.total_effort
norm = LogNorm(vmin=max(1, eff[eff > 0].min()), vmax=eff.max())
cmap = cm.get_cmap("YlOrRd")
for rec, sh in zip(recs, shps):
    tag = rec["TAG"]
    for ring in rings(sh):
        if tag in ct.index and ct.loc[tag, "total_effort"] > 0:
            fc = cmap(norm(ct.loc[tag, "total_effort"]))
        elif tag in ct.index:
            fc = (0.85, 0.85, 0.85, 1)  # in dataset but zero effort
        else:
            fc = NOGRID
        ax.add_patch(MPoly(ring, closed=True, facecolor=fc, edgecolor=EDGE, linewidth=0.4))
ax.set_title("(a) Recording effort by catchment\n(target-group records 2004–2024, log scale)", fontsize=12)
sm = cm.ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
cb = fig.colorbar(sm, ax=ax, shrink=0.55); cb.set_label("target-group effort records (log)")

# ---- Panel (b): coverage ----
ax = axes[1]
for rec, sh in zip(recs, shps):
    tag = rec["TAG"]
    if tag in ct.index:
        fc = COV if ct.loc[tag, "covered"] == 1 else UNCOV
    else:
        fc = NOGRID
    for ring in rings(sh):
        ax.add_patch(MPoly(ring, closed=True, facecolor=fc, edgecolor=EDGE, linewidth=0.4))
# dots sized by number of Lunney survey records, on covered catchments
for rec, sh in zip(recs, shps):
    tag = rec["TAG"]
    if tag not in ct.index:
        continue
    lr = ct.loc[tag, "lunney_records"]
    if lr >= 1:
        pts = np.array(sh.points); cx, cy = pts[:, 0].mean(), pts[:, 1].mean()
        ax.scatter(cx, cy, s=12 + lr/2.5, c="#08306b", edgecolor="white",
                   linewidth=0.5, zorder=5, alpha=0.9)
# label the uncovered MDB catchments
labels = {"DARLING(NOT_NOTIFIED)": "Darling", "LAKE.VICTORIA(NOT_NOTIFIED)": "Lake Victoria",
          "CONDAMINE/CULGOA(NOT_NOTIFIED)": "Condamine/Culgoa", "MOONIE(NOT_NOTIFIED)": "Moonie"}
for rec, sh in zip(recs, shps):
    tag = rec["TAG"]
    if tag in labels:
        pts = np.array(sh.points); cx, cy = pts[:, 0].mean(), pts[:, 1].mean()
        ax.annotate(labels[tag], (cx, cy), fontsize=7.5, color="#3a0000",
                    ha="center", va="center", zorder=6)
ax.set_title("(b) Lunney survey coverage by catchment\n(blue = surveyed; dot ∝ survey records)", fontsize=12)
leg = [Patch(facecolor=COV, edgecolor=EDGE, label="Surveyed (≥1 record)"),
       Patch(facecolor=UNCOV, edgecolor=EDGE, label="Not surveyed (0 records)"),
       Patch(facecolor=NOGRID, edgecolor=EDGE, label="No 25 km grid cell (far west)"),
       Line2D([0], [0], marker='o', color='w', markerfacecolor="#08306b",
              markeredgecolor='white', markersize=9, label="Survey records (dot size)")]
ax.legend(handles=leg, loc="lower left", fontsize=8.5, framealpha=0.95)

for ax in axes:
    ax.set_xlim(140.5, 154); ax.set_ylim(-38, -28.2)
    ax.set_xlabel("longitude"); ax.set_ylabel("latitude")
    ax.set_aspect(1.18)

fig.suptitle("NSW catchments: recording effort and Lunney survey coverage are concentrated on the coast",
             fontsize=13, y=1.0)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(FIG, f"nsw_catchment_effort_coverage.{ext}"), dpi=150, bbox_inches="tight")
print("saved 2-panel nsw_catchment_effort_coverage")
