"""
NSW catchment figure, v3 — two equal-sized panels, both shaded (no dots):
  (a) recording effort (target-group records, log)
  (b) Lunney survey coverage = number of survey records (log); 'not surveyed'
      and 'no grid cell' shown as distinct greys.
"""
import numpy as np, pandas as pd, shapefile, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly, Patch
from matplotlib.colors import LogNorm
import matplotlib
from mpl_toolkits.axes_grid1 import make_axes_locatable

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(os.path.dirname(HERE), "figures")
SHP = "/sessions/vibrant-optimistic-tesla/mnt/GIS DATA/Catchment_Boundaries_NSW/Data/Catchments"

ct = pd.read_csv(os.path.join(HERE, "nsw_catchment_effort_coverage.csv")).set_index("catchment")
rc = shapefile.Reader(shp=open(SHP+".shp","rb"), dbf=open(SHP+".dbf","rb"), shx=open(SHP+".shx","rb"))
recs = rc.records(); shps = rc.shapes()

NOTSURV = "#bdbdbd"   # in dataset, 0 survey records
EDGE = "#555555"

def rings(sh):
    parts = list(sh.parts) + [len(sh.points)]
    return [sh.points[parts[i]:parts[i+1]] for i in range(len(parts)-1) if parts[i+1]-parts[i] >= 3]

fig, axes = plt.subplots(1, 2, figsize=(15, 7.5))

# ---- Panel (a): effort ----
ax = axes[0]
eff = ct.total_effort
na = LogNorm(vmin=max(1, eff[eff > 0].min()), vmax=eff.max())
ca = matplotlib.colormaps["YlOrRd"]
for rec, sh in zip(recs, shps):
    tag = rec["TAG"]
    if tag not in ct.index:
        for ring in rings(sh):  # off-range far-western catchment: white, keep state outline whole
            ax.add_patch(MPoly(ring, closed=True, facecolor="white", edgecolor=EDGE, linewidth=0.4))
        continue
    fc = ca(na(ct.loc[tag, "total_effort"])) if ct.loc[tag, "total_effort"] > 0 else NOTSURV
    for ring in rings(sh):
        ax.add_patch(MPoly(ring, closed=True, facecolor=fc, edgecolor=EDGE, linewidth=0.4))
ax.set_title("(a) Recording effort\n(target-group records 2004–2024, log)", fontsize=12)
sm = matplotlib.cm.ScalarMappable(norm=na, cmap=ca); sm.set_array([])
cax = make_axes_locatable(ax).append_axes("right", size="4.5%", pad=0.12)
fig.colorbar(sm, cax=cax).set_label("effort records (log)")

# ---- Panel (b): survey records ----
ax = axes[1]
sr = ct.lunney_records
nb = LogNorm(vmin=1, vmax=sr.max())
cb = matplotlib.colormaps["PuBu"]
for rec, sh in zip(recs, shps):
    tag = rec["TAG"]
    if tag not in ct.index:
        for ring in rings(sh):  # off-range far-western catchment: white, keep state outline whole
            ax.add_patch(MPoly(ring, closed=True, facecolor="white", edgecolor=EDGE, linewidth=0.4))
        continue
    fc = cb(nb(ct.loc[tag, "lunney_records"])) if ct.loc[tag, "lunney_records"] >= 1 else NOTSURV
    for ring in rings(sh):
        ax.add_patch(MPoly(ring, closed=True, facecolor=fc, edgecolor=EDGE, linewidth=0.4))
ax.set_title("(b) Lunney survey coverage\n(survey records per catchment, log)", fontsize=12)
sm2 = matplotlib.cm.ScalarMappable(norm=nb, cmap=cb); sm2.set_array([])
cax2 = make_axes_locatable(ax).append_axes("right", size="4.5%", pad=0.12)
fig.colorbar(sm2, cax=cax2).set_label("survey records (log)")
ax.legend(handles=[Patch(facecolor=NOTSURV, edgecolor=EDGE, label="Not surveyed (0 records)")],
          loc="lower left", fontsize=8.5, framealpha=0.95)

for ax in axes:
    ax.set_xlim(140.5, 154); ax.set_ylim(-38, -28.2)
    ax.set_xlabel("longitude"); ax.set_ylabel("latitude")
    ax.set_aspect(1.18)

fig.suptitle("NSW catchments: recording effort and Lunney survey coverage are both concentrated on the coast",
             fontsize=13, y=0.99)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(FIG, f"nsw_catchment_effort_coverage.{ext}"), dpi=150, bbox_inches="tight")
print("saved v3 two-panel catchment figure")
