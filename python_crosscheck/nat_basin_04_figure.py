"""National division figures: (A) reporting-rate + occupied-proportion trajectories,
(B) map of platypus-range divisions shaded by reporting-rate fold-change."""
import sys, numpy as np, pandas as pd
sys.path.insert(0,".")
from common import OUT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import shapefile
from shapely.geometry import shape

FIG="/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/figures"
SHP="/sessions/vibrant-optimistic-tesla/mnt/GIS DATA/DrainageBasins_platypus.shp"
WIN=["2004-2010","2011-2017","2018-2024"]; XW=[2007,2014,2021]

m3=pd.read_csv(f"{OUT}/national_division_reporting_rate.csv")
m2=pd.read_csv(f"{OUT}/national_division_occupied_cells.csv")
DIVS=["Carpentaria Coast","Murray-Darling Basin","North East Coast",
      "South Australian Gulf","South East Coast (NSW)",
      "South East Coast (Victoria)","Tasmania"]
COL=dict(zip(DIVS,plt.cm.tab10(np.linspace(0,1,len(DIVS)))))

# ---- Panel figure: trajectories ----
fig,ax=plt.subplots(1,2,figsize=(13,5.5))
for d in DIVS:
    s=m3[m3.division==d].set_index("window").reindex(WIN)
    ax[0].plot(XW,s.rel_to_w1,marker="o",color=COL[d],label=d,lw=2)
    so=m2[m2.division==d].set_index("window").reindex(WIN)
    ax[1].plot(XW,so.prop_occupied,marker="s",color=COL[d],label=d,lw=2)
ax[0].axhline(1,ls="--",c="grey",lw=1)
ax[0].set_ylabel("Effort-standardised reporting rate\n(relative to 2004-2010)")
ax[0].set_title("(a) Effort-standardised reporting rate")
ax[1].set_ylabel("Proportion of effort-active cells occupied")
ax[1].set_title("(b) Occupied-cell proportion")
for a in ax:
    a.set_xticks(XW); a.set_xticklabels(WIN,rotation=20); a.set_xlabel("Period")
    a.grid(alpha=0.3)
ax[1].legend(fontsize=8,loc="upper left")
fig.suptitle("Platypus trend by drainage division, 2004-2024 (national ALA, effort-standardised)",fontsize=12)
fig.tight_layout(rect=[0,0,1,0.96])
fig.savefig(f"{FIG}/national_division_trends.png",dpi=150)
fig.savefig(f"{FIG}/national_division_trends.pdf")
plt.close(fig)
print("saved national_division_trends")

# ---- Map: divisions shaded by fold-change ----
fold=(m3[m3.window=="2018-2024"].set_index("division").rate_per_1000 /
      m3[m3.window=="2004-2010"].set_index("division").rate_per_1000)
r=shapefile.Reader(SHP)
fields=[f[0] for f in r.fields[1:]]; di=fields.index("Division")
import matplotlib.colors as mc
# diverging: <1 red (decline), >1 blue (increase); log scale centred at 1
def colour(fc):
    if not np.isfinite(fc): return (0.8,0.8,0.8)
    l=np.log2(fc); l=np.clip(l,-2,2)
    cmap=plt.cm.RdBu; return cmap((l+2)/4)
fig,ax=plt.subplots(figsize=(11,9))
for sr in r.shapeRecords():
    name=sr.record[di]; g=shape(sr.shape.__geo_interface__)
    fc=fold.get(name,np.nan)
    geoms=[g] if g.geom_type=="Polygon" else list(g.geoms)
    for poly in geoms:
        x,y=poly.exterior.xy
        ax.fill(x,y,color=colour(fc),ec="black",lw=0.5)
    cx,cy=g.representative_point().x,g.representative_point().y
    lbl=f"{name}\n{fc:.2f}x" if np.isfinite(fc) else f"{name}\nn/a"
    ax.annotate(lbl,(cx,cy),ha="center",va="center",fontsize=8,fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.2",fc="white",alpha=0.75,ec="none"))
ax.set_xlabel("Longitude"); ax.set_ylabel("Latitude")
ax.set_title("Effort-standardised platypus reporting-rate change by drainage division\n2004-2010 -> 2018-2024 (fold-change; red<1 decline, blue>1 increase)")
ax.set_aspect(1.2); ax.grid(alpha=0.25)
sm=plt.cm.ScalarMappable(cmap=plt.cm.RdBu,norm=mc.Normalize(-2,2))
cb=fig.colorbar(sm,ax=ax,fraction=0.03,pad=0.02)
cb.set_ticks([-2,-1,0,1,2]); cb.set_ticklabels(["0.25x","0.5x","1x","2x","4x"])
cb.set_label("fold-change (log2 scale)")
fig.tight_layout()
fig.savefig(f"{FIG}/national_division_map.png",dpi=150)
fig.savefig(f"{FIG}/national_division_map.pdf")
plt.close(fig)
print("saved national_division_map")
