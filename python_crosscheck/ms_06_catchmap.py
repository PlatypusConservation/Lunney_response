import numpy as np, pandas as pd, shapefile, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly
from matplotlib.collections import PatchCollection
from matplotlib.colors import LogNorm
import matplotlib.cm as cm
FIG="../figures"

ct=pd.read_csv("nsw_catchment_effort_coverage.csv").set_index("catchment")
_cb="/tmp/catch/Catchments"
rc=shapefile.Reader(shp=open(_cb+".shp","rb"),dbf=open(_cb+".dbf","rb"),shx=open(_cb+".shx","rb"))

fig,ax=plt.subplots(figsize=(11,8))
effvals=ct.total_effort
norm=LogNorm(vmin=max(1,effvals[effvals>0].min()),vmax=effvals.max())
cmap=cm.get_cmap("YlOrRd")
patches=[]; fcs=[]
covered_lab=set(); mdb_lab=set()
for rec,sh in zip(rc.records(),rc.shapes()):
    tag=rec["TAG"]
    parts=list(sh.parts)+[len(sh.points)]
    for i in range(len(parts)-1):
        ring=sh.points[parts[i]:parts[i+1]]
        if len(ring)<3: continue
        if tag in ct.index:
            te=ct.loc[tag,"total_effort"]
            fc=cmap(norm(te)) if te>0 else (0.9,0.9,0.9,1)
            grp=ct.loc[tag,"group"]; cov=ct.loc[tag,"covered"]
        else:
            fc=(0.96,0.96,0.96,1); cov=0; grp=None
        p=MPoly(ring,closed=True)
        p.set_facecolor(fc); p.set_edgecolor("#555"); p.set_linewidth(0.4)
        ax.add_patch(p)
        # hatch uncovered MDB / mark covered
        if tag in ct.index and cov==0:
            ph=MPoly(ring,closed=True,fill=False,hatch="xxx",edgecolor="#003",linewidth=0)
            ax.add_patch(ph)
# centroid dots: covered catchments get a dot sized by Lunney records
for rec,sh in zip(rc.records(),rc.shapes()):
    tag=rec["TAG"]
    if tag not in ct.index: continue
    pts=np.array(sh.points); cx,cy=pts[:,0].mean(),pts[:,1].mean()
    lr=ct.loc[tag,"lunney_records"]
    if lr>=1:
        ax.scatter(cx,cy,s=20+lr/3,c="#0050b3",edgecolor="white",linewidth=0.4,zorder=5,alpha=0.85)
ax.set_xlim(140.5,154); ax.set_ylim(-38,-28)
ax.set_xlabel("longitude"); ax.set_ylabel("latitude")
ax.set_title("NSW catchments — target-group effort (2004-2024) shaded;\nLunney survey coverage overlaid (blue dot ∝ survey records; ×-hatch = uncovered)")
sm=cm.ScalarMappable(norm=norm,cmap=cmap); sm.set_array([])
cb=fig.colorbar(sm,ax=ax,shrink=0.6); cb.set_label("total target-group effort records (log)")
ax.text(141,-29,"INLAND / MDB\n(coastal effort >> inland;\nfar-west catchments\nsparse or uncovered)",fontsize=8,color="#333")
fig.tight_layout(); fig.savefig(f"{FIG}/nsw_catchment_effort_coverage.png",dpi=140)
fig.savefig(f"{FIG}/nsw_catchment_effort_coverage.pdf")
print("saved catchment map")
