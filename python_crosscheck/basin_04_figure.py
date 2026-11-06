import sys, json, numpy as np, pandas as pd
sys.path.insert(0, ".")
from common import OUT, YEARS, load_grid
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely.geometry import shape
from shapely.ops import unary_union
FIG = "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/figures"

m3 = pd.read_csv(f"{OUT}/basin_reporting_rate.csv")
m2 = pd.read_csv(f"{OUT}/basin_occupied_cells.csv")
lut = pd.read_csv(f"{OUT}/nsw_cell_basins.csv")
wmid = {"2004-2010":2007,"2011-2017":2014,"2018-2024":2021}
cols = {"Coastal":"#1f78b4","MDB-North":"#e31a1c","MDB-South":"#ff7f00"}
mk = {"Coastal":"o","MDB-North":"^","MDB-South":"s"}

fig = plt.figure(figsize=(13,4.6))
gs = fig.add_gridspec(1,3, width_ratios=[1,1,1.05])

# Panel A: reporting rate (relative)
axA = fig.add_subplot(gs[0,0])
for reg in ["Coastal","MDB-North","MDB-South"]:
    d = m3[m3.region==reg].sort_values("window")
    axA.plot([wmid[w] for w in d.window], d.rel_to_w1, marker=mk[reg], color=cols[reg], lw=2, ms=7, label=reg)
axA.axhline(1.0, color="0.6", ls=":", lw=1)
axA.set_title("(a) Effort-standardised reporting rate\n(relative to 2004-2010)")
axA.set_ylabel("Rate relative to first window"); axA.set_xlabel("Window midpoint")
axA.set_xticks(list(wmid.values())); axA.legend(fontsize=8)

# Panel B: proportion of effort-cells occupied
axB = fig.add_subplot(gs[0,1])
for reg in ["Coastal","MDB-North","MDB-South"]:
    d = m2[m2.region==reg].sort_values("window")
    axB.plot([wmid[w] for w in d.window], d.prop_occupied, marker=mk[reg], color=cols[reg], lw=2, ms=7, label=reg)
axB.set_title("(b) Occupied cells as proportion of\ncells with effort")
axB.set_ylabel("Occupied / effort cells"); axB.set_xlabel("Window midpoint")
axB.set_xticks(list(wmid.values())); axB.legend(fontsize=8)

# Panel C: region map
axC = fig.add_subplot(gs[0,2])
gj = json.load(open(f"{OUT}/states.geojson"))
geom = {f["properties"]["STATE_NAME"]: shape(f["geometry"]) for f in gj["features"]}
nsw_poly = unary_union([geom["New South Wales"], geom["Australian Capital Territory"]])
gs_ = nsw_poly.geoms if nsw_poly.geom_type=="MultiPolygon" else [nsw_poly]
for gg in gs_: axC.plot(*gg.exterior.xy, color="0.4", lw=0.7)
for reg in ["Coastal","MDB-North","MDB-South"]:
    d = lut[lut.region==reg]
    axC.scatter(d.lon, d.lat, s=11, c=cols[reg], marker=mk[reg], alpha=0.75,
                label=f"{reg} (n={len(d)} cells)")
_al=np.array([-37.0,-35.5,-33.5,-31.5,-28.5]); _ao=np.array([148.2,149.0,149.8,151.3,152.0])
ll=np.linspace(-37.3,-28.2,200); axC.plot(np.interp(ll,_al,_ao), ll, "k--", lw=1.2)
axC.axhline(-33.0, color="0.3", ls="-.", lw=1.0)
axC.set_title("(c) Region classification of NSW 25 km cells")
axC.set_xlabel("Longitude (E)"); axC.set_ylabel("Latitude")
axC.legend(fontsize=7, loc="lower left"); axC.set_aspect(1.15)
axC.set_xlim(140.8,154.2); axC.set_ylim(-37.6,-27.9)

fig.suptitle("Platypus trend by drainage region, NSW (2004-2024): coast rises, Murray-Darling Basin does not", fontsize=11)
fig.tight_layout(rect=[0,0,1,0.96])
fig.savefig(f"{FIG}/basin_trends.png", dpi=160)
fig.savefig(f"{FIG}/basin_trends.pdf")
print("saved", f"{FIG}/basin_trends.png/.pdf")
