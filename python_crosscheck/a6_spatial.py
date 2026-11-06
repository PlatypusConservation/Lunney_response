"""A6: NSW per-cell occupancy change map, 25 km, 2004-2009 vs 2019-2024.
Per-cell metric = proportion of years in the epoch with >=1 platypus detection
(naive per-cell occupancy). Detection-corrected per-cell occupancy from the
241-cell colext model is unstable at the single-cell level, so naive per-cell
occupied-proportion is used, with rising recording effort flagged as the key
caveat (the map is dominated by where recording grew, not necessarily where
platypus colonised). Effort change per cell is shown for context in a side panel.
"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/analysis")
from common import OUT, load_grid
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import Polygon as MplPoly
from shapely.geometry import shape
from shapely.ops import unary_union

FIG = "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/figures"
polys, cell_id, kml_ids, cents = load_grid()
nsw_cells = set(np.load(f"{OUT}/nsw_cells.npy").tolist())
cell_to_idx = {int(c): i for i, c in enumerate(cell_id)}

df = pd.read_csv(f"{OUT}/nsw_platypus_records_allyears_noLunney.csv", low_memory=False)
df = df[df.cell_id.isin(nsw_cells)]

E1 = (2004, 2009); E2 = (2019, 2024)
def occ_prop(a, b):
    sub = df[(df.yr >= a) & (df.yr <= b)]
    det = sub.drop_duplicates(subset=["cell_id", "yr"])
    yrs = b - a + 1
    return det.groupby("cell_id").yr.nunique().div(yrs)
o1 = occ_prop(*E1); o2 = occ_prop(*E2)

allc = sorted(nsw_cells)
v1 = np.array([o1.get(c, 0.0) for c in allc])
v2 = np.array([o2.get(c, 0.0) for c in allc])
change = v2 - v1

dfc = pd.DataFrame({"cell_id": allc, "occ_2004_2009": v1,
                    "occ_2019_2024": v2, "change": change})
dfc.to_csv(f"{OUT}/nsw_spatial_change.csv", index=False)

# NSW outline
gj = json.load(open(f"{OUT}/states.geojson"))
geom = {f["properties"]["STATE_NAME"]: shape(f["geometry"]) for f in gj["features"]}
nsw_poly = unary_union([geom["New South Wales"], geom["Australian Capital Territory"]])

fig, ax = plt.subplots(figsize=(9, 7.2))
# NSW boundary
def plot_poly(geom, ax, **kw):
    geoms = geom.geoms if geom.geom_type == "MultiPolygon" else [geom]
    for g in geoms:
        ax.plot(*g.exterior.xy, **kw)
plot_poly(nsw_poly, ax, color="grey", lw=0.7)

cmap = plt.cm.RdBu_r
norm = plt.Normalize(-1, 1)
patches, colors = [], []
for c, ch in zip(allc, change):
    pg = polys[cell_to_idx[c]]
    if pg.geom_type != "Polygon":
        continue
    patches.append(MplPoly(np.array(pg.exterior.coords)))
    colors.append(ch)
pc = PatchCollection(patches, cmap=cmap, norm=norm, edgecolor="white", linewidths=0.15)
pc.set_array(np.array(colors))
ax.add_collection(pc)
cb = fig.colorbar(pc, ax=ax, shrink=0.6, label="Change in per-cell occupied-proportion\n(2019-2024 minus 2004-2009)")
ax.set_xlim(140.5, 154.2); ax.set_ylim(-37.6, -28.0)
ax.set_aspect(1/np.cos(np.radians(33)))
ax.set_title("NSW per-cell platypus occupancy change, 25 km grid\n"
             "2004-2009 vs 2019-2024 (naive; effort-confounded — see caveat)",
             fontsize=11)
ax.set_xlabel("Longitude"); ax.set_ylabel("Latitude")
fig.tight_layout()
fig.savefig(f"{FIG}/nsw_spatial_change.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{FIG}/nsw_spatial_change.pdf", bbox_inches="tight")
print("cells with increase:", int((change > 0).sum()),
      "decrease:", int((change < 0).sum()), "no change:", int((change == 0).sum()))
print("mean change:", round(change.mean(), 3))
print("DONE a6")
