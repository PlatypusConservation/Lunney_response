"""A1: NSW subset + NSW cell frame.
NSW cells = 25 km grid cells whose CENTROID falls within the NSW (incl. ACT)
state polygon (rowanhogan australian-states geojson, derived from ABS/ASGS).
ACT is enclosed by NSW and folded into the NSW frame (documented in DECISIONS).
Records subset: stateProvince in {New South Wales, ACT}; focal Lunney survey
deposits excluded by datasetName; Tom Grant BioNet records (GRAT/GRATR) retained.
"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/analysis")
from common import *
from shapely.geometry import shape, Point
from shapely.ops import unary_union
from shapely.prepared import prep

gj = json.load(open(f"{OUT}/states.geojson"))
geom = {f["properties"]["STATE_NAME"]: shape(f["geometry"]) for f in gj["features"]}
nsw_poly = unary_union([geom["New South Wales"], geom["Australian Capital Territory"]])
nsw_prep = prep(nsw_poly)

polys, cell_id, kml_ids, cents = load_grid()
nsw_cells = []
for i, (cx, cy) in enumerate(cents):
    if nsw_prep.covers(Point(cx, cy)):
        nsw_cells.append(int(cell_id[i]))
nsw_cells = sorted(nsw_cells)
print("NSW (incl ACT) grid cells by centroid:", len(nsw_cells))
np.save(f"{OUT}/nsw_cells.npy", np.array(nsw_cells))

# Records subset (all years cleaned + joined)
df = pd.read_csv(f"{OUT}/records_with_cells_allyears.csv", low_memory=False)
FOCAL = {"Dan Lunney's Community Wildlife Survey", "2019-21 Community Wildlife Survey"}
df["is_focal"] = df.datasetName.isin(FOCAL)
df["rb"] = df.recordedBy.fillna("").astype(str)
df["is_grant"] = df.rb.str.contains(r"\bGRATR?\b", regex=True)

# NSW by stateProvince OR by cell membership (for records lacking state but in NSW cell)
nsw_state = df.stateProvince.isin(["New South Wales", "Australian Capital Territory"])
nsw_cellin = df.cell_id.isin(nsw_cells)
df["nsw"] = nsw_state | nsw_cellin

nsw = df[df.nsw].copy()
print("NSW candidate records (all years):", len(nsw),
      "| focal:", int(nsw.is_focal.sum()), "| Grant:", int(nsw.is_grant.sum()))

# exclude focal Lunney deposits explicitly
nsw_clean = nsw[~nsw.is_focal].copy()
print("after excluding focal deposits:", len(nsw_clean))

# post-2000 file requested (A1 filename says post2000); keep year>=2000
nsw_post2000 = nsw_clean[nsw_clean.yr >= 2000].copy()
print("NSW clean post-2000:", len(nsw_post2000),
      "| in 2004-2024:", int(((nsw_post2000.yr>=2004)&(nsw_post2000.yr<=2024)).sum()))
nsw_post2000.to_csv(f"{OUT}/nsw_platypus_records_post2000_noLunney.csv", index=False)

# also save full all-years NSW cleaned (no focal) for A3 pre-2000 windows
nsw_clean.to_csv(f"{OUT}/nsw_platypus_records_allyears_noLunney.csv", index=False)
print("DONE build_nsw")
