"""A3: Lunney et al. 20x20 km grid replication on ALA records.
Build a 20 km grid over NSW (equal-area EPSG:3577 Albers), count occupied cells
(>=1 platypus record) in three windows: 1986-1988 ('1987'), 2005-2007 ('2006'),
2018-2024 (recent). Uses the FULL raw cleaned download for pre-2000 windows.
Reports occupied-cell counts per window + effort (total records) as caveat."""
import sys, os, json, numpy as np, pandas as pd
# Path repointed 2026-08-30: the previous hard-coded absolute session path was stale.
# Resolve the analysis directory from this script's own location instead, so the
# script is portable and archivable (see Supplementary S11).
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
import common
OUT = _HERE
from shapely.geometry import shape, Point
from shapely.ops import unary_union
from shapely.prepared import prep
from pyproj import Transformer

gj = json.load(open(f"{OUT}/states.geojson"))
geom = {f["properties"]["STATE_NAME"]: shape(f["geometry"]) for f in gj["features"]}
nsw_poly = unary_union([geom["New South Wales"], geom["Australian Capital Territory"]])

# Full cleaned records (all years), with state/cell already attached
df = pd.read_csv(f"{OUT}/records_with_cells_allyears.csv", low_memory=False)
FOCAL = {"Dan Lunney's Community Wildlife Survey", "2019-21 Community Wildlife Survey"}
df["is_focal"] = df.datasetName.isin(FOCAL)

# NSW membership: stateProvince OR point-in-NSW polygon
to3577 = Transformer.from_crs(4326, 3577, always_xy=True)
nsw_prep = prep(nsw_poly)
state_nsw = df.stateProvince.isin(["New South Wales", "Australian Capital Territory"])
# point-in-polygon for the rest
need = ~state_nsw
pin = np.zeros(len(df), dtype=bool)
lons = df.lon.values; lats = df.lat.values
idx = np.where(need.values)[0]
for i in idx:
    if nsw_prep.covers(Point(lons[i], lats[i])):
        pin[i] = True
df["nsw"] = state_nsw.values | pin
nsw = df[df.nsw].copy()
print("NSW records all years (incl focal):", len(nsw))

# Project to Albers metres, assign to 20 km grid
x, y = to3577.transform(nsw.lon.values, nsw.lat.values)
nsw = nsw.assign(x=x, y=y)
CELL = 20000.0
nsw["gx"] = np.floor(nsw.x / CELL).astype(int)
nsw["gy"] = np.floor(nsw.y / CELL).astype(int)
nsw["g20"] = nsw.gx.astype(str) + "_" + nsw.gy.astype(str)

windows = {"1986-1988 (Lunney '1987')": (1986, 1988),
           "2005-2007 (Lunney '2006')": (2005, 2007),
           "2018-2024 (recent)":        (2018, 2024),
           # Duration-matched 3-year recent windows added 2026-08-30 for the
           # like-for-like robustness check requested by Reviewer 1 (minor pt 3).
           "2018-2020 (recent, 3 yr)":  (2018, 2020),
           "2022-2024 (recent, 3 yr)":  (2022, 2024)}

def counts(data, label):
    rows = []
    for lab, (a, b) in windows.items():
        w = data[(data.yr >= a) & (data.yr <= b)]
        rows.append(dict(window=lab, occupied_20km_cells=w.g20.nunique(),
                         n_records=len(w)))
    out = pd.DataFrame(rows)
    out["dataset"] = label
    return out

allrec = counts(nsw, "all ALA (incl focal)")
noluney = counts(nsw[~nsw.is_focal], "ALA excl. Lunney surveys")
res = pd.concat([allrec, noluney], ignore_index=True)
res.to_csv(f"{OUT}/nsw_20km_replication.csv", index=False)
print(res.to_string())

# per-window change relative to first window (occupied cells)
for label, sub in [("all ALA", allrec), ("excl Lunney", noluney)]:
    c = sub.occupied_20km_cells.values[:3]  # first three windows are the original set
    print(f"\n{label}: occupied cells {list(c)}; "
          f"'87->'06 {100*(c[1]-c[0])/c[0]:+.0f}%; "
          f"'06->recent {100*(c[2]-c[1])/c[1]:+.0f}%; "
          f"overall '87->recent {100*(c[2]-c[0])/c[0]:+.0f}%")
print("DONE a3")
