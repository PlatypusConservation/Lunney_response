"""National drainage-division classification via DrainageBasins_platypus.shp."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, ".")
from common import load_grid, OUT
import shapefile
from shapely.geometry import shape, Point
from shapely.prepared import prep
from shapely.strtree import STRtree

SHP = "/sessions/vibrant-optimistic-tesla/mnt/GIS DATA/DrainageBasins_platypus.shp"
LUNNEY = ["Dan Lunney's Community Wildlife Survey", "2019-21 Community Wildlife Survey"]

r = shapefile.Reader(SHP)
fields = [f[0] for f in r.fields[1:]]
div_i = fields.index("Division")
geoms, names = [], []
for sr in r.shapeRecords():
    geoms.append(shape(sr.shape.__geo_interface__))
    names.append(sr.record[div_i])
prepared = [prep(g) for g in geoms]
tree = STRtree(geoms)

def division_of(lon, lat):
    pt = Point(lon, lat)
    for j in tree.query(pt):
        jj = int(j)
        if prepared[jj].contains(pt):
            return names[jj]
    return "Unassigned"

polys, cell_id, kml_ids, cents = load_grid()
rows = []
for i, c in enumerate(cell_id):
    lon, lat = float(cents[i][0]), float(cents[i][1])
    rows.append(dict(cell_id=int(c), lon=round(lon,4), lat=round(lat,4),
                     division=division_of(lon, lat)))
lut = pd.DataFrame(rows)
lut.to_csv(f"{OUT}/national_cell_divisions.csv", index=False)
print("=== Cells per division (all 3018 grid cells) ===")
print(lut.division.value_counts().to_string())
print("Unassigned:", (lut.division=="Unassigned").sum())

frame = set(int(c) for c in np.load(f"{OUT}/nat_framecells.npy").tolist())
fl = lut[lut.cell_id.isin(frame)]
print("\n=== Frame cells per division (628-cell national colext frame) ===")
print(fl.division.value_counts().to_string())

df = pd.read_csv(f"{OUT}/records_with_cells_allyears.csv", low_memory=False)
n0 = len(df)
df = df[~df.datasetName.isin(LUNNEY)].copy()
print(f"\nNational records: {n0} -> {len(df)} after focal-author exclusion ({n0-len(df)} removed)")
cell2div = dict(zip(lut.cell_id, lut.division))
df["division"] = df.cell_id.map(cell2div).fillna("Unassigned")
keep = ["datasetName","year","yr","lat","lon","cell_id","division","stateProvince"]
df[keep].to_csv(f"{OUT}/national_records_divisions.csv", index=False)
print("\n=== National records (all years, focal-excluded) per division ===")
print(df.division.value_counts().to_string())
yr = df[(df.yr>=2004)&(df.yr<=2024)]
print("\n=== 2004-2024 records per division ===")
print(yr.division.value_counts().to_string())
print("Total 2004-2024:", len(yr))
