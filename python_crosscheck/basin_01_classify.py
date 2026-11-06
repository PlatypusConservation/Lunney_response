"""Basin classification of NSW 25km cells and records.
Level 1: Coastal (east-draining) vs MDB (west-draining) via Great Dividing
Range rule (reused from spatial_coverage.py).
Level 2: split MDB into North vs South at -33 S (a documented convention
approximating gazetted basins: North = Border Rivers/Gwydir/Namoi/
Macquarie-Castlereagh; South = Lachlan/Murrumbidgee/Murray).
"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, ".")
from common import load_grid, OUT

# --- divide rule (identical to spatial_coverage.py) ---
_anchor_lat = np.array([-37.0, -35.5, -33.5, -31.5, -28.5])
_anchor_lon = np.array([148.2, 149.0, 149.8, 151.3, 152.0])
def divide_lon(lat):
    return np.interp(lat, _anchor_lat, _anchor_lon)
MDB_SPLIT_LAT = -33.0  # north of this = Northern MDB

def region_of(lon, lat):
    lon = np.asarray(lon, float); lat = np.asarray(lat, float)
    coastal = lon >= divide_lon(lat)
    out = np.where(coastal, "Coastal",
          np.where(lat >= MDB_SPLIT_LAT, "MDB-North", "MDB-South"))
    return out

polys, cell_id, kml_ids, cents = load_grid()
nsw_cells = set(int(c) for c in np.load(f"{OUT}/nsw_cells.npy").tolist())
idx = {int(c): i for i, c in enumerate(cell_id)}
rows = []
for c in sorted(nsw_cells):
    lon, lat = cents[idx[c]]
    reg = region_of(lon, lat).item()
    rows.append(dict(cell_id=c, lon=round(float(lon),4), lat=round(float(lat),4), region=reg))
lut = pd.DataFrame(rows)
lut.to_csv(f"{OUT}/nsw_cell_basins.csv", index=False)
print("Cells per region:")
print(lut.region.value_counts().to_string())
print("Total NSW cells:", len(lut))

# classify records
df = pd.read_csv(f"{OUT}/nsw_platypus_records_allyears_noLunney.csv", low_memory=False)
df = df[df.cell_id.isin(nsw_cells)].copy()
df["region"] = region_of(df.lon.values, df.lat.values)
df[["cell_id","yr","lon","lat","region"]].to_csv(f"{OUT}/nsw_records_basins.csv", index=False)
print("\nRecords (all years, in NSW frame, Lunney-excluded) per region:")
print(df.region.value_counts().to_string())
print("Total records:", len(df))
yr = df[(df.yr>=2004)&(df.yr<=2024)]
print("\n2004-2024 records per region:")
print(yr.region.value_counts().to_string())
