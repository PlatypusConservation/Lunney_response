"""Build platypus detection matrices (national + NSW) from the raw ALA download.
Saves intermediate CSVs so the heavy spatial join runs once."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/analysis")
from common import *

polys, cell_id, kml_ids, cents = load_grid()
print("grid cells:", len(polys))
np.save(f"{OUT}/grid_centroids.npy", cents)
np.save(f"{OUT}/grid_cellid.npy", cell_id)

usecols = ["decimalLatitude", "decimalLongitude", "eventDate", "year",
           "stateProvince", "datasetName", "recordedBy"]
df = pd.read_csv(RAW, usecols=usecols, dtype=str, low_memory=False)
print("raw rows:", len(df))

df["lat"] = pd.to_numeric(df.decimalLatitude, errors="coerce")
df["lon"] = pd.to_numeric(df.decimalLongitude, errors="coerce")
df = df[df.lat.notna() & df.lon.notna()]
df = df[~((df.lat == 0) & (df.lon == 0))]

# year: prefer 'year', else first 4 chars of eventDate
yr = pd.to_numeric(df.year, errors="coerce")
yr2 = pd.to_numeric(df.eventDate.str.slice(0, 4), errors="coerce")
df["yr"] = yr.fillna(yr2)
df = df[df.yr.notna()]
df["yr"] = df.yr.astype(int)

# Save full cleaned (all years) BEFORE distinct/window for A3 pre-2000 windows
df.to_csv(f"{OUT}/records_cleaned_allyears.csv", index=False)
print("cleaned (all years):", len(df))

# spatial join ALL cleaned records to cells (do once, reuse)
cells = assign_cells(None, df.lon.values, df.lat.values, polys, cell_id)
df["cell_id"] = cells
df.to_csv(f"{OUT}/records_with_cells_allyears.csv", index=False)
print("joined; with cell:", (df.cell_id > 0).sum())
print("DONE build_detection")
