"""Build target-group effort cell-year counts from the 198MB V4 pool.
Chunked read; filter to window + valid coords; spatial join on UNIQUE
coordinates (effort pool has many repeated locations) then expand counts.
Saves effort_cellyear.csv (cell_id, year, n_effort)."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/analysis")
from common import *
from shapely.geometry import Point
from shapely.strtree import STRtree

polys, cell_id, kml_ids, cents = load_grid()
tree = STRtree(polys)

def join_one(lon, lat):
    pt = Point(lon, lat)
    for j in tree.query(pt):
        if polys[j].covers(pt):
            return int(cell_id[j])
    return -1

# Accumulate counts per (cell, year). Use a coordinate->cell cache.
from collections import defaultdict
cellyear = defaultdict(int)
coord_cache = {}
usecols = ["decimalLatitude", "decimalLongitude", "year"]
total = 0
reader = pd.read_csv(EFFORT, usecols=usecols, chunksize=200000, low_memory=False)
for ci, chunk in enumerate(reader):
    chunk["lat"] = pd.to_numeric(chunk.decimalLatitude, errors="coerce")
    chunk["lon"] = pd.to_numeric(chunk.decimalLongitude, errors="coerce")
    chunk["yr"] = pd.to_numeric(chunk.year, errors="coerce")
    chunk = chunk[chunk.lat.notna() & chunk.lon.notna() & chunk.yr.notna()]
    chunk = chunk[(chunk.yr >= YEAR_START) & (chunk.yr <= YEAR_END)]
    chunk["yr"] = chunk.yr.astype(int)
    # quick bbox prefilter to grid extent
    chunk = chunk[(chunk.lon >= 136.5) & (chunk.lon <= 153.9) &
                  (chunk.lat >= -43.7) & (chunk.lat <= -14.9)]
    for lon, lat, yr in zip(chunk.lon.values, chunk.lat.values, chunk.yr.values):
        key = (round(lon, 5), round(lat, 5))
        c = coord_cache.get(key)
        if c is None:
            c = join_one(lon, lat)
            coord_cache[key] = c
        if c > 0:
            cellyear[(c, yr)] += 1
            total += 1
    print(f"chunk {ci} done; kept-in-grid total so far {total}; cache {len(coord_cache)}", flush=True)

rows = [{"cell_id": k[0], "year": k[1], "n_effort": v} for k, v in cellyear.items()]
ef = pd.DataFrame(rows)
ef.to_csv(f"{OUT}/effort_cellyear.csv", index=False)
print("effort cell-years:", len(ef), "total effort records in grid+window:", total)
print("DONE build_effort")
