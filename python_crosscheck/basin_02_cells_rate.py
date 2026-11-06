"""Metric 2 (occupied-cell trend) and Metric 3 (effort-standardised reporting
rate) per region, across windows 2004-2010 / 2011-2017 / 2018-2024."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, ".")
from common import OUT

lut = pd.read_csv(f"{OUT}/nsw_cell_basins.csv")
cell_region = dict(zip(lut.cell_id, lut.region))
nsw_cells = set(lut.cell_id)

# detections: NSW platypus records, deduped cell-year, 2004-2024
det = pd.read_csv(f"{OUT}/nsw_records_basins.csv")
det = det[(det.yr>=2004)&(det.yr<=2024)].copy()

# effort cell-year, restricted to NSW cells, tagged region
ef = pd.read_csv(f"{OUT}/effort_cellyear.csv")
ef = ef[ef.cell_id.isin(nsw_cells) & (ef.year>=2004) & (ef.year<=2024)].copy()
ef["region"] = ef.cell_id.map(cell_region)

WINDOWS = [("2004-2010",2004,2010),("2011-2017",2011,2017),("2018-2024",2018,2024)]
REGIONS = ["Coastal","MDB-North","MDB-South","MDB-all","NSW-all"]

def reg_mask_cells(df, reg):
    if reg=="MDB-all": return df.region.isin(["MDB-North","MDB-South"])
    if reg=="NSW-all": return df.region.notna()
    return df.region==reg

# ---- Metric 2: occupied cells & proportion of effort-cells occupied ----
rows2 = []
for reg in REGIONS:
    for wname,a,b in WINDOWS:
        d = det[(det.yr>=a)&(det.yr<=b) & reg_mask_cells(det,reg)]
        occ_cells = d.cell_id.nunique()
        e = ef[(ef.year>=a)&(ef.year<=b) & reg_mask_cells(ef,reg)]
        eff_cells = e.cell_id.nunique()
        prop = occ_cells/eff_cells if eff_cells>0 else np.nan
        rows2.append(dict(region=reg, window=wname, occupied_cells=occ_cells,
                          effort_cells=eff_cells, prop_occupied=round(prop,3)))
m2 = pd.DataFrame(rows2)
m2.to_csv(f"{OUT}/basin_occupied_cells.csv", index=False)
print("=== METRIC 2: occupied cells / cells-with-effort ===")
print(m2.to_string(index=False))

# ---- Metric 3: reporting rate = platypus records per 1000 effort records ----
# platypus record counts per region-window (use raw record rows, not deduped)
rows3 = []
for reg in REGIONS:
    for wname,a,b in WINDOWS:
        d = det[(det.yr>=a)&(det.yr<=b) & reg_mask_cells(det,reg)]
        n_plat = len(d)
        e = ef[(ef.year>=a)&(ef.year<=b) & reg_mask_cells(ef,reg)]
        n_eff = e.n_effort.sum()
        rate = 1000*n_plat/n_eff if n_eff>0 else np.nan
        rows3.append(dict(region=reg, window=wname, platypus_records=n_plat,
                          effort_records=int(n_eff), rate_per_1000=round(rate,3)))
m3 = pd.DataFrame(rows3)
# relativise to first window per region
base = m3[m3.window=="2004-2010"].set_index("region").rate_per_1000
m3["rel_to_w1"] = [round(r/base[reg],3) if base[reg]>0 else np.nan
                   for reg,r in zip(m3.region, m3.rate_per_1000)]
m3.to_csv(f"{OUT}/basin_reporting_rate.csv", index=False)
print("\n=== METRIC 3: effort-standardised reporting rate (plat per 1000 effort) ===")
print(m3.to_string(index=False))
