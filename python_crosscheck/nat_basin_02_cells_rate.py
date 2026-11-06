"""National Metric 2 (occupied cells) & Metric 3 (effort-standardised reporting
rate) per drainage division, windows 2004-2010/2011-2017/2018-2024."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, ".")
from common import OUT

lut = pd.read_csv(f"{OUT}/national_cell_divisions.csv")
cell_div = dict(zip(lut.cell_id, lut.division))

det = pd.read_csv(f"{OUT}/national_records_divisions.csv")
det = det[(det.yr>=2004)&(det.yr<=2024)].copy()

ef = pd.read_csv(f"{OUT}/effort_cellyear.csv")
ef = ef[(ef.year>=2004)&(ef.year<=2024)].copy()
ef["division"] = ef.cell_id.map(cell_div).fillna("Unassigned")

WINDOWS=[("2004-2010",2004,2010),("2011-2017",2011,2017),("2018-2024",2018,2024)]
DIVS=["Carpentaria Coast","Murray-Darling Basin","North East Coast",
      "South Australian Gulf","South East Coast (NSW)",
      "South East Coast (Victoria)","Tasmania","National (all divs)"]

def dmask(s, d):
    if d=="National (all divs)": return s!="Unassigned"
    return s==d

# Metric 2: occupied cells / cells with effort, per window
rows2=[]
for d in DIVS:
    for wn,a,b in WINDOWS:
        dd=det[(det.yr>=a)&(det.yr<=b)&dmask(det.division,d)]
        occ=dd.cell_id.nunique()
        ee=ef[(ef.year>=a)&(ef.year<=b)&dmask(ef.division,d)]
        ec=ee.cell_id.nunique()
        rows2.append(dict(division=d,window=wn,occupied_cells=occ,
                          effort_cells=ec,prop_occupied=round(occ/ec,3) if ec>0 else np.nan))
m2=pd.DataFrame(rows2)
m2.to_csv(f"{OUT}/national_division_occupied_cells.csv",index=False)
print("=== METRIC 2: occupied / effort cells ===")
print(m2.to_string(index=False))

# Metric 3: reporting rate = platypus records per 1000 effort records
rows3=[]
for d in DIVS:
    for wn,a,b in WINDOWS:
        dd=det[(det.yr>=a)&(det.yr<=b)&dmask(det.division,d)]
        np_=len(dd)
        ee=ef[(ef.year>=a)&(ef.year<=b)&dmask(ef.division,d)]
        ne=ee.n_effort.sum()
        rows3.append(dict(division=d,window=wn,platypus_records=np_,
                          effort_records=int(ne),
                          rate_per_1000=round(1000*np_/ne,3) if ne>0 else np.nan))
m3=pd.DataFrame(rows3)
base=m3[m3.window=="2004-2010"].set_index("division").rate_per_1000
m3["rel_to_w1"]=[round(r/base[d],3) if base[d]>0 else np.nan
                 for d,r in zip(m3.division,m3.rate_per_1000)]
m3.to_csv(f"{OUT}/national_division_reporting_rate.csv",index=False)
print("\n=== METRIC 3: effort-standardised reporting rate ===")
print(m3.to_string(index=False))
