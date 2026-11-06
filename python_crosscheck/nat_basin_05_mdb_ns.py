"""Optional secondary cut: split proper-polygon MDB into North/South at -33.0 S."""
import sys, numpy as np, pandas as pd
sys.path.insert(0,".")
from common import OUT
SPLIT=-33.0
lut=pd.read_csv(f"{OUT}/national_cell_divisions.csv")
mdb=lut[lut.division=="Murray-Darling Basin"].copy()
mdb["subreg"]=np.where(mdb.lat>=SPLIT,"MDB-North","MDB-South")
cell_sub=dict(zip(mdb.cell_id,mdb.subreg)); mset=set(mdb.cell_id)
print("MDB cells:",len(mdb),mdb.subreg.value_counts().to_dict())
det=pd.read_csv(f"{OUT}/national_records_divisions.csv")
det=det[(det.yr>=2004)&(det.yr<=2024)&det.cell_id.isin(mset)].copy()
det["subreg"]=det.cell_id.map(cell_sub)
ef=pd.read_csv(f"{OUT}/effort_cellyear.csv")
ef=ef[(ef.year>=2004)&(ef.year<=2024)&ef.cell_id.isin(mset)].copy()
ef["subreg"]=ef.cell_id.map(cell_sub)
WINDOWS=[("2004-2010",2004,2010),("2011-2017",2011,2017),("2018-2024",2018,2024)]
rows=[]
for s in ["MDB-North","MDB-South"]:
    for wn,a,b in WINDOWS:
        dd=det[(det.yr>=a)&(det.yr<=b)&(det.subreg==s)]
        ee=ef[(ef.year>=a)&(ef.year<=b)&(ef.subreg==s)]
        ne=ee.n_effort.sum()
        rows.append(dict(subreg=s,window=wn,platypus_records=len(dd),
                         effort_records=int(ne),
                         rate_per_1000=round(1000*len(dd)/ne,3) if ne>0 else np.nan))
r=pd.DataFrame(rows)
base=r[r.window=="2004-2010"].set_index("subreg").rate_per_1000
r["rel"]=[round(x/base[s],3) if base[s]>0 else np.nan for s,x in zip(r.subreg,r.rate_per_1000)]
r.to_csv(f"{OUT}/national_mdb_northsouth.csv",index=False)
print(r.to_string(index=False))
