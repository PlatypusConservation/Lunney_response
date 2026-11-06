"""Scale 3: NSW catchment effort + Lunney coverage DIAGNOSTIC (not trend).
Assign NSW cells (done), effort, platypus records, and Lunney focal records to
catchments. Coastal vs MDB grouping documented."""
import numpy as np, pandas as pd, shapefile
from shapely.geometry import Polygon, Point
from shapely.prepared import prep
from shapely.strtree import STRtree
from shapely.ops import unary_union

FOCAL = {"Dan Lunney's Community Wildlife Survey", "2019-21 Community Wildlife Survey"}
WINS = [("2004-2010",2004,2010),("2011-2017",2011,2017),("2018-2024",2018,2024)]
def win_of(y):
    for nm,a,b in WINS:
        if a<=y<=b: return nm
    return None

cells = pd.read_csv("ms_cell_state_catchment.csv")
nsw = cells[cells.state=="NSW"].copy()

# catchment polygons for record assignment
_cb="/tmp/catch/Catchments"
rc=shapefile.Reader(shp=open(_cb+".shp","rb"),dbf=open(_cb+".dbf","rb"),shx=open(_cb+".shx","rb"))
cat_polys={}
for rec,sh in zip(rc.records(),rc.shapes()):
    tag=rec["TAG"]; parts=list(sh.parts)+[len(sh.points)]
    rings=[sh.points[parts[i]:parts[i+1]] for i in range(len(parts)-1)]
    g=unary_union([Polygon(r) for r in rings if len(r)>=4])
    cat_polys[tag]=unary_union([cat_polys[tag],g]) if tag in cat_polys else g
cnames=list(cat_polys.keys()); cgeoms=[cat_polys[n] for n in cnames]
cprep=[prep(g) for g in cgeoms]; ctree=STRtree(cgeoms)
def assign(lon,lat):
    out=[]
    for x,y in zip(lon,lat):
        pt=Point(x,y); hit=None
        for j in ctree.query(pt):
            if cprep[j].contains(pt) or cgeoms[j].covers(pt): hit=cnames[j];break
        out.append(hit)
    return out

# ---- coastal vs MDB grouping (documented) ----
MDB={'MACINTYRE','MOONIE(NOT_NOTIFIED)','CONDAMINE/CULGOA(NOT_NOTIFIED)','WARREGO(NOT_NOTIFIED)',
     'PAROO(NOT_NOTIFIED)','LAKE.FROME(NOT_NOTIFIED)','COOPER(NOT_NOTIFIED)','BULLOO(NOT_NOTIFIED)',
     'GWYDIR.RIVER.C.A.','LAKE.BANCANNIA(NOT_NOTIFIED)','NAMOI','MACQUARIE','DARLING(NOT_NOTIFIED)',
     'CASTLEREAGH','LAKE.VICTORIA(NOT_NOTIFIED)','LACHLAN','MURRUMBIDGEE','MURRAY','A.C.T.',
     'SNOWY','LAKE GEORGE','PEACOCK.CREEK(NOT_NOTIFIED)'}
def grp(tag):
    if tag is None: return None
    return 'MDB' if tag in MDB else 'Coastal'

# ---- effort per cell-year -> catchment ----
cell_cat=dict(zip(cells.cell_id,cells.catchment))
eff=pd.read_csv("effort_cellyear.csv")
eff=eff[(eff.year>=2004)&(eff.year<=2024)].copy()
eff["catchment"]=eff.cell_id.map(cell_cat)
eff=eff[eff.catchment.notna()].copy()  # NSW catchment cells only
eff["win"]=eff.year.apply(win_of)

# ---- records -> catchment (by lat/lon directly, robust) ----
rec=pd.read_csv("records_with_cells_allyears.csv")
rec=rec[(rec.year>=2004)&(rec.year<=2024)].copy()
rec["catchment"]=rec.cell_id.map(cell_cat)  # via NSW cell membership
rec=rec[rec.catchment.notna()].copy()
plat=rec[~rec.datasetName.isin(FOCAL)]

# ---- Lunney focal records: assign by their OWN lat/lon (coverage), all years ----
recall=pd.read_csv("records_with_cells_allyears.csv")
lun=recall[recall.datasetName.isin(FOCAL)].dropna(subset=["lon","lat"]).copy()
lun["catchment"]=assign(lun.lon.values,lun.lat.values)
lun=lun[lun.catchment.notna()]
print("Lunney records in NSW catchments:",len(lun))

# ---- build per-catchment table ----
ncell=nsw.groupby("catchment").cell_id.nunique()
rows=[]
for tag in sorted(ncell.index):
    sube=eff[eff.catchment==tag]
    tot=int(sube.n_effort.sum())
    ebw={nm:int(sube[sube.win==nm].n_effort.sum()) for nm,_,_ in WINS}
    lr=int((lun.catchment==tag).sum())
    pr=int((plat.catchment==tag).sum())
    rows.append(dict(catchment=tag,group=grp(tag),n_cells=int(ncell[tag]),
                     total_effort=tot,eff_2004_2010=ebw["2004-2010"],
                     eff_2011_2017=ebw["2011-2017"],eff_2018_2024=ebw["2018-2024"],
                     lunney_records=lr,covered=int(lr>=1),platypus_records=pr))
ct=pd.DataFrame(rows).sort_values(["group","total_effort"],ascending=[True,False])
ct.to_csv("nsw_catchment_effort_coverage.csv",index=False)
print(ct.to_string(index=False))

# ---- coastal vs MDB summary ----
print("\n==== Coastal vs MDB summary ====")
g=ct.groupby("group").agg(n_catchments=("catchment","size"),n_cells=("n_cells","sum"),
    total_effort=("total_effort","sum"),lunney_records=("lunney_records","sum"),
    covered=("covered","sum"),platypus_records=("platypus_records","sum")).reset_index()
g["pct_catchments_covered"]=round(100*g.covered/g.n_catchments,1)
g["pct_total_effort"]=round(100*g.total_effort/g.total_effort.sum(),1)
g["pct_lunney"]=round(100*g.lunney_records/g.lunney_records.sum(),1)
g.to_csv("nsw_catchment_group_summary.csv",index=False)
print(g.to_string(index=False))
