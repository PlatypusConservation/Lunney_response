"""Scale 2: per-state effort-standardised reporting rate, naive occupied cells,
effort timing. Window 2004-2024; sub-windows 04-10/11-17/18-24.
Focal-author surveys excluded from platypus counts."""
import numpy as np, pandas as pd

FOCAL = {"Dan Lunney's Community Wildlife Survey", "2019-21 Community Wildlife Survey"}
WINS = [("2004-2010",2004,2010),("2011-2017",2011,2017),("2018-2024",2018,2024)]
def win_of(y):
    for nm,a,b in WINS:
        if a<=y<=b: return nm
    return None

cells = pd.read_csv("ms_cell_state_catchment.csv")  # cell_id,lon,lat,division,state,catchment
cell_state = dict(zip(cells.cell_id, cells.state))

# ---- records ----
rec = pd.read_csv("records_with_cells_allyears.csv")
rec = rec[(rec.year>=2004)&(rec.year<=2024)].copy()
rec["state"] = rec.cell_id.map(cell_state)
rec["win"] = rec.year.apply(win_of)
plat = rec[~rec.datasetName.isin(FOCAL)].copy()   # platypus, focal excluded
print("platypus recs 2004-24 (focal excl):", len(plat), "with state:", plat.state.notna().sum())

# ---- effort ----
eff = pd.read_csv("effort_cellyear.csv")  # cell_id,year,n_effort
eff = eff[(eff.year>=2004)&(eff.year<=2024)].copy()
eff["state"] = eff.cell_id.map(cell_state)
eff["win"] = eff.year.apply(win_of)

states = ["NSW","VIC","TAS","QLD","SA"]

# ---- (1) reporting rate per state per window, rel to 2004-2010 ----
rows=[]
for st in states:
    base=None
    for nm,a,b in WINS:
        pn = ((plat.state==st)&(plat.win==nm)).sum()
        en = eff[(eff.state==st)&(eff.win==nm)].n_effort.sum()
        rate = 1000*pn/en if en>0 else np.nan
        rows.append(dict(state=st,window=nm,plat_recs=pn,effort_recs=int(en),rate_per1000=round(rate,2)))
    df=pd.DataFrame([r for r in rows if r["state"]==st])
    base=df[df.window=="2004-2010"].rate_per1000.values[0]
    for r in rows:
        if r["state"]==st:
            r["rel_2004_10"]=round(r["rate_per1000"]/base,2) if base and base>0 else np.nan
rr=pd.DataFrame(rows)
rr.to_csv("state_reporting_rate.csv",index=False)
print("\n== reporting rate =="); print(rr.to_string(index=False))

# ---- (2) naive occupied cells per state per window ----
rows=[]
ncell_state = cells.groupby("state").cell_id.nunique()
for st in states:
    ncell = int(ncell_state.get(st,0))
    for nm,a,b in WINS:
        occ = plat[(plat.state==st)&(plat.win==nm)].cell_id.nunique()
        rows.append(dict(state=st,window=nm,n_cells_state=ncell,occupied_cells=occ,
                         prop_occupied=round(occ/ncell,4) if ncell else np.nan))
oc=pd.DataFrame(rows)
# fold occupied 04-10 -> 18-24
for st in states:
    sub=oc[oc.state==st]
    base=sub[sub.window=="2004-2010"].occupied_cells.values[0]
    oc.loc[oc.state==st,"occ_fold_vs_0410"]=round(sub[sub.window=="2018-2024"].occupied_cells.values[0]/base,2) if base else np.nan
oc.to_csv("state_occupied_cells.csv",index=False)
print("\n== occupied cells =="); print(oc.to_string(index=False))

# ---- (3) effort timing per state ----
ey = eff.groupby(["state","year"]).n_effort.sum().reset_index()
ey.to_csv("state_effort_by_year.csv",index=False)
rows=[]
for st in states:
    sub=ey[ey.state==st].sort_values("year")
    tot=sub.n_effort.sum()
    # median year of cumulative effort
    cum=sub.n_effort.cumsum()
    medyr=sub[cum>=tot/2].year.min() if tot>0 else np.nan
    post2015=sub[sub.year>=2015].n_effort.sum()
    pct_post15=round(100*post2015/tot,1) if tot>0 else np.nan
    e0410=eff[(eff.state==st)&(eff.win=="2004-2010")].n_effort.sum()
    e1824=eff[(eff.state==st)&(eff.win=="2018-2024")].n_effort.sum()
    fold=round(e1824/e0410,2) if e0410>0 else np.nan
    rows.append(dict(state=st,total_effort=int(tot),median_effort_year=int(medyr) if tot>0 else None,
                     pct_effort_post2015=pct_post15,eff_0410=int(e0410),eff_1824=int(e1824),
                     effort_fold_0410_1824=fold))
et=pd.DataFrame(rows)
et.to_csv("state_effort_timing.csv",index=False)
print("\n== effort timing =="); print(et.to_string(index=False))
