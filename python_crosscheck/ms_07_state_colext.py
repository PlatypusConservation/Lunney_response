"""Scale 2 (4): per-state colext M0/M2, context only. Frame = cells detected in
>=2 distinct years within state, focal surveys excluded. Validated engine."""
import sys, numpy as np, pandas as pd
sys.path.insert(0,".")
from common import YEARS, YEAR_START, YEAR_END, fit_colext, psi_trajectory, aic

FOCAL={"Dan Lunney's Community Wildlife Survey","2019-21 Community Wildlife Survey"}
cells=pd.read_csv("ms_cell_state_catchment.csv")
cell_state=dict(zip(cells.cell_id,cells.state))

rec=pd.read_csv("records_with_cells_allyears.csv")
rec=rec[(rec.year>=YEAR_START)&(rec.year<=YEAR_END)]
rec=rec[~rec.datasetName.isin(FOCAL)].copy()
rec["state"]=rec.cell_id.map(cell_state)
rec["yr"]=rec.year.astype(int)
det=rec.dropna(subset=["state"]).drop_duplicates(subset=["cell_id","yr"])

ef=pd.read_csv("effort_cellyear.csv"); ef["state"]=ef.cell_id.map(cell_state)
yi={y:j for j,y in enumerate(YEARS)}

def build(st):
    dd=det[det.state==st]
    ny=dd.groupby("cell_id").yr.nunique(); frame=sorted(ny[ny>=2].index.tolist())
    if not frame: return None,None,frame
    ci={c:i for i,c in enumerate(frame)}; n,T=len(frame),len(YEARS)
    ymat=np.zeros((n,T))
    for c,y in zip(dd.cell_id,dd.yr):
        if c in ci: ymat[ci[c],yi[y]]=1.0
    emat=np.zeros((n,T))
    e=ef[ef.state==st]
    for c,y,ne in zip(e.cell_id,e.year,e.n_effort):
        if c in ci and y in yi: emat[ci[c],yi[y]]=ne
    return ymat,np.log1p(emat),frame

rows=[]
for st in ["NSW","VIC","TAS","QLD","SA"]:
    ymat,logeff,frame=build(st); n=len(frame)
    if n<8:
        rows.append(dict(state=st,n_frame_cells=n,status="too_sparse",
            naive_psi04=round(float(ymat[:,0].mean()),3) if n>0 else None,
            naive_psi24=round(float(ymat[:,-1].mean()),3) if n>0 else None))
        continue
    res={}
    for model,npar in [("M0",4),("M2",5)]:
        m=fit_colext(ymat,logeff,model); mg=psi_trajectory(m.x)
        res[model]=dict(aic=aic(m.fun,npar),psi04=float(mg[0]),psi24=float(mg[-1]),
                        chg=100*(mg[-1]-mg[0])/max(mg[0],1e-6))
    best="M2" if res["M2"]["aic"]<res["M0"]["aic"] else "M0"
    rows.append(dict(state=st,n_frame_cells=n,status="fit",best=best,
        naive_psi04=round(float(ymat[:,0].mean()),3),naive_psi24=round(float(ymat[:,-1].mean()),3),
        M0_aic=round(res["M0"]["aic"],1),M2_aic=round(res["M2"]["aic"],1),
        M2_psi04=round(res["M2"]["psi04"],3),M2_psi24=round(res["M2"]["psi24"],3),
        M2_chg_pct=round(res["M2"]["chg"],1),
        M0_psi04=round(res["M0"]["psi04"],3),M0_psi24=round(res["M0"]["psi24"],3),
        M0_chg_pct=round(res["M0"]["chg"],1)))
sc=pd.DataFrame(rows)
sc.to_csv("state_colext.csv",index=False)
print(sc.to_string(index=False))
