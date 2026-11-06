"""National Metric 1: colext M0/M2 occupancy per drainage division, 2004-2024,
validated engine. Frame = cells detected in >=2 distinct years within division."""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0,".")
from common import (OUT, YEARS, YEAR_START, YEAR_END, fit_colext, colext_nll,
                    smoothed_trajectory, psi_trajectory, aic)
import numdiff

lut=pd.read_csv(f"{OUT}/national_cell_divisions.csv")
cell_div=dict(zip(lut.cell_id,lut.division))

det=pd.read_csv(f"{OUT}/national_records_divisions.csv")
det=det[(det.yr>=YEAR_START)&(det.yr<=YEAR_END)].drop_duplicates(subset=["cell_id","yr"]).copy()

ef=pd.read_csv(f"{OUT}/effort_cellyear.csv")
ef["division"]=ef.cell_id.map(cell_div).fillna("Unassigned")

def dfilter(s,d):
    if d=="National (all divs)": return s!="Unassigned"
    return s==d

def build(d):
    dd=det[dfilter(det.division,d)]
    ny=dd.groupby("cell_id").yr.nunique()
    frame=sorted(ny[ny>=2].index.tolist())
    if not frame: return None,None,frame
    ci={c:i for i,c in enumerate(frame)}; yi={y:j for j,y in enumerate(YEARS)}
    n,T=len(frame),len(YEARS)
    ymat=np.zeros((n,T))
    for c,y in zip(dd.cell_id,dd.yr):
        if c in ci: ymat[ci[c],yi[y]]=1.0
    emat=np.zeros((n,T))
    e=ef[dfilter(ef.division,d)]
    for c,y,ne in zip(e.cell_id,e.year,e.n_effort):
        if c in ci and y in yi: emat[ci[c],yi[y]]=ne
    return ymat,np.log1p(emat),frame

def fit_div(d):
    ymat,logeff,frame=build(d)
    n=len(frame); rec=dict(division=d,n_frame_cells=n)
    if n<8:
        rec["status"]="too_sparse"
        rec["naive_psi04"]=round(float(ymat[:,0].mean()),3) if n>0 else None
        rec["naive_psi24"]=round(float(ymat[:,-1].mean()),3) if n>0 else None
        return rec,None
    res={}
    for model,npar in [("M0",4),("M2",5)]:
        m=fit_colext(ymat,logeff,model)
        mg=psi_trajectory(m.x)
        H=numdiff.hessian(lambda p: colext_nll(p,ymat,logeff,model),m.x)
        try: cov=np.linalg.inv(H)
        except np.linalg.LinAlgError: cov=np.linalg.pinv(H)
        rng=np.random.default_rng(42)
        try:
            L=np.linalg.cholesky(cov+1e-9*np.eye(npar))
            draws=m.x+rng.standard_normal((4000,npar))@L.T
        except np.linalg.LinAlgError:
            sd=np.sqrt(np.clip(np.diag(cov),0,None))
            draws=m.x+rng.standard_normal((4000,npar))*sd
        traj=np.array([psi_trajectory(dr) for dr in draws])
        chg=100*(traj[:,-1]-traj[:,0])/np.clip(traj[:,0],1e-6,None)
        res[model]=dict(par=m.x.tolist(),nll=float(m.fun),aic=float(aic(m.fun,npar)),
            marg=mg.tolist(),psi04=float(mg[0]),psi24=float(mg[-1]),
            chg=float(np.median(chg)),chg_lo=float(np.percentile(chg,2.5)),
            chg_hi=float(np.percentile(chg,97.5)))
    best="M2" if res["M2"]["aic"]<res["M0"]["aic"] else "M0"
    rec.update(status="fit",best=best,
        dAIC_M0_minus_M2=round(res["M0"]["aic"]-res["M2"]["aic"],2),
        naive_psi04=round(float(ymat[:,0].mean()),3),
        naive_psi24=round(float(ymat[:,-1].mean()),3))
    for model in ["M0","M2"]:
        r=res[model]
        rec[f"{model}_aic"]=round(r["aic"],2)
        rec[f"{model}_psi04"]=round(r["psi04"],3); rec[f"{model}_psi24"]=round(r["psi24"],3)
        rec[f"{model}_chg"]=round(r["chg"],1)
        rec[f"{model}_chg_lo"]=round(r["chg_lo"],1); rec[f"{model}_chg_hi"]=round(r["chg_hi"],1)
    return rec,res

DIVS=["Carpentaria Coast","Murray-Darling Basin","North East Coast",
      "South Australian Gulf","South East Coast (NSW)",
      "South East Coast (Victoria)","Tasmania","National (all divs)"]
summary=[]; traj={}
for d in DIVS:
    rec,res=fit_div(d); summary.append(rec)
    if res: traj[d]={m:res[m]["marg"] for m in res}
    s=rec.get("status")
    if s=="fit":
        print(f"{d:30s} n={rec['n_frame_cells']:3d} best={rec['best']} "
              f"dAIC={rec['dAIC_M0_minus_M2']:6.1f} M2 psi {rec['M2_psi04']}->{rec['M2_psi24']} "
              f"chg={rec['M2_chg']}% [{rec['M2_chg_lo']},{rec['M2_chg_hi']}]")
    else:
        print(f"{d:30s} n={rec['n_frame_cells']:3d} TOO SPARSE naive {rec['naive_psi04']}->{rec['naive_psi24']}")
pd.DataFrame(summary).to_csv(f"{OUT}/national_division_colext.csv",index=False)
json.dump(traj,open(f"{OUT}/_nat_basin_traj.json","w"))
print("saved national_division_colext.csv")
