"""Metric 1: effort-corrected occupancy (colext M0/M2) per region, 2004-2024,
using the VALIDATED engine. Frame = cells detected in >=2 distinct years within
the region. Build matrices, fit, derive psi traj + 95% CI via parametric MC."""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, ".")
from common import (OUT, YEARS, YEAR_START, YEAR_END, fit_colext, colext_nll,
                    smoothed_trajectory, psi_trajectory, aic)
import numdiff

lut = pd.read_csv(f"{OUT}/nsw_cell_basins.csv")
cell_region = dict(zip(lut.cell_id, lut.region))
nsw_cells = set(lut.cell_id)

det = pd.read_csv(f"{OUT}/nsw_records_basins.csv")
det = det[(det.yr>=YEAR_START)&(det.yr<=YEAR_END)].copy()
det = det.drop_duplicates(subset=["cell_id","yr"])

ef = pd.read_csv(f"{OUT}/effort_cellyear.csv")
ef = ef[ef.cell_id.isin(nsw_cells)].copy()
ef["region"] = ef.cell_id.map(cell_region)

def regfilter(s, reg):
    if reg=="MDB-all": return s.isin(["MDB-North","MDB-South"])
    if reg=="NSW-all": return s.notna()
    return s==reg

def build(reg):
    d = det[regfilter(det.region, reg)]
    ny = d.groupby("cell_id").yr.nunique()
    frame = sorted(ny[ny>=2].index.tolist())
    if len(frame)==0: return None,None,frame
    ci = {c:i for i,c in enumerate(frame)}; yi={y:j for j,y in enumerate(YEARS)}
    n,T = len(frame), len(YEARS)
    ymat = np.zeros((n,T))
    for c,y in zip(d.cell_id, d.yr):
        if c in ci: ymat[ci[c], yi[y]] = 1.0
    emat = np.zeros((n,T))
    e = ef[regfilter(ef.region, reg)]
    for c,y,ne in zip(e.cell_id, e.year, e.n_effort):
        if c in ci and y in yi: emat[ci[c], yi[y]] = ne
    return ymat, np.log1p(emat), frame

def fit_region(reg):
    ymat, logeff, frame = build(reg)
    n = len(frame)
    rec = dict(region=reg, n_frame_cells=n)
    if n < 8:
        rec["status"] = "too_sparse"
        rec["naive_psi04"] = round(float(ymat[:,0].mean()),3) if n>0 else None
        rec["naive_psi24"] = round(float(ymat[:,-1].mean()),3) if n>0 else None
        return rec, None
    res = {}
    for model,npar in [("M0",4),("M2",5)]:
        m = fit_colext(ymat, logeff, model)
        mg = psi_trajectory(m.x); sm = smoothed_trajectory(m.x, ymat, logeff, model)
        H = numdiff.hessian(lambda p: colext_nll(p,ymat,logeff,model), m.x)
        try: cov = np.linalg.inv(H)
        except np.linalg.LinAlgError: cov = np.linalg.pinv(H)
        rng = np.random.default_rng(42)
        try:
            L = np.linalg.cholesky(cov + 1e-9*np.eye(npar))
            draws = m.x + rng.standard_normal((4000,npar)) @ L.T
        except np.linalg.LinAlgError:
            sd = np.sqrt(np.clip(np.diag(cov),0,None))
            draws = m.x + rng.standard_normal((4000,npar))*sd
        traj = np.array([psi_trajectory(d) for d in draws])
        chg = 100*(traj[:,-1]-traj[:,0])/np.clip(traj[:,0],1e-6,None)
        res[model] = dict(par=m.x.tolist(), nll=float(m.fun), aic=float(aic(m.fun,npar)),
            marg=mg.tolist(), sm=sm.tolist(),
            psi04=float(mg[0]), psi24=float(mg[-1]),
            chg=float(np.median(chg)), chg_lo=float(np.percentile(chg,2.5)),
            chg_hi=float(np.percentile(chg,97.5)))
    best = "M2" if res["M2"]["aic"] < res["M0"]["aic"] else "M0"
    rec.update(status="fit", best=best, dAIC_M0_minus_M2=round(res["M0"]["aic"]-res["M2"]["aic"],2),
        naive_psi04=round(float(ymat[:,0].mean()),3), naive_psi24=round(float(ymat[:,-1].mean()),3))
    for model in ["M0","M2"]:
        r=res[model]
        rec[f"{model}_aic"]=round(r["aic"],2)
        rec[f"{model}_psi04"]=round(r["psi04"],3); rec[f"{model}_psi24"]=round(r["psi24"],3)
        rec[f"{model}_chg"]=round(r["chg"],1); rec[f"{model}_chg_lo"]=round(r["chg_lo"],1)
        rec[f"{model}_chg_hi"]=round(r["chg_hi"],1)
    return rec, res

REGIONS = ["Coastal","MDB-North","MDB-South","MDB-all","NSW-all"]
summary=[]; traj_store={}
for reg in REGIONS:
    rec, res = fit_region(reg)
    summary.append(rec)
    if res is not None: traj_store[reg]={m:{"marg":res[m]["marg"],"sm":res[m]["sm"]} for m in res}
    print(reg, "n=",rec["n_frame_cells"], rec.get("status"),
          ("best="+rec.get("best","-")) if rec.get("status")=="fit" else "",
          ("M2 psi04={} psi24={} chg={}% [{},{}]".format(
            rec.get("M2_psi04"),rec.get("M2_psi24"),rec.get("M2_chg"),
            rec.get("M2_chg_lo"),rec.get("M2_chg_hi")) if rec.get("status")=="fit" else
            "naive psi04={} psi24={}".format(rec.get("naive_psi04"),rec.get("naive_psi24"))))

pd.DataFrame(summary).to_csv(f"{OUT}/basin_colext_summary.csv", index=False)
json.dump(traj_store, open(f"{OUT}/_basin_traj.json","w"))
print("\nsaved basin_colext_summary.csv")
