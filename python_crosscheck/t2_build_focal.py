"""Task 2 prep: build & save detection/effort matrices for the THREE focal fits
under the CURRENT (>=2 detection-year) frame; fit M2; store asymptotic CI."""
import sys, json
import numpy as np, pandas as pd
# Path repointed 30 Aug 2026 for the AZ26036 deposit: the previous
# hard-coded /sessions/... path was stale and made this script unrunnable
# from an archive. It now resolves from this file's own location.
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rob_common import build_matrices, fit_change, ANA
sys.path.insert(0, ANA)
from common import colext_nll, psi_trajectory, fit_colext, aic, smoothed_trajectory, YEARS
import numdiff

effort = pd.read_csv(f"{ANA}/effort_cellyear.csv")
nat_det = pd.read_csv(f"{ANA}/records_with_cells_allyears.csv", low_memory=False)[["cell_id", "yr"]]
y_nat, e_nat, f_nat = build_matrices(nat_det, effort, "ge2", cell_subset=None)
nsw_cells = set(np.load(f"{ANA}/nsw_cells.npy").tolist())
nsw_det = pd.read_csv(f"{ANA}/nsw_platypus_records_allyears_noLunney.csv", low_memory=False)[["cell_id", "yr"]]
y_nsw, e_nsw, f_nsw = build_matrices(nsw_det, effort, "ge2", cell_subset=nsw_cells)
lut = pd.read_csv(f"{ANA}/national_cell_divisions.csv")
secvic_cells = set(lut.loc[lut.division == "South East Coast (Victoria)", "cell_id"].astype(int).tolist())
y_sec, e_sec, f_sec = build_matrices(nat_det, effort, "ge2", cell_subset=secvic_cells)

for nm, y, e, f in [("national", y_nat, e_nat, f_nat), ("nsw", y_nsw, e_nsw, f_nsw), ("secvic", y_sec, e_sec, f_sec)]:
    np.save(f"{ANA}/_rob_{nm}_y.npy", y); np.save(f"{ANA}/_rob_{nm}_e.npy", e)
    np.save(f"{ANA}/_rob_{nm}_frame.npy", np.array(f))
    print(f"{nm}: n={len(f)} cells, y{y.shape}")

def asymp(y, e, model="M2", npar=5, nmc=4000):
    m = fit_colext(y, e, model)
    mg = psi_trajectory(m.x); sm = smoothed_trajectory(m.x, y, e, model)
    H = numdiff.hessian(lambda p: colext_nll(p, y, e, model), m.x)
    try: cov = np.linalg.inv(H)
    except np.linalg.LinAlgError: cov = np.linalg.pinv(H)
    rng = np.random.default_rng(42)
    try:
        L = np.linalg.cholesky(cov + 1e-9 * np.eye(npar)); draws = m.x + rng.standard_normal((nmc, npar)) @ L.T
    except np.linalg.LinAlgError:
        sd = np.sqrt(np.clip(np.diag(cov), 0, None)); draws = m.x + rng.standard_normal((nmc, npar)) * sd
    traj = np.array([psi_trajectory(d) for d in draws])
    chg = 100 * (traj[:, -1] - traj[:, 0]) / np.clip(traj[:, 0], 1e-6, None)
    return dict(par=m.x.tolist(), aic=float(aic(m.fun, npar)),
                marg04=float(mg[0]), marg24=float(mg[-1]), sm04=float(sm[0]), sm24=float(sm[-1]),
                chg_marg=float(100*(mg[-1]-mg[0])/mg[0]), chg_sm=float(100*(sm[-1]-sm[0])/sm[0]),
                asymp_chg_med=float(np.median(chg)), asymp_chg_lo=float(np.percentile(chg, 2.5)),
                asymp_chg_hi=float(np.percentile(chg, 97.5)),
                asymp_psi04_lo=float(np.percentile(traj[:,0],2.5)), asymp_psi04_hi=float(np.percentile(traj[:,0],97.5)),
                asymp_psi24_lo=float(np.percentile(traj[:,-1],2.5)), asymp_psi24_hi=float(np.percentile(traj[:,-1],97.5)))

out = {}
for nm, y, e in [("national", y_nat, e_nat), ("nsw", y_nsw, e_nsw), ("secvic", y_sec, e_sec)]:
    out[nm] = asymp(y, e); r = out[nm]
    print(f"{nm}: marg {r['marg04']:.3f}->{r['marg24']:.3f} chg_marg {r['chg_marg']:+.1f}% "
          f"asympCI[{r['asymp_chg_lo']:+.1f},{r['asymp_chg_hi']:+.1f}]  sm {r['sm04']:.3f}->{r['sm24']:.3f} chg_sm {r['chg_sm']:+.1f}%", flush=True)
json.dump(out, open(f"{ANA}/_rob_focal_point.json", "w"), indent=2)
print("DONE_T2_BUILD", flush=True)
