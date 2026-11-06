"""A2: NSW colext headline. Build NSW detection+effort matrices (NSW cells,
detected >=2 years, 2004-2024), fit M0 & M2, derive psi trajectory + 95% CI
via the delta method on the MLE covariance (inverse numerical Hessian of the
NLL), propagated through the logit-inverse recursion by parametric Monte Carlo
draws from the asymptotic MVN of the parameters."""
import sys, json, numpy as np, pandas as pd
# Path repointed 30 Aug 2026 for the AZ26036 deposit: the previous
# hard-coded /sessions/... path was stale and made this script unrunnable
# from an archive. It now resolves from this file's own location.
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

nsw_cells = set(np.load(f"{OUT}/nsw_cells.npy").tolist())

# detection from cleaned-but-NOT-focal NSW records, 2004-2024
df = pd.read_csv(f"{OUT}/nsw_platypus_records_allyears_noLunney.csv", low_memory=False)
df = df[(df.yr >= YEAR_START) & (df.yr <= YEAR_END) & (df.cell_id.isin(nsw_cells))].copy()
df = df.drop_duplicates(subset=["lat", "lon", "yr"])
det = df.drop_duplicates(subset=["cell_id", "yr"])[["cell_id", "yr"]].copy()
ny = det.groupby("cell_id").yr.nunique()
frame = sorted(ny[ny >= 2].index.tolist())
print("NSW modelling-frame cells (det >=2 yrs):", len(frame))

ci = {c: i for i, c in enumerate(frame)}; yi = {y: j for j, y in enumerate(YEARS)}
n, T = len(frame), len(YEARS)
ymat = np.zeros((n, T))
for c, y in zip(det.cell_id, det.yr):
    if c in ci:
        ymat[ci[c], yi[y]] = 1.0

# effort restricted to NSW frame cells
ef = pd.read_csv(f"{OUT}/effort_cellyear.csv")
emat = np.zeros((n, T))
for c, y, ne in zip(ef.cell_id, ef.year, ef.n_effort):
    if c in ci and y in yi:
        emat[ci[c], yi[y]] = ne
log_eff = np.log1p(emat)
np.save(f"{OUT}/nsw_ymat.npy", ymat); np.save(f"{OUT}/nsw_logeff.npy", log_eff)
print("naive NSW psi04", round(ymat[:, 0].mean(), 3), "psi24", round(ymat[:, -1].mean(), 3))

def fit_and_ci(model, npar):
    m = fit_colext(ymat, log_eff, model)
    smv = smoothed_trajectory(m.x, ymat, log_eff, model)
    mgv = psi_trajectory(m.x)
    # numerical Hessian of NLL at MLE -> covariance
    import numdiff
    H = numdiff.hessian(lambda p: colext_nll(p, ymat, log_eff, model), m.x)
    try:
        cov = np.linalg.inv(H)
    except np.linalg.LinAlgError:
        cov = np.linalg.pinv(H)
    # parametric MC for trajectory CI
    rng = np.random.default_rng(42)
    try:
        L = np.linalg.cholesky(cov + 1e-9 * np.eye(npar))
        draws = m.x + (rng.standard_normal((4000, npar)) @ L.T)
    except np.linalg.LinAlgError:
        sd = np.sqrt(np.clip(np.diag(cov), 0, None))
        draws = m.x + rng.standard_normal((4000, npar)) * sd
    traj = np.array([psi_trajectory(d) for d in draws])
    lo = np.percentile(traj, 2.5, 0); hi = np.percentile(traj, 97.5, 0)
    # change% distribution
    chg = 100 * (traj[:, -1] - traj[:, 0]) / traj[:, 0]
    return dict(par=m.x.tolist(), nll=float(m.fun), aic=float(aic(m.fun, npar)),
                smoothed=smv.tolist(), marginal=mgv.tolist(),
                psi_lo=lo.tolist(), psi_hi=hi.tolist(),
                chg_mean=float(np.mean(chg)), chg_lo=float(np.percentile(chg, 2.5)),
                chg_hi=float(np.percentile(chg, 97.5)),
                cov=cov.tolist())

res = {}
for model, npar in [("M0", 4), ("M2", 5)]:
    res[model] = fit_and_ci(model, npar)
    r = res[model]
    print(f"{model} AIC={r['aic']:.2f} marg04={r['marginal'][0]:.3f} "
          f"marg24={r['marginal'][-1]:.3f} chg={r['chg_mean']:.1f}% "
          f"[{r['chg_lo']:.1f},{r['chg_hi']:.1f}] sm04={r['smoothed'][0]:.3f} sm24={r['smoothed'][-1]:.3f}")

json.dump(res, open(f"{OUT}/nsw_fit.json", "w"))

pd.DataFrame({"year": YEARS,
    "psi_M2_smoothed": res["M2"]["smoothed"], "psi_M2_marginal": res["M2"]["marginal"],
    "psi_M2_lo": res["M2"]["psi_lo"], "psi_M2_hi": res["M2"]["psi_hi"],
    "psi_M0_smoothed": res["M0"]["smoothed"], "psi_M0_marginal": res["M0"]["marginal"],
    "psi_naive": ymat.mean(0)}).to_csv(f"{OUT}/nsw_colext_trajectory.csv", index=False)

def row(model, npar):
    r = res[model]
    return dict(model=model, n_sites=n, npar=npar, nll=round(r["nll"], 2),
                AIC=round(r["aic"], 2),
                psi_2004=round(r["marginal"][0], 4), psi_2024=round(r["marginal"][-1], 4),
                psi_2004_smoothed=round(r["smoothed"][0], 4),
                psi_2024_smoothed=round(r["smoothed"][-1], 4),
                change_pct=round(r["chg_mean"], 1),
                change_lo=round(r["chg_lo"], 1), change_hi=round(r["chg_hi"], 1))
summ = pd.DataFrame([row("M0", 4), row("M2", 5)])
summ["dAIC"] = summ.AIC - summ.AIC.min()
summ.to_csv(f"{OUT}/nsw_model_summary.csv", index=False)
print(summ.to_string())
print("DONE fit_nsw")
