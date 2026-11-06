"""Validation: reproduce published AU-wide M0/M2 colext result."""
import sys, numpy as np, pandas as pd
# Path repointed 30 Aug 2026 for the AZ26036 deposit: the previous
# hard-coded /sessions/... path was stale and made this script unrunnable
# from an archive. It now resolves from this file's own location.
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

df = pd.read_csv(f"{OUT}/records_with_cells_allyears.csv", low_memory=False)
df = df[(df.yr >= YEAR_START) & (df.yr <= YEAR_END) & (df.cell_id > 0)].copy()

# distinct (lat, lon, year) de-dup as in qmd, then distinct cell-year detection
df = df.drop_duplicates(subset=["lat", "lon", "yr"])
det = df.drop_duplicates(subset=["cell_id", "yr"])[["cell_id", "yr"]].copy()
det["detected"] = 1

# modelling frame: cells detected in >= 2 distinct years
ny = det.groupby("cell_id").yr.nunique()
frame_cells = sorted(ny[ny >= 2].index.tolist())
print("national modelling-frame cells:", len(frame_cells))

ci = {c: i for i, c in enumerate(frame_cells)}
yi = {y: j for j, y in enumerate(YEARS)}
n, T = len(frame_cells), len(YEARS)

ymat = np.zeros((n, T), dtype=float)
for c, y in zip(det.cell_id, det.yr):
    if c in ci:
        ymat[ci[c], yi[y]] = 1.0

# effort matrix -> log1p
ef = pd.read_csv(f"{OUT}/effort_cellyear.csv")
emat = np.zeros((n, T), dtype=float)
for c, y, ne in zip(ef.cell_id, ef.year, ef.n_effort):
    if c in ci and y in yi:
        emat[ci[c], yi[y]] = ne
log_eff = np.log1p(emat)

np.save(f"{OUT}/nat_ymat.npy", ymat)
np.save(f"{OUT}/nat_logeff.npy", log_eff)
np.save(f"{OUT}/nat_framecells.npy", np.array(frame_cells))

# fit
m0 = fit_colext(ymat, log_eff, "M0", verbose=True)
m2 = fit_colext(ymat, log_eff, "M2", verbose=True)
aic0 = aic(m0.fun, 4); aic2 = aic(m2.fun, 5)
tr0 = psi_trajectory(m0.x); tr2 = psi_trajectory(m2.x)

print(f"\nM0 AIC={aic0:.2f}  M2 AIC={aic2:.2f}  dAIC(M0-M2)={aic0-aic2:.2f}")
print(f"M2 marginal psi(2004)={tr2[0]:.3f} psi(2024)={tr2[-1]:.3f} d={100*(tr2[-1]-tr2[0])/tr2[0]:.1f}%")
print(f"M0 marginal psi(2004)={tr0[0]:.3f} psi(2024)={tr0[-1]:.3f}")
print("M2 params (psi1,gam,eps,a,b) logit:", np.round(m2.x,3))
print("naive psi(2004)", ymat[:,0].mean(), "psi(2024)", ymat[:,-1].mean())

pd.DataFrame({"year": YEARS, "psi_M2_marginal": tr2, "psi_M0_marginal": tr0,
              "psi_naive": ymat.mean(0)}).to_csv(f"{OUT}/validation_trajectory.csv", index=False)
pd.DataFrame({"model": ["M0", "M2"], "npar": [4, 5],
              "nll": [m0.fun, m2.fun], "AIC": [aic0, aic2]}).to_csv(
              f"{OUT}/validation_aic.csv", index=False)
print("DONE validation")
