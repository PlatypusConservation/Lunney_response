"""Task 1: frame-selection sensitivity. Re-fit M2 (p~log_effort, constant
dynamics) for the NATIONAL and NSW frames under four frame-definition rules.
Reports n cells, psi(2004), psi(2024), %change for each (marginal & smoothed)."""
import sys, json, time
import numpy as np, pandas as pd
# Path repointed 30 Aug 2026 for the AZ26036 deposit: the previous
# hard-coded /sessions/... path was stale and made this script unrunnable
# from an archive. It now resolves from this file's own location.
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rob_common import build_matrices, fit_change, ANA

OUTJSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_rob_frame_sensitivity.json")

# --- detection sources ---
nat_det = pd.read_csv(f"{ANA}/records_with_cells_allyears.csv", low_memory=False)
nat_det = nat_det[["cell_id", "yr"]].copy()

nsw_cells = set(np.load(f"{ANA}/nsw_cells.npy").tolist())
nsw_det = pd.read_csv(f"{ANA}/nsw_platypus_records_allyears_noLunney.csv", low_memory=False)
nsw_det = nsw_det[["cell_id", "yr"]].copy()

effort = pd.read_csv(f"{ANA}/effort_cellyear.csv")

RULES = [("ge1", ">=1 detection-year"),
         ("ge2", ">=2 detection-years (current)"),
         ("ge3", ">=3 detection-years"),
         ("early", "early-window 2004-2010 fixed")]

results = {"national": [], "nsw": []}

def run(label, det, subset):
    rows = []
    for rule, desc in RULES:
        t0 = time.time()
        ymat, log_eff, frame = build_matrices(det, effort, rule, cell_subset=subset)
        n = len(frame)
        fit = fit_change(ymat, log_eff, "M2")
        naive04 = float(ymat[:, 0].mean()); naive24 = float(ymat[:, -1].mean())
        row = dict(scope=label, rule=rule, desc=desc, n_cells=n,
                   naive04=naive04, naive24=naive24,
                   marg04=fit["marg04"], marg24=fit["marg24"], chg_marg=fit["chg_marg"],
                   sm04=fit["sm04"], sm24=fit["sm24"], chg_sm=fit["chg_sm"],
                   aic=fit["aic"], par=fit["par"])
        rows.append(row)
        print(f"[{label}] {rule:6s} n={n:4d}  marg {fit['marg04']:.3f}->{fit['marg24']:.3f} "
              f"({fit['chg_marg']:+.1f}%)  sm {fit['sm04']:.3f}->{fit['sm24']:.3f} "
              f"({fit['chg_sm']:+.1f}%)  {time.time()-t0:.1f}s", flush=True)
    return rows

results["national"] = run("national", nat_det, None)
results["nsw"] = run("nsw", nsw_det, nsw_cells)

json.dump(results, open(OUTJSON, "w"), indent=2)
print("SAVED", OUTJSON, flush=True)
print("DONE_T1", flush=True)
