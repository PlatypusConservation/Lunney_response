"""Task 2: nonparametric block bootstrap that resamples whole CELLS (entire
detection+effort histories) with replacement, refits M2, recomputes %change
and psi endpoints. Runs in time-bounded chunks; appends one JSON line per
replicate to _rob_boot_<scope>.jsonl so progress survives the 45s shell cap.

Usage: python3 t2_bootstrap.py <scope> <n_target> <wall_seconds>
  scope in {national, nsw, secvic}
"""
import sys, json, time, os
import numpy as np
# Path repointed 30 Aug 2026 for the AZ26036 deposit: the previous
# hard-coded /sessions/... path was stale and made this script unrunnable
# from an archive. It now resolves from this file's own location.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rob_common import ANA
sys.path.insert(0, ANA)
from common import fit_colext, psi_trajectory, smoothed_trajectory

scope = sys.argv[1]
n_target = int(sys.argv[2])
wall = float(sys.argv[3]) if len(sys.argv) > 3 else 40.0

y = np.load(f"{ANA}/_rob_{scope}_y.npy")
e = np.load(f"{ANA}/_rob_{scope}_e.npy")
n_cells = y.shape[0]
jl = f"{ANA}/_rob_boot_{scope}.jsonl"

done = 0
if os.path.exists(jl):
    with open(jl) as fh:
        done = sum(1 for _ in fh)
print(f"scope={scope} cells={n_cells} already_done={done} target={n_target}", flush=True)

t0 = time.time()
made = 0
with open(jl, "a") as fh:
    while done + made < n_target and (time.time() - t0) < wall:
        rep = done + made
        rng = np.random.default_rng(10000 + rep)  # deterministic per-replicate
        idx = rng.integers(0, n_cells, size=n_cells)  # resample cells w/ replacement
        yb = y[idx]; eb = e[idx]
        try:
            m = fit_colext(yb, eb, "M2")
            mg = psi_trajectory(m.x)
            sm = smoothed_trajectory(m.x, yb, eb, "M2")
            rec = dict(rep=rep,
                       marg04=float(mg[0]), marg24=float(mg[-1]),
                       sm04=float(sm[0]), sm24=float(sm[-1]),
                       chg_marg=float(100*(mg[-1]-mg[0])/mg[0]),
                       chg_sm=float(100*(sm[-1]-sm[0])/sm[0]),
                       nll=float(m.fun), ok=True)
        except Exception as ex:
            rec = dict(rep=rep, ok=False, err=str(ex)[:80])
        fh.write(json.dumps(rec) + "\n"); fh.flush()
        made += 1
print(f"made {made} this call; total now {done+made}; elapsed {time.time()-t0:.1f}s", flush=True)
