import sys, time, numpy as np, pandas as pd, json
# Path repointed 30 Aug 2026 for the AZ26036 deposit: the previous
# hard-coded /sessions/... path was stale and made this script unrunnable
# from an archive. It now resolves from this file's own location.
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

y = np.load(f"{OUT}/nat_ymat.npy"); e = np.load(f"{OUT}/nat_logeff.npy")
print("frame", y.shape, flush=True)

res = {}
for model, npar in [("M0", 4), ("M2", 5)]:
    t0 = time.time()
    m = fit_colext(y, e, model, verbose=True)
    sm = smoothed_trajectory(m.x, y, e, model)
    mg = psi_trajectory(m.x)
    res[model] = dict(par=m.x.tolist(), nll=float(m.fun), aic=float(aic(m.fun, npar)),
                      smoothed=sm.tolist(), marginal=mg.tolist())
    print(f"{model} done in {time.time()-t0:.1f}s AIC={aic(m.fun,npar):.2f} "
          f"sm04={sm[0]:.3f} sm24={sm[-1]:.3f} d={100*(sm[-1]-sm[0])/sm[0]:.1f}%", flush=True)

json.dump(res, open(f"{OUT}/nat_fit.json", "w"))
df = pd.DataFrame({"year": YEARS,
                   "psi_M2_smoothed": res["M2"]["smoothed"],
                   "psi_M0_smoothed": res["M0"]["smoothed"],
                   "psi_M2_marginal": res["M2"]["marginal"],
                   "psi_naive": y.mean(0)})
df.to_csv(f"{OUT}/validation_trajectory.csv", index=False)
pd.DataFrame({"model": ["M0", "M2"], "npar": [4, 5],
              "nll": [res["M0"]["nll"], res["M2"]["nll"]],
              "AIC": [res["M0"]["aic"], res["M2"]["aic"]]}).to_csv(
              f"{OUT}/validation_aic.csv", index=False)
print("DONE_FIT_NATIONAL", flush=True)
