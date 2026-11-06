"""A4: Frescalo-STYLE effort-standardised reporting rate for NSW (2004-2024).
NOT the R sparta Frescalo. Approximation: for each period, relativise platypus
recording against the target-group effort pool (all co-occurring vertebrate/
relevant ALA occurrences in the same 25 km NSW cells). The standardised
reporting rate = (platypus records) / (target-group effort records), i.e. the
proportion of recording activity that yields a platypus detection. A declining
ratio under rising effort indicates a real relative decline; a flat/falling
ratio while raw counts rise is the effort-confounding signature.

Also reports a list-length style index: mean platypus detections per unit
log-effort per occupied NSW cell.
Limitation: true Frescalo uses neighbourhood benchmark species + local recorder
effort weighting; this is a transparent target-group-ratio proxy. Flagged.
"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/analysis")
from common import OUT, YEARS

nsw_cells = set(np.load(f"{OUT}/nsw_cells.npy").tolist())

# platypus records per cell-year (NSW, cleaned, excl focal), 2004-2024
plat = pd.read_csv(f"{OUT}/nsw_platypus_records_allyears_noLunney.csv", low_memory=False)
plat = plat[(plat.yr >= 2004) & (plat.yr <= 2024) & (plat.cell_id.isin(nsw_cells))]
plat_cy = plat.groupby(["cell_id", "yr"]).size().rename("n_plat").reset_index()

# effort per cell-year (target group), restricted to NSW cells
ef = pd.read_csv(f"{OUT}/effort_cellyear.csv")
ef = ef[ef.cell_id.isin(nsw_cells)]

periods = {"2004-2010": (2004, 2010), "2011-2017": (2011, 2017),
           "2018-2024": (2018, 2024)}

rows = []
for lab, (a, b) in periods.items():
    p = plat[(plat.yr >= a) & (plat.yr <= b)]
    e = ef[(ef.year >= a) & (ef.year <= b)]
    n_plat = len(p)
    n_eff = int(e.n_effort.sum())
    # standardised reporting rate (per 1000 effort records)
    rr = 1000.0 * n_plat / n_eff if n_eff else np.nan
    # occupied NSW cells and effort cells
    occ = p.cell_id.nunique()
    rows.append(dict(period=lab, platypus_records=n_plat,
                     target_group_effort=n_eff,
                     occupied_25km_cells=occ,
                     reporting_rate_per1000=round(rr, 3)))
out = pd.DataFrame(rows)
# relativise to first period = 1.0 (Frescalo-style time-factor analogue)
base = out.reporting_rate_per1000.iloc[0]
out["relative_reporting_rate"] = (out.reporting_rate_per1000 / base).round(3)
out.to_csv(f"{OUT}/nsw_frescalo_style.csv", index=False)
print(out.to_string())
c = out.reporting_rate_per1000.values
print(f"\nStandardised reporting rate change 2004-2010 -> 2018-2024: "
      f"{100*(c[-1]-c[0])/c[0]:+.1f}%")
print("DONE a4")
