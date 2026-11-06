#!/usr/bin/env python3
"""The Section S8 test statistics, on the corrected 2006-only selection.

WHY THIS SCRIPT EXISTS
----------------------
`coverage_2006_build_R2.py` produces the S8 coverage *tables* (Tables S8.1 and
S8.2 and the region summaries) but computes no test statistics.  Section S8
also quotes two chi-square tests and the ratios derived from them, and neither
was re-derivable from any deposited output.  This script supplies them, so that
every number in S8 has a script and an output file behind it.

Quantities re-derived here, with the S8 sentence each supports:

  1. Cell-coverage chi-square, all-NSW frame:
       "contingency (coastal-east covered/not = 195/37; inland-west = 159/566)
        gives chi-square = 288.3, df = 1, p = 1e-64"
     and the coverage ratios "about 3.8 times" (all-NSW) and "about 3.2 times"
     (in-range core-only).  The pooled two-survey values (316.8, 206/26,
     167/558) are computed alongside, because they are what the submitted
     version reported.
  2. Record-share chi-square:
       "the 2006 survey's eastern share of NSW records, 73.0 per cent, is not
        distinguishable from the broader ALA pool at 72.5 per cent
        (chi-square = 0.28, p = 0.60)"
     Selection, recovered and stated explicitly here because it was not
     documented anywhere: the 2006 survey records that are EITHER labelled
     stateProvince "New South Wales" OR fall in the 957-cell frame (n = 2,618);
     the comparison pool is the non-focal Atlas records inside the 957-cell
     frame (n = 6,423).  Yates-corrected chi-square, as scipy defaults to.
  3. Frame-wide coverage: 354 of 957 cells (37.0 per cent) for the 2006 survey,
     373 (39.0 per cent) on the pooled selection.
  4. The range mask: 127 inland cells removed, and the in-range inland MDB
     share of in-range NSW cells ("about 72 per cent").

East/inland classification is the piecewise-linear dividing longitude of
`spatial_coverage.py`, verbatim, as used by `coverage_2006_build_R2.py`.

Output (new file; nothing existing is overwritten):
    coverage_2006_S8_stats.csv     one row per quantity; column `value`

Run: MPLCONFIGDIR=/tmp python3 coverage_2006_S8_stats_R2.py
"""
import os
import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))

SURVEY_2006 = "Dan Lunney's Community Wildlife Survey"
SURVEY_2019 = "2019-21 Community Wildlife Survey"
FOCAL_ALL = [SURVEY_2006, SURVEY_2019]

_alat = np.array([-37.0, -35.5, -33.5, -31.5, -28.5])
_alon = np.array([148.2, 149.0, 149.8, 151.3, 152.0])


def classify(lon, lat):
    return np.where(np.asarray(lon) >= np.interp(np.asarray(lat), _alat, _alon),
                    "coastal_east", "inland_west")


recs = pd.read_csv(os.path.join(HERE, "records_with_cells_allyears.csv"),
                   low_memory=False)
cells = pd.read_csv(os.path.join(HERE, "ms_cell_state_catchment.csv"))
nsw_cells = set(int(c) for c in np.load(os.path.join(HERE, "nsw_cells.npy")).tolist())
rm = pd.read_csv(os.path.join(HERE, "range_mask_cells.csv")).set_index("cell_id")
cell_class = {int(k): str(v) for k, v in rm["class"].to_dict().items()}

inframe = cells[cells.cell_id.isin(nsw_cells)]
cell_region = {int(r.cell_id): str(classify(r.lon, r.lat)) for r in inframe.itertuples()}

r = recs.dropna(subset=["lon", "lat"]).copy()
r["reg"] = classify(r.lon.values, r.lat.values)

rows = []


def add(q, v, note):
    rows.append(dict(quantity=q, value=v, note=note))
    print("%-58s %-14s %s" % (q, v, note))


# ---- 1. cell-coverage chi-square ------------------------------------------
print("\n1. CELL COVERAGE BY REGION")
for label, sel in [("2006 survey only", r[r.datasetName == SURVEY_2006]),
                   ("pooled (both surveys)", r[r.datasetName.isin(FOCAL_ALL)])]:
    covered = set(int(c) for c in sel[sel.cell_id.isin(nsw_cells)].cell_id.unique())
    def counts(keep):
        out = {}
        for reg in ("coastal_east", "inland_west"):
            cl = [c for c in cell_region if keep(c) and cell_region[c] == reg]
            out[reg] = (sum(1 for c in cl if c in covered), len(cl))
        return out
    allnsw = counts(lambda c: True)
    core = counts(lambda c: cell_class.get(c) == "core")
    ct = np.array([[allnsw["coastal_east"][0],
                    allnsw["coastal_east"][1] - allnsw["coastal_east"][0]],
                   [allnsw["inland_west"][0],
                    allnsw["inland_west"][1] - allnsw["inland_west"][0]]])
    c2, p, dof, _ = stats.chi2_contingency(ct, correction=True)
    pe = 100 * allnsw["coastal_east"][0] / allnsw["coastal_east"][1]
    pi = 100 * allnsw["inland_west"][0] / allnsw["inland_west"][1]
    pic = 100 * core["inland_west"][0] / core["inland_west"][1]
    tag = "2006" if label.startswith("2006") else "pooled"
    add("cells covered, %s / all NSW frame" % tag,
        "%d of 957" % len(covered), "%.1f per cent" % (100 * len(covered) / 957))
    add("contingency east covered/not, %s" % tag,
        "%d/%d" % (ct[0, 0], ct[0, 1]), "%.1f per cent covered" % pe)
    add("contingency inland covered/not, %s" % tag,
        "%d/%d" % (ct[1, 0], ct[1, 1]), "%.1f per cent covered" % pi)
    add("cell-coverage chi-square (df 1), %s" % tag, "%.1f" % c2, "p = %.3g" % p)
    add("east:inland coverage ratio, all-NSW, %s" % tag, "%.2f" % (pe / pi), "")
    add("east:inland coverage ratio, in-range core only, %s" % tag,
        "%.2f" % (pe / pic), "inland core-only coverage %.1f per cent" % pic)

# ---- 2. record-share chi-square -------------------------------------------
print("\n2. RECORD SHARE, 2006 SURVEY AGAINST THE BROADER ATLAS POOL")
sel06 = r[(r.datasetName == SURVEY_2006) &
          (r.stateProvince.isin(["New South Wales"]) | r.cell_id.isin(nsw_cells))]
pool = r[(~r.datasetName.isin(FOCAL_ALL)) & (r.cell_id.isin(nsw_cells))]
ct = np.array([[(sel06.reg == "coastal_east").sum(), (sel06.reg == "inland_west").sum()],
               [(pool.reg == "coastal_east").sum(), (pool.reg == "inland_west").sum()]])
c2, p, dof, _ = stats.chi2_contingency(ct, correction=True)
add("2006 survey NSW records", "%d" % len(sel06),
    "eastern share %.1f per cent" % (100 * ct[0, 0] / len(sel06)))
add("non-focal Atlas pool, 957-cell frame", "%d" % len(pool),
    "eastern share %.1f per cent" % (100 * ct[1, 0] / len(pool)))
add("record-share chi-square (df 1)", "%.2f" % c2, "p = %.2f" % p)

# ---- 3. the range mask ----------------------------------------------------
print("\n3. THE RANGE MASK")
n_inland_all = sum(1 for c in cell_region if cell_region[c] == "inland_west")
n_inland_core = sum(1 for c in cell_region
                    if cell_region[c] == "inland_west" and cell_class.get(c) == "core")
n_east = sum(1 for c in cell_region if cell_region[c] == "coastal_east")
add("inland cells removed by the core-only mask",
    "%d" % (n_inland_all - n_inland_core), "%d -> %d" % (n_inland_all, n_inland_core))
add("inland share of in-range (core-only) NSW cells",
    "%.1f per cent" % (100 * n_inland_core / (n_inland_core + n_east)),
    "%d of %d" % (n_inland_core, n_inland_core + n_east))

out = pd.DataFrame(rows)
p_out = os.path.join(HERE, "coverage_2006_S8_stats.csv")
if os.path.exists(p_out) and os.environ.get("ALLOW_R2_OVERWRITE") != "1":
    raise SystemExit("refusing to overwrite %s" % p_out)
out.to_csv(p_out, index=False)
print("\nwrote", p_out)
