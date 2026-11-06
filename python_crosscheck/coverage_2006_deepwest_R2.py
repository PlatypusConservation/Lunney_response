#!/usr/bin/env python3
"""Deep inland west (< 146 deg E) record count for Supplementary Section S8.

WHY THIS SCRIPT EXISTS
----------------------
Supplementary Section S8 states that "the deep inland west (< 146 deg E) holds
eight 2006 survey records within the in-range frame".  Pre-submission
verification (RESULT_verification.md, item C10) could not re-derive that number
from any deposited output: `coverage_2006_console.txt` carries every other S8
coverage figure but no longitude split, and no script in the deposit applied
one.  This script supplies the missing derivation, and writes it to a CSV so
the claim is checkable against a named file and a named column.

DEFINITION (the one used by the earlier, undeposited derivation, recovered from
analysis/RANGEMASK_RESULTS.md and reproduced here exactly)
------------------------------------------------------------------------------
A record counts if all three hold:
  1. it belongs to the 2006 community wildlife survey deposit, i.e.
       datasetName == "Dan Lunney's Community Wildlife Survey"
     -- the corrected, 2006-only selection of coverage_2006_build_R2.py, which
     drops the 810 records of the 2019-21 Community Wildlife Survey that
     postdate the 1987-2006 comparison entirely;
  2. its longitude is west of 146 deg E (lon < 146.0);
  3. its cell falls inside the 957-cell New South Wales modelling frame
     (nsw_cells.npy) AND that cell is in range, i.e. its class in
     range_mask_cells.csv is not "excluded".

The published (pooled two-survey) selection is computed alongside, because the
figure that appeared in the submitted Supplementary -- nine records -- was
computed on that pooled selection.  A 145 deg E variant is reported as a
sensitivity only; it is not quoted anywhere in the manuscript.

Outputs (new files; nothing existing is overwritten):
    coverage_2006_deepwest_146E.csv      one row per (selection, threshold,
                                         frame stage); column `n_records` is
                                         the quantity S8 quotes
    coverage_2006_deepwest_records.csv   the eight records themselves, so the
                                         count can be inspected record by record

Run: MPLCONFIGDIR=/tmp python3 coverage_2006_deepwest_R2.py
"""
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))

SURVEY_2006 = "Dan Lunney's Community Wildlife Survey"
SURVEY_2019 = "2019-21 Community Wildlife Survey"
FOCAL_ALL = [SURVEY_2006, SURVEY_2019]
THRESHOLDS = [146.0, 145.0]

recs = pd.read_csv(os.path.join(HERE, "records_with_cells_allyears.csv"),
                   low_memory=False)
nsw_cells = set(int(c) for c in np.load(os.path.join(HERE, "nsw_cells.npy")).tolist())
rm = pd.read_csv(os.path.join(HERE, "range_mask_cells.csv")).set_index("cell_id")
cell_class = {int(k): str(v) for k, v in rm["class"].to_dict().items()}

print("frame cells in nsw_cells.npy      : %d" % len(nsw_cells))
print("cells classified in range_mask    : %d (core %d, marginal %d, excluded %d)"
      % (len(cell_class),
         sum(1 for v in cell_class.values() if v == "core"),
         sum(1 for v in cell_class.values() if v == "marginal"),
         sum(1 for v in cell_class.values() if v == "excluded")))

selections = [
    ("2006 survey only (corrected)", recs[recs.datasetName == SURVEY_2006]),
    ("published pooled (both surveys)", recs[recs.datasetName.isin(FOCAL_ALL)]),
]

rows = []
kept = None
for label, sel in selections:
    sel = sel.dropna(subset=["lon", "lat"]).copy()
    for thr in THRESHOLDS:
        west = sel[sel.lon < thr]
        inframe = west[west.cell_id.isin(nsw_cells)]
        inrange = inframe[[cell_class.get(int(c)) != "excluded"
                           for c in inframe.cell_id]]
        core = inframe[[cell_class.get(int(c)) == "core"
                        for c in inframe.cell_id]]
        for stage, df in [("all NSW records", west),
                          ("in the 957-cell frame", inframe),
                          ("in frame AND in range (S8 definition)", inrange),
                          ("in frame AND core only", core)]:
            rows.append(dict(selection=label, lon_threshold_degE=thr,
                             frame_stage=stage, n_records=len(df),
                             n_cells=df.cell_id.nunique()))
        if label.startswith("2006") and thr == 146.0:
            kept = inrange.copy()

out = pd.DataFrame(rows)
print("\nDEEP INLAND WEST RECORD COUNTS")
print(out.to_string(index=False))

hdr = out[(out.selection.str.startswith("2006")) &
          (out.lon_threshold_degE == 146.0) &
          (out.frame_stage.str.startswith("in frame AND in range"))]
pub = out[(out.selection.str.startswith("published")) &
          (out.lon_threshold_degE == 146.0) &
          (out.frame_stage.str.startswith("in frame AND in range"))]
n06 = int(hdr.n_records.iloc[0])
npub = int(pub.n_records.iloc[0])
print("\nS8 HEADLINE: the deep inland west (< 146 deg E) holds %d 2006 survey "
      "records within the in-range frame." % n06)
print("             (published pooled two-survey selection gave %d; the "
      "difference is the %d records of the 2019-21 deposit.)"
      % (npub, npub - n06))
print("             S8 says 'eight': %s" % ("MATCHES" if n06 == 8 else "DOES NOT MATCH"))

kept = kept.sort_values("lon")
kept = kept[["datasetName", "eventDate", "year", "stateProvince",
             "lat", "lon", "cell_id"]]
kept["mask_class"] = [cell_class.get(int(c)) for c in kept.cell_id]
print("\nTHE %d RECORDS" % len(kept))
print(kept.to_string(index=False))

for fn, df in [("coverage_2006_deepwest_146E.csv", out),
               ("coverage_2006_deepwest_records.csv", kept)]:
    p = os.path.join(HERE, fn)
    if os.path.exists(p) and os.environ.get("ALLOW_R2_OVERWRITE") != "1":
        raise SystemExit("refusing to overwrite %s" % p)
    df.to_csv(p, index=False)
    print("wrote", p)
