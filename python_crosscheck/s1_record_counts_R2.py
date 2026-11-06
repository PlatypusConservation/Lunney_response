#!/usr/bin/env python3
"""The Section S1 record counts, re-derived from the deposited records file.

WHY THIS SCRIPT EXISTS
----------------------
Supplementary Section S1 quotes a set of descriptive counts -- the national
total, what the focal-author exclusion removes, the sizes of the two survey
deposits, how many of the larger deposit are undated, Tom Grant's retained
BioNet records, and the range-mask class counts -- none of which had a
producing script in the deposit.  They are all one-line derivations from
`records_with_cells_allyears.csv` and `range_mask_cells.csv`, and this script
performs them so that the section is checkable rather than merely plausible.

The New South Wales membership rule is stated explicitly because it was not
documented anywhere and two plausible readings give different answers: a record
counts as New South Wales if its `stateProvince` is "New South Wales" OR its
cell belongs to the 957-cell New South Wales frame (`nsw_cells.npy`).  That
rule, and only that rule, gives the 3,428 of Section S1 (stateProvince alone
gives 3,416; frame membership alone gives 3,356).  It is the same rule used for
the record-share comparison in `coverage_2006_S8_stats_R2.py`.

Output (new file; nothing existing is overwritten):
    s1_record_counts.csv    one row per quantity; column `value`

Run: MPLCONFIGDIR=/tmp python3 s1_record_counts_R2.py
"""
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SURVEY_2006 = "Dan Lunney's Community Wildlife Survey"
SURVEY_2019 = "2019-21 Community Wildlife Survey"

recs = pd.read_csv(os.path.join(HERE, "records_with_cells_allyears.csv"),
                   low_memory=False)
nsw_cells = set(int(c) for c in np.load(os.path.join(HERE, "nsw_cells.npy")).tolist())
rm = pd.read_csv(os.path.join(HERE, "range_mask_cells.csv"))

focal = recs.datasetName.isin([SURVEY_2006, SURVEY_2019])
is_nsw = (recs.stateProvince.isin(["New South Wales"]) |
          recs.cell_id.isin(nsw_cells))

rows = []


def add(q, v, note=""):
    rows.append(dict(quantity=q, value=v, note=note))
    print("%-62s %10s  %s" % (q, v, note))


add("national records, cleaned and cell-joined", len(recs), "records_with_cells_allyears.csv")
add("focal-author deposit records removed, national", int(focal.sum()), "")
add("national records after focal exclusion", int((~focal).sum()), "22,958 -> 19,525")
add("focal-author deposit records removed, New South Wales",
    int((focal & is_nsw).sum()),
    "stateProvince NSW OR cell in the 957-cell frame")
add("  (stateProvince 'New South Wales' alone)",
    int((focal & recs.stateProvince.isin(["New South Wales"])).sum()), "not the S1 rule")
add("  (cell in the 957-cell frame alone)",
    int((focal & recs.cell_id.isin(nsw_cells)).sum()), "not the S1 rule")
add("2006 deposit (Dan Lunney's Community Wildlife Survey)",
    int((recs.datasetName == SURVEY_2006).sum()), "")
add("2019-21 Community Wildlife Survey deposit",
    int((recs.datasetName == SURVEY_2019).sum()), "")
d06 = recs[recs.datasetName == SURVEY_2006]
add("2006 deposit records with no usable year", int(d06.year.isna().sum()),
    "dropped by the 2004-2024 filter in any case")
grant = recs.recordedBy.fillna("").astype(str).str.contains(r"\bGRATR?\b", regex=True)
add("Tom Grant BioNet records retained, New South Wales",
    int((grant & is_nsw).sum()), "retained as independent observations")

vc = rm["class"].value_counts()
add("range-mask cells, total", int(len(rm)), "957-cell New South Wales frame")
for k in ("core", "marginal", "excluded"):
    add("range-mask cells, %s" % k, int(vc.get(k, 0)), "")
add("range-mask cells, in range (core + marginal)",
    int((rm["class"] != "excluded").sum()), "")
excl = set(rm.loc[rm["class"] == "excluded", "cell_id"].astype(int))
nonfocal_cells = set(recs.loc[~focal, "cell_id"].dropna().astype(int))
add("excluded cells containing any retained record",
    len(nonfocal_cells & excl), "the mask never removes an occupied cell")

out = pd.DataFrame(rows)
p = os.path.join(HERE, "s1_record_counts.csv")
if os.path.exists(p) and os.environ.get("ALLOW_R2_OVERWRITE") != "1":
    raise SystemExit("refusing to overwrite %s" % p)
out.to_csv(p, index=False)
print("\nwrote", p)
