#!/usr/bin/env python3
"""Rebuild the Section S9 result tables from the fitted JSON, for the deposit.

WHY THIS SCRIPT EXISTS
----------------------
Supplementary Tables S9.1-S9.4 are read off two CSV files,
`colext_frame_sensitivity.csv` and `colext_bootstrap_cis.csv`.  Both were
assembled by hand from the JSON that the fitting scripts write, so neither had
a producing script in the deposit: the numbers were reproducible, but the step
from JSON to table was not.  This script performs that step, and checks its
output cell by cell against the deposited files.

Inputs (all produced by deposited scripts):
    _rob_frame_sensitivity.json   <- t1_frame_sensitivity.py   (Tables S9.1, S9.2)
    _rob_bootstrap_summary.json   <- t2_summarise.py over the JSONL replicates
                                     written by t2_bootstrap.py (Tables S9.3, S9.4)
    _rob_secvic112_summary.json   <- the same, for the published 112-cell frame

Outputs:
    colext_frame_sensitivity_R2.csv
    colext_bootstrap_cis_R2.csv
and a printed cell-by-cell comparison against `colext_frame_sensitivity.csv`
and `colext_bootstrap_cis.csv` as deposited.

Run: MPLCONFIGDIR=/tmp python3 s9_tables_from_json_R2.py
"""
import json
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUTD = HERE
# the JSON summaries are collected in outputs/ in the deposit; fall back to it
CAND = [HERE, os.path.join(os.path.dirname(HERE), "outputs")]


def find(name):
    for d in CAND:
        p = os.path.join(d, name)
        if os.path.exists(p):
            return p
    raise SystemExit("cannot find %s in %s" % (name, CAND))


# ---- Tables S9.1 and S9.2 --------------------------------------------------
fs = json.load(open(find("_rob_frame_sensitivity.json")))
rows = []
for scope in ("national", "nsw"):
    for r in fs[scope]:
        rows.append(dict(scope=r["scope"], rule=r["rule"], desc=r["desc"],
                         n_cells=r["n_cells"],
                         naive04=round(r["naive04"], 3), naive24=round(r["naive24"], 3),
                         marg_psi04=round(r["marg04"], 3), marg_psi24=round(r["marg24"], 3),
                         chg_marg_pct=round(r["chg_marg"], 1),
                         sm_psi04=round(r["sm04"], 3), sm_psi24=round(r["sm24"], 3),
                         chg_sm_pct=round(r["chg_sm"], 1),
                         M2_AIC=round(r["aic"], 1)))
fs_df = pd.DataFrame(rows)

# ---- Tables S9.3 and S9.4 --------------------------------------------------
bs = json.load(open(find("_rob_bootstrap_summary.json")))
extra = json.load(open(find("_rob_secvic112_summary.json")))
rows = []
for d in [bs["national"], bs["nsw"], bs["secvic"], extra]:
    rows.append(dict(fit=d["label"], n_boot=d["n_boot"],
                     marg_psi04=d["marg04"], marg_psi24=d["marg24"],
                     chg_marg_pct=d["chg_marg"],
                     asymp_chg_lo=d["asymp_chg"][0], asymp_chg_hi=d["asymp_chg"][1],
                     boot_chg_lo=d["boot_chg_marg"][0], boot_chg_hi=d["boot_chg_marg"][1],
                     boot_chg_median=d["boot_chg_marg_med"],
                     spans_zero_marg=d["spans_zero_marg"],
                     chg_sm_pct=d["chg_sm"],
                     boot_chg_sm_lo=d["boot_chg_sm"][0],
                     boot_chg_sm_hi=d["boot_chg_sm"][1],
                     spans_zero_sm=d["spans_zero_sm"]))
bs_df = pd.DataFrame(rows)


def compare(new, deposited_name, keycols):
    p = find(deposited_name)
    old = pd.read_csv(p)
    print("\n== %s ==" % deposited_name)
    if list(old.columns) != list(new.columns):
        print("  columns differ:", list(old.columns), "vs", list(new.columns))
        return
    m = old.merge(new, on=keycols, suffixes=("_dep", "_new"), how="outer",
                  indicator=True)
    print("  rows deposited %d, rebuilt %d, matched on key %d"
          % (len(old), len(new), (m._merge == "both").sum()))
    bad = 0
    for c in new.columns:
        if c in keycols:
            continue
        a, b = m[c + "_dep"], m[c + "_new"]
        ne = ~(a.astype(str) == b.astype(str))
        try:
            ne = ne & ~((a.astype(float) - b.astype(float)).abs() < 5e-4)
        except (ValueError, TypeError):
            pass
        if ne.any():
            bad += int(ne.sum())
            for i in m.index[ne]:
                print("   MISMATCH %-16s row %s: deposited %s / rebuilt %s"
                      % (c, m.loc[i, keycols[0]], a[i], b[i]))
    print("  %s" % ("EXACT REPRODUCTION - every cell matches" if bad == 0
                    else "%d mismatched cells" % bad))


compare(fs_df, "colext_frame_sensitivity.csv", ["scope", "rule"])
compare(bs_df, "colext_bootstrap_cis.csv", ["fit"])

for fn, df in [("colext_frame_sensitivity_R2.csv", fs_df),
               ("colext_bootstrap_cis_R2.csv", bs_df)]:
    p = os.path.join(OUTD, fn)
    if os.path.exists(p) and os.environ.get("ALLOW_R2_OVERWRITE") != "1":
        raise SystemExit("refusing to overwrite %s" % p)
    df.to_csv(p, index=False)
    print("wrote", p)
