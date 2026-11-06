"""Summarise block-bootstrap replicates into 95% percentile CIs vs asymptotic CIs."""
import json
import numpy as np
# Path repointed 30 Aug 2026 for the AZ26036 deposit: the previous
# hard-coded /sessions/... path was stale and made this script unrunnable
# from an archive. It now resolves from this file's own location.
import os
ANA = os.path.dirname(os.path.abspath(__file__))
point = json.load(open(f"{ANA}/_rob_focal_point.json"))
labels = {"national": "National (628-cell, all divs)",
          "nsw": "NSW (241-cell)",
          "secvic": "South East Coast (Victoria) (116-cell)"}

def load(scope):
    return [json.loads(ln) for ln in open(f"{ANA}/_rob_boot_{scope}.jsonl")
            if json.loads(ln).get("ok")]

summary = {}
for scope in ["national", "nsw", "secvic"]:
    recs = load(scope)
    cm = np.array([r["chg_marg"] for r in recs]); cs = np.array([r["chg_sm"] for r in recs])
    m04 = np.array([r["marg04"] for r in recs]); m24 = np.array([r["marg24"] for r in recs])
    s04 = np.array([r["sm04"] for r in recs]); s24 = np.array([r["sm24"] for r in recs])
    p = point[scope]
    def ci(a): return [round(float(np.percentile(a, 2.5)), 2), round(float(np.percentile(a, 97.5)), 2)]
    summary[scope] = dict(
        scope=scope, label=labels[scope], n_boot=len(recs),
        chg_marg=round(p["chg_marg"], 1), chg_sm=round(p["chg_sm"], 1),
        marg04=round(p["marg04"], 3), marg24=round(p["marg24"], 3),
        sm04=round(p["sm04"], 3), sm24=round(p["sm24"], 3),
        asymp_chg=[round(p["asymp_chg_lo"], 1), round(p["asymp_chg_hi"], 1)],
        asymp_psi04=[round(p["asymp_psi04_lo"], 3), round(p["asymp_psi04_hi"], 3)],
        asymp_psi24=[round(p["asymp_psi24_lo"], 3), round(p["asymp_psi24_hi"], 3)],
        boot_chg_marg=ci(cm), boot_chg_sm=ci(cs),
        boot_marg04=ci(m04), boot_marg24=ci(m24),
        boot_sm04=ci(s04), boot_sm24=ci(s24),
        boot_chg_marg_med=round(float(np.median(cm)), 1),
        boot_chg_sm_med=round(float(np.median(cs)), 1),
        boot_chg_marg_sd=round(float(np.std(cm)), 1),
        spans_zero_marg=bool(np.percentile(cm, 2.5) < 0 < np.percentile(cm, 97.5)),
        spans_zero_sm=bool(np.percentile(cs, 2.5) < 0 < np.percentile(cs, 97.5)))
    s = summary[scope]
    print(f"\n=== {labels[scope]}  (n_boot={s['n_boot']}) ===")
    print(f"  MARGINAL psi: {s['marg04']} -> {s['marg24']}  change {s['chg_marg']:+}%")
    print(f"    asymptotic 95% CI (MVN):   [{s['asymp_chg'][0]:+}, {s['asymp_chg'][1]:+}]%")
    print(f"    BOOTSTRAP 95% CI (cells):  [{s['boot_chg_marg'][0]:+}, {s['boot_chg_marg'][1]:+}]%  median {s['boot_chg_marg_med']:+}%  spans0={s['spans_zero_marg']}")
    print(f"    boot psi04 CI {s['boot_marg04']}  psi24 CI {s['boot_marg24']}")
    print(f"  SMOOTHED psi: {s['sm04']} -> {s['sm24']}  change {s['chg_sm']:+}%")
    print(f"    BOOTSTRAP 95% CI (cells):  [{s['boot_chg_sm'][0]:+}, {s['boot_chg_sm'][1]:+}]%  spans0={s['spans_zero_sm']}")

json.dump(summary, open(f"{ANA}/_rob_bootstrap_summary.json", "w"), indent=2)
print("\nSAVED _rob_bootstrap_summary.json")
