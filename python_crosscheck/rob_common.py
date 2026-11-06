"""Robustness-analysis helpers. Reuses the validated colext engine in
common.py (do NOT rewrite the likelihood). Builds detection/effort matrices
for arbitrary frame-definition rules, for the national and NSW frames and for
a single drainage division (e.g. South East Coast (Victoria)).

Frame rules supported (string `rule`):
  'ge1'   cells detected in >=1 distinct year over the full window 2004-2024
  'ge2'   cells detected in >=2 distinct years (CURRENT/published rule)
  'ge3'   cells detected in >=3 distinct years
  'early' cells detected in >=1 year within the EARLY window 2004-2010,
          then the detection/effort history evaluated over the full 2004-2024.
"""
import sys
import numpy as np
import pandas as pd

# Path repointed 30 Aug 2026 for the AZ26036 deposit: the previous
# hard-coded /sessions/... path was stale and made this script unrunnable
# from an archive. It now resolves from this file's own location.
import os
ANA = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ANA)
from common import (YEARS, YEAR_START, YEAR_END, fit_colext, colext_nll,
                    smoothed_trajectory, psi_trajectory, aic)

EARLY_START, EARLY_END = 2004, 2010


def _frame_cells(det, rule):
    if rule == "early":
        early = det[(det.yr >= EARLY_START) & (det.yr <= EARLY_END)]
        ny = early.groupby("cell_id").yr.nunique()
        return sorted(ny[ny >= 1].index.tolist())
    thr = {"ge1": 1, "ge2": 2, "ge3": 3}[rule]
    ny = det.groupby("cell_id").yr.nunique()
    return sorted(ny[ny >= thr].index.tolist())


def build_matrices(det_records, effort_df, rule, cell_subset=None):
    det = det_records[(det_records.yr >= YEAR_START) & (det_records.yr <= YEAR_END)
                      & (det_records.cell_id > 0)].copy()
    if cell_subset is not None:
        cs = set(int(c) for c in cell_subset)
        det = det[det.cell_id.isin(cs)]
    det = det.drop_duplicates(subset=["cell_id", "yr"])[["cell_id", "yr"]]
    frame = _frame_cells(det, rule)
    ci = {c: i for i, c in enumerate(frame)}
    yi = {y: j for j, y in enumerate(YEARS)}
    n, T = len(frame), len(YEARS)
    ymat = np.zeros((n, T))
    for c, y in zip(det.cell_id, det.yr):
        if c in ci and y in yi:
            ymat[ci[c], yi[y]] = 1.0
    emat = np.zeros((n, T))
    for c, y, ne in zip(effort_df.cell_id, effort_df.year, effort_df.n_effort):
        if c in ci and y in yi:
            emat[ci[c], yi[y]] = ne
    log_eff = np.log1p(emat)
    return ymat, log_eff, frame


def fit_change(ymat, log_eff, model="M2"):
    npar = 4 if model == "M0" else 5
    m = fit_colext(ymat, log_eff, model)
    mg = psi_trajectory(m.x)
    sm = smoothed_trajectory(m.x, ymat, log_eff, model)
    return dict(
        par=m.x.tolist(), nll=float(m.fun), aic=float(aic(m.fun, npar)),
        marg04=float(mg[0]), marg24=float(mg[-1]),
        sm04=float(sm[0]), sm24=float(sm[-1]),
        chg_marg=float(100 * (mg[-1] - mg[0]) / mg[0]),
        chg_sm=float(100 * (sm[-1] - sm[0]) / sm[0]),
        marginal=mg.tolist(), smoothed=sm.tolist())
