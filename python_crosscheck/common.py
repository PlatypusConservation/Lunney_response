"""Shared utilities for the Lunney rebuttal colext analyses.
Replicates EPC2026_manuscript_analysis.qmd in Python.
"""
import re
import numpy as np
import pandas as pd
from shapely.geometry import Polygon, Point
from shapely.strtree import STRtree

# Path repointed 2026-08-30 for the AZ26036 revision: the previous hard-coded
# absolute session path (/sessions/vibrant-optimistic-tesla/mnt/EPC_2026) was
# stale and made every importing script unrunnable from an archive.  BASE is
# now resolved from this file's own location -- analysis/ sits two levels below
# the EPC_2026 root -- and can be overridden with the EPC_2026_BASE environment
# variable.  OUT is the directory holding this file (see Supplementary S11).
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
BASE = _os.environ.get(
    "EPC_2026_BASE",
    _os.path.abspath(_os.path.join(_HERE, _os.pardir, _os.pardir)))
GRID_KML = f"{BASE}/cPlatypus_25km_grid_extracted/doc.kml"
RAW = f"{BASE}/records-2026-03-03/records-2026-03-03.csv"
EFFORT = f"{BASE}/ALA_occurrences_V4.csv"
OUT = _os.environ.get("EPC_2026_ANALYSIS", _HERE)
YEAR_START, YEAR_END = 2004, 2024
YEARS = list(range(YEAR_START, YEAR_END + 1))


def load_grid():
    txt = open(GRID_KML).read()
    pls = re.findall(r"<Placemark>.*?</Placemark>", txt, re.S)
    polys, kml_ids = [], []
    for p in pls:
        kid = int(re.search(r'name="id"><value>(\d+)</value>', p).group(1))
        coordtxt = re.search(r"<coordinates>(.*?)</coordinates>", p, re.S).group(1).strip()
        pts = [(float(t.split(",")[0]), float(t.split(",")[1])) for t in coordtxt.split()]
        polys.append(Polygon(pts)); kml_ids.append(kid)
    cell_id = np.arange(1, len(polys) + 1)
    cents = np.array([[pg.centroid.x, pg.centroid.y] for pg in polys])
    return polys, cell_id, np.array(kml_ids), cents


def assign_cells(_lon, lon_arr, lat_arr, polys, cell_id):
    tree = STRtree(polys)
    out = np.full(len(lon_arr), -1, dtype=np.int64)
    for i in range(len(lon_arr)):
        pt = Point(lon_arr[i], lat_arr[i])
        for j in tree.query(pt):
            if polys[j].covers(pt):
                out[i] = cell_id[j]; break
    return out


def _logit_inv(x):
    return 1.0 / (1.0 + np.exp(-x))


def colext_nll(par, y, eff, model):
    psi1 = _logit_inv(par[0]); gam = _logit_inv(par[1]); eps = _logit_inv(par[2])
    if model == "M0":
        a = par[3]; b = 0.0
    else:
        a = par[3]; b = par[4]
    n_sites, n_years = y.shape
    T = np.array([[1 - gam, gam], [eps, 1 - eps]])
    p = np.full((n_sites, n_years), _logit_inv(a)) if model == "M0" else _logit_inv(a + b * eff)
    miss = np.isnan(y); yy = np.where(miss, 0.0, y)
    em = np.empty((n_sites, n_years, 2))
    em[..., 0] = np.where(yy == 1, 0.0, 1.0)
    em[..., 1] = np.where(yy == 1, p, 1 - p)
    em[miss] = 1.0
    alpha = np.empty((n_sites, 2))
    alpha[:, 0] = (1 - psi1) * em[:, 0, 0]; alpha[:, 1] = psi1 * em[:, 0, 1]
    ll = np.zeros(n_sites)
    c = alpha.sum(1)
    if np.any(c <= 0): return 1e10
    alpha /= c[:, None]; ll += np.log(c)
    for t in range(1, n_years):
        alpha = (alpha @ T) * em[:, t, :]
        c = alpha.sum(1)
        if np.any(c <= 0): return 1e10
        alpha /= c[:, None]; ll += np.log(c)
    return -ll.sum()


def fit_colext(y, eff, model, seeds=None, verbose=False):
    from scipy.optimize import minimize
    npar = 4 if model == "M0" else 5
    if seeds is None:
        base = {"M0": [2.0, -2.0, -2.0, 0.0], "M2": [2.0, -2.0, -2.0, -1.0, 0.5]}[model]
        rng = np.random.default_rng(0)
        seeds = [base] + [list(np.array(base) + rng.normal(0, 0.8, npar)) for _ in range(3)]
    best = None
    for s0 in seeds:
        try:
            r1 = minimize(colext_nll, s0, args=(y, eff, model), method="L-BFGS-B")
            r2 = minimize(colext_nll, r1.x, args=(y, eff, model), method="Nelder-Mead",
                          options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 5000})
            cand = r2 if r2.fun < r1.fun else r1
        except Exception:
            continue
        if best is None or cand.fun < best.fun:
            best = cand
    if verbose and best is not None:
        print(f"  {model} nll={best.fun:.3f}")
    return best


def psi_trajectory(par):
    psi1 = _logit_inv(par[0]); gam = _logit_inv(par[1]); eps = _logit_inv(par[2])
    psi = [psi1]
    for _ in range(1, len(YEARS)):
        prev = psi[-1]
        psi.append(prev * (1 - eps) + (1 - prev) * gam)
    return np.array(psi)


def smoothed_trajectory(par, y, eff, model):
    psi1 = _logit_inv(par[0]); gam = _logit_inv(par[1]); eps = _logit_inv(par[2])
    if model == "M0":
        a = par[3]; b = 0.0
    else:
        a = par[3]; b = par[4]
    n_sites, n_years = y.shape
    T = np.array([[1 - gam, gam], [eps, 1 - eps]])
    p = np.full((n_sites, n_years), _logit_inv(a)) if model == "M0" else _logit_inv(a + b * eff)
    miss = np.isnan(y); yy = np.where(miss, 0.0, y)
    em = np.empty((n_sites, n_years, 2))
    em[..., 0] = np.where(yy == 1, 0.0, 1.0)
    em[..., 1] = np.where(yy == 1, p, 1 - p)
    em[miss] = 1.0
    alpha = np.empty((n_sites, n_years, 2))
    a0 = np.empty((n_sites, 2))
    a0[:, 0] = (1 - psi1) * em[:, 0, 0]; a0[:, 1] = psi1 * em[:, 0, 1]
    alpha[:, 0, :] = a0 / a0.sum(1)[:, None]
    for t in range(1, n_years):
        at = (alpha[:, t - 1, :] @ T) * em[:, t, :]
        alpha[:, t, :] = at / at.sum(1)[:, None]
    beta = np.ones((n_sites, n_years, 2))
    for t in range(n_years - 2, -1, -1):
        bt = (beta[:, t + 1, :] * em[:, t + 1, :]) @ T.T
        beta[:, t, :] = bt / bt.sum(1)[:, None]
    post = alpha * beta
    post /= post.sum(2)[:, :, None]
    return post[:, :, 1].mean(0)


def aic(nll, npar):
    return 2 * nll + 2 * npar
