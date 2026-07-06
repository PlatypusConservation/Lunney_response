"""
Deterministic demonstration indicator series.

When no authenticated Earth Engine session is available (see earth_engine.py),
build_dataset.py uses this module to synthesise a *reproducible*, physically
plausible set of annual indicator series for every site, so the web tool has a
complete dataset to render. The series are generated from a per-site random
seed derived from the site code, so the output is identical on every machine and
every run -- there is no wall-clock randomness.

These are DEMONSTRATION values, not measurements. The archetypes below encode
the broadly documented direction of travel for well-studied sites (e.g. Lake
Urmia's desiccation, the reflooding of the Mesopotamian Marshes, Everglades
restoration), so the map is realistic, but the exact numbers are modelled. Run
the pipeline with `--source ee` to replace them with real satellite retrievals.
"""

from __future__ import annotations

import hashlib
import math
import random
from typing import Dict, List

YEARS = list(range(2000, 2025))

# Open-water fraction and baseline NDVI by broad wetland type keyword. Used to
# turn a designated area (ha) into a plausible inundated area (km2) and greenness.
_TYPE_WATER_FRAC = [
    ("marine", 0.85), ("intertidal", 0.80), ("lagoon", 0.55), ("estuary", 0.55),
    ("delta", 0.35), ("lake", 0.70), ("floodplain", 0.30), ("marsh", 0.30),
    ("swamp", 0.35), ("mangrove", 0.25), ("bog", 0.20), ("peat", 0.20),
    ("oasis", 0.15), ("spring", 0.15), ("grassland", 0.20),
]
_TYPE_NDVI = [
    ("mangrove", 0.72), ("swamp", 0.68), ("marsh", 0.62), ("floodplain", 0.58),
    ("bog", 0.55), ("peat", 0.55), ("grassland", 0.52), ("delta", 0.50),
    ("lagoon", 0.30), ("estuary", 0.30), ("lake", 0.25), ("saline", 0.20),
    ("marine", 0.12), ("intertidal", 0.15), ("oasis", 0.35), ("desert", 0.20),
]

# Archetypes: (water_trend %/yr, water_cv, thermal_trend C/decade, veg_trend/decade)
ARCHETYPES = {
    "stable":         (0.000, 0.08, 0.10, 0.00),
    "variable":       (0.000, 0.30, 0.15, 0.00),
    "drying":         (-0.012, 0.18, 0.35, -0.04),
    "severe_decline": (-0.035, 0.25, 0.60, -0.09),
    "recovering":     (0.020, 0.20, -0.10, 0.06),
}

# Curated archetype for well-documented sites; the rest are assigned by hash.
CURATED = {
    "lake-urmia": "severe_decline",
    "aral-sudochye": "severe_decline",
    "lake-chilwa": "variable",
    "mesopotamian-marshes": "recovering",
    "everglades": "recovering",
    "whangamarino": "recovering",
    "tram-chim": "recovering",
    "donana": "drying",
    "titicaca": "drying",
    "coorong": "drying",
    "macquarie-marshes": "drying",
    "azraq": "drying",
    "wadi-el-rayan": "drying",
    "tonle-sap": "drying",
    "cienaga-grande": "drying",
    "poyang": "variable",
    "chilika": "variable",
    "kakadu": "variable",
    "inner-niger-delta": "variable",
    "bangweulu": "variable",
    "mar-chiquita": "variable",
    "pantanal": "variable",
    "lake-nakuru": "variable",
    "camargue": "stable",
    "wadden-sea": "stable",
    "danube-delta": "stable",
    "kushiro": "stable",
    "keoladeo": "stable",
    "mai-po": "stable",
    "biebrza": "stable",
    "firth-of-thames": "stable",
    "srebarna": "stable",
    "prespa": "stable",
}


def _seed(site_code: str) -> int:
    return int(hashlib.sha256(site_code.encode()).hexdigest(), 16) % (2**32)


def _lookup(table, name: str, default: float) -> float:
    low = name.lower()
    for key, val in table:
        if key in low:
            return val
    return default


def archetype_for(site_code: str) -> str:
    if site_code in CURATED:
        return CURATED[site_code]
    rng = random.Random(_seed(site_code) ^ 0xA5A5)
    return rng.choices(
        ["stable", "variable", "drying", "recovering"], weights=[0.4, 0.3, 0.2, 0.1]
    )[0]


def generate(site: dict) -> Dict[str, Dict[int, float]]:
    """Return {indicator: {year: value}} for one inventory row (dict from CSV)."""
    code = site["site_code"]
    rng = random.Random(_seed(code))
    arch = archetype_for(code)
    w_trend, w_cv, t_trend, v_trend = ARCHETYPES[arch]

    area_km2 = float(site["area_ha"]) / 100.0
    wtype = site["wetland_type"]
    water_frac = _lookup(_TYPE_WATER_FRAC, wtype, 0.35)
    base_water = area_km2 * water_frac
    base_ndvi = _lookup(_TYPE_NDVI, wtype, 0.45)
    if "salin" in wtype.lower() or "hypersaline" in wtype.lower():
        base_ndvi = 0.18

    # Latitude-driven rainfall normal (mm/yr): wet tropics -> dry subtropics.
    lat = abs(float(site["lat"]))
    base_precip = 300.0 + 1400.0 * math.exp(-((lat - 5.0) ** 2) / 400.0)
    base_precip *= rng.uniform(0.7, 1.3)

    water: Dict[int, float] = {}
    ndvi: Dict[int, float] = {}
    precip: Dict[int, float] = {}
    lst: Dict[int, float] = {}

    # Shared drought driver so water, greenness and rainfall co-vary realistically.
    for i, year in enumerate(YEARS):
        drought = rng.gauss(0.0, 1.0)
        w = base_water * (1.0 + w_trend * i) * (1.0 + w_cv * drought * 0.6)
        w = max(w, base_water * 0.03)
        water[year] = round(w, 2)

        n = base_ndvi + (v_trend / 10.0) * i + 0.05 * drought + rng.gauss(0, 0.015)
        ndvi[year] = round(min(0.92, max(0.02, n)), 4)

        p = base_precip * (1.0 + 0.18 * drought) * (1.0 + (w_trend * 0.3) * i)
        precip[year] = round(max(20.0, p), 1)

        a = (t_trend / 10.0) * i - 0.4 * drought + rng.gauss(0, 0.2)
        lst[year] = round(a, 2)

    return {
        "surface_water_extent": water,
        "ndvi": ndvi,
        "precipitation": precip,
        "lst_anomaly": lst,
    }


def years() -> List[int]:
    return list(YEARS)
