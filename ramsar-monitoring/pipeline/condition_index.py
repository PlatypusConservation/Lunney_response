"""
Wetland Condition Index (WCI) from remotely sensed indicator time series.

The WCI is a transparent 0-100 composite that summarises the current ecological
state of a wetland and how it is trending, using only satellite-derived
indicators. It is deliberately simple and auditable: every sub-score is a
documented, monotone transform of an observable quantity, and the weights are
explicit. It is designed to align with the Ramsar concept of "ecological
character" and with UN SDG indicator 6.6.1 (change in water-related ecosystem
extent), for which satellite surface-water extent is the primary measure.

Four sub-indices (each 0-100), combined with the weights below:

    water     0.40  Surface-water availability and stability.
                    Level: most recent 3-yr mean extent vs the site's long-term
                    maximum. Stability: penalises high inter-annual variability
                    (collapse/refill cycles) and a negative extent trend.
    veg       0.25  Vegetation condition from NDVI: recent greenness vs the
                    site baseline, penalising both large declines (die-back) and
                    sustained anomalies.
    water_bal 0.20  Water balance / drought exposure from precipitation trend
                    and the most recent rainfall relative to the site normal.
    thermal   0.15  Thermal stress from the land-surface-temperature anomaly
                    (rising surface temperature indicates drying/exposure).

Outputs:
    wci        float 0-100
    status     Good (>=70) / Fair (50-69) / Poor (30-49) / Critical (<30)
    trend      Improving / Stable / Declining, from the Theil-Sen slope of the
               annual WCI series over the record.
"""

from __future__ import annotations

from statistics import fmean, pstdev
from typing import Dict, List, Tuple

WEIGHTS = {"water": 0.40, "veg": 0.25, "water_bal": 0.20, "thermal": 0.15}


def _clamp(x: float, lo: float = 0.0, hi: float = 100.0) -> float:
    return max(lo, min(hi, x))


def _sorted_years(series: Dict[int, float]) -> List[int]:
    return sorted(series.keys())


def _theil_sen_slope(years: List[int], values: List[float]) -> float:
    """Median of pairwise slopes; robust to outliers and short records."""
    slopes = []
    n = len(years)
    for i in range(n):
        for j in range(i + 1, n):
            dx = years[j] - years[i]
            if dx != 0:
                slopes.append((values[j] - values[i]) / dx)
    if not slopes:
        return 0.0
    slopes.sort()
    m = len(slopes)
    return slopes[m // 2] if m % 2 else (slopes[m // 2 - 1] + slopes[m // 2]) / 2


def _recent_mean(series: Dict[int, float], k: int = 3) -> float:
    ys = _sorted_years(series)[-k:]
    return fmean(series[y] for y in ys)


def water_subindex(extent: Dict[int, float]) -> float:
    """Surface-water availability (level) and stability (variability + trend)."""
    ys = _sorted_years(extent)
    vals = [extent[y] for y in ys]
    peak = max(vals) or 1e-9
    recent = _recent_mean(extent)

    # Level: recent extent as a fraction of the site's historical maximum.
    level = 100.0 * (recent / peak)

    # Stability: coefficient of variation over the record (0 CV -> full marks).
    mean_all = fmean(vals) or 1e-9
    cv = pstdev(vals) / mean_all
    stability = 100.0 * max(0.0, 1.0 - cv)

    # Trend: normalise the Theil-Sen slope by the mean extent (fractional/yr).
    slope = _theil_sen_slope(ys, vals) / mean_all
    trend = _clamp(50.0 + slope * 500.0)  # +/-10%/yr saturates the term

    return _clamp(0.50 * level + 0.30 * stability + 0.20 * trend)


def veg_subindex(ndvi: Dict[int, float]) -> float:
    """Vegetation condition: recent greenness vs the site's own baseline."""
    ys = _sorted_years(ndvi)
    vals = [ndvi[y] for y in ys]
    baseline = fmean(vals[: max(3, len(vals) // 3)]) or 1e-9
    recent = _recent_mean(ndvi)

    # Ratio of recent to baseline greenness, centred so parity -> 70.
    ratio = recent / baseline
    level = _clamp(70.0 + (ratio - 1.0) * 200.0)

    slope = _theil_sen_slope(ys, vals) / (abs(baseline) or 1e-9)
    trend = _clamp(50.0 + slope * 1000.0)

    return _clamp(0.65 * level + 0.35 * trend)


def water_balance_subindex(precip: Dict[int, float]) -> float:
    """Drought exposure from rainfall level (recent vs normal) and trend."""
    ys = _sorted_years(precip)
    vals = [precip[y] for y in ys]
    normal = fmean(vals) or 1e-9
    recent = _recent_mean(precip)

    level = _clamp(60.0 + (recent / normal - 1.0) * 150.0)
    slope = _theil_sen_slope(ys, vals) / normal
    trend = _clamp(50.0 + slope * 400.0)

    return _clamp(0.6 * level + 0.4 * trend)


def thermal_subindex(lst_anom: Dict[int, float]) -> float:
    """Thermal stress: recent LST anomaly (deg C). 0 anomaly -> 80; each +1 C
    of warming removes ~20 points, cooling adds up to full marks."""
    recent = _recent_mean(lst_anom)
    return _clamp(80.0 - recent * 20.0)


def compute_wci_series(indicators: Dict[str, Dict[int, float]]) -> Dict[int, float]:
    """Annual WCI, recomputed each year from the record up to and including that
    year, so the series itself can be trended for the direction of travel."""
    years = _sorted_years(indicators["surface_water_extent"])
    out: Dict[int, float] = {}
    for cutoff in years:
        window = {k: {y: v for y, v in s.items() if y <= cutoff} for k, s in indicators.items()}
        if len(window["surface_water_extent"]) < 3:
            continue
        wci = (
            WEIGHTS["water"] * water_subindex(window["surface_water_extent"])
            + WEIGHTS["veg"] * veg_subindex(window["ndvi"])
            + WEIGHTS["water_bal"] * water_balance_subindex(window["precipitation"])
            + WEIGHTS["thermal"] * thermal_subindex(window["lst_anomaly"])
        )
        out[cutoff] = round(_clamp(wci), 1)
    return out


def status_from_wci(wci: float) -> str:
    if wci >= 70:
        return "Good"
    if wci >= 50:
        return "Fair"
    if wci >= 30:
        return "Poor"
    return "Critical"


def water_extent_trend(extent: Dict[int, float]) -> float:
    """Fractional change in inundated area per year (Theil-Sen slope / mean).
    This is the quantity SDG indicator 6.6.1 tracks for water-related
    ecosystems, so it is the most defensible headline measure of whether a
    wetland is gaining or losing surface water."""
    ys = _sorted_years(extent)
    vals = [extent[y] for y in ys]
    mean_all = fmean(vals) or 1e-9
    return _theil_sen_slope(ys, vals) / mean_all


def trend_from_extent(extent: Dict[int, float]) -> Tuple[str, float]:
    """Headline direction of travel from surface-water extent change (%/yr).
    Thresholds: +/-0.5 %/yr, below satellite/interannual detectability -> Stable."""
    ys = _sorted_years(extent)
    if len(ys) < 4:
        return "Stable", 0.0
    frac = water_extent_trend(extent)
    pct = round(frac * 100.0, 2)
    if pct >= 0.5:
        return "Improving", pct
    if pct <= -0.5:
        return "Declining", pct
    return "Stable", pct


def assess(indicators: Dict[str, Dict[int, float]]) -> Dict[str, object]:
    """Full assessment for one site from its indicator series."""
    wci_series = compute_wci_series(indicators)
    latest_year = max(wci_series)
    wci = wci_series[latest_year]
    trend, slope = trend_from_extent(indicators["surface_water_extent"])

    latest = {k: s[max(s)] for k, s in indicators.items()}
    subscores = {
        "water": round(water_subindex(indicators["surface_water_extent"]), 1),
        "veg": round(veg_subindex(indicators["ndvi"]), 1),
        "water_bal": round(water_balance_subindex(indicators["precipitation"]), 1),
        "thermal": round(thermal_subindex(indicators["lst_anomaly"]), 1),
    }
    return {
        "wci": wci,
        "status": status_from_wci(wci),
        "trend": trend,
        "trend_slope": slope,
        "latest_year": latest_year,
        "subscores": subscores,
        "wci_series": wci_series,
        "latest_indicators": {k: round(v, 3) for k, v in latest.items()},
    }
