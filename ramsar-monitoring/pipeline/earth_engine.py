"""
Earth Engine-ready remote-sensing extractors for Ramsar wetland monitoring.

Each function returns an annual time series of one satellite-derived indicator
for a wetland, given its geometry (a buffered point or an imported polygon) and
a range of years. The four indicators feed the Wetland Condition Index
(see condition_index.py):

    surface_water_extent  -- inundated area (km2)      JRC Global Surface Water / Sentinel-1
    ndvi                  -- growing-season greenness  MODIS MOD13Q1 / Sentinel-2
    precipitation         -- annual rainfall (mm)      CHIRPS
    lst_anomaly           -- land-surface temp anomaly MODIS MOD11A2

This module is intentionally importable *without* the `earthengine-api` package
installed. Calling an extractor without an authenticated Earth Engine session
raises EarthEngineUnavailable, which build_dataset.py catches to fall back to the
bundled demonstration series. Install and authenticate to run against live data:

    pip install earthengine-api
    earthengine authenticate
    # then run build_dataset.py with --source ee

References
---------
- Pekel et al. (2016) High-resolution mapping of global surface water and its
  long-term changes. Nature 540, 418-422. (JRC Global Surface Water)
- Didan (2015) MOD13Q1 MODIS/Terra Vegetation Indices 16-Day L3 Global 250m.
- Funk et al. (2015) The climate hazards infrared precipitation with stations
  (CHIRPS). Scientific Data 2, 150066.
- UN Environment SDG indicator 6.6.1: change in the extent of water-related
  ecosystems, which uses satellite surface-water extent exactly as below.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List


class EarthEngineUnavailable(RuntimeError):
    """Raised when no authenticated Earth Engine session is available."""


@dataclass
class SiteGeometry:
    """A wetland footprint. In live mode `ee_geometry` is an ee.Geometry;
    for a point-only inventory we buffer the coordinate by `buffer_km`."""

    site_code: str
    lat: float
    lon: float
    buffer_km: float = 10.0
    ee_geometry: object | None = None


def _require_ee():
    try:
        import ee  # noqa: F401
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise EarthEngineUnavailable(
            "earthengine-api is not installed; run `pip install earthengine-api`"
        ) from exc
    import ee

    try:
        ee.Number(1).getInfo()
    except Exception as exc:  # pragma: no cover - environment dependent
        raise EarthEngineUnavailable(
            "Earth Engine is not initialised; run `earthengine authenticate` and "
            "call ee.Initialize(project=...) before extraction."
        ) from exc
    return ee


def _geometry(ee, site: SiteGeometry):
    if site.ee_geometry is not None:
        return site.ee_geometry
    return ee.Geometry.Point([site.lon, site.lat]).buffer(site.buffer_km * 1000)


def surface_water_extent(site: SiteGeometry, years: List[int]) -> Dict[int, float]:
    """Annual maximum inundated area (km2) within the footprint.

    Uses the JRC Global Surface Water monthly history (Pekel et al. 2016):
    a pixel counts as water in a year if it is water in >=2 months, and the
    per-year extent is the summed water-pixel area. This is the same operational
    definition UN Environment uses for SDG 6.6.1 open-water extent.
    """
    ee = _require_ee()
    geom = _geometry(ee, site)
    monthly = ee.ImageCollection("JRC/GSW1_4/MonthlyHistory")
    out: Dict[int, float] = {}
    for year in years:
        yr = monthly.filterDate(f"{year}-01-01", f"{year}-12-31")
        # water == 2 in MonthlyHistory; count months of water per pixel
        months_wet = yr.map(lambda img: img.eq(2)).sum()
        water = months_wet.gte(2)
        area = (
            water.multiply(ee.Image.pixelArea())
            .reduceRegion(
                reducer=ee.Reducer.sum(),
                geometry=geom,
                scale=30,
                maxPixels=1e10,
            )
            .get("water")
        )
        km2 = ee.Number(area).divide(1e6).getInfo()
        out[year] = round(float(km2 or 0.0), 2)
    return out


def ndvi(site: SiteGeometry, years: List[int]) -> Dict[int, float]:
    """Growing-season mean NDVI within the footprint (MODIS MOD13Q1, 250 m)."""
    ee = _require_ee()
    geom = _geometry(ee, site)
    coll = ee.ImageCollection("MODIS/061/MOD13Q1").select("NDVI")
    out: Dict[int, float] = {}
    for year in years:
        yr = coll.filterDate(f"{year}-01-01", f"{year}-12-31").mean()
        val = yr.reduceRegion(
            reducer=ee.Reducer.mean(), geometry=geom, scale=250, maxPixels=1e10
        ).get("NDVI")
        scaled = ee.Number(val).multiply(0.0001).getInfo()
        out[year] = round(float(scaled or 0.0), 4)
    return out


def precipitation(site: SiteGeometry, years: List[int]) -> Dict[int, float]:
    """Annual accumulated precipitation (mm) from CHIRPS daily."""
    ee = _require_ee()
    geom = _geometry(ee, site)
    coll = ee.ImageCollection("UCSB-CHG/CHIRPS/DAILY").select("precipitation")
    out: Dict[int, float] = {}
    for year in years:
        total = coll.filterDate(f"{year}-01-01", f"{year}-12-31").sum()
        val = total.reduceRegion(
            reducer=ee.Reducer.mean(), geometry=geom, scale=5000, maxPixels=1e10
        ).get("precipitation")
        out[year] = round(float(ee.Number(val).getInfo() or 0.0), 1)
    return out


def lst_anomaly(site: SiteGeometry, years: List[int], baseline: List[int]) -> Dict[int, float]:
    """Annual daytime land-surface-temperature anomaly (deg C) vs a baseline
    mean (MODIS MOD11A2, 1 km). Positive anomalies indicate thermal stress /
    drying of the wetland surface."""
    ee = _require_ee()
    geom = _geometry(ee, site)
    coll = ee.ImageCollection("MODIS/061/MOD11A2").select("LST_Day_1km")

    def annual_mean(year):
        img = coll.filterDate(f"{year}-01-01", f"{year}-12-31").mean()
        c = img.multiply(0.02).subtract(273.15)  # scale to deg C
        return c.reduceRegion(
            reducer=ee.Reducer.mean(), geometry=geom, scale=1000, maxPixels=1e10
        ).get("LST_Day_1km")

    base_vals = [ee.Number(annual_mean(y)) for y in baseline]
    base_mean = ee.Number(0)
    for v in base_vals:
        base_mean = base_mean.add(v)
    base_mean = base_mean.divide(len(base_vals))

    out: Dict[int, float] = {}
    for year in years:
        anom = ee.Number(annual_mean(year)).subtract(base_mean).getInfo()
        out[year] = round(float(anom or 0.0), 2)
    return out


def extract_all(site: SiteGeometry, years: List[int]) -> Dict[str, Dict[int, float]]:
    """Convenience wrapper returning every indicator series for one site.
    Raises EarthEngineUnavailable if no live session; callers fall back to demo."""
    baseline = years[: max(3, len(years) // 3)]
    return {
        "surface_water_extent": surface_water_extent(site, years),
        "ndvi": ndvi(site, years),
        "precipitation": precipitation(site, years),
        "lst_anomaly": lst_anomaly(site, years, baseline),
    }
