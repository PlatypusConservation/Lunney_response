#!/usr/bin/env python3
"""
Build the web tool's dataset from the Ramsar inventory and remotely sensed
indicators.

    python build_dataset.py                 # bundled demonstration series (default)
    python build_dataset.py --source ee     # live Google Earth Engine retrieval
    python build_dataset.py --source ee --project my-gee-project

Writes ../web/data/sites.json: for every site, its metadata plus the Wetland
Condition Index, status, trend, sub-scores and the full annual indicator series
that the dashboard renders.

In `--source ee` mode each site's indicators come from earth_engine.extract_all;
any site that fails (no coverage, quota, transient error) falls back to the
deterministic demonstration series and is flagged `"source": "demo"` in the
output, so the provenance of every value is explicit in the file.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import condition_index as ci
import demo_series

HERE = Path(__file__).resolve().parent
INVENTORY = HERE / "ramsar_sites.csv"
OUT = HERE.parent / "web" / "data" / "sites.json"


def load_inventory() -> list[dict]:
    with INVENTORY.open() as fh:
        return list(csv.DictReader(fh))


def indicators_ee(site: dict, project: str | None):
    import earth_engine as ee_mod

    try:
        import ee

        ee.Initialize(project=project) if project else ee.Initialize()
    except Exception as exc:  # noqa: BLE001
        raise ee_mod.EarthEngineUnavailable(str(exc))

    geom = ee_mod.SiteGeometry(
        site_code=site["site_code"], lat=float(site["lat"]), lon=float(site["lon"])
    )
    return ee_mod.extract_all(geom, demo_series.years())


def build(source: str, project: str | None) -> dict:
    rows = load_inventory()
    features = []
    n_live = n_demo = 0

    for site in rows:
        used = "demo"
        indicators = None
        if source == "ee":
            try:
                indicators = indicators_ee(site, project)
                used = "earth-engine"
                n_live += 1
            except Exception as exc:  # noqa: BLE001
                print(f"  ! {site['site_code']}: EE failed ({exc}); using demo", file=sys.stderr)
        if indicators is None:
            indicators = demo_series.generate(site)
            n_demo += 1

        assessment = ci.assess(indicators)
        features.append(
            {
                "site_code": site["site_code"],
                "name": site["name"],
                "country": site["country"],
                "region": site["region"],
                "lat": float(site["lat"]),
                "lon": float(site["lon"]),
                "area_ha": int(float(site["area_ha"])),
                "designated": int(site["designated"]),
                "wetland_type": site["wetland_type"],
                "source": used,
                "wci": assessment["wci"],
                "status": assessment["status"],
                "trend": assessment["trend"],
                "trend_slope": assessment["trend_slope"],
                "latest_year": assessment["latest_year"],
                "subscores": assessment["subscores"],
                "latest_indicators": assessment["latest_indicators"],
                "series": {
                    "years": demo_series.years(),
                    "wci": [assessment["wci_series"].get(y) for y in demo_series.years()],
                    "surface_water_extent": [indicators["surface_water_extent"][y] for y in demo_series.years()],
                    "ndvi": [indicators["ndvi"][y] for y in demo_series.years()],
                    "precipitation": [indicators["precipitation"][y] for y in demo_series.years()],
                    "lst_anomaly": [indicators["lst_anomaly"][y] for y in demo_series.years()],
                },
            }
        )

    features.sort(key=lambda f: f["wci"])
    status_counts: dict[str, int] = {}
    for f in features:
        status_counts[f["status"]] = status_counts.get(f["status"], 0) + 1

    return {
        "meta": {
            "title": "Global Ramsar Wetland Condition Monitor",
            "generated_from": source,
            "n_sites": len(features),
            "n_earth_engine": n_live,
            "n_demo": n_demo,
            "year_range": [demo_series.years()[0], demo_series.years()[-1]],
            "index": {
                "name": "Wetland Condition Index (WCI)",
                "weights": ci.WEIGHTS,
                "status_bands": {"Good": ">=70", "Fair": "50-69", "Poor": "30-49", "Critical": "<30"},
            },
            "status_counts": status_counts,
        },
        "sites": features,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", choices=["demo", "ee"], default="demo")
    ap.add_argument("--project", default=None, help="Google Cloud project for Earth Engine")
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()

    data = build(args.source, args.project)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(data, separators=(",", ":")))
    m = data["meta"]
    print(f"Wrote {out} - {m['n_sites']} sites "
          f"({m['n_earth_engine']} live, {m['n_demo']} demo); "
          f"status {m['status_counts']}")


if __name__ == "__main__":
    main()
