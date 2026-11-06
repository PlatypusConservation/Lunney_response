"""Supplementary Table S4.3 -- three-year recent windows of equal duration.

Derives the duration-matched window table from `nsw_20km_replication.csv`,
the output of `a3_20km.py`, so that Table S4.3 has an explicit provenance
rather than being a hand-assembled result file.

Input : nsw_20km_replication.csv   (written by a3_20km.py; five windows x
                                    two datasets, 20 km grid, default origin)
Output: a3_20km_window_duration_S4_3_R1.csv

The `cells_per_year_of_window` column is carried for continuity with the
originally deposited file, but is NOT quoted anywhere in the manuscript:
occupied-cell counts saturate rather than accumulating linearly with window
length, so a per-year normalisation over-corrects (Supplementary S4).  Windows
of equal duration, not a per-year normalisation, are the defensible correction.
"""
import os
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))

DURATION = {
    "1986-1988 (Lunney '1987')": 3,
    "2005-2007 (Lunney '2006')": 3,
    "2018-2024 (recent)": 7,
    "2018-2020 (recent, 3 yr)": 3,
    "2022-2024 (recent, 3 yr)": 3,
}
DATASET_ORDER = ["ALA excl. Lunney surveys", "all ALA (incl focal)"]
WINDOW_ORDER = list(DURATION)

src = pd.read_csv(os.path.join(_HERE, "nsw_20km_replication.csv"))
src["duration_years"] = src.window.map(DURATION)
src["records_per_year"] = (src.n_records / src.duration_years).round(1)
src["cells_per_year_of_window"] = (
    src.occupied_20km_cells / src.duration_years).round(1)
src["records_per_cell"] = (src.n_records / src.occupied_20km_cells).round(2)

src["_d"] = src.dataset.map({d: i for i, d in enumerate(DATASET_ORDER)})
src["_w"] = src.window.map({w: i for i, w in enumerate(WINDOW_ORDER)})
out = src.sort_values(["_d", "_w"])[
    ["dataset", "window", "duration_years", "n_records", "records_per_year",
     "occupied_20km_cells", "cells_per_year_of_window", "records_per_cell"]]

dest = os.path.join(_HERE, "a3_20km_window_duration_S4_3_R1.csv")
out.to_csv(dest, index=False)
print(out.to_string(index=False))
print("\nWrote", os.path.basename(dest))

prev = os.path.join(_HERE, "a3_20km_window_duration_S4_3.csv")
if os.path.exists(prev):
    a = pd.read_csv(prev).sort_values(["dataset", "window"]).reset_index(drop=True)
    b = pd.read_csv(dest).sort_values(["dataset", "window"]).reset_index(drop=True)
    same = a[sorted(a.columns)].equals(b[sorted(b.columns)])
    print("Comparison with the previously deposited "
          "a3_20km_window_duration_S4_3.csv: %s"
          % ("IDENTICAL" if same else "DIFFERS -- inspect"))
    if not same:
        print(a.compare(b).to_string())
print("DONE a3_window_duration_table_R1")
