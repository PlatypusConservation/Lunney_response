"""A3 grid-resolution and grid-origin sensitivity sweep (revision R1).

Generalises `a3_20km.py` from a single 20 km grid at the default (projection)
origin to a full sweep over grid cell sizes and grid origin offsets, for the
windows used in Supplementary Section S4.

What it does
------------
Applies Lunney et al.'s (2026) presence/absence occupied-grid-cell method to
Atlas of Living Australia New South Wales platypus records on a regular
square Albers equal-area tiling (EPSG:3577), a cell counting as occupied if
>= 1 NSW platypus record falls in it, and repeats the count for

  * cell sizes  : 10, 20, 25, 30 and 40 km
  * grid origins: the projection origin plus five offsets, expressed as a
                  fraction of the cell size in each axis -- a half-cell shift
                  in both axes (the origin reported in Table S4.2), a
                  half-cell shift in x only, a half-cell shift in y only, and
                  two quarter/three-quarter diagonal shifts
  * windows     : 1986-1988 ('1987'), 2005-2007 ('2006'), 2018-2024 (recent,
                  7 yr) and the two duration-matched three-year recent
                  windows 2018-2020 and 2022-2024 added at revision
  * datasets    : all ALA records, and ALA excluding the focal-author
                  deposits (the same focal-exclusion rule as `a3_20km.py`)

Outputs (written beside this script)
------------------------------------
  a3_grid_window_sensitivity_R1.csv          long form, one row per
                                             dataset x grid x origin x window
  a3_grid_window_direction_summary_R1.csv    one row per dataset x grid x
                                             origin, with the monotonicity
                                             flags and fold changes
  a3_grid_window_sensitivity_R1_console.txt  console log (provenance)

It also re-reads the previously deposited `a3_grid_window_sensitivity.csv`,
if present, and reports a cell-by-cell comparison over the combinations the
two files share (10/20/40 km, default and half-shift origins, the three
original windows).

Notes on conventions
--------------------
* "origin0" is the Albers projection origin: gx = floor(x / cell).
* "origin_half (shifted)" is a half-cell shift in BOTH axes:
  gx = floor((x - 0.5*cell) / cell), likewise for y.  This is the convention
  that reproduces Table S4.2; a shift in a single axis is reported here as
  well and gives different individual counts but the same direction.
* Record counts do not depend on the grid and are therefore identical across
  cell sizes and origins within a dataset x window.

Reproducibility: the script resolves its data directory from its own
location, so it runs unchanged from the archived package.
"""
import os
import sys
import json
import numpy as np
import pandas as pd

# Resolve the analysis directory from this script's own location, so the
# script is portable and archivable (see Supplementary Section S11).
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
OUT = _HERE

from shapely.geometry import shape, Point
from shapely.ops import unary_union
from shapely.prepared import prep
from pyproj import Transformer

_LOG = []


def say(msg=""):
    print(msg)
    _LOG.append(str(msg))


# ---------------------------------------------------------------- parameters
# Cell sizes in metres.  10-40 km is the range over which the main Reply
# claims invariance of direction; 25 and 30 km are added at revision so the
# claimed range is covered at five resolutions rather than three.
CELL_SIZES_M = [10000.0, 20000.0, 25000.0, 30000.0, 40000.0]

# Grid origin offsets as (fraction of cell in x, fraction of cell in y).
ORIGINS = [
    ("origin0",                    0.00, 0.00),
    ("origin_half (shifted)",      0.50, 0.50),
    ("origin_half_x",              0.50, 0.00),
    ("origin_half_y",              0.00, 0.50),
    ("origin_quarter (diagonal)",  0.25, 0.25),
    ("origin_threequarter (diag)", 0.75, 0.75),
]

WINDOWS = {
    "1986-1988 (Lunney '1987')": (1986, 1988),
    "2005-2007 (Lunney '2006')": (2005, 2007),
    "2018-2024 (recent)":        (2018, 2024),
    # Duration-matched three-year recent windows, added at revision for the
    # like-for-like check of Table S4.3.
    "2018-2020 (recent, 3 yr)":  (2018, 2020),
    "2022-2024 (recent, 3 yr)":  (2022, 2024),
}

# The three windows on which the direction-invariance claim of Table S4.2
# rests, and the two duration-matched alternatives to the seven-year window.
TRIPLE_ORIGINAL = ["1986-1988 (Lunney '1987')", "2005-2007 (Lunney '2006')",
                   "2018-2024 (recent)"]
TRIPLE_2018_20 = ["1986-1988 (Lunney '1987')", "2005-2007 (Lunney '2006')",
                  "2018-2020 (recent, 3 yr)"]
TRIPLE_2022_24 = ["1986-1988 (Lunney '1987')", "2005-2007 (Lunney '2006')",
                  "2022-2024 (recent, 3 yr)"]

FOCAL = {"Dan Lunney's Community Wildlife Survey",
         "2019-21 Community Wildlife Survey"}


# ------------------------------------------------------- data and NSW filter
def load_nsw_records():
    """Return the NSW platypus records with Albers x, y attached.

    Identical selection to `a3_20km.py`: NSW membership is stateProvince in
    {New South Wales, Australian Capital Territory} OR the point falling
    inside the NSW+ACT polygon union.
    """
    gj = json.load(open(f"{OUT}/states.geojson"))
    geom = {f["properties"]["STATE_NAME"]: shape(f["geometry"])
            for f in gj["features"]}
    nsw_poly = unary_union([geom["New South Wales"],
                            geom["Australian Capital Territory"]])

    df = pd.read_csv(f"{OUT}/records_with_cells_allyears.csv", low_memory=False)
    df["is_focal"] = df.datasetName.isin(FOCAL)

    to3577 = Transformer.from_crs(4326, 3577, always_xy=True)
    nsw_prep = prep(nsw_poly)
    state_nsw = df.stateProvince.isin(["New South Wales",
                                       "Australian Capital Territory"])
    pin = np.zeros(len(df), dtype=bool)
    lons = df.lon.values
    lats = df.lat.values
    for i in np.where((~state_nsw).values)[0]:
        if nsw_prep.covers(Point(lons[i], lats[i])):
            pin[i] = True
    df["nsw"] = state_nsw.values | pin

    nsw = df[df.nsw].copy()
    x, y = to3577.transform(nsw.lon.values, nsw.lat.values)
    return nsw.assign(x=x, y=y)


# ------------------------------------------------------------- the grid sweep
def occupied_cells(sub, cell_m, off_x, off_y):
    """Number of distinct occupied cells at cell size `cell_m` (metres) with
    the grid origin shifted by (off_x, off_y) cell fractions."""
    if len(sub) == 0:
        return 0
    gx = np.floor((sub.x.values - off_x * cell_m) / cell_m).astype(np.int64)
    gy = np.floor((sub.y.values - off_y * cell_m) / cell_m).astype(np.int64)
    return len(set(zip(gx.tolist(), gy.tolist())))


def sweep(nsw):
    rows = []
    panels = [("all ALA (incl focal)", nsw),
              ("ALA excl. Lunney surveys", nsw[~nsw.is_focal])]
    for ds_label, data in panels:
        for cell_m in CELL_SIZES_M:
            km = int(round(cell_m / 1000.0))
            grid_label = f"{km}km (current)" if km == 20 else f"{km}km"
            for org_label, ox, oy in ORIGINS:
                for w_label, (a, b) in WINDOWS.items():
                    w = data[(data.yr >= a) & (data.yr <= b)]
                    rows.append(dict(
                        dataset=ds_label,
                        grid=grid_label,
                        grid_km=km,
                        origin=org_label,
                        origin_offset_x_cells=ox,
                        origin_offset_y_cells=oy,
                        window=w_label,
                        window_start=a,
                        window_end=b,
                        duration_years=b - a + 1,
                        occupied_cells=occupied_cells(w, cell_m, ox, oy),
                        n_records=len(w),
                    ))
    return pd.DataFrame(rows)


def direction_summary(long_df, triple, tag):
    """Monotonicity and fold change across a three-window sequence."""
    rows = []
    keys = ["dataset", "grid", "grid_km", "origin"]
    for key, g in long_df.groupby(keys, sort=False):
        g = g.set_index("window")
        if not all(w in g.index for w in triple):
            continue
        occ = [int(g.loc[w, "occupied_cells"]) for w in triple]
        rec = [int(g.loc[w, "n_records"]) for w in triple]
        rows.append(dict(
            zip(keys, key),
            window_set=tag,
            w1=triple[0], w2=triple[1], w3=triple[2],
            occ_w1=occ[0], occ_w2=occ[1], occ_w3=occ[2],
            occ_monotonic_up=bool(occ[0] < occ[1] < occ[2]),
            rec_w1=rec[0], rec_w2=rec[1], rec_w3=rec[2],
            rec_monotonic_up=bool(rec[0] < rec[1] < rec[2]),
            occ_fold_w1_w3=round(occ[2] / occ[0], 2) if occ[0] else np.nan,
            occ_fold_w2_w3=round(occ[2] / occ[1], 2) if occ[1] else np.nan,
            rec_fold_w1_w3=round(rec[2] / rec[0], 2) if rec[0] else np.nan,
        ))
    return pd.DataFrame(rows)


# ------------------------------------------------ comparison with the deposit
def compare_with_deposit(long_df):
    """Cell-by-cell comparison against the previously deposited
    `a3_grid_window_sensitivity.csv` over the combinations both files share."""
    # Look beside this script first (project working tree), then in the
    # archived package's outputs/ directory.
    dep_path = f"{OUT}/a3_grid_window_sensitivity.csv"
    if not os.path.exists(dep_path):
        alt = os.path.join(os.path.dirname(OUT), "outputs",
                           "a3_grid_window_sensitivity.csv")
        if os.path.exists(alt):
            dep_path = alt
    if not os.path.exists(dep_path):
        say("\n[compare] deposited a3_grid_window_sensitivity.csv not found; "
            "comparison skipped.")
        return None
    dep = pd.read_csv(dep_path)
    keys = ["dataset", "grid", "origin", "window"]
    mine = long_df[keys + ["occupied_cells", "n_records"]]
    m = dep.merge(mine, on=keys, how="left", suffixes=("_deposited", "_R1"))
    m["occupied_match"] = m.occupied_cells_deposited == m.occupied_cells_R1
    m["records_match"] = m.n_records_deposited == m.n_records_R1
    n = len(m)
    n_occ = int(m.occupied_match.sum())
    n_rec = int(m.records_match.sum())
    say("\n[compare] rows in deposited file: %d; matched on keys: %d"
        % (n, int(m.occupied_cells_R1.notna().sum())))
    say("[compare] occupied-cell counts identical: %d / %d" % (n_occ, n))
    say("[compare] record counts identical:        %d / %d" % (n_rec, n))
    bad = m[~(m.occupied_match & m.records_match)]
    if len(bad):
        say("[compare] DISCREPANCIES:")
        say(bad.to_string(index=False))
    else:
        say("[compare] EXACT REPRODUCTION of the deposited file "
            "on every shared cell.")
    m.to_csv(f"{OUT}/a3_grid_window_sensitivity_R1_vs_deposit.csv", index=False)
    return m


# ------------------------------------------------------------------ main flow
def main():
    nsw = load_nsw_records()
    say("NSW records all years (incl focal): %d" % len(nsw))
    say("NSW records all years (excl focal): %d" % int((~nsw.is_focal).sum()))

    long_df = sweep(nsw)
    long_df.to_csv(f"{OUT}/a3_grid_window_sensitivity_R1.csv", index=False)
    say("\nWrote a3_grid_window_sensitivity_R1.csv (%d rows: %d datasets x "
        "%d cell sizes x %d origins x %d windows)"
        % (len(long_df), long_df.dataset.nunique(), len(CELL_SIZES_M),
           len(ORIGINS), len(WINDOWS)))

    summ = pd.concat([
        direction_summary(long_df, TRIPLE_ORIGINAL, "original (3/3/7 yr)"),
        direction_summary(long_df, TRIPLE_2018_20, "recent 2018-2020 (3/3/3 yr)"),
        direction_summary(long_df, TRIPLE_2022_24, "recent 2022-2024 (3/3/3 yr)"),
    ], ignore_index=True)
    summ.to_csv(f"{OUT}/a3_grid_window_direction_summary_R1.csv", index=False)
    say("Wrote a3_grid_window_direction_summary_R1.csv (%d rows)" % len(summ))

    for tag, g in summ.groupby("window_set", sort=False):
        say("\n=== %s ===" % tag)
        say(g[["dataset", "grid", "origin", "occ_w1", "occ_w2", "occ_w3",
               "occ_monotonic_up", "occ_fold_w1_w3",
               "occ_fold_w2_w3"]].to_string(index=False))
        n_up = int(g.occ_monotonic_up.sum())
        say("occupied-cell counts rise monotonically in %d of %d "
            "grid x origin x dataset combinations" % (n_up, len(g)))
        if n_up < len(g):
            say("NOT monotonic in:")
            say(g[~g.occ_monotonic_up][["dataset", "grid", "origin", "occ_w1",
                                        "occ_w2", "occ_w3"]].to_string(index=False))
        say("fold w1->w3 range: %.2f to %.2f"
            % (g.occ_fold_w1_w3.min(), g.occ_fold_w1_w3.max()))
        say("fold w2->w3 range: %.2f to %.2f"
            % (g.occ_fold_w2_w3.min(), g.occ_fold_w2_w3.max()))

    compare_with_deposit(long_df)

    with open(f"{OUT}/a3_grid_window_sensitivity_R1_console.txt", "w") as fh:
        fh.write("\n".join(_LOG) + "\n")
    print("DONE a3_grid_window_sensitivity_R1")


if __name__ == "__main__":
    main()
