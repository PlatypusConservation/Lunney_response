"""
Coverage analysis restricted to the 2006 community wildlife survey (AZ26036 R2).

WHY THIS SCRIPT EXISTS
----------------------
`ms_04_catchment.py` and `spatial_coverage.py` select the focal deposits as

    FOCAL = {"Dan Lunney's Community Wildlife Survey",
             "2019-21 Community Wildlife Survey"}

over ALL years. That pools two different surveys: 810 of the 3,433 focal
records (23.6 per cent) belong to the 2019-21 Community Wildlife Survey, which
postdates the 1987-2006 comparison entirely. Section S8 / Figure 3 describe the
coverage of the 2006 survey, so the 2019-21 deposit must be dropped.

SELECTION RULE ADOPTED (filter on the SURVEY, not on the sighting date)
-----------------------------------------------------------------------
    datasetName == "Dan Lunney's Community Wildlife Survey"
      (equivalently, in the raw Atlas download:
       dataResourceUid == "dr368" (NSW BioNet Atlas) AND datasetID == 65)

In the raw download the two deposits separate cleanly on datasetID:
    datasetID 65   -> Dan Lunney's Community Wildlife Survey   n = 2,623
    datasetID 3504 -> 2019-21 Community Wildlife Survey        n =   810

Within datasetID 65 every record shares the same provenance metadata
(recordedBy 'UNK', catalogNumber 'WS-nnnnn', recordNumber 'Form: nnnnn',
coordinateUncertaintyInMeters 10,000, one bibliographic-citation timestamp),
and eventDate takes only nine values, dominated by two placeholders:
    2004-07-01  n = 1,649   (Lunney et al. 2026: the paper 'reports
                             specifically on the Platypus for the 2 years
                             leading to 2006')
    1980-01-01  n =   963   (sightings respondents dated to earlier years)
195 survey form numbers occur in BOTH date bins, and paired records sharing a
form number lie a median of 1.4 km apart (random 1980/2004 pairs: 347 km;
76 per cent of paired records within 25 km against 3 per cent at random).
The two date bins are therefore the same respondent forms reporting sightings
of different vintages, not two surveys. Filtering on eventDate would split a
single survey's coverage; the quantity of interest is where the 2006 survey
obtained coverage, so the filter is on the deposit. A sighting-date variant is
reported as a sensitivity only.

Outputs (all new files; nothing existing is overwritten):
    rangemask_catchment_classes_2006.csv
    rangemask_region_summary_2006.csv
    rangemask_northern_mdb_2006.csv
    rangemask_catchment_group_2006.csv
    coverage_2006_console.txt   (written by the caller via tee)

Run: PYTHONPATH=/tmp/pylibs MPLCONFIGDIR=/tmp python3 coverage_2006_build_R2.py
"""
import os
import numpy as np
import pandas as pd
import shapefile
from shapely.geometry import Polygon, Point
from shapely.prepared import prep
from shapely.strtree import STRtree
from shapely.ops import unary_union

HERE = os.path.dirname(os.path.abspath(__file__))
SHP = os.environ.get(
    "CATCHMENTS_SHP",
    os.path.join(os.path.expanduser("~"), "mnt", "Catchment_Boundaries_NSW",
                 "Data", "Catchments"))

SURVEY_2006 = "Dan Lunney's Community Wildlife Survey"
SURVEY_2019 = "2019-21 Community Wildlife Survey"
FOCAL_ALL = [SURVEY_2006, SURVEY_2019]
WINS = [("2004-2010", 2004, 2010), ("2011-2017", 2011, 2017), ("2018-2024", 2018, 2024)]

# ---- east / inland split rule, verbatim from spatial_coverage.py -----------
_alat = np.array([-37.0, -35.5, -33.5, -31.5, -28.5])
_alon = np.array([148.2, 149.0, 149.8, 151.3, 152.0])
def divide_lon(lat): return np.interp(lat, _alat, _alon)
def classify(lon, lat):
    return np.where(np.asarray(lon) >= divide_lon(np.asarray(lat)),
                    "coastal_east", "inland_west")

MDB = {'MACINTYRE', 'MOONIE(NOT_NOTIFIED)', 'CONDAMINE/CULGOA(NOT_NOTIFIED)',
       'WARREGO(NOT_NOTIFIED)', 'PAROO(NOT_NOTIFIED)', 'LAKE.FROME(NOT_NOTIFIED)',
       'COOPER(NOT_NOTIFIED)', 'BULLOO(NOT_NOTIFIED)', 'GWYDIR.RIVER.C.A.',
       'LAKE.BANCANNIA(NOT_NOTIFIED)', 'NAMOI', 'MACQUARIE', 'DARLING(NOT_NOTIFIED)',
       'CASTLEREAGH', 'LAKE.VICTORIA(NOT_NOTIFIED)', 'LACHLAN', 'MURRUMBIDGEE',
       'MURRAY', 'A.C.T.', 'SNOWY', 'LAKE GEORGE', 'PEACOCK.CREEK(NOT_NOTIFIED)'}
def grp(tag): return None if tag is None else ('MDB' if tag in MDB else 'Coastal')

NMDB = ['NAMOI', 'GWYDIR.RIVER.C.A.', 'MACQUARIE', 'MACINTYRE', 'CASTLEREAGH',
        'CONDAMINE/CULGOA(NOT_NOTIFIED)']

# ---------------------------------------------------------------- inputs ----
cells = pd.read_csv(os.path.join(HERE, "ms_cell_state_catchment.csv"))
nsw = cells[cells.state == "NSW"].copy()
nsw_cells = set(np.load(os.path.join(HERE, "nsw_cells.npy")).tolist())
cell_cat = dict(zip(cells.cell_id, cells.catchment))
rm = pd.read_csv(os.path.join(HERE, "range_mask_cells.csv")).set_index("cell_id")
cell_class = rm["class"].to_dict()
oldct = pd.read_csv(os.path.join(HERE, "rangemask_catchment_classes.csv")).set_index("catchment")

inframe = cells[cells.cell_id.isin(nsw_cells)]
cell_region = {int(r.cell_id): str(classify(r.lon, r.lat)) for r in inframe.itertuples()}

recs = pd.read_csv(os.path.join(HERE, "records_with_cells_allyears.csv"), low_memory=False)

# ---- catchment polygons, for assigning survey records by their own lat/lon --
rc = shapefile.Reader(shp=open(SHP + ".shp", "rb"), dbf=open(SHP + ".dbf", "rb"),
                      shx=open(SHP + ".shx", "rb"))
cat_polys = {}
for rec, sh in zip(rc.records(), rc.shapes()):
    tag = rec["TAG"]; parts = list(sh.parts) + [len(sh.points)]
    rings = [sh.points[parts[i]:parts[i + 1]] for i in range(len(parts) - 1)]
    g = unary_union([Polygon(r) for r in rings if len(r) >= 4])
    cat_polys[tag] = unary_union([cat_polys[tag], g]) if tag in cat_polys else g
cnames = list(cat_polys.keys()); cgeoms = [cat_polys[n] for n in cnames]
cprep = [prep(g) for g in cgeoms]; ctree = STRtree(cgeoms)
def assign(lon, lat):
    out = []
    for x, y in zip(lon, lat):
        pt = Point(x, y); hit = None
        for j in ctree.query(pt):
            if cprep[j].contains(pt) or cgeoms[j].covers(pt):
                hit = cnames[j]; break
        out.append(hit)
    return out

# ---------------------------------------------------------------- helpers ---
def region_table(sel, label):
    fr = sel[sel.cell_id.isin(nsw_cells)]
    covered = set(int(c) for c in fr.cell_id.unique())
    rows = []
    defs = {"all_nsw_old": lambda c: True,
            "in_range_incl_marginal": lambda c: cell_class.get(c) != "excluded",
            "in_range_core_only": lambda c: cell_class.get(c) == "core"}
    for vname, keep in defs.items():
        for reg in ("coastal_east", "inland_west"):
            cl = [c for c in cell_region if keep(c) and cell_region[c] == reg]
            cv = sum(1 for c in cl if c in covered)
            rows.append(dict(selection=label, version=vname, region=reg,
                             n_cells=len(cl), covered=cv,
                             pct=round(100 * cv / len(cl), 1)))
    return pd.DataFrame(rows), covered, fr

def catchment_table(sel, label):
    lun = sel.dropna(subset=["lon", "lat"]).copy()
    lun["catchment"] = assign(lun.lon.values, lun.lat.values)
    lun = lun[lun.catchment.notna()]
    covered_cells = set(int(c) for c in sel[sel.cell_id.isin(nsw_cells)].cell_id.unique())
    ncell = nsw.groupby("catchment").cell_id.nunique()
    rows = []
    for tag in sorted(ncell.index):
        frame_cells = [c for c in inframe[inframe.catchment == tag].cell_id]
        cov_cells = sum(1 for c in frame_cells if int(c) in covered_cells)
        lr = int((lun.catchment == tag).sum())
        rows.append(dict(catchment=tag, group=grp(tag), n_cells=int(ncell[tag]),
                         total_effort=int(oldct.loc[tag, "total_effort"]),
                         eff_2004_2010=int(oldct.loc[tag, "eff_2004_2010"]),
                         eff_2011_2017=int(oldct.loc[tag, "eff_2011_2017"]),
                         eff_2018_2024=int(oldct.loc[tag, "eff_2018_2024"]),
                         lunney_records=lr, covered=int(lr >= 1),
                         platypus_records=int(oldct.loc[tag, "platypus_records"]),
                         mask_class=oldct.loc[tag, "mask_class"],
                         frame_cells=len(frame_cells),
                         lunney_covered_cells=cov_cells,
                         pct_cells_covered=round(100 * cov_cells / len(frame_cells), 1)
                         if frame_cells else float("nan")))
    return pd.DataFrame(rows).set_index("catchment"), lun

def group_summary(ct):
    out = []
    for vname, keep in [("all_nsw_old", lambda r: True),
                        ("in_range_incl_marginal", lambda r: r.mask_class != "excluded"),
                        ("in_range_core_only", lambda r: r.mask_class == "core")]:
        s = ct[[keep(r) for r in ct.itertuples()]]
        g = s.groupby("group").agg(n_catchments=("n_cells", "size"),
                                   n_cells=("n_cells", "sum"),
                                   total_effort=("total_effort", "sum"),
                                   lunney_records=("lunney_records", "sum"),
                                   covered=("covered", "sum"),
                                   platypus_records=("platypus_records", "sum")).reset_index()
        g["version"] = vname
        g["pct_effort"] = (100 * g.total_effort / g.total_effort.sum()).round(1)
        g["pct_lunney"] = (100 * g.lunney_records / g.lunney_records.sum()).round(1)
        g["pct_catchments_covered"] = (100 * g.covered / g.n_catchments).round(1)
        out.append(g)
    return pd.concat(out, ignore_index=True)

# ---------------------------------------------------------------- run -------
sel_all = recs[recs.datasetName.isin(FOCAL_ALL)].dropna(subset=["lon", "lat"])
sel_06 = recs[recs.datasetName == SURVEY_2006].dropna(subset=["lon", "lat"]).copy()
sel_06["ed"] = sel_06.eventDate.str[:10]
sel_06_recent = sel_06[sel_06.ed >= "2003-01-01"]

print("RECORD COUNTS")
print("  focal deposits, both surveys (published selection): %d" % len(sel_all))
print("  2006 survey deposit only                          : %d" % len(sel_06))
print("  2019-21 deposit (now dropped)                     : %d  (%.1f per cent of the old pool)"
      % (len(sel_all) - len(sel_06), 100 * (len(sel_all) - len(sel_06)) / len(sel_all)))
print("  2006 deposit, sighting date >= 2003 (sensitivity) : %d" % len(sel_06_recent))

for sel, lab in [(sel_all, "published (both surveys)"),
                 (sel_06, "2006 survey only"),
                 (sel_06_recent, "2006 survey, sighting date >=2003")]:
    rt, cov, fr = region_table(sel, lab)
    print("\n" + "=" * 92)
    print("%s | records %d | in 957-cell NSW frame %d | cells covered %d"
          % (lab, len(sel), len(fr), len(cov)))
    print(rt.to_string(index=False))

ct_all, _ = catchment_table(sel_all, "published")
ct_06, lun06 = catchment_table(sel_06, "2006")

print("\n" + "=" * 92)
print("REPRODUCTION CHECK against rangemask_catchment_classes.csv (published selection)")
chk = ct_all.lunney_records.astype(int) - oldct.lunney_records.astype(int)
print("  catchments whose lunney_records differ:", list(chk[chk != 0].index) or "none")
print("  total effort identical:",
      int(ct_all.total_effort.sum()) == int(oldct.total_effort.sum()))

print("\nNORTHERN MURRAY-DARLING (Khurana et al. 2024 zone) -- 2006 survey only")
n06 = ct_06.loc[NMDB, ["mask_class", "frame_cells", "total_effort", "lunney_records",
                       "lunney_covered_cells", "pct_cells_covered", "platypus_records"]]
print(n06.to_string())
print("  TOTAL frame cells %d, survey records %d, covered cells %d (%.1f per cent)"
      % (n06.frame_cells.sum(), n06.lunney_records.sum(), n06.lunney_covered_cells.sum(),
         100 * n06.lunney_covered_cells.sum() / n06.frame_cells.sum()))
nall = ct_all.loc[NMDB]
print("  (published selection: covered cells %d of %d = %.1f per cent)"
      % (nall.lunney_covered_cells.sum(), nall.frame_cells.sum(),
         100 * nall.lunney_covered_cells.sum() / nall.frame_cells.sum()))

print("\nIN-RANGE CATCHMENTS WITH ZERO 2006 SURVEY RECORDS")
inr = ct_06[ct_06.mask_class != "excluded"]
print("  any class :", list(inr.index[inr.lunney_records == 0]))
print("  core only :", list(inr.index[(inr.lunney_records == 0) & (inr.mask_class == "core")]))

gs = group_summary(ct_06)
print("\nCOASTAL vs MDB SUMMARY -- 2006 survey only")
print(gs.to_string(index=False))

# ---------------------------------------------------------------- write -----
outs = {
    "rangemask_catchment_classes_2006.csv": ct_06.reset_index(),
    "rangemask_region_summary_2006.csv": region_table(sel_06, "2006 survey only")[0],
    "rangemask_northern_mdb_2006.csv": n06.reset_index(),
    "rangemask_catchment_group_2006.csv": gs,
}
for fn, df in outs.items():
    p = os.path.join(HERE, fn)
    if os.path.exists(p) and os.environ.get("ALLOW_R2_OVERWRITE") != "1":
        raise SystemExit("refusing to overwrite %s" % p)
    df.to_csv(p, index=False)
    print("wrote", p)
