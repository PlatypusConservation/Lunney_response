"""
Spatial-coverage bias analysis for the Lunney rebuttal.
Question: are Daniel Lunney's community wildlife survey records spatially
concentrated in the settled coastal/eastern-draining catchments (where platypus
persist) and under-sampling the inland Murray-Darling Basin / far south-west
(where declines are documented)? If so, a survey-based "no change in
distribution" finding could partly be a coverage artefact.

Lunney survey records are used for SPATIAL coverage only (location valid even
when undated). British/Australian spelling.
"""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/analysis")
from common import load_grid, RAW, OUT, assign_cells
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from shapely.geometry import shape
from shapely.ops import unary_union
from scipy.stats import chi2_contingency

FIG = "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/figures"
LUNNEY = ["Dan Lunney's Community Wildlife Survey", "2019-21 Community Wildlife Survey"]

# ---------------------------------------------------------------------------
# Grid + NSW frame
# ---------------------------------------------------------------------------
polys, cell_id, kml_ids, cents = load_grid()
nsw_cells = set(np.load(f"{OUT}/nsw_cells.npy").tolist())
idx = {int(c): i for i, c in enumerate(cell_id)}
cell_lon = {int(c): cents[idx[c], 0] for c in nsw_cells}
cell_lat = {int(c): cents[idx[c], 1] for c in nsw_cells}

# ---------------------------------------------------------------------------
# EAST / INLAND SPLIT RULE
# ---------------------------------------------------------------------------
# A point/cell is classified as COASTAL-EAST (eastern-draining, east of the
# Great Dividing Range) or INLAND-WEST (Murray-Darling Basin / western-draining)
# by a latitude-dependent longitude threshold that tracks the Great Dividing
# Range crest -- the topographic divide separating coastal catchments from the
# Murray-Darling Basin. The crest runs at higher longitude in the north and
# swings west toward the south. Anchor longitudes of the divide by latitude
# (degrees E), from standard NSW physiographic/MDB-boundary references:
#     lat -28.5 (far north / Qld border) -> 152.0
#     lat -31.5 (New England)            -> 151.3
#     lat -33.5 (central tablelands)     -> 149.8
#     lat -35.5 (southern tablelands)    -> 149.0
#     lat -37.0 (far south / Vic border) -> 148.2
# Linear interpolation between anchors; clamp outside range.
_anchor_lat = np.array([-37.0, -35.5, -33.5, -31.5, -28.5])
_anchor_lon = np.array([148.2, 149.0, 149.8, 151.3, 152.0])
def divide_lon(lat):
    return np.interp(lat, _anchor_lat, _anchor_lon)
def classify(lon, lat):
    # east (coastal) if lon >= divide longitude at that latitude
    return np.where(np.asarray(lon) >= divide_lon(np.asarray(lat)), "coastal_east", "inland_west")

# ---------------------------------------------------------------------------
# 1. Lunney survey records (RAW download) -> NSW, assign cells
# ---------------------------------------------------------------------------
raw = pd.read_csv(RAW, usecols=["datasetName", "stateProvince",
                                "decimalLatitude", "decimalLongitude", "year"],
                  low_memory=False)
lun = raw[raw.datasetName.isin(LUNNEY)].copy()
lun = lun.dropna(subset=["decimalLatitude", "decimalLongitude"])
lun["lon"] = lun.decimalLongitude; lun["lat"] = lun.decimalLatitude
# assign to grid cells
lun_cells = assign_cells(None, lun.lon.values, lun.lat.values, polys, cell_id)
lun["cell_id"] = lun_cells
# NSW flag: state in {NSW, ACT} OR cell in NSW frame (matches D1)
lun["in_nsw_frame"] = lun.cell_id.isin(nsw_cells)
lun_nsw = lun[(lun.stateProvince.isin(["New South Wales", "Australian Capital Territory"]))
              | (lun.in_nsw_frame)].copy()
# restrict spatial analysis to records whose cell is in the NSW frame (so the
# grid-based coverage numbers are internally consistent); also keep all NSW
# records for the raw east/west point split
lun_nsw["region"] = classify(lun_nsw.lon.values, lun_nsw.lat.values)

n_lun_total = len(lun)
n_lun_nsw = len(lun_nsw)
print(f"Lunney survey records (raw, with coords): {n_lun_total}")
print(f"Lunney survey records flagged NSW: {n_lun_nsw}")
reg_counts = lun_nsw.region.value_counts()
print("Region split (all NSW Lunney records):")
print(reg_counts)
print((reg_counts / n_lun_nsw * 100).round(1))

# In-frame subset (cell within NSW 957-cell frame)
lun_frame = lun_nsw[lun_nsw.cell_id.isin(nsw_cells)].copy()
print(f"Lunney records whose cell is in the 957-cell NSW frame: {len(lun_frame)}")
reg_counts_frame = lun_frame.region.value_counts()
print("Region split (in-frame):"); print(reg_counts_frame)

# ---------------------------------------------------------------------------
# Survey-covered cells
# ---------------------------------------------------------------------------
lun_covered_cells = set(int(c) for c in lun_frame.cell_id.unique())
n_covered = len(lun_covered_cells)
n_nsw_cells = len(nsw_cells)
print(f"\nNSW 25 km cells: {n_nsw_cells}")
print(f"Cells with >=1 Lunney survey record: {n_covered} ({n_covered/n_nsw_cells*100:.1f}%)")

# cell regions
cell_region = {c: classify(cell_lon[c], cell_lat[c]).item() for c in nsw_cells}
covered_east = sum(1 for c in lun_covered_cells if cell_region[c] == "coastal_east")
covered_west = sum(1 for c in lun_covered_cells if cell_region[c] == "inland_west")
total_east = sum(1 for c in nsw_cells if cell_region[c] == "coastal_east")
total_west = sum(1 for c in nsw_cells if cell_region[c] == "inland_west")
print(f"NSW cells: coastal_east={total_east}, inland_west={total_west}")
print(f"Survey-covered cells: east={covered_east} ({covered_east/total_east*100:.1f}% of east cells), "
      f"west={covered_west} ({covered_west/total_west*100:.1f}% of west cells)")

# ---------------------------------------------------------------------------
# 2a. Other NSW ALA records (Lunney-excluded) for comparison
# ---------------------------------------------------------------------------
other = pd.read_csv(f"{OUT}/nsw_platypus_records_allyears_noLunney.csv", low_memory=False)
other = other[other.cell_id.isin(nsw_cells)].copy()
other["region"] = classify(other.lon.values, other.lat.values)
oth_reg = other.region.value_counts()
print("\nOther NSW ALA records (Lunney-excluded), region split:")
print(oth_reg); print((oth_reg / len(other) * 100).round(1))
other_covered_cells = set(int(c) for c in other.cell_id.unique())
print(f"Cells with >=1 other-ALA record: {len(other_covered_cells)}")

# ---------------------------------------------------------------------------
# 2b. Coverage vs occupancy-change classes (effort-confounded; see D8)
# ---------------------------------------------------------------------------
chg = pd.read_csv(f"{OUT}/nsw_spatial_change.csv")
def cls(x):
    if x > 0.01: return "increase"
    if x < -0.01: return "decrease"
    return "stable"
chg["klass"] = chg.change.apply(cls)
chg["covered"] = chg.cell_id.isin(lun_covered_cells)
chg["region"] = chg.cell_id.map(cell_region)
ct_change = pd.crosstab(chg.klass, chg.covered)
ct_change["pct_covered"] = (ct_change.get(True, 0) /
                            (ct_change.get(True, 0) + ct_change.get(False, 0)) * 100).round(1)
print("\nLunney survey coverage by occupancy-change class (effort-confounded):")
print(ct_change)

# ---------------------------------------------------------------------------
# CONTINGENCY TESTS
# ---------------------------------------------------------------------------
# (i) Survey coverage (cell covered yes/no) x region (east/west)
cov_region = pd.DataFrame({
    "covered": [covered_east, covered_west],
    "not_covered": [total_east - covered_east, total_west - covered_west],
}, index=["coastal_east", "inland_west"])
chi1 = chi2_contingency(cov_region.values)
print("\n[TEST 1] Cell coverage x region")
print(cov_region)
print(f"chi2={chi1[0]:.2f}, p={chi1[1]:.3e}, dof={chi1[2]}")

# (ii) Survey RECORDS distribution east/west vs other-ALA records east/west
rec_tab = pd.DataFrame({
    "lunney": [reg_counts.get("coastal_east", 0), reg_counts.get("inland_west", 0)],
    "other_ala": [oth_reg.get("coastal_east", 0), oth_reg.get("inland_west", 0)],
}, index=["coastal_east", "inland_west"])
chi2t = chi2_contingency(rec_tab.values)
print("\n[TEST 2] Record counts: Lunney vs other-ALA  x  region")
print(rec_tab)
print(f"chi2={chi2t[0]:.2f}, p={chi2t[1]:.3e}, dof={chi2t[2]}")

# (iii) coverage in increase+stable vs decrease cells
chg["inc_stable"] = chg.klass.isin(["increase", "stable"])
ct3 = pd.crosstab(np.where(chg.inc_stable, "increase_stable", "decrease"), chg.covered)
chi3 = chi2_contingency(ct3.values)
print("\n[TEST 3] coverage x (increase/stable vs decrease)")
print(ct3)
print(f"chi2={chi3[0]:.2f}, p={chi3[1]:.3e}, dof={chi3[2]}")

# ---------------------------------------------------------------------------
# CSV summaries
# ---------------------------------------------------------------------------
summ = pd.DataFrame({
    "region": ["coastal_east", "inland_west", "total"],
    "lunney_records": [reg_counts.get("coastal_east",0), reg_counts.get("inland_west",0), n_lun_nsw],
    "lunney_records_pct": [round(reg_counts.get("coastal_east",0)/n_lun_nsw*100,1),
                           round(reg_counts.get("inland_west",0)/n_lun_nsw*100,1), 100.0],
    "lunney_records_inframe": [reg_counts_frame.get("coastal_east",0),
                               reg_counts_frame.get("inland_west",0), len(lun_frame)],
    "other_ala_records": [oth_reg.get("coastal_east",0), oth_reg.get("inland_west",0), len(other)],
    "other_ala_pct": [round(oth_reg.get("coastal_east",0)/len(other)*100,1),
                      round(oth_reg.get("inland_west",0)/len(other)*100,1), 100.0],
    "nsw_cells": [total_east, total_west, n_nsw_cells],
    "survey_covered_cells": [covered_east, covered_west, n_covered],
    "pct_cells_covered": [round(covered_east/total_east*100,1),
                          round(covered_west/total_west*100,1),
                          round(n_covered/n_nsw_cells*100,1)],
})
summ.to_csv(f"{OUT}/lunney_coverage_by_region.csv", index=False)
ct_change.to_csv(f"{OUT}/lunney_coverage_by_changeclass.csv")
print("\nSaved lunney_coverage_by_region.csv and lunney_coverage_by_changeclass.csv")

# stash numbers for the markdown writer
import json as _json
stats = dict(
    n_lun_total=int(n_lun_total), n_lun_nsw=int(n_lun_nsw), n_lun_frame=int(len(lun_frame)),
    east_rec=int(reg_counts.get("coastal_east",0)), west_rec=int(reg_counts.get("inland_west",0)),
    east_pct=round(reg_counts.get("coastal_east",0)/n_lun_nsw*100,1),
    west_pct=round(reg_counts.get("inland_west",0)/n_lun_nsw*100,1),
    other_east=int(oth_reg.get("coastal_east",0)), other_west=int(oth_reg.get("inland_west",0)),
    other_east_pct=round(oth_reg.get("coastal_east",0)/len(other)*100,1),
    other_west_pct=round(oth_reg.get("inland_west",0)/len(other)*100,1),
    n_nsw_cells=int(n_nsw_cells), n_covered=int(n_covered),
    pct_covered=round(n_covered/n_nsw_cells*100,1),
    total_east=int(total_east), total_west=int(total_west),
    covered_east=int(covered_east), covered_west=int(covered_west),
    pct_east_cov=round(covered_east/total_east*100,1),
    pct_west_cov=round(covered_west/total_west*100,1),
    chi1=round(chi1[0],2), p1=chi1[1], chi2=round(chi2t[0],2), p2=chi2t[1],
    chi3=round(chi3[0],2), p3=chi3[1],
    ct_change=ct_change.to_dict(), ct3=ct3.to_dict(),
)
_json.dump(stats, open(f"{OUT}/_spatial_stats.json","w"), indent=2, default=str)

# ---------------------------------------------------------------------------
# 4. FIGURE
# ---------------------------------------------------------------------------
gj = json.load(open(f"{OUT}/states.geojson"))
geom = {f["properties"]["STATE_NAME"]: shape(f["geometry"]) for f in gj["features"]}
nsw_poly = unary_union([geom["New South Wales"], geom["Australian Capital Territory"]])

def plot_poly(g, ax, **kw):
    gs = g.geoms if g.geom_type == "MultiPolygon" else [g]
    for gg in gs:
        ax.plot(*gg.exterior.xy, **kw)

fig, ax = plt.subplots(figsize=(10, 7.5))
plot_poly(nsw_poly, ax, color="0.4", lw=0.8)
# divide line
lat_line = np.linspace(-37.3, -28.2, 200)
ax.plot(divide_lon(lat_line), lat_line, color="black", lw=1.6, ls="--",
        label="Great Dividing Range / MDB boundary (split rule)")
# other ALA
ax.scatter(other.lon, other.lat, s=5, c="#bbbbbb", alpha=0.5,
           label=f"Other NSW ALA platypus records (n={len(other):,})", zorder=2)
# Lunney
ce = lun_nsw[lun_nsw.region == "coastal_east"]
iw = lun_nsw[lun_nsw.region == "inland_west"]
ax.scatter(ce.lon, ce.lat, s=10, c="#1f78b4", alpha=0.7,
           label=f"Lunney surveys, coastal-east (n={len(ce):,})", zorder=3)
ax.scatter(iw.lon, iw.lat, s=14, c="#e31a1c", alpha=0.85, marker="^",
           label=f"Lunney surveys, inland-west (n={len(iw):,})", zorder=4)
ax.set_xlabel("Longitude (E)"); ax.set_ylabel("Latitude")
ax.set_title("Lunney community wildlife survey coverage vs other ALA platypus records, NSW")
ax.legend(loc="lower left", fontsize=8, framealpha=0.9)
ax.set_aspect(1.15); ax.set_xlim(140.8, 154.2); ax.set_ylim(-37.6, -27.9)
fig.tight_layout()
fig.savefig(f"{FIG}/lunney_survey_coverage.png", dpi=160)
fig.savefig(f"{FIG}/lunney_survey_coverage.pdf")
print(f"\nSaved figure to {FIG}/lunney_survey_coverage.png/.pdf")
