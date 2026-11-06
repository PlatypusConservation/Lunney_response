"""
Figure 3 (R2) — NSW catchments within the plausible platypus range:
recording effort and coverage of the 2006 survey of Lunney et al. (2026).

R2 supersedes R1 on one point only: **panel (b) is now restricted to the 2006
community wildlife survey.** The published selection pooled two deposits,
`{"Dan Lunney's Community Wildlife Survey", "2019-21 Community Wildlife
Survey"}`, across all years, so 810 of 3,433 records (23.6 per cent) plotted in
panel (b) came from the 2019-21 survey, which postdates the 1987-2006
comparison the manuscript is about. Panel (b) now uses the 2006 deposit alone
(datasetName == "Dan Lunney's Community Wildlife Survey"; Atlas dataResourceUid
dr368, datasetID 65; n = 2,623, of which 2,561 fall in the 957-cell NSW frame).
See `analysis/coverage_2006_build_R2.py` for the selection rule and its
justification, and `Revision/_worktext/RESULT_coverage_2006.md` for the
recomputed statistics.

**Panel (a) is unchanged and is unaffected by the fix.** Recording effort comes
from `effort_cellyear.csv`, built by `build_effort.py` from the broad
target-group Atlas pool (`ALA_occurrences_V4.csv`) over 2004-2024, reading only
latitude, longitude and year; it applies no dataset filter and never touches the
focal deposits. Its per-catchment values are byte-identical to R1.

Everything R1 corrected is retained:
  1. In-panel text names the source in full ("Lunney et al. (2026)"); bare
     surnames are banned by the revision style brief.
  2. Panel labels are "(a)" and "(b)", matching Figures 1 and 2.
  3. The legend appears in BOTH panels and names all three mask classes --
     grey "no record", hatched "marginal range", white "masked, outside
     plausible range" -- with the masked swatch drawn as it is drawn on the map
     (plain white, no hatch).
  4. "New South Wales" spelled out; en dash in "2004-2024"; 300 dpi; vector PDF
     and a greyscale proof.

The class scheme, colour maps, norms, extent and geometry are unchanged. Range
classes come from `analysis/rangemask_catchment_classes_2006.csv`:
  core     -- habitat within the plausible range
  marginal -- lowland northern-MDB rivers reached only by episodic dispersal
  excluded -- arid / endorheic far west, true absence; masked out (white)
Catchments with no 25 km grid-cell centroid at all (Paroo, Warrego, Bulloo,
Cooper, Lake Frome, Lake Bancannia, Lake George) are likewise off-range and
drawn white, so the state outline stays whole.

Outputs (new files; nothing existing is overwritten):
  figures/nsw_catchment_effort_coverage_R2.png   (300 dpi)
  figures/nsw_catchment_effort_coverage_R2.pdf   (vector)
  figures/nsw_catchment_effort_coverage_R2_grey.png  (greyscale proof)

Run:  PYTHONPATH=/tmp/pylibs MPLCONFIGDIR=/tmp python3 rangemask_02_figure_R2.py
Needs numpy, pandas, pyshp, matplotlib.
"""
import os
import numpy as np
import pandas as pd
import shapefile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly, Patch
from matplotlib.colors import LogNorm
from mpl_toolkits.axes_grid1 import make_axes_locatable

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(os.path.dirname(HERE), "figures")

# NSW catchment boundaries (GDA94 geographic). The submitted scripts carried a
# hard-coded session path that no longer resolves; set CATCHMENTS_SHP to point
# at the "Catchment_Boundaries_NSW/Data/Catchments" stem on this machine.
SHP = os.environ.get(
    "CATCHMENTS_SHP",
    os.path.join(os.path.expanduser("~"), "mnt", "Catchment_Boundaries_NSW",
                 "Data", "Catchments"),
)

CLASSES = os.path.join(HERE, "rangemask_catchment_classes_2006.csv")

NORECS = "#bdbdbd"   # in the table, but zero records on this panel's measure
EDGE = "#555555"
OFFRANGE = "white"   # masked: outside the plausible range
HATCH = "//"         # overlay marking marginal (episodic-dispersal) catchments

ct = pd.read_csv(CLASSES).set_index("catchment")
rc = shapefile.Reader(shp=open(SHP + ".shp", "rb"),
                      dbf=open(SHP + ".dbf", "rb"),
                      shx=open(SHP + ".shx", "rb"))
recs, shps = rc.records(), rc.shapes()


def rings(sh):
    parts = list(sh.parts) + [len(sh.points)]
    return [sh.points[parts[i]:parts[i + 1]] for i in range(len(parts) - 1)
            if parts[i + 1] - parts[i] >= 3]


def klass(tag):
    """core / marginal / excluded; catchments absent from the grid are excluded."""
    if tag not in ct.index:
        return "excluded"
    return ct.loc[tag, "mask_class"]


def draw(ax, column, cmap_name, norm):
    """Fill every catchment; return nothing. Masked catchments are white."""
    cmap = matplotlib.colormaps[cmap_name]
    for rec, sh in zip(recs, shps):
        tag = rec["TAG"]
        cls = klass(tag)
        if cls == "excluded":
            fc, hatch = OFFRANGE, None
        else:
            v = ct.loc[tag, column]
            fc = cmap(norm(v)) if v >= 1 else NORECS
            hatch = HATCH if cls == "marginal" else None
        for ring in rings(sh):
            ax.add_patch(MPoly(ring, closed=True, facecolor=fc,
                               edgecolor=EDGE, linewidth=0.4, hatch=hatch))


def legend_handles(norec_label):
    return [
        Patch(facecolor=NORECS, edgecolor=EDGE, label=norec_label),
        Patch(facecolor="white", edgecolor=EDGE, hatch=HATCH,
              label="Hatched: marginal range, episodic dispersal"),
        Patch(facecolor=OFFRANGE, edgecolor=EDGE,
              label="Masked: outside plausible range (arid far west)"),
    ]


def build():
    inr = ct[ct.mask_class != "excluded"]

    fig, axes = plt.subplots(1, 2, figsize=(15, 7.0))

    # ---- (a) recording effort -------------------------------------------
    ax = axes[0]
    eff = inr.total_effort
    na = LogNorm(vmin=max(1, eff[eff > 0].min()), vmax=eff.max())
    draw(ax, "total_effort", "YlOrRd", na)
    ax.set_title("(a) Recording effort\n"
                 "(target-group records 2004–2024, log; in-range only)",
                 fontsize=12)
    sm = matplotlib.cm.ScalarMappable(norm=na, cmap=matplotlib.colormaps["YlOrRd"])
    sm.set_array([])
    cax = make_axes_locatable(ax).append_axes("right", size="4.5%", pad=0.12)
    fig.colorbar(sm, cax=cax).set_label("effort records (log)")
    ax.legend(handles=legend_handles("No effort records"),
              loc="lower left", fontsize=7.0, framealpha=1.0,
              handlelength=1.5, handletextpad=0.55,
              borderpad=0.45, labelspacing=0.42)

    # ---- (b) Lunney et al. (2026) survey coverage ------------------------
    ax = axes[1]
    sr = inr.lunney_records
    nb = LogNorm(vmin=1, vmax=sr.max())
    draw(ax, "lunney_records", "PuBu", nb)
    ax.set_title("(b) Coverage of the 2006 survey of Lunney et al. (2026)\n"
                 "(2006 survey records per catchment, log; in-range only)",
                 fontsize=12)
    sm2 = matplotlib.cm.ScalarMappable(norm=nb, cmap=matplotlib.colormaps["PuBu"])
    sm2.set_array([])
    cax2 = make_axes_locatable(ax).append_axes("right", size="4.5%", pad=0.12)
    fig.colorbar(sm2, cax=cax2).set_label("2006 survey records (log)")
    ax.legend(handles=legend_handles("No 2006 survey record"),
              loc="lower left", fontsize=7.0, framealpha=1.0,
              handlelength=1.5, handletextpad=0.55,
              borderpad=0.45, labelspacing=0.42)

    for ax in axes:
        ax.set_xlim(140.5, 154)
        ax.set_ylim(-38, -28.2)
        ax.set_xlabel("longitude")
        ax.set_ylabel("latitude")
        ax.set_aspect(1.18)

    fig.suptitle("New South Wales catchments within the plausible platypus range: "
                 "recording effort and coverage of the 2006 survey of Lunney et al. (2026)\n"
                 "(arid, largely endorheic far west masked out)",
                 fontsize=12.5, y=0.985)
    fig.tight_layout(rect=(0, 0, 1, 0.955))
    return fig


if __name__ == "__main__":
    fig = build()
    png = os.path.join(FIG, "nsw_catchment_effort_coverage_R2.png")
    pdf = os.path.join(FIG, "nsw_catchment_effort_coverage_R2.pdf")
    for p in (png, pdf):
        if os.path.exists(p) and os.environ.get("ALLOW_R2_OVERWRITE") != "1":
            raise SystemExit("refusing to overwrite %s" % p)
    fig.savefig(png, dpi=300, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    print("saved", png)
    print("saved", pdf)

    # greyscale proof (the journal may print mono)
    try:
        from PIL import Image
        grey = os.path.join(FIG, "nsw_catchment_effort_coverage_R2_grey.png")
        Image.open(png).convert("L").save(grey)
        print("saved", grey)
    except Exception as exc:  # pragma: no cover
        print("greyscale proof skipped:", exc)

    # console cross-check of the numbers the figure carries
    inr = ct[ct.mask_class != "excluded"]
    print("in-range catchments: %d (core %d, marginal %d); excluded %d"
          % (len(inr), (ct.mask_class == "core").sum(),
             (ct.mask_class == "marginal").sum(),
             (ct.mask_class == "excluded").sum()))
    print("in-range catchments with 0 2006 survey records:",
          list(inr.index[inr.lunney_records == 0]))
    print("in-range CORE catchments with 0 2006 survey records:",
          list(inr.index[(inr.lunney_records == 0) & (inr.mask_class == "core")]))
    print("effort colour range: %.0f to %.0f" %
          (inr.total_effort[inr.total_effort > 0].min(), inr.total_effort.max()))
    print("survey-record colour range: 1 to %d" % inr.lunney_records.max())
