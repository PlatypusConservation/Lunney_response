"""
WINDOW 1987 vs 2006 identifiability analysis -- REVISION 1 (R1).

Revised version of window_identifiability.py for the AZ26036 revision.
The analysis is unchanged; the FIGURE is rebuilt so that the two directions of
the non-identifiability carry equal visual weight (Reviewer 2, Major Comment 3).

Changes relative to window_identifiability.py
---------------------------------------------
1. "Masked-decline region" is renamed the FEASIBILITY ENVELOPE, and BOTH halves
   of the envelope are shaded with equal weight: the half in which true
   occupancy declined and the half in which it rose.
2. The upward case is given equal prominence: the ceiling at +64 per cent
   (attained only if the 1987 survey detected every occupied cell) and the
   mirror worked case (1987 detection rate 0.90 -> about +47 per cent true
   increase) are both marked. Above the break-even point an observed rise can
   only OVERSTATE a true increase.
3. The break-even line is labelled neutrally ("break-even: true occupancy
   unchanged") and the figure states that it is bounded above by
   302/494 = 0.611 for any effort ratio.
4. Panel (b) keeps all three effort ratios but makes 5x visually primary
   (thick, near-black), because the revised main text quotes the conservative
   -57 per cent lower edge rather than -72 per cent.
5. Colour: the two halves of the envelope are drawn at identical alpha in two
   colour-blind-safe hues of near-identical greyscale luminance, separated by
   opposing hatch directions so that the figure is legible in mono. Neither
   direction is alarm-coloured; the warm hue is on the INCREASE side.
6. No "saturation assumption" is attributed to Lunney et al. Appendix 2 fixes
   detection at 0.14 and 0.23 and assumes no saturation. Complete 1987
   detection is presented here as OUR OWN limiting case.
7. scipy is not required (bisection is implemented locally); paths are resolved
   relative to this file rather than hard-coded.

Outputs (originals are NOT overwritten):
    figures/window_1987_2006_identifiability_R1.png   (300 dpi)
    figures/window_1987_2006_identifiability_R1.pdf   (vector)
    analysis/window_identifiability_sweep_R1.csv

MODEL (unchanged from the submitted version)
--------------------------------------------
Observed occupied 20 x 20 km cells are a DETECTION outcome, not occupancy.
    P(cell recorded occupied) = psi_y * phi_y
        psi_y = true occupancy probability
        phi_y = P(at least one detection | cell occupied) = 1 - (1 - d)^(E_y)
    C_y   = N * psi_y * phi_y,   N = 2144 cells.
Given phi_1987 and the effort ratio R, phi_2006 = 1 - (1 - phi_1987)^R follows
from the same per-unit detection probability d, with no further assumption.
psi_y = C_y / (N * phi_y). phi_1987 is not identified by the data; the sweep
below is a bounding exercise, not a claim that change of either sign occurred.
"""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE   = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.dirname(HERE)
FIGDIR = os.path.join(OUTDIR, "figures")
ANADIR = os.path.join(OUTDIR, "analysis")

# ---- Lunney et al. (2026) reported numbers -----------------------------------
N        = 2144
C1987    = 302
C2006    = 494
S1987    = 723
REC2006  = 8077
RESP2006 = 16526
R_head   = REC2006 / S1987          # 11.17x (records:sightings)
R_CONS   = 5.0                      # conservative ratio quoted in the main text
R_HIGH   = 22.9                     # respondents:sightings

RATIOS = [R_CONS, R_head, R_HIGH]

print("=== LUNNEY ET AL. (2026) REPORTED NUMBERS ===")
print(f"N cells={N}  C1987={C1987}  C2006={C2006}  "
      f"observed rise=+{C2006-C1987} (+{100*(C2006-C1987)/C1987:.1f}%)")
print(f"1987 sightings={S1987}  2006 records={REC2006}  2006 respondents={RESP2006}")
print(f"effort ratios swept: {R_CONS:.0f}x, {R_head:.2f}x, {R_HIGH:.1f}x")
R_MATH = C2006 / C1987                       # unconstrained root condition
R_FEAS = np.log(1.0 - C2006 / N) / np.log(1.0 - C1987 / N)   # with psi_1987 <= 1
print(f"A masked decline requires R > {R_FEAS:.4f} (feasibility-constrained: the\n"
      f"    break-even must satisfy phi_1987 >= C1987/N, i.e.\n"
      f"    R >= log(1 - C2006/N)/log(1 - C1987/N) = {R_FEAS:.6f}).\n"
      f"Ignoring the psi_1987 <= 1 constraint a root exists for R > C2006/C1987 =\n"
      f"    {R_MATH:.4f}, but for R between {R_MATH:.3f} and {R_FEAS:.3f} that root\n"
      f"    implies psi_1987 > 1 and is inadmissible (at R = 1.7 the minimum implied\n"
      f"    true change is still +1.29%, an increase; it crosses zero at R = 1.72504).\n")

# ---- core relations ----------------------------------------------------------
def phi06_from_phi87(phi87, R):
    return 1.0 - (1.0 - phi87) ** R

def implied(phi87, R):
    phi06 = phi06_from_phi87(phi87, R)
    psi87 = C1987 / (N * phi87)
    psi06 = C2006 / (N * phi06)
    return phi06, psi87, psi06

phi87_floor = C1987 / N             # psi_1987 <= 1 requires phi_1987 >= 302/2144
print(f"Feasibility floor: phi_1987 >= C1987/N = {phi87_floor:.4f}\n")

results = {}
for R in RATIOS:
    grid = np.linspace(phi87_floor + 1e-4, 1.0, 900)
    rows = []
    for ph87 in grid:
        ph06, ps87, ps06 = implied(ph87, R)
        if ps06 > 1 or ps87 > 1:
            continue
        rows.append((ph87, ph06, ps87, ps06, ps06 - ps87, (ps06 - ps87) / ps87))
    results[R] = np.array(rows)

# ---- sweep table (R1 copy; the submitted sweep file is left untouched) --------
arr = results[R_head]
with open(os.path.join(ANADIR, "window_identifiability_sweep_R1.csv"), "w",
          newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["phi1987", "phi2006", "psi1987", "psi2006", "abs_dpsi",
                "rel_dpsi", "occ1987_cells", "occ2006_cells"])
    for ph87, ph06, ps87, ps06, ab, rel in arr:
        w.writerow([f"{ph87:.4f}", f"{ph06:.4f}", f"{ps87:.4f}", f"{ps06:.4f}",
                    f"{ab:.4f}", f"{rel:.4f}", f"{ps87*N:.0f}", f"{ps06*N:.0f}"])

# ---- break-even (true change == 0): phi_2006/phi_1987 == C2006/C1987 ---------
target = C2006 / C1987

def _bisect(fn, lo, hi, tol=1e-12, itmax=300):
    flo, fhi = fn(lo), fn(hi)
    if flo * fhi > 0:
        return None
    for _ in range(itmax):
        mid = 0.5 * (lo + hi)
        fm = fn(mid)
        if fm == 0 or (hi - lo) < tol:
            return mid
        if flo * fm < 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)

phi_zero = {}
for R in RATIOS:
    phi_zero[R] = _bisect(lambda x: phi06_from_phi87(x, R) / x - target,
                          phi87_floor + 1e-6, 1 - 1e-9)

print("=== BREAK-EVEN: true occupancy unchanged (observed rise is purely effort) ===")
for R in RATIOS:
    z = phi_zero[R]
    ph06, ps87, ps06 = implied(z, R)
    print(f"  R={R:5.2f}x : 1987 detection rate = {z:.4f} "
          f"(2006 = {ph06:.3f}) -> true occupancy flat at {ps87*N:.0f} cells")
print(f"  Bounded above by C1987/C2006... note: the break-even rate is bounded "
      f"above by 302/494 = {C1987/C2006:.4f} for ANY effort ratio,\n"
      f"  because phi_2006 <= 1 forces phi_1987 >= C1987/C2006 at break-even.\n")

# ---- both edges of the feasibility envelope ---------------------------------
print("=== FEASIBILITY ENVELOPE: both edges ===")
for R in RATIOS:
    a = results[R]
    lo = a[np.argmin(a[:, 5])]
    hi = a[np.argmax(a[:, 5])]
    print(f"  R={R:5.2f}x : lower edge {100*lo[5]:+6.1f}% "
          f"(1987 detection {lo[0]:.3f})   upper edge {100*hi[5]:+6.1f}% "
          f"(1987 detection {hi[0]:.3f})")

ceiling = 100 * ((C2006 / N) - (C1987 / N)) / (C1987 / N)
print(f"\n  Ceiling (our limiting case, complete 1987 detection, phi_1987 = 1): "
      f"{ceiling:+.1f}%")

# ---- the upward mirror case --------------------------------------------------
MIRROR_PHI = 0.90
print("\n=== UPWARD MIRROR CASE (1987 detection rate 0.90) ===")
for R in RATIOS:
    ph06, ps87, ps06 = implied(MIRROR_PHI, R)
    print(f"  R={R:5.2f}x : true change {100*(ps06-ps87)/ps87:+.1f}% "
          f"({ps87*N:.0f} -> {ps06*N:.0f} true cells)")
mirror_val = 100 * (implied(MIRROR_PHI, R_head)[2] - implied(MIRROR_PHI, R_head)[1]) \
             / implied(MIRROR_PHI, R_head)[1]
print("  An observed rise can therefore only OVERSTATE a true increase: above "
      "break-even\n  the implied true increase is always smaller than the "
      f"observed +{100*(C2006-C1987)/C1987:.1f}%.\n")

# =============================================================================
# FIGURE  (R1)
# =============================================================================
# Colour-blind-safe pair of near-identical greyscale luminance, drawn at equal
# alpha and separated by opposing hatch directions so the two halves of the
# envelope are equally salient in colour AND in mono. The warm hue is on the
# INCREASE side so that neither direction reads as alarm-coloured.
C_DOWN = "#4477AA"      # cool  -> true occupancy declined
C_UP   = "#CC6677"      # warm  -> true occupancy rose
A_FILL = 0.26
A_HATCH = 0.55
matplotlib.rcParams["hatch.linewidth"] = 0.55

C_1987 = "#1B3F73"      # solid
C_2006 = "#8C3A46"      # dashed  (greyscale-separable by linestyle)
C_RULE = "#3A3A3A"

def shade_pair(ax, x, lo, hi, mask_down, mask_up):
    """Shade both halves of the feasibility envelope with equal weight."""
    for mask, col, hatch in ((mask_down, C_DOWN, "//"),
                             (mask_up,   C_UP,   "\\\\")):
        ax.fill_between(x, lo, hi, where=mask, facecolor=col, alpha=A_FILL,
                        linewidth=0.0, interpolate=True, zorder=1)
        ax.fill_between(x, lo, hi, where=mask, facecolor="none", hatch=hatch,
                        edgecolor=col, alpha=A_HATCH, linewidth=0.0,
                        interpolate=True, zorder=1.1)

fig, axes = plt.subplots(1, 2, figsize=(13.2, 6.0))

# ---------------------------------------------------------------- panel (a) --
ax = axes[0]
a = results[R_head]
x   = a[:, 0]
y87 = a[:, 2] * N
y06 = a[:, 3] * N
z   = phi_zero[R_head]

shade_pair(ax, x, y87, y06, x <= z, x >= z)

ax.plot(x, y87, color=C_1987, lw=2.6, ls="-",  zorder=3,
        label="Implied true occupied cells, 1987 (behind 302)")
ax.plot(x, y06, color=C_2006, lw=2.6, ls="--", zorder=3,
        label="Implied true occupied cells, 2006 (behind 494)")
ax.axhline(C1987, color=C_1987, ls=":", lw=1.0, zorder=2)
ax.axhline(C2006, color=C_2006, ls=":", lw=1.0, zorder=2)
ax.text(0.985, C1987 - 78, "observed 302", color=C_1987, fontsize=8.5,
        ha="right", va="bottom", zorder=5,
        bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.2))
ax.text(0.985, C2006 + 24, "observed 494", color=C_2006, fontsize=8.5,
        ha="right", va="bottom", zorder=5,
        bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.2))

ax.axvline(z, color=C_RULE, ls="--", lw=1.3, zorder=2.5)
ax.text(z + 0.015, 1520,
        "break-even:\ntrue occupancy unchanged\n"
        f"(1987 detection rate = {z:.2f})",
        fontsize=8.8, color=C_RULE, ha="left", va="top", zorder=5,
        bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))

# the two directions, labelled inside the envelope
ax.text(0.30, 1450, "true occupancy\ndeclined", fontsize=9.5, color="#26456B",
        ha="center", va="center", zorder=4)
ax.annotate("true occupancy rose\n(the observed rise\noverstates it)",
            xy=(0.88, 380), xytext=(0.86, 830),
            fontsize=9.5, color="#7A3A44", ha="center", va="center", zorder=4,
            arrowprops=dict(arrowstyle="-", color="#7A3A44", lw=0.9))

ax.text(0.985, 60,
        "The break-even rate is bounded above by\n"
        f"302/494 = {C1987/C2006:.3f} for any effort ratio",
        fontsize=8.0, color="#555555", ha="right", va="bottom", style="italic")

ax.set_xlabel("1987 detection rate  =  P(detect | occupied) in the low-effort 1987 survey",
              fontsize=9.8)
ax.set_ylabel("Implied true occupied 20 × 20 km cells (of 2,144)", fontsize=9.8)
ax.set_ylim(0, N)
ax.set_xlim(phi87_floor, 1.0)
ax.set_title("(a) True occupancy consistent with the observed counts of 302 and 494\n"
             f"(effort ratio 2006:1987 = {R_head:.1f}×, records:sightings)",
             fontsize=10.5)

handles_a = [
    Line2D([], [], color=C_1987, lw=2.6, ls="-",
           label="Implied true occupied cells, 1987 (behind 302)"),
    Line2D([], [], color=C_2006, lw=2.6, ls="--",
           label="Implied true occupied cells, 2006 (behind 494)"),
    Patch(facecolor=C_DOWN, alpha=A_FILL, hatch="//", edgecolor=C_DOWN,
          label="Feasibility envelope: true occupancy declined"),
    Patch(facecolor=C_UP, alpha=A_FILL, hatch="\\\\", edgecolor=C_UP,
          label="Feasibility envelope: true occupancy rose"),
]
ax.legend(handles=handles_a, fontsize=8.0, loc="upper right",
          framealpha=0.94, borderpad=0.6)

# ---------------------------------------------------------------- panel (b) --
ax = axes[1]
style = {R_CONS: dict(color="#1A1A1A", lw=3.2, ls="-",  zorder=5),
         R_head: dict(color="#6E6E6E", lw=1.5, ls="--", zorder=4),
         R_HIGH: dict(color="#6E6E6E", lw=1.5, ls=":",  zorder=4)}
label = {R_CONS: "effort ratio 5× (conservative; quoted in the text)",
         R_head: f"effort ratio {R_head:.1f}× (records:sightings)",
         R_HIGH: "effort ratio 22.9× (respondents:sightings)"}

# envelope: both halves, spanned by the full family of effort ratios
xg = np.linspace(phi87_floor + 1e-4, 1.0, 900)
lo_env = np.full_like(xg, np.nan)
hi_env = np.full_like(xg, np.nan)
for i, ph in enumerate(xg):
    vals = []
    for R in RATIOS:
        ph06, ps87, ps06 = implied(ph, R)
        if ps06 <= 1 and ps87 <= 1:
            vals.append(100 * (ps06 - ps87) / ps87)
    lo_env[i] = min(vals)
    hi_env[i] = max(vals)

shade_pair(ax, xg, np.minimum(lo_env, 0.0), np.zeros_like(xg),
           hi_env < 0, np.zeros(len(xg), dtype=bool))
shade_pair(ax, xg, np.zeros_like(xg), np.maximum(hi_env, 0.0),
           np.zeros(len(xg), dtype=bool), lo_env > 0)
# transition band around break-even: shade by the sign of each curve
shade_pair(ax, xg, np.minimum(lo_env, 0.0), np.zeros_like(xg),
           lo_env < 0, np.zeros(len(xg), dtype=bool))
shade_pair(ax, xg, np.zeros_like(xg), np.maximum(hi_env, 0.0),
           np.zeros(len(xg), dtype=bool), hi_env > 0)

for R in RATIOS:
    a = results[R]
    ax.plot(a[:, 0], 100 * a[:, 5], **style[R])

ax.axhline(0, color="#888888", lw=1.0, zorder=3)

# ceiling: OUR limiting case, complete 1987 detection
ax.axhline(ceiling, color=C_RULE, ls=":", lw=1.3, zorder=3)
ax.text(phi87_floor + 0.008, ceiling + 2.4,
        f"ceiling +{ceiling:.0f}%: our limiting case, complete 1987 detection",
        fontsize=8.6, color=C_RULE, ha="left", va="bottom")

# break-even
zb = phi_zero[R_head]
ax.axvline(zb, color=C_RULE, ls="--", lw=1.3, zorder=3)
ax.text(zb + 0.014, -22,
        "break-even:\ntrue occupancy unchanged\n(≈ 0.61 for every effort ratio,\n"
        "bounded above by 302/494 = 0.611)",
        fontsize=8.4, color=C_RULE, ha="left", va="top", zorder=6,
        bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))

# upward mirror case
ph06_m, ps87_m, ps06_m = implied(MIRROR_PHI, R_CONS)
mv = 100 * (ps06_m - ps87_m) / ps87_m
ax.plot([MIRROR_PHI], [mv], marker="o", ms=7.5, mfc=C_UP, mec="#5E2A32",
        mew=1.2, zorder=6)
ax.annotate(f"1987 detection rate 0.90\n→ true increase of only +{mv:.0f}%\n"
            "(an observed rise can only\noverstate a true increase)",
            xy=(MIRROR_PHI, mv), xytext=(0.705, 34),
            fontsize=8.4, color="#5E2A32", ha="right", va="top", zorder=6,
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5),
            arrowprops=dict(arrowstyle="->", color="#5E2A32", lw=1.0))

# conservative lower edge
a5 = results[R_CONS]
lo5 = a5[np.argmin(a5[:, 5])]
ax.plot([lo5[0]], [100 * lo5[5]], marker="o", ms=7.5, mfc=C_DOWN,
        mec="#22405F", mew=1.2, zorder=6)
ax.annotate(f"conservative lower edge \u2212{abs(100*lo5[5]):.0f}%\n(effort ratio 5×)",
            xy=(lo5[0], 100 * lo5[5]), xytext=(0.255, -77),
            fontsize=8.4, color="#22405F", ha="left", va="center", zorder=6,
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5),
            arrowprops=dict(arrowstyle="->", color="#22405F", lw=1.0))

ax.set_xlabel("1987 detection rate  =  P(detect | occupied) in 1987", fontsize=9.8)
ax.set_ylabel("Implied true change in occupancy, 1987 → 2006 (%)", fontsize=9.8)
ax.set_xlim(phi87_floor, 1.0)
ax.set_ylim(-84, 78)
ax.set_title("(b) The same counts are consistent with true change from\n"
             "−57% (conservative effort ratio) to +64%", fontsize=10.5)

handles_b = [
    Patch(facecolor=C_DOWN, alpha=A_FILL, hatch="//", edgecolor=C_DOWN,
          label="Feasibility envelope: true occupancy declined"),
    Patch(facecolor=C_UP, alpha=A_FILL, hatch="\\\\", edgecolor=C_UP,
          label="Feasibility envelope: true occupancy rose"),
] + [Line2D([], [], label=label[R], **{k: v for k, v in style[R].items()
                                       if k != "zorder"}) for R in RATIOS]
ax.legend(handles=handles_b, fontsize=8.0, loc="lower right",
          framealpha=0.94, borderpad=0.6)

for axx in axes:
    axx.tick_params(labelsize=9)
    for s in ("top", "right"):
        axx.spines[s].set_visible(False)

fig.tight_layout()
png = os.path.join(FIGDIR, "window_1987_2006_identifiability_R1.png")
pdf = os.path.join(FIGDIR, "window_1987_2006_identifiability_R1.pdf")
fig.savefig(png, dpi=300, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")
print(f"\nFigure: {png}")
print(f"Figure: {pdf}")
print("Sweep:  analysis/window_identifiability_sweep_R1.csv")
print("DONE")
