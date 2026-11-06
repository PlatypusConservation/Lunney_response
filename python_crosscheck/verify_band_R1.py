#!/usr/bin/env python3
# verify_band_R1.py -- independent re-derivation of the feasibility band, the
# break-even 1987 detection rate, and the masked-decline threshold reported in
# the Reply to Lunney et al. (2026) (Supplementary S3, Table S3.1, Figure 1).
#
# Written for the R1 revision as a self-contained, dependency-free check. It
# does NOT read any project file and does NOT import the analysis pipeline:
# everything is re-derived from Lunney et al.'s own two published counts.
#
# MODEL
#   Observed occupied-cell count in a survey:   C = psi * N * phi
#       psi  true occupancy fraction of the grid
#       N    number of 20 x 20 km grid cells (2144)
#       phi  probability that the survey detects >=1 platypus in an occupied cell
#
#   Lunney et al. (2026), Appendix 2, Fig. A5:  C_1987 = 302, C_2006 = 494, N = 2144.
#
#   Detection is binomial in the amount of observation directed at a cell.
#   Writing the 1987 canvass as one unit of observation and the 2006 survey as
#   R units:
#       phi_1987 = 1 - (1 - p)^1   =>   (1 - p) = 1 - phi_1987
#       phi_2006 = 1 - (1 - p)^R   =    1 - (1 - phi_1987)^R
#
#   Implied true occupancy in each year:  psi = C / (N * phi).
#   Implied true change 1987 -> 2006:
#       D(phi_1987, R) = psi_2006/psi_1987 - 1
#                      = (C_2006/C_1987) * (phi_1987 / phi_2006) - 1
#
# FEASIBILITY CONSTRAINT
#   psi_1987 <= 1  =>  phi_1987 >= C_1987 / N = 302/2144 = 0.140858...
#   psi_2006 <= 1 is checked explicitly at every evaluated point.
#
# Run:  python3 verify_band_R1.py
# Writes: verify_band_R1_output.csv (alongside this script)

import csv
import math
import os

C87 = 302.0
C06 = 494.0
N = 2144.0

RATIO = C06 / C87          # 1.6358 -- the observed rise in occupied cells
INV_RATIO = C87 / C06      # 0.6113 -- the asymptotic break-even detection rate
PHI_MIN = C87 / N          # 0.1409 -- psi_1987 <= 1 binds here

# Two distinct thresholds for "a masked decline is possible at all":
#   R_MATH  ignores the psi <= 1 constraint: a break-even root exists in (0,1]
#           iff R >= C_2006/C_1987.
#   R_FEAS  imposes psi_1987 <= 1, i.e. phi_1987 >= C_1987/N. The break-even must
#           then lie at or above PHI_MIN, which requires
#               1 - (1 - C_1987/N)^R >= C_2006/N
#           i.e. R >= log(1 - C_2006/N) / log(1 - C_1987/N).
#           This is the threshold consistent with the rest of the analysis,
#           because the band's lower edge is evaluated at phi_1987 = C_1987/N.
R_MATH = RATIO
R_FEAS = math.log(1.0 - C06 / N) / math.log(1.0 - C87 / N)


def phi06(phi87, R):
    """Detection probability in 2006 given 1987 detection and effort ratio R."""
    return 1.0 - (1.0 - phi87) ** R


def true_change(phi87, R):
    """Implied true proportional change in occupancy, 1987 -> 2006."""
    return RATIO * (phi87 / phi06(phi87, R)) - 1.0


def psi(C, phi):
    return C / (N * phi)


def breakeven(R, lo=1e-12, hi=1.0, tol=1e-14):
    """phi_1987 at which the implied true change is exactly zero.

    Solve g(phi) = (1 - (1-phi)^R)/phi = C06/C87. g is strictly decreasing on
    (0, 1], with g(phi) -> R as phi -> 0+ and g(1) = 1, so a root exists iff
    R >= C06/C87. Bisection, no external solver.
    """
    def g(phi):
        return (1.0 - (1.0 - phi) ** R) / phi
    if R < RATIO:
        return None                      # no masked decline is possible
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if g(mid) > RATIO:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def band(R, n_grid=2_000_001):
    """Feasibility band: min and max implied true change over feasible phi_1987.

    D(phi, R) is monotone increasing in phi (phi/phi_2006 increases with phi),
    so the edges sit at the ends of the feasible interval [PHI_MIN, 1]. The
    dense sweep below is a brute-force confirmation of that, not an assumption.
    """
    lo_v = true_change(PHI_MIN, R)
    hi_v = true_change(1.0, R)
    step = (1.0 - PHI_MIN) / (n_grid - 1)
    mn, mx, arg_mn, arg_mx = lo_v, lo_v, PHI_MIN, PHI_MIN
    monotone = True
    prev = lo_v
    for i in range(n_grid):
        phi = PHI_MIN + i * step
        if phi > 1.0:
            phi = 1.0
        d = true_change(phi, R)
        if d < prev - 1e-12:
            monotone = False
        prev = d
        if d < mn:
            mn, arg_mn = d, phi
        if d > mx:
            mx, arg_mx = d, phi
    return dict(min=mn, argmin=arg_mn, max=mx, argmax=arg_mx,
                monotone=monotone, endpoint_lo=lo_v, endpoint_hi=hi_v)


def main():
    W = 78
    print("=" * W)
    print("INDEPENDENT VERIFICATION OF THE FEASIBILITY BAND -- Reply to Lunney et al.")
    print("=" * W)
    print(f"C_1987 = {C87:.0f}   C_2006 = {C06:.0f}   N = {N:.0f}")
    print(f"C_2006 / C_1987 = {RATIO:.4f}   (observed rise in occupied cells)")
    print(f"C_1987 / C_2006 = {INV_RATIO:.4f}   (asymptotic break-even detection rate)")
    print(f"phi_1987 floor from psi_1987 <= 1: {C87:.0f}/{N:.0f} = {PHI_MIN:.6f}")
    print()

    Rs = [5.0, 11.2, 22.9]

    # -- 1. break-even -------------------------------------------------------
    print("-" * W)
    print("1. BREAK-EVEN phi_1987 (implied true occupancy unchanged, 1987 -> 2006)")
    print("-" * W)
    print(f"{'R':>8} {'break-even phi_1987':>22} {'phi_2006':>12} "
          f"{'psi_1987':>10} {'psi_2006':>10}")
    for R in [1.6357, 1.7, R_FEAS, 2.0, 2.3, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0,
              10.0, 11.2, 15.0, 22.9, 50.0, 100.0, 1000.0]:
        be = breakeven(R)
        if be is None:
            print(f"{R:>8.4f} {'none (no masked decline)':>22}")
            continue
        p6 = phi06(be, R)
        flag = ("" if be > PHI_MIN + 1e-9 else ("  <- exactly at the feasibility floor" if be > PHI_MIN - 1e-9 else "  <- infeasible: implies psi_1987 > 1"))
        print(f"{R:>8.4f} {be:>22.3f} {p6:>12.3f} "
              f"{psi(C87, be):>10.3f} {psi(C06, p6):>10.3f}{flag}")
    print()
    for R in Rs:
        print(f"   R = {R:>5}  ->  break-even phi_1987 = {breakeven(R):.3f}")
    print()

    # -- 2. upper bound on the break-even ------------------------------------
    print("-" * W)
    print("2. THE BREAK-EVEN IS BOUNDED ABOVE BY C_1987/C_2006 = 0.6113 FOR EVERY R")
    print("-" * W)
    print("   As R increases, phi_2006 -> 1 and the zero-change condition")
    print("   phi_1987/phi_2006 = C_1987/C_2006 reduces to phi_1987 = 302/494.")
    print("   The break-even therefore approaches 0.6113 strictly from below.")
    viol = [R for R in [1.7, 2, 3, 5, 7, 10, 11.2, 22.9, 100, 1e4, 1e6]
            if breakeven(R) > INV_RATIO + 1e-12]
    print(f"   Sweep R in [1.7 ... 1e6]: values exceeding 0.6113 -> {viol if viol else 'none'}")
    print(f"   Supremum (R -> inf)      : {INV_RATIO:.4f}")
    print(f"   {'R':>8} {'break-even':>12} {'shortfall from 0.6113':>24}")
    reached = None
    for R in [2, 3, 4, 5, 6, 7, 8, 9, 10, 11.2, 15, 22.9, 50]:
        be = breakeven(R)
        gap = INV_RATIO - be
        print(f"   {R:>8} {be:>12.4f} {gap:>24.5f}")
        if reached is None and round(be, 3) == round(INV_RATIO, 3):
            reached = R
    print(f"   Rounded to three decimals the bound 0.611 is first reached at R = {reached}")
    print()

    # -- 3. existence threshold ----------------------------------------------
    print("-" * W)
    print("3. THRESHOLD FOR A MASKED DECLINE TO BE POSSIBLE AT ALL")
    print("-" * W)
    print("   (a) UNCONSTRAINED. g(phi) = (1-(1-phi)^R)/phi is strictly decreasing")
    print("       on (0,1], sup g = R as phi -> 0+, and g(1) = 1. A root of")
    print("       g(phi) = C_2006/C_1987 therefore exists iff R >= C_2006/C_1987.")
    print(f"       R_math = C_2006/C_1987 = {R_MATH:.4f}")
    print()
    print("   (b) WITH psi_1987 <= 1 IMPOSED (the constraint used everywhere else in")
    print("       this analysis, and the one that fixes the band's lower edge at")
    print("       phi_1987 = 302/2144). The break-even must then lie at or above")
    print("       PHI_MIN, requiring 1 - (1 - C_1987/N)^R >= C_2006/N:")
    print(f"       R_feas = log(1 - 494/2144)/log(1 - 302/2144) = {R_FEAS:.4f}")
    print()
    print("   Between R_math and R_feas a break-even root exists but implies")
    print("   psi_1987 > 1, so no decline is attainable within the model.")
    print()
    print(f"   {'R':>10} {'min implied true change':>26} {'decline attainable?':>21}")
    for R in [1.0, 1.2, 1.5, 1.6, R_MATH, 1.65, 1.70, R_FEAS - 1e-6, R_FEAS,
              R_FEAS + 1e-6, 1.75, 1.8, 2.0, 2.3, 5.0]:
        b = band(R, n_grid=200_001)
        print(f"   {R:>10.6f} {100*b['min']:>25.2f}% {str(b['min'] < 0):>21}")
    print()
    print("   Candidate effort ratios, against R_feas = %.3f:" % R_FEAS)
    for name, R in [("Lunney et al. Appendix 2 (494/302)", RATIO),
                    ("ALA cross-check", 2.3), ("conservative", 5.0),
                    ("records:sightings", 11.2), ("respondents:sightings", 22.9)]:
        print(f"     {name:<38} R = {R:>6.3f}  "
              f"{'CLEARS' if R > R_FEAS else 'DOES NOT CLEAR'}")
    print()

    # -- 4. the band ---------------------------------------------------------
    print("-" * W)
    print("4. FEASIBILITY BAND (min and max implied true change over feasible phi_1987)")
    print("-" * W)
    print(f"{'R':>8} {'lower edge':>12} {'at phi_1987':>13} "
          f"{'upper edge':>12} {'at phi_1987':>13} {'monotone':>10}")
    band_rows = []
    for R in [1.7, 2.0, 2.3, 3.0, 5.0, 7.0, 11.2, 22.9]:
        b = band(R, n_grid=200_001)
        print(f"{R:>8} {100*b['min']:>11.1f}% {b['argmin']:>13.4f} "
              f"{100*b['max']:>11.1f}% {b['argmax']:>13.4f} {str(b['monotone']):>10}")
        band_rows.append((R, b))
    print()
    for R in Rs:
        b = band(R, n_grid=200_001)
        print(f"   R = {R:>5}  ->  lower edge {100*b['min']:+.1f}%  "
              f"(at phi_1987 = {b['argmin']:.4f} = 302/2144, psi_1987 = 1.000)")
    print()
    print(f"   Upper edge, every R: {100*(RATIO-1):+.2f}%  at phi_1987 = 1.000")
    print("   (phi_1987 = 1 forces phi_2006 = 1, so the observed counts are the")
    print("    true counts and the change is exactly (494-302)/302.)")
    print()

    # -- 5. the upward mirror -------------------------------------------------
    print("-" * W)
    print("5. UPWARD MIRROR: implied true change when 1987 detection was already high")
    print("-" * W)
    for R in [5.0, 11.2]:
        d = true_change(0.90, R)
        print(f"   phi_1987 = 0.90, R = {R:>5}  ->  implied true change {100*d:+.1f}% "
              f"(observed {100*(RATIO-1):+.1f}%)")
    print()
    print(f"   {'phi_1987':>10} {'R=5: phi_2006':>15} {'R=5: change':>13} "
          f"{'R=11.2: phi_2006':>18} {'R=11.2: change':>16}")
    mirror = []
    for phi in [0.30, 0.50, 0.61, 0.70, 0.80, 0.90, 1.00]:
        d5, d11 = true_change(phi, 5.0), true_change(phi, 11.2)
        p5, p11 = phi06(phi, 5.0), phi06(phi, 11.2)
        print(f"   {phi:>10.2f} {p5:>15.3f} {100*d5:>12.1f}% "
              f"{p11:>18.3f} {100*d11:>15.1f}%")
        mirror.append((phi, p5, d5, p11, d11))
    print()
    print("   An observed rise can only OVERSTATE a true increase: for every")
    print("   phi_1987 < 1 the implied true change is below the observed +63.6%.")
    print()

    # -- 6. sanity checks -----------------------------------------------------
    print("-" * W)
    print("6. SANITY CHECKS")
    print("-" * W)
    ok = True

    def chk(name, cond, detail=""):
        nonlocal ok
        ok = ok and cond
        print(f"   [{'PASS' if cond else 'FAIL'}] {name} {detail}")

    chk("psi_1987 = 1 exactly at phi_1987 = 302/2144",
        abs(psi(C87, PHI_MIN) - 1.0) < 1e-12)
    chk("psi_2006 <= 1 at every band lower edge",
        all(psi(C06, phi06(band(R, 20001)['argmin'], R)) <= 1.0 + 1e-9 for R in Rs))
    chk("break-even gives zero implied change",
        all(abs(true_change(breakeven(R), R)) < 1e-9 for R in Rs))
    chk("break-even <= 302/494 for every finite R (bisection tol 1e-14)",
        all(breakeven(R) <= INV_RATIO + 1e-12 for R in [2, 5, 11.2, 22.9, 1e6]))
    chk("no break-even below R = 1.636",
        breakeven(1.6) is None and breakeven(1.5) is None)
    chk("upper edge equals (494-302)/302",
        abs(true_change(1.0, 11.2) - (C06 - C87) / C87) < 1e-12,
        f"= {100*(C06-C87)/C87:+.4f}%")
    chk("Lunney et al. Fig. A5 detection rates recovered",
        abs(C06 / N - 0.2304) < 1e-3 and abs(C87 / N - 0.1409) < 1e-3,
        f"494/2144 = {C06/N:.4f}, 302/2144 = {C87/N:.4f}")
    print()
    print("   OVERALL:", "ALL CHECKS PASS" if ok else "*** A CHECK FAILED ***")
    print()

    # -- write csv -----------------------------------------------------------
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, "verify_band_R1_output.csv")
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["table", "R", "phi_1987", "phi_2006",
                    "implied_true_change_pct", "note"])
        for R in [1.7, 2.0, 2.3, 3.0, 5.0, 7.0, 11.2, 22.9, 100.0]:
            be = breakeven(R)
            b = band(R, n_grid=200_001)
            w.writerow(["breakeven", R, f"{be:.6f}", f"{phi06(be, R):.6f}",
                        "0.000000", "zero-change boundary"])
            w.writerow(["band_lower", R, f"{b['argmin']:.6f}",
                        f"{phi06(b['argmin'], R):.6f}", f"{100*b['min']:.4f}",
                        "maximum true decline consistent with 302 -> 494"])
            w.writerow(["band_upper", R, f"{b['argmax']:.6f}",
                        f"{phi06(b['argmax'], R):.6f}", f"{100*b['max']:.4f}",
                        "maximum true increase; independent of R"])
        for phi, p5, d5, p11, d11 in mirror:
            w.writerow(["mirror", 5.0, f"{phi:.2f}", f"{p5:.6f}", f"{100*d5:.4f}", ""])
            w.writerow(["mirror", 11.2, f"{phi:.2f}", f"{p11:.6f}", f"{100*d11:.4f}", ""])
    print(f"   Wrote {path}")


if __name__ == "__main__":
    main()
