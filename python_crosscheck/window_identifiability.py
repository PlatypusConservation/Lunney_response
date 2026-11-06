"""
WINDOW 1987 vs 2006 identifiability analysis.

Extends Lunney et al. (2026) Australian Zoologist AZ25060 Appendix 2 binomial
argument quantitatively, on THEIR window and THEIR reported effort.

-------------------------------------------------------------------------------
MODEL (their own detection logic, made symmetric and concrete)
-------------------------------------------------------------------------------
Observed occupied 20x20 km cells are a DETECTION outcome, not occupancy.
Per cell, for a survey year y:
    P(cell recorded occupied) = psi_y * phi_y
        psi_y = TRUE occupancy probability (fraction of cells truly occupied)
        phi_y = per-cell prob of >=1 detection GIVEN the cell is occupied
              = 1 - (1 - d)^(E_y)                                  (binomial)
        d     = per-unit detection probability (shared latent recorder skill)
        E_y   = recording effort touching a cell in year y
Expected occupied-cell count:
        C_y = N * psi_y * phi_y,     N = 2144 cells.

Authors observed  C1987 = 302,  C2006 = 494  (Table 2).
Authors' OWN effort metrics for the two windows differ greatly:
        1987:  723 sightings (Grant 1991, p.3)
        2006:  8077 platypus records from 16526 respondents (p.5)
The effort RATIO is large. Headline R = records:sightings = 8077/723 = 11.2x.
(If 2006 effort is indexed by respondents vs 1987 sightings the ratio is ~22.9x;
we treat R as a swept variable, R in {5, 11.2, 23}.)

-------------------------------------------------------------------------------
WHAT THE AUTHORS ASSUME (implicitly) AND WHY IT IS NOT IDENTIFIED
-------------------------------------------------------------------------------
Appendix 2 set "detection probability" = C/N (0.141 in 1987, 0.230 in 2006) and
showed (Figs A4/A5) the apparent rise is reproduced by effort alone OR offset by
a lower probability. Setting detection = C/N is equivalent to assuming phi_y = 1
(SATURATION: every occupied cell was detected) so that psi_y = C_y/N. Only under
that assumption does 302 -> 494 read as a true +63.6% rise.

But the 1987 survey had ~11x LESS effort, so phi_1987 < 1 is expected, and
phi_1987 < phi_2006. The data cannot identify phi separately from psi. We
therefore PARAMETERISE by phi_1987 in (0,1] (how close the low-effort 1987 survey
came to saturation), derive phi_2006 from the SAME per-unit d via the effort
ratio, and read off the implied TRUE occupancy change. This is a transparent
bounding / sensitivity calculation -- NOT a claim that decline occurred. It shows
the observed RISE does not exclude a substantial true DECLINE.
"""
import numpy as np, csv
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUTDIR = "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal"
FIGDIR = OUTDIR + "/figures"
ANADIR = OUTDIR + "/analysis"

# ---- Authors' reported numbers ----------------------------------------------
N        = 2144
C1987    = 302
C2006    = 494
S1987    = 723
REC2006  = 8077
RESP2006 = 16526
R_head   = REC2006 / S1987          # 11.17x  (records:sightings) -- headline

print("=== AUTHORS' NUMBERS (extracted from AZ25060) ===")
print(f"N cells={N}  C1987={C1987}  C2006={C2006}  "
      f"rise=+{C2006-C1987} (+{100*(C2006-C1987)/C1987:.1f}%)")
print(f"1987 sightings={S1987}  2006 records={REC2006}  2006 respondents={RESP2006}")
print(f"effort ratio R (records:sightings) = {R_head:.2f}x")
print(f"Authors' implicit psi (=C/N): 1987={C1987/N:.4f}  2006={C2006/N:.4f} "
      f"-> their nominal 'rise' = +{100*((C2006/N)-(C1987/N))/(C1987/N):.1f}%\n")

# ---- core relations ----------------------------------------------------------
# phi_1987 = 1-(1-d)^E1 ;  phi_2006 = 1-(1-d)^(R*E1) = 1-(1-phi_1987)^R
# So given phi_1987 and effort ratio R, phi_2006 follows with NO extra assumption.
# psi_y = C_y / (N * phi_y).  Feasible region: psi_y <= 1.
def phi06_from_phi87(phi87, R):
    return 1.0 - (1.0 - phi87) ** R

def implied(phi87, R):
    phi06 = phi06_from_phi87(phi87, R)
    psi87 = C1987 / (N * phi87)
    psi06 = C2006 / (N * phi06)
    return phi06, psi87, psi06

# psi87<=1 requires phi87 >= C1987/N = 0.1409 -> floor on phi_1987.
phi87_floor = C1987 / N
print(f"Feasibility floor: phi_1987 >= C1987/N = {phi87_floor:.4f} "
      f"(else implied true 1987 occupancy > 100%)\n")

results = {}
for R in [5.0, R_head, 22.9]:
    grid = np.linspace(phi87_floor + 1e-4, 1.0, 600)
    rows = []
    for ph87 in grid:
        ph06, ps87, ps06 = implied(ph87, R)
        if ps06 > 1 or ps87 > 1:
            continue
        rel = (ps06 - ps87) / ps87
        rows.append((ph87, ph06, ps87, ps06, ps06 - ps87, rel))
    results[R] = np.array(rows)

# Save the headline sweep
arr = results[R_head]
with open(ANADIR + "/window_identifiability_sweep.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["phi1987","phi2006","psi1987","psi2006","abs_dpsi","rel_dpsi",
                "occ1987_cells","occ2006_cells"])
    for ph87, ph06, ps87, ps06, ab, rel in arr:
        w.writerow([f"{ph87:.4f}",f"{ph06:.4f}",f"{ps87:.4f}",f"{ps06:.4f}",
                    f"{ab:.4f}",f"{rel:.4f}",f"{ps87*N:.0f}",f"{ps06*N:.0f}"])

# Landmark readouts on the headline ratio
print(f"=== IDENTIFIABILITY ENVELOPE  (headline R = {R_head:.1f}x) ===")
print("phi_1987 | phi_2006 | true psi1987 | true psi2006 | true change")
for ph87 in [1.00, 0.80, 0.60, 0.40, 0.30, 0.20, 0.15]:
    if ph87 < phi87_floor: continue
    ph06, ps87, ps06 = implied(ph87, R_head)
    if ps06 <= 1 and ps87 <= 1:
        print(f"  {ph87:4.2f}   |  {ph06:5.3f} |   {ps87:6.3f}    |   {ps06:6.3f}   "
              f"|  {100*(ps06-ps87)/ps87:+6.1f}%")

# Boundary: phi_1987 giving true change == 0  (psi87 == psi06)
#   C1987/phi87 = C2006/phi06  => phi06/phi87 = C2006/C1987 = 1.636
target = C2006 / C1987
def zero_fn(ph87, R):
    return phi06_from_phi87(ph87, R) / ph87 - target
phi_zero = {}
for R in results:
    try:
        z = brentq(lambda x: zero_fn(x, R), phi87_floor+1e-4, 1-1e-6)
        phi_zero[R] = z
    except Exception:
        phi_zero[R] = None

print("\n=== TRUE-CHANGE = 0 BOUNDARY (observed rise is PURELY effort) ===")
for R in [5.0, R_head, 22.9]:
    z = phi_zero[R]
    if z:
        ph06, ps87, ps06 = implied(z, R)
        print(f"  R={R:4.1f}x : phi_1987={z:.3f} (phi_2006={ph06:.3f}) -> "
              f"true psi flat at {ps87:.3f}  ({ps87*N:.0f} cells true both years)")
        print(f"            For phi_1987 BELOW {z:.3f}: observed 302->494 RISE "
              f"masks a true occupancy DECLINE.")

# Headline masked-decline magnitudes at the feasibility floor (max maskable decline)
print("\n=== MAXIMUM MASKED DECLINE consistent with observed 302 -> 494 ===")
for R in [5.0, R_head, 22.9]:
    a = results[R]
    worst = a[np.argmin(a[:,5])]
    print(f"  R={R:4.1f}x : up to {100*worst[5]:+.1f}% true change "
          f"(phi_1987={worst[0]:.3f}: true psi 1987={worst[2]:.3f} -> 2006={worst[3]:.3f}; "
          f"{worst[2]*N:.0f} -> {worst[3]*N:.0f} true cells)")

# A concrete, plausible worked example for the write-up (headline ratio,
# moderate 1987 under-detection phi_1987 = 0.35):
ph06, ps87, ps06 = implied(0.35, R_head)
print(f"\nWorked example (R={R_head:.1f}x, phi_1987=0.35 i.e. ~1/3 of occupied "
      f"cells detected in low-effort 1987):")
print(f"  phi_2006={ph06:.3f}; true occupancy {ps87:.3f} -> {ps06:.3f} "
      f"({ps87*N:.0f} -> {ps06*N:.0f} cells) = {100*(ps06-ps87)/ps87:+.1f}% TRUE change,")
print(f"  yet OBSERVED occupied cells rose 302 -> 494 (+63.6%).")

# Sampling-error envelope (binomial counts, effort-blind)
def ci(C):
    p=C/N; se=np.sqrt(p*(1-p)/N)*N; return C-1.96*se, C+1.96*se
print(f"\n=== Effort-blind binomial 95% CIs (for reference only) ===")
print(f"  302 -> [{ci(C1987)[0]:.0f},{ci(C1987)[1]:.0f}]   "
      f"494 -> [{ci(C2006)[0]:.0f},{ci(C2006)[1]:.0f}]")

# ============================================================================
# FIGURE
# ============================================================================
fig, axes = plt.subplots(1, 2, figsize=(13, 5.6))
colors = {5.0:"#7fbf7b", R_head:"#222222", 22.9:"#c2547a"}

# Panel A: implied TRUE occupied cells vs phi_1987 (headline ratio)
ax = axes[0]
a = results[R_head]
ax.plot(a[:,0], a[:,2]*N, color="#2166ac", lw=2.4,
        label="True occupied cells 1987 (behind 302)")
ax.plot(a[:,0], a[:,3]*N, color="#b2182b", lw=2.4,
        label="True occupied cells 2006 (behind 494)")
ax.axhline(C1987, color="#2166ac", ls=":", lw=1.1)
ax.axhline(C2006, color="#b2182b", ls=":", lw=1.1)
ax.text(0.16, C1987+8, "observed 302", color="#2166ac", fontsize=8)
ax.text(0.16, C2006+8, "observed 494", color="#b2182b", fontsize=8)
z = phi_zero[R_head]
ax.axvline(z, color="#444", ls="--", lw=1.2)
ax.text(z+0.01, N*0.92, f"true change = 0\n(phi_1987={z:.2f})", fontsize=8, color="#444")
msk = a[:,0] < z
ax.fill_between(a[msk,0], a[msk,2]*N, a[msk,3]*N, where=a[msk,2]>a[msk,3],
                color="#fdae61", alpha=0.5,
                label="Masked-decline region\n(true 1987 > true 2006)")
ax.set_xlabel("phi_1987  =  P(detect | occupied) in the low-effort 1987 survey")
ax.set_ylabel("Implied TRUE occupied 20 km cells (of 2144)")
ax.set_ylim(0, N); ax.set_xlim(phi87_floor, 1.0)
ax.set_title("A. True occupancy behind the observed 302 -> 494\n"
             f"(effort ratio 2006:1987 = {R_head:.1f}x, records:sightings)", fontsize=10)
ax.legend(fontsize=7.6, loc="upper right")

# Panel B: implied TRUE relative change vs phi_1987, three effort ratios
ax = axes[1]
for R in [5.0, R_head, 22.9]:
    a = results[R]
    lab = {5.0:"R = 5x (conservative)", R_head:f"R = {R_head:.1f}x (records:sightings)",
           22.9:"R = 22.9x (respondents:sightings)"}[R]
    ax.plot(a[:,0], 100*a[:,5], color=colors[R], lw=2.3, label=lab)
ax.axhline(0, color="#888", lw=1)
a = results[R_head]
ax.fill_between(a[:,0], 100*a[:,5], 0, where=a[:,5]<0, color="#b2182b", alpha=0.18)
sat = 100*((C2006/N)-(C1987/N))/(C1987/N)
ax.axhline(sat, color="#2166ac", ls=":", lw=1.3)
ax.text(0.62, sat+3, f"+{sat:.0f}%  authors' saturation assumption (phi=1)",
        fontsize=8, color="#2166ac")
ax.set_xlabel("phi_1987  =  P(detect | occupied) in 1987")
ax.set_ylabel("Implied TRUE change in occupancy 1987 -> 2006 (%)")
ax.set_xlim(phi87_floor, 1.0)
ax.set_title("B. Same observed counts -> true change spans\nstrong decline to +64% increase",
             fontsize=10)
ax.legend(fontsize=8, loc="lower right")

fig.suptitle("Identifiability of occupancy change within Lunney et al. (2026) 1987 vs 2006 window\n"
             "Observed occupied-cell counts (302 -> 494) are effort-dependent and cannot exclude a true decline",
             fontsize=11.5, y=1.03)
fig.tight_layout()
fig.savefig(FIGDIR + "/window_1987_2006_identifiability.png", dpi=300, bbox_inches="tight")
fig.savefig(FIGDIR + "/window_1987_2006_identifiability.pdf", bbox_inches="tight")
print("\nFigure: figures/window_1987_2006_identifiability.png")
print("Sweep:  analysis/window_identifiability_sweep.csv")
print("DONE")
