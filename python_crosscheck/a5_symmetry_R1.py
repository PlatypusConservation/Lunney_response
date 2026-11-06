"""
A5 (R1): Binomial symmetry illustration -- BOTH directions.

Revision of a5_symmetry.py for AZ26036. The submitted SFig2 is captioned as a
demonstration of binomial symmetry but simulates only the decline case, so the
figure reads as an argument for decline rather than for non-identifiability
(Reviewer 2, Major Comment 3). This version adds the mirror panel, so that both
directions are simulated and shown side by side under an identical growth in
recording effort and detection:

  (a) TRUE occupancy falls 40 per cent  -> the observed occupied-cell count
      nevertheless RISES steeply: growing effort can hide a real decline.
  (b) TRUE occupancy rises 40 per cent  -> the observed occupied-cell count
      rises by an order of magnitude more: growing effort can also grossly
      OVERSTATE a real increase.

Neither panel is evidence about which happened. The point is that the observed
series is nearly uninformative about the sign or the size of the true change
once effort is free to vary.

Model (unchanged): P(cell recorded occupied) = psi * [1 - (1 - p)^k], with psi
the true occupancy, p the per-visit detection probability and k the number of
visits per cell. psi, p and k follow identical trajectories in the two panels
except for the direction of psi.

Outputs (originals are NOT overwritten):
    figures/binomial_symmetry_R1.png   (300 dpi)
    figures/binomial_symmetry_R1.pdf   (vector)
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
FIG  = os.path.join(os.path.dirname(HERE), "figures")

rng = np.random.default_rng(7)

N      = 400                       # grid cells
years  = np.arange(2004, 2025)
T      = len(years)
p_visit = np.linspace(0.10, 0.55, T)   # per-visit detection rises with effort
visits  = np.linspace(1, 6, T)         # visits per cell rise 1 -> 6

# Identical effort/detection trajectories; opposite true-occupancy trajectories.
SCEN = [
    dict(key="decline", psi=np.linspace(0.70, 0.42, T),
         tag="(a) True occupancy falls 40 per cent"),
    dict(key="increase", psi=np.linspace(0.50, 0.70, T),
         tag="(b) True occupancy rises 40 per cent"),
]

# ---- colours: equal salience, colour-blind safe, greyscale-separable by
#      linestyle (true = solid, observed = dashed, detection = dotted).
C_TRUE = "#1B3F73"
C_OBS  = "#CC6677"
C_DET  = "#6E6E6E"

fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.4), sharey=True)

summary = []
for ax1, sc in zip(axes, SCEN):
    psi_true = sc["psi"]
    p_record = psi_true * (1 - (1 - p_visit) ** visits)
    true_occ = psi_true * N
    obs_occ  = p_record * N
    real     = rng.binomial(N, p_record)

    d_true = 100 * (true_occ[-1] - true_occ[0]) / true_occ[0]
    d_obs  = 100 * (obs_occ[-1] - obs_occ[0]) / obs_occ[0]
    summary.append((sc["key"], true_occ[0], true_occ[-1], d_true,
                    obs_occ[0], obs_occ[-1], d_obs))

    ax1.plot(years, true_occ, color=C_TRUE, lw=2.6, ls="-", zorder=4)
    ax1.plot(years, obs_occ,  color=C_OBS,  lw=2.6, ls="--", zorder=4)
    ax1.scatter(years, real, facecolor="white", edgecolor=C_OBS, s=26,
                lw=1.2, zorder=5)
    ax1.set_xlabel("Year", fontsize=10)
    ax1.set_ylim(0, N)
    ax1.set_xlim(years[0] - 0.6, years[-1] + 0.6)
    ax1.set_xticks(years[::4])
    ax1.tick_params(labelsize=9)

    ax2 = ax1.twinx()
    ax2.plot(years, p_visit, color=C_DET, lw=1.7, ls=":", zorder=3)
    ax2.set_ylim(0, 1)
    ax2.tick_params(labelsize=9, colors=C_DET)
    if sc is SCEN[-1]:
        ax2.set_ylabel("Per-visit detection probability (identical in both panels)",
                       color=C_DET, fontsize=9.4)
    else:
        ax2.set_yticklabels([])
        ax2.tick_params(right=False)

    def _pct(v):
        return ("+" if v >= 0 else "\u2212") + f"{abs(v):.0f}%"
    ax1.set_title(f"{sc['tag']}\n"
                  f"true {true_occ[0]:.0f} → {true_occ[-1]:.0f} cells "
                  f"({_pct(d_true)});  observed {obs_occ[0]:.0f} → "
                  f"{obs_occ[-1]:.0f} cells ({_pct(d_obs)})",
                  fontsize=10.4)

    note = ("Growing effort can HIDE a real decline:\n"
            "the observed count rises while true occupancy falls."
            if sc["key"] == "decline" else
            "Growing effort can also OVERSTATE a real increase:\n"
            "the observed rise is far larger than the true one.")
    ax1.text(0.035, 0.965, note, transform=ax1.transAxes, fontsize=9.0,
             color="#333333", ha="left", va="top",
             bbox=dict(fc="white", ec="#BBBBBB", lw=0.7, alpha=0.92, pad=4.0))

    for s in ("top",):
        ax1.spines[s].set_visible(False)
        ax2.spines[s].set_visible(False)

axes[0].set_ylabel("Occupied cells (of %d)" % N, fontsize=10)

handles = [
    Line2D([], [], color=C_TRUE, lw=2.6, ls="-",
           label="True occupied cells"),
    Line2D([], [], color=C_OBS, lw=2.6, ls="--",
           label="Expected observed occupied cells"),
    Line2D([], [], color=C_OBS, lw=0, marker="o", mfc="white", mec=C_OBS,
           mew=1.2, ms=6.5, label="Observed, one stochastic realisation"),
    Line2D([], [], color=C_DET, lw=1.7, ls=":",
           label="Per-visit detection probability (right axis)"),
]
fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=9.0,
           frameon=False, bbox_to_anchor=(0.5, -0.035))

fig.tight_layout(rect=(0, 0.035, 1, 1))
png = os.path.join(FIG, "binomial_symmetry_R1.png")
pdf = os.path.join(FIG, "binomial_symmetry_R1.pdf")
fig.savefig(png, dpi=300, bbox_inches="tight")
fig.savefig(pdf, bbox_inches="tight")

print("=== BINOMIAL SYMMETRY, BOTH DIRECTIONS ===")
for k, t0, t1, dt, o0, o1, do in summary:
    print(f"  {k:9s}: true {t0:6.0f} -> {t1:6.0f} ({dt:+6.1f}%)   "
          f"observed {o0:6.1f} -> {o1:6.1f} ({do:+8.1f}%)")
print(f"\nFigure: {png}")
print(f"Figure: {pdf}")
print("DONE a5 R1")
