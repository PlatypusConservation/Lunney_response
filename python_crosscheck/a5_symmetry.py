"""A5: Binomial symmetry illustration (turns Lunney Appendix 2 logic back).
Simulate a fixed grid where TRUE occupancy psi declines linearly while detection
probability p rises with survey effort. Show that the OBSERVED occupied-cell
count can stay flat or rise even as true psi falls: occupied-cell counts are
jointly determined by psi and p (P(detect in cell) = psi * [1-(1-p)^k]).
"""
import sys, numpy as np
sys.path.insert(0, "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/analysis")
from common import OUT
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIG = "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/figures"
rng = np.random.default_rng(7)

N = 400               # grid cells
years = np.arange(2004, 2025)
T = len(years)
# true occupancy declines 0.70 -> 0.42 (a real -40% decline)
psi_true = np.linspace(0.70, 0.42, T)
# per-visit detection prob rises with effort 0.10 -> 0.55
p_visit = np.linspace(0.10, 0.55, T)
# survey effort (visits per cell) rises 1 -> 6
visits = np.linspace(1, 6, T)

# expected probability a cell is recorded as occupied
p_record = psi_true * (1 - (1 - p_visit) ** visits)
obs_occ = p_record * N            # expected observed occupied-cell count
true_occ = psi_true * N

# one stochastic realisation for realism
real = rng.binomial(N, p_record)

fig, ax1 = plt.subplots(figsize=(8.2, 5.0))
ax1.plot(years, true_occ, color="#b2182b", lw=2.4, label="True occupied cells (psi declines -40%)")
ax1.plot(years, obs_occ, color="#2166ac", lw=2.4, label="Expected OBSERVED occupied cells")
ax1.scatter(years, real, color="#2166ac", s=22, zorder=5,
            label="Observed (one stochastic realisation)")
ax1.set_xlabel("Year")
ax1.set_ylabel("Occupied 25 km cells (of %d)" % N)
ax1.set_ylim(0, N)
ax1.set_xticks(years[::3])
ax2 = ax1.twinx()
ax2.plot(years, p_visit, color="#777777", lw=1.6, ls="--",
         label="Per-visit detection p (rising effort)")
ax2.set_ylabel("Per-visit detection probability", color="#555555")
ax2.set_ylim(0, 1)
ax1.set_title("Occupied-cell counts can rise while true occupancy falls\n"
              "(the binomial symmetry of Lunney et al. Appendix 2, reversed)",
              fontsize=11)
l1, lab1 = ax1.get_legend_handles_labels()
l2, lab2 = ax2.get_legend_handles_labels()
ax1.legend(l1 + l2, lab1 + lab2, loc="upper left", fontsize=8, frameon=True)
fig.tight_layout()
fig.savefig(f"{FIG}/binomial_symmetry.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{FIG}/binomial_symmetry.pdf", bbox_inches="tight")
print("true occ 2004/2024:", round(true_occ[0]), round(true_occ[-1]),
      "(-%.0f%%)" % (100*(true_occ[0]-true_occ[-1])/true_occ[0]))
print("obs occ  2004/2024:", round(obs_occ[0]), round(obs_occ[-1]),
      "(+%.0f%%)" % (100*(obs_occ[-1]-obs_occ[0])/obs_occ[0]))
print("DONE a5")
