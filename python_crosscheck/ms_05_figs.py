import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
FIG="../figures"

# ============ FIG 1: state trends ============
rr=pd.read_csv("state_reporting_rate.csv"); oc=pd.read_csv("state_occupied_cells.csv")
ey=pd.read_csv("state_effort_by_year.csv")
states=["NSW","VIC","TAS","QLD","SA"]
wlab=["2004-2010","2011-2017","2018-2024"]; xw=[2007,2014,2021]
cols=dict(zip(states,plt.cm.tab10(np.linspace(0,0.5,5))))
fig,ax=plt.subplots(1,3,figsize=(15,4.6))
for st in states:
    s=rr[rr.state==st].set_index("window").reindex(wlab)
    ax[0].plot(xw,s.rel_2004_10,"o-",color=cols[st],label=st)
ax[0].axhline(1,ls=":",c="grey"); ax[0].set_title("(a) Effort-standardised reporting rate\n(rel. to 2004-2010)")
ax[0].set_ylabel("relative rate"); ax[0].legend(fontsize=8)
for st in states:
    s=oc[oc.state==st].set_index("window").reindex(wlab)
    ax[1].plot(xw,s.prop_occupied,"s-",color=cols[st],label=st)
ax[1].set_title("(b) Naive proportion of cells occupied\n(effort-confounded)"); ax[1].set_ylabel("prop. cells occupied")
for st in states:
    s=ey[ey.state==st].sort_values("year")
    ax[2].plot(s.year,s.n_effort,color=cols[st],label=st)
ax[2].set_title("(c) Target-group effort by year\n(effort onset timing)"); ax[2].set_ylabel("effort records / yr"); ax[2].set_xlabel("year")
for a in ax: a.grid(alpha=0.3)
fig.suptitle("Multi-scale (state) — apparent occupancy tracks recording effort; effort-standardised rate is flatter",fontsize=11)
fig.tight_layout()
fig.savefig(f"{FIG}/multiscale_state_trends.png",dpi=140); fig.savefig(f"{FIG}/multiscale_state_trends.pdf")
print("saved fig1")

# ============ FIG 2: trend vs effort ============
df=pd.read_csv("trend_vs_effort.csv")
da=pd.read_csv("trend_vs_effort_absolute.csv")
from scipy.stats import spearmanr,pearsonr
fig,ax=plt.subplots(1,2,figsize=(13,5.4))
# left: fold-change occ vs eff_fold, overlay rate_fold
sub=df.dropna(subset=["eff_fold","occ_fold"])
for _,r in sub.iterrows():
    mk="^" if "sparse" in str(r.type) else ("o" if r.type=="state" else "s")
    ax[0].scatter(r.eff_fold,r.occ_fold,marker=mk,s=70,c="#1f4e79",zorder=3)
    ax[0].annotate(r.unit[:14],(r.eff_fold,r.occ_fold),fontsize=6,xytext=(3,3),textcoords="offset points")
sub2=df.dropna(subset=["eff_fold","rate_fold"])
ax[0].scatter(sub2.eff_fold,sub2.rate_fold,marker="x",s=55,c="#c00000",zorder=2,label="effort-standardised rate fold")
sp,_=spearmanr(sub.eff_fold,sub.occ_fold); pe,_=pearsonr(sub.eff_fold,sub.occ_fold)
ax[0].set_xlabel("effort fold-change 2004-10 → 2018-24"); ax[0].set_ylabel("fold-change")
ax[0].set_title(f"(a) Fold-change view (weak)\noccupied-cell fold vs effort fold:\nSpearman r={sp:.2f}, Pearson r={pe:.2f} (n={len(sub)})")
ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3)
ax[0].scatter([],[],marker="o",c="#1f4e79",label="state"); 
# right: LEVEL occ_1824 vs eff_1824 (the strong demonstration)
s=da.copy()
for _,r in s.iterrows():
    mk="^" if "sparse" in str(r.type) else ("o" if r.type=="state" else "s")
    ax[1].scatter(r.eff_1824,r.occ_1824,marker=mk,s=70,c="#1f4e79",zorder=3)
    ax[1].annotate(r.unit[:14],(r.eff_1824,r.occ_1824),fontsize=6,xytext=(3,3),textcoords="offset points")
sp2,_=spearmanr(s.eff_1824,s.occ_1824); pe2,_=pearsonr(s.eff_1824,s.occ_1824)
ax[1].set_xscale("log"); ax[1].set_xlabel("target-group effort records 2018-24 (log)")
ax[1].set_ylabel("occupied cells 2018-24")
ax[1].set_title(f"(b) Level view (strong) — apparent occupancy\ntracks effort: Spearman r={sp2:.2f}, Pearson r={pe2:.2f} (n={len(s)})")
ax[1].grid(alpha=0.3,which="both")
fig.suptitle("Apparent platypus occupancy is dominated by recording effort (states + drainage divisions pooled)",fontsize=11)
fig.tight_layout(); fig.savefig(f"{FIG}/trend_vs_effort.png",dpi=140); fig.savefig(f"{FIG}/trend_vs_effort.pdf")
print("saved fig2")
