"""KEY DEMONSTRATION: across pooled units (5 states + 7 divisions), does apparent
occupancy change track effort growth? Spearman + Pearson. Overlay effort-
standardised reporting-rate change for contrast."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr

def folds(df_eff_records, df_occ, key, name_map=None):
    pass

# ---- STATES ----
rr = pd.read_csv("state_reporting_rate.csv")
oc = pd.read_csv("state_occupied_cells.csv")
et = pd.read_csv("state_effort_timing.csv")
units=[]
for st in ["NSW","VIC","TAS","QLD"]:  # SA excluded (0-base, no platypus signal) but reported sep
    r0=rr[(rr.state==st)&(rr.window=="2004-2010")].iloc[0]
    r2=rr[(rr.state==st)&(rr.window=="2018-2024")].iloc[0]
    o0=oc[(oc.state==st)&(oc.window=="2004-2010")].iloc[0]
    o2=oc[(oc.state==st)&(oc.window=="2018-2024")].iloc[0]
    eff_fold=et[et.state==st].iloc[0].effort_fold_0410_1824
    pct15=et[et.state==st].iloc[0].pct_effort_post2015
    occ_fold=o2.occupied_cells/o0.occupied_cells if o0.occupied_cells>0 else np.nan
    rate_fold=r2.rate_per1000/r0.rate_per1000 if r0.rate_per1000>0 else np.nan
    units.append(dict(unit=st,type="state",eff_fold=eff_fold,pct_post2015=pct15,
                      occ_fold=occ_fold,rate_fold=rate_fold,
                      occ_0410=int(o0.occupied_cells),occ_1824=int(o2.occupied_cells)))

# ---- DIVISIONS ----
drr=pd.read_csv("national_division_reporting_rate.csv")
doc=pd.read_csv("national_division_occupied_cells.csv")
divs=["Murray-Darling Basin","North East Coast","South East Coast (NSW)",
      "South East Coast (Victoria)","Tasmania","Carpentaria Coast","South Australian Gulf"]
for dv in divs:
    sub_r=drr[drr.division==dv]
    r0=sub_r[sub_r.window=="2004-2010"]; r2=sub_r[sub_r.window=="2018-2024"]
    if len(r0)==0 or len(r2)==0: continue
    r0=r0.iloc[0]; r2=r2.iloc[0]
    o0=doc[(doc.division==dv)&(doc.window=="2004-2010")].iloc[0]
    o2=doc[(doc.division==dv)&(doc.window=="2018-2024")].iloc[0]
    e0410=r0.effort_records; e1824=r2.effort_records
    eff_fold=e1824/e0410 if e0410>0 else np.nan
    occ_fold=o2.occupied_cells/o0.occupied_cells if o0.occupied_cells>0 else np.nan
    rate_fold=r2.rate_per_1000/r0.rate_per_1000 if r0.rate_per_1000>0 else np.nan
    sparse = dv in ("Carpentaria Coast","South Australian Gulf")
    units.append(dict(unit=dv,type="division"+("(sparse)" if sparse else ""),
                      eff_fold=round(eff_fold,2),pct_post2015=np.nan,
                      occ_fold=round(occ_fold,2) if occ_fold==occ_fold else np.nan,
                      rate_fold=round(rate_fold,2) if rate_fold==rate_fold else np.nan,
                      occ_0410=int(o0.occupied_cells),occ_1824=int(o2.occupied_cells)))

df=pd.DataFrame(units)
df.to_csv("trend_vs_effort.csv",index=False)
print(df.to_string(index=False))

# ---- correlations (drop sparse + non-finite for the headline; report both) ----
def corr(d,label):
    d=d.dropna(subset=["eff_fold","occ_fold"])
    d=d[np.isfinite(d.eff_fold)&np.isfinite(d.occ_fold)]
    if len(d)<3: 
        print(label,"n<3"); return
    sp,sppp=spearmanr(d.eff_fold,d.occ_fold)
    pe,pepp=pearsonr(d.eff_fold,d.occ_fold)
    print(f"\n[{label}] n={len(d)}")
    print(f"  occ_fold vs eff_fold: Spearman r={sp:.3f} (p={sppp:.3f}); Pearson r={pe:.3f} (p={pepp:.3f})")
    d2=d.dropna(subset=["rate_fold"]); d2=d2[np.isfinite(d2.rate_fold)]
    if len(d2)>=3:
        sp2,_=spearmanr(d2.eff_fold,d2.rate_fold); pe2,_=pearsonr(d2.eff_fold,d2.rate_fold)
        print(f"  rate_fold (effort-standardised) vs eff_fold: Spearman r={sp2:.3f}; Pearson r={pe2:.3f}  (n={len(d2)})")

corr(df,"ALL pooled (states+divisions)")
corr(df[~df.type.str.contains("sparse")],"NON-SPARSE pooled")
corr(df[df.type=="state"],"states only")
corr(df[df.type.str.startswith("division")],"divisions only")

# ---- ABSOLUTE-change variant (additional diagnostic) ----
print("\n\n==== ABSOLUTE change variant ====")
# need absolute effort 0410 and 1824 per unit
et=pd.read_csv("state_effort_timing.csv")
rows=[]
for st in ["NSW","VIC","TAS","QLD"]:
    e=et[et.state==st].iloc[0]
    o0=oc[(oc.state==st)&(oc.window=="2004-2010")].iloc[0].occupied_cells
    o2=oc[(oc.state==st)&(oc.window=="2018-2024")].iloc[0].occupied_cells
    rows.append(dict(unit=st,type="state",d_eff=e.eff_1824-e.eff_0410,d_occ=o2-o0,
                     eff_1824=e.eff_1824,occ_1824=o2))
for dv in divs:
    sr=drr[drr.division==dv]
    r0=sr[sr.window=="2004-2010"]; r2=sr[sr.window=="2018-2024"]
    if len(r0)==0 or len(r2)==0: continue
    o0=doc[(doc.division==dv)&(doc.window=="2004-2010")].iloc[0].occupied_cells
    o2=doc[(doc.division==dv)&(doc.window=="2018-2024")].iloc[0].occupied_cells
    sparse=dv in ("Carpentaria Coast","South Australian Gulf")
    rows.append(dict(unit=dv,type="division"+("(sparse)" if sparse else ""),
                     d_eff=int(r2.iloc[0].effort_records-r0.iloc[0].effort_records),
                     d_occ=o2-o0,eff_1824=int(r2.iloc[0].effort_records),occ_1824=o2))
da=pd.DataFrame(rows)
da.to_csv("trend_vs_effort_absolute.csv",index=False)
print(da.to_string(index=False))
for lab,sub in [("ALL",da),("NON-SPARSE",da[~da.type.str.contains('sparse')])]:
    s=sub.dropna(subset=["d_eff","d_occ"])
    sp,spp=spearmanr(s.d_eff,s.d_occ); pe,pep=pearsonr(s.d_eff,s.d_occ)
    print(f"[{lab}] Δoccupied vs Δeffort: Spearman r={sp:.3f}(p={spp:.3f}); Pearson r={pe:.3f}(p={pep:.3f}) n={len(s)}")
    # level: occupancy 1824 vs effort 1824
    sp2,_=spearmanr(s.eff_1824,s.occ_1824); pe2,_=pearsonr(s.eff_1824,s.occ_1824)
    print(f"        level occ_1824 vs eff_1824: Spearman r={sp2:.3f}; Pearson r={pe2:.3f}")
