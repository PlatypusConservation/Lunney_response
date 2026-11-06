import pandas as pd, numpy as np
from common import OUT
m3=pd.read_csv(f"{OUT}/national_division_reporting_rate.csv")
piv=m3.pivot(index="division",columns="window",values="rate_per_1000")
nrec=m3.pivot(index="division",columns="window",values="platypus_records")
erec=m3.pivot(index="division",columns="window",values="effort_records")
rank=pd.DataFrame({
  "rate_2004_10":piv["2004-2010"],"rate_2018_24":piv["2018-2024"],
  "fold_change":(piv["2018-2024"]/piv["2004-2010"]).round(3),
  "plat_04_10":nrec["2004-2010"].astype(int),"plat_18_24":nrec["2018-2024"].astype(int),
  "eff_04_10":erec["2004-2010"].astype(int),"eff_18_24":erec["2018-2024"].astype(int),
}).sort_values("fold_change")
rank.to_csv(f"{OUT}/national_division_ranking.csv")
print("=== NATIONAL RANKING: effort-standardised reporting-rate change 2004-10 -> 2018-24 ===")
print(rank.to_string())
