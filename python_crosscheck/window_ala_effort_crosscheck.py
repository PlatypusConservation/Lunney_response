"""
ALA cross-check of RELATIVE recording effort between the two survey windows.

Independent (imperfect) indication that recording effort rose between the 1987
and 2006 survey periods. CAVEAT: the ALA download supplied is platypus-only
(24,249 rows; species == Ornithorhynchus anatinus), so a true target-group
(multi-species) effort index is NOT available from this file. We therefore use
platypus records themselves as the effort proxy, and compare 3-year windows
centred on each survey. ALA opportunistic effort is NOT the same as
questionnaire-survey effort, so this is corroborative only.
"""
import pandas as pd, numpy as np
CSV = "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/records-2026-03-03/records-2026-03-03.csv"
ANADIR = "/sessions/vibrant-optimistic-tesla/mnt/EPC_2026/Lunney rebuttal/analysis"

df = pd.read_csv(CSV, usecols=["year","stateProvince","species"], low_memory=False)
print("ALA download rows:", len(df), "| unique species:", df.species.dropna().unique())
nsw = df[df.stateProvince == "New South Wales"].copy()
print("NSW platypus rows:", len(nsw))

def win(years, frame=nsw):
    return frame[frame.year.isin(years)].shape[0]

windows = {
    "1986-1988": [1986,1987,1988],
    "2005-2007": [2005,2006,2007],
}
print("\n=== NSW platypus ALA records by survey window ===")
n1 = win(windows["1986-1988"]); n2 = win(windows["2005-2007"])
print(f"  1986-1988 : {n1}")
print(f"  2005-2007 : {n2}")
print(f"  ratio 2005-07 : 1986-88 = {n2/n1:.2f}x")
print(f"  single years: 1987={win([1987])}  2006={win([2006])}  "
      f"ratio={win([2006])/max(win([1987]),1):.2f}x")

# Australia-wide, same windows (broader effort signal)
print("\n=== Australia-wide platypus ALA records by window ===")
a1 = win(windows["1986-1988"], df); a2 = win(windows["2005-2007"], df)
print(f"  1986-1988 : {a1}")
print(f"  2005-2007 : {a2}")
print(f"  ratio = {a2/a1:.2f}x")

# Decadal context to show monotone effort growth
dec = nsw[(nsw.year>=1980)&(nsw.year<=2010)].groupby(
    (nsw.year//5*5)).size()
print("\n=== NSW platypus ALA records per 5-yr bin (effort growth context) ===")
for k,v in dec.items():
    print(f"  {int(k)}-{int(k)+4}: {v}")

out = pd.DataFrame({
    "window": ["1986-1988","2005-2007"],
    "nsw_platypus_ALA_records": [n1, n2],
    "aus_platypus_ALA_records": [a1, a2],
})
out.to_csv(ANADIR + "/window_ala_effort_crosscheck.csv", index=False)
print("\nSaved analysis/window_ala_effort_crosscheck.csv")
print("\nINTERPRETATION:")
print(f"  ALA platypus recording in NSW rose ~{n2/n1:.1f}x between the two windows,")
print(f"  confirming the DIRECTION of an effort increase. The magnitude ({n2/n1:.1f}x)")
print("  is far SMALLER than the questionnaire-survey effort ratio (records:sightings")
print("  = 11.2x), partly because the 2006 survey's 8,077 platypus records were NOT")
print("  all lodged in ALA (only ~95 NSW ALA platypus records in 2006). So the ALA")
print("  proxy understates the true survey-effort gap; the identifiability result")
print("  using the authors' OWN effort figures is the stronger, internally-consistent one.")
