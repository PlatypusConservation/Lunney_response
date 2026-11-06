# Python cross-check

This folder holds the code of the independent Python implementation in which the
Reply's analyses were first run. The R package in `../Reply_R_pipeline/` is the
canonical implementation and the reproduction route. This code is deposited so
that the R-versus-Python cross-check described in the Supplementary Material
(Sections S2, S11 and D0) can be inspected.

## How it relates to the R package

- The outputs this code produced are in `../Reply_R_pipeline/ref/`.
- The R scripts R06, R14 and R21 compare the R results with those outputs. The
  comparison tables are `../Reply_R_pipeline/outputs/COMPARISON_A.csv`,
  `COMPARISON_B.csv`, `COMPARISON_C.csv` and the `CMP_*.csv` files, summarised in
  `../Reply_R_pipeline/outputs/VERIFICATION.md`.
- Where an R value differs from the Python value, the R value is the one the
  paper reports. `VERIFICATION.md` lists each difference and its cause.

## What to expect if you open it

- The scripts are deposited exactly as they were run, without alteration.
- They read the raw Atlas of Living Australia downloads (the platypus occurrence
  download and the target-group occurrence pool) and a 25 km grid. These are not
  redistributed here. Section S1 of the Supplementary Material cites them.
- Several scripts contain absolute paths from the environment they were run in.
- The code therefore does not run from this repository as it stands. To
  reproduce the paper, use the R package.

Requirements as run: Python 3 with numpy, pandas, scipy, matplotlib, shapely and
pyproj.

`common.py` holds the shared multi-season occupancy (colonisation–extinction)
engine. `numdiff.py` holds the finite-difference Hessian used for confidence
intervals. Scripts with the suffix `_R1` or `_R2` were written during revision.
