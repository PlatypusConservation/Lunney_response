import math
N=2144; C87=302.0; C06=494.0
floor=C87/N
def phi06(p,R): return 1.0-(1.0-p)**R
def D(p,R):
    return (C06/C87)*(p/phi06(p,R))-1.0
R_math=C06/C87
R_feas=math.log(1-C06/N)/math.log(1-C87/N)
print("floor phi87 =",floor)
print("R_math =",R_math)
print("R_feas =",R_feas)
def breakeven(R):
    lo,hi=1e-12,1.0
    f=lambda p:(1-(1-p)**R)/p-C06/C87
    if f(hi)>0: return None
    if f(lo)<0: return None
    for _ in range(300):
        mid=(lo+hi)/2
        if f(mid)>0: lo=mid
        else: hi=mid
    return (lo+hi)/2
def sweep(R,n=200001):
    best=None;bp=None
    for i in range(n):
        p=floor+(1.0-floor)*i/(n-1)
        if p<=0: continue
        d=D(p,R)
        if best is None or d<best: best=d;bp=p
    return best,bp
rows=[1.636,1.7,R_feas,2.0,2.3,3.0,5.0,7.0,11.2,22.9]
for R in rows:
    be=breakeven(R)
    lo,lp=sweep(R)
    up=D(1.0,R)
    adm = (be is not None and be>=floor)
    print(f"R={R:.6f} be={None if be is None else round(be,6)} adm={adm} psi87@be={None if be is None else round(C87/(N*be),4)} lower={lo*100:.4f}% at phi={lp:.6f} upper={up*100:.4f}%")
for R in [1.636,1.65,1.7,1.72,1.725041,1.73]:
    print(f"R={R}: D(floor)={D(floor,R)*100:.4f}%")
lo,hi=1.6,1.9
for _ in range(200):
    mid=(lo+hi)/2
    if D(floor,mid)>0: lo=mid
    else: hi=mid
print("zero crossing R =",(lo+hi)/2)
print("302/494 =",C87/C06)
print("upper edge (494-302)/302 =",(C06-C87)/C87*100)
