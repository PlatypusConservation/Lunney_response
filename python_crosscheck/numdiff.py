import numpy as np
def hessian(f, x, eps=1e-4):
    x = np.asarray(x, float); n = len(x)
    H = np.zeros((n, n))
    f0 = f(x)
    for i in range(n):
        for j in range(i, n):
            xi = x.copy()
            hi = eps * max(1.0, abs(x[i])); hj = eps * max(1.0, abs(x[j]))
            xpp = x.copy(); xpp[i]+=hi; xpp[j]+=hj
            xpm = x.copy(); xpm[i]+=hi; xpm[j]-=hj
            xmp = x.copy(); xmp[i]-=hi; xmp[j]+=hj
            xmm = x.copy(); xmm[i]-=hi; xmm[j]-=hj
            H[i,j] = (f(xpp)-f(xpm)-f(xmp)+f(xmm))/(4*hi*hj)
            H[j,i] = H[i,j]
    return H
