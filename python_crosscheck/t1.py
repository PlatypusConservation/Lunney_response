import sys,time,numpy as np
sys.path.insert(0,'.')
from common import *
y=np.load(f'{OUT}/nat_ymat.npy'); e=np.load(f'{OUT}/nat_logeff.npy')
t0=time.time()
print('eval',colext_nll([2,-2,-2,0],y,e,'M0'),round(time.time()-t0,3),flush=True)
from scipy.optimize import minimize
t0=time.time()
r=minimize(colext_nll,[2,-2,-2,0],args=(y,e,'M0'),method='L-BFGS-B')
print('lbfgs M0',round(r.fun,2),round(time.time()-t0,2),'s',flush=True)
t0=time.time()
r2=minimize(colext_nll,r.x,args=(y,e,'M0'),method='Nelder-Mead',options={'xatol':1e-6,'fatol':1e-6,'maxiter':5000})
print('nm M0',round(r2.fun,2),round(time.time()-t0,2),'s nfev',r2.nfev,flush=True)
