import sys,time,numpy as np,json
sys.path.insert(0,'.')
from common import *
model=sys.argv[1]; npar=4 if model=='M0' else 5
y=np.load(f'{OUT}/nat_ymat.npy'); e=np.load(f'{OUT}/nat_logeff.npy')
base={'M0':[2.0,-2.0,-2.0,0.0],'M2':[2.0,-2.0,-2.0,-1.0,0.5]}[model]
rng=np.random.default_rng(1); seeds=[base, list(np.array(base)+rng.normal(0,0.8,npar))]
m=fit_colext(y,e,model,seeds=seeds)
sm=smoothed_trajectory(m.x,y,e,model); mg=psi_trajectory(m.x)
out=dict(par=m.x.tolist(),nll=float(m.fun),aic=float(aic(m.fun,npar)),
         smoothed=sm.tolist(),marginal=mg.tolist())
json.dump(out,open(f'{OUT}/nat_{model}.json','w'))
print(model,'AIC',round(out['aic'],2),'sm04',round(sm[0],3),'sm24',round(sm[-1],3),
      'd%',round(100*(sm[-1]-sm[0])/sm[0],1),'par',np.round(m.x,3))
