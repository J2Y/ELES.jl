"""Verify optimized integral constraints with adaptive QUADPACK (not Gauss rule)."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'experiments'))
import model
c=json.loads((HERE/'experiment_candidates.json').read_text());base=c[0]
A0=base['A'];a0=np.array(base['a'])
def diff(x,A,a):
 k,dk=model.profile(np.array([x]),A,a,True)
 kb,dkb=model.profile(np.array([x]),A0,a0,True)
 return k[0]-kb[0],dk[0]-dkb[0]
def integral_of(A,a,fun):
 return quad(lambda x:fun(*diff(x,A,a)),0,4,epsabs=1e-10,epsrel=1e-10,points=[1e-5,.001],limit=250)[0]
out={}
for v in c:
 A=v['A']; a=np.array(v['a'])
 grid=np.linspace(0,4,10001); k=model.profile(grid,A,a);idx=int(np.argmax(k))
 lo=grid[max(0,idx-1)];hi=grid[min(len(grid)-1,idx+1)]
 fit=minimize_scalar(lambda x:-model.profile(np.array([x]),A,a)[0],bounds=(lo,hi),method='bounded', options={'xatol':1e-14})
 out[v['name']]={'integral_delta':integral_of(A,a,lambda d,dd:d),'l2':integral_of(A,a,lambda d,dd:d*d),'h1':integral_of(A,a,lambda d,dd:dd*dd),'max_k':-float(fit.fun),'argmax_k':float(fit.x)}
print(json.dumps(out,indent=2))
(HERE/'independent_constraints.json').write_text(json.dumps(out,indent=2)+'\n')
