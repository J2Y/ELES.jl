"""Independent integration/refinement checks for experiments/model.py candidates.

Run baseline with --baseline; optionally supply JSON array of candidate entries
with fields name, A, a[6]. Reads model.py only for the model's layered result;
the continuous ODE and viscosity formula are independent implementations.
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
EXP=HERE.parent/'experiments'
sys.path.insert(0,str(EXP))
import model
L=4.; KREF=5.; G=10.; NU=1.5e-5; KAPPA=.4; AP=17.406894230421; DELTA=np.sqrt(2*KREF/1e-4); EPS=NU/KREF
X=np.unique(np.concatenate(([0.,4.],np.geomspace(1e-9,.01,100),np.linspace(.01,4,401),[.5,.75,1.,1.5,2.])))

def independent_k(x,A,a):
    D=-np.expm1(-x*A*KREF/(AP*NU*KAPPA))
    return EPS+A*x*np.exp(-1.4*x)*D*D*np.exp(sum(a[n]*np.sin((n+1)*np.pi*x/4.) for n in range(6)))

def independent(A,a,xs=X):
    def ode(x,y):
        k=independent_k(x,A,a)
        return np.array([y[1]/k,2j*y[0],y[3]/k,2j*y[2]],complex)
    s=solve_ivp(ode,(0,4),[-1+0j,0j,0j,1+0j],method='DOP853',rtol=5e-13,atol=5e-15,dense_output=True)
    if not s.success:raise RuntimeError(s.message)
    r=s.y[:,-1]; q0=-r[0]/r[2]; y=s.sol(xs)
    return y[0]+q0*y[2], y[1]+q0*y[3],q0

def assess(name,A,a):
    w,q,q0=independent(A,a)
    out={'name':name,'A':A,'a':list(map(float,a)),'continuous_q0':[q0.real,q0.imag],
         'continuous_q0_abs':abs(q0),
         'self_consistency_residual':float(A-KAPPA*DELTA/KREF*np.sqrt(KREF*G/DELTA*abs(q0))), 'refinements':[]}
    for level in [1,2,4,8]:
        grid=model.mesh(level)
        k=model.profile(grid,A,a)
        wL,qL=model.forward(A,a,grid=grid,xs=X)
        out['refinements'].append({'layers':len(grid)-1,
           'q0': [float(qL[0].real),float(qL[0].imag)],
           'q0_abs_error':float(abs(qL[0]-q0)),
           'q0_relative_error':float(abs(qL[0]-q0)/abs(q0)),
           'max_w_abs_error':float(np.max(abs(wL-w))), 'max_q_abs_error':float(np.max(abs(qL-q))),
           'max_abs_delta_k_over_kleft':float(np.max(np.abs(np.diff(k))/k[:-1]))})
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--candidates',type=Path);ap.add_argument('--output',type=Path,default=HERE/'experiment_check.json');args=ap.parse_args()
    z=np.zeros(6)
    A0=brentq(lambda A:A-KAPPA*DELTA/KREF*np.sqrt(KREF*G/DELTA*abs(independent(A,z,xs=np.array([0.]))[2])),.1,10.,xtol=1e-11)
    candidates=[{'name':'continuous_baseline','A':A0,'a':z.tolist()}]
    if args.candidates:
        more=json.loads(args.candidates.read_text())
        assert isinstance(more,list)
        candidates+=more
    result=[assess(c['name'],float(c['A']),np.asarray(c['a'])) for c in candidates]
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)
