"""Exploratory self-consistent smooth-wall reference.

Input G=10 m/s, f=1e-4 1/s, Kref=5 m2/s, kappa=.4, nu=1.5e-5
m2/s. The illustrative scalar-viscosity profile uses wall damping and an
outer Ekman taper; u_star is solved consistently with the resulting total
wall-stress vector. This is an idealized smooth wall, not a rough ABL closure.
"""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from check import grid, layered, DELTA, L
HERE=Path(__file__).resolve().parent
G=10.; KREF=5.; NU=1.5e-5; KAPPA=.4; APLUS=17.406894230421; EPS=NU/KREF

def kprofile(x,ustar):
    x=np.asarray(x)
    damp=-np.expm1(-ustar*DELTA*x/(APLUS*NU))
    return EPS+(KAPPA*ustar*DELTA/KREF)*x*np.exp(-1.4*x)*damp*damp

def result(n):
    nodes=grid(n); xs=np.array([0.,.25,.5,.75,1.,1.5,2.,4.])
    def calc(u):
        w,q,q0=layered(nodes,kprofile(nodes,u),xs)
        return u*u-(G*KREF/DELTA)*abs(q0)
    root=brentq(calc,.01,.5,xtol=1e-12)
    w,q,q0=layered(nodes,kprofile(nodes,root),xs)
    return root,w,q,q0

def direct(ustar,rtol=5e-13,atol=5e-15):
    def ode(x,y):
        k=kprofile(x,ustar)
        return np.array([y[1]/k,2j*y[0],y[3]/k,2j*y[2]],complex)
    s=solve_ivp(ode,(0.,L),[-1+0j,0j,0j,1+0j],method='DOP853',rtol=rtol,atol=atol,dense_output=True)
    if not s.success: raise RuntimeError(s.message)
    y=s.y[:,-1]; q0=-y[0]/y[2]
    return q0,s

if __name__=='__main__':
    rows=[]
    for n in [96,192,384,768,1536]:
        u,w,q,q0=result(n); qs,_=direct(u)
        row={'layers':n,'u_star_m_per_s':u,'q0_real':q0.real,'q0_imag':q0.imag,
             'continuous_check_q0_relative_error':abs(q0-qs)/abs(qs),
             'self_consistency_residual_m2_per_s2':u*u-G*KREF/DELTA*abs(q0)}
        rows.append(row); print(row,flush=True)
    u=brentq(lambda uu:uu*uu-G*KREF/DELTA*abs(direct(uu)[0]),.15,.3,xtol=5e-13)
    qc,_=direct(u)
    print('continuous root:',u,'continuous q0:',qc,flush=True)
    out={'description':'illustrative scalar eddy-viscosity wall-damped smooth-wall profile, with u_star matched to |surface flux|; not a rough wall or empirical validation',
         'G_m_per_s':G,'Kref_m2_per_s':KREF,'delta_m':DELTA,'nu_m2_per_s':NU,
         'kappa':KAPPA,'Aplus':APLUS,'k_at_wall':EPS,'outer_taper':'exp(-1.4*x)',
         'continuous_u_star':u,'continuous_q0':[qc.real,qc.imag],
         'x_v':APLUS*NU/(u*DELTA),'results':rows}
    (HERE/'self_consistent.json').write_text(json.dumps(out,indent=2)+'\n')
