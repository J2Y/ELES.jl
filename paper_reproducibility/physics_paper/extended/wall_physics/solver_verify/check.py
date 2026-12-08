"""Verify a graded exact-layer forward solver against continuous-profile DOP853.

The physical coefficient is a diagnostic test, not a calibrated atmosphere:
 k=3e-6+2*x*exp(-1.4*x)*(1-exp(-x/xv))^2,
 xv=17.406894230421*nu/(u_tau*delta), delta=sqrt(2*Kref/f). The imposed u_tau in the
 damping length is illustrative and not solved self-consistently with flux.
Run from any directory: python3 path/to/check.py
"""
from pathlib import Path
import ctypes
import json
import math
import time
import numpy as np
from scipy.integrate import solve_ivp

HERE=Path(__file__).resolve().parent
L=4.0
EPS=3e-6
DELTA=np.sqrt(2*5.0/1e-4)
XV=17.406894230421*1.5e-5/(0.3*DELTA)
XSHIFT=1e-6

def profile(x):
    x=np.asarray(x)
    damping=-np.expm1(-x/XV)
    return EPS+2*x*np.exp(-1.4*x)*damping*damping

def grid(n):
    return XSHIFT*np.expm1(np.linspace(0,np.log1p(L/XSHIFT),n+1))

lib=ctypes.CDLL(str(HERE/'graded_layer.so'))
A=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
lib.solve_profile.argtypes=[A,A,ctypes.c_int,A,ctypes.c_int,A,A]

def layered(xnodes,k,xs):
    xnodes=np.ascontiguousarray(xnodes,dtype=np.float64)
    k=np.ascontiguousarray(k,dtype=np.float64)
    xs=np.ascontiguousarray(xs,dtype=np.float64)
    assert np.all(np.diff(xnodes)>0) and np.all(k>0) and np.all(np.diff(xs)>=0)
    assert np.max(np.abs(np.diff(k))/k[:-1])<0.5, 'left-expansion convergence unsafe'
    out=np.empty(4*len(xs)); q0=np.empty(2)
    lib.solve_profile(xnodes,k,len(k)-1,xs,len(xs),out,q0)
    out=out.reshape(-1,4)
    return out[:,0]+1j*out[:,1],out[:,2]+1j*out[:,3],q0[0]+1j*q0[1]

def continuous(xs,rtol=2e-12,atol=2e-14):
    def fun(x,y):
        k=profile(x)
        return np.array([y[1]/k,2j*y[0],y[3]/k,2j*y[2]],complex)
    sol=solve_ivp(fun,(0,L),[-1+0j,0j,0j,1+0j],method='DOP853',rtol=rtol,atol=atol,dense_output=True)
    if not sol.success: raise RuntimeError(sol.message)
    y=sol.sol(xs); yl=sol.y[:,-1]
    q0=-yl[0]/yl[2]
    w=y[0]+q0*y[2]; q=y[1]+q0*y[3]
    return w,q,q0,sol.nfev

if __name__=='__main__':
    xs=np.unique(np.concatenate(([0,L],np.geomspace(1e-9,1e-2,100),np.linspace(.01,L,401))))
    t=time.perf_counter(); wr,qr,q0r,nfev=continuous(xs); ref_sec=time.perf_counter()-t
    wr2,qr2,q0r2,nfev2=continuous(xs,rtol=5e-13,atol=5e-15)
    print('x_v=',XV,'continuous q0=',q0r,'ref self check=',abs(q0r-q0r2), flush=True)
    rows=[]
    for n in [96,192,384,768,1536,3072]:
        xnodes=grid(n); k=profile(xnodes)
        t=time.perf_counter(); w,q,q0=layered(xnodes,k,xs); elapsed=time.perf_counter()-t
        row={'layers':n,'max_relative_delta_k':float(np.max(np.abs(np.diff(k))/k[:-1])),
             'q0_real':float(q0.real),'q0_imag':float(q0.imag),
             'q0_abs_error':float(abs(q0-q0r)), 'q0_rel_error':float(abs(q0-q0r)/abs(q0r)),
             'max_w_abs_error':float(np.max(abs(w-wr))), 'max_q_abs_error':float(np.max(abs(q-qr))),
             'wall_ms':1000*elapsed}
        rows.append(row); print(row,flush=True)
    d={'experiment':'diagnostic damped profile; imposed friction velocity in damping is illustrative and not self-consistent',
       'dimensionless_k_wall':EPS,'delta_m':float(DELTA),'x_v':float(XV),'grid_shift':XSHIFT,
       'dop853_q0_real':float(q0r.real),'dop853_q0_imag':float(q0r.imag),
       'dop853_self_difference':float(abs(q0r-q0r2)), 'dop853_nfev':nfev,'dop853_nfev_tight':nfev2,
       'dop853_seconds':ref_sec,'results':rows}
    (HERE/'verification.json').write_text(json.dumps(d,indent=2)+'\n')
