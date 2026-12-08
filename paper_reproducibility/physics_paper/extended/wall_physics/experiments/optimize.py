"""Constrained Ekman W/F searches with wall-damped viscosity and self-consistent u*.
Run: OPENBLAS_NUM_THREADS=1 python3 optimize.py --level 2 --output results.json
"""
import argparse,json,sys,time
import numpy as np
from scipy.optimize import minimize
from model import Experiment,KR,KAPPA,DELTA,NU,F,G,EPS,APLUS


def optimize(e,kind,sign,starts=3,h1_budget=.5,kmax=2.0,spread=.003):
    base=e.initial(); q0=e.q0; tol=e.tol
    def val(v):return e.evaluate(v)
    def objective(v):
        r=val(v)
        if kind=='W':return sign*abs(r['q'][0])/abs(q0)
        return sign*(r['veer']-e.veer0)*180/np.pi
    def eq(v):
        r=val(v); z=[r['self']/5.,r['integral']]
        if kind=='F': z.extend([(r['q'][0].real-q0.real)/abs(q0),(r['q'][0].imag-q0.imag)/abs(q0)])
        return np.array(z)
    def ineq(v):
        r=val(v); z=[1-r['l2']/.1,1-r['h1']/h1_budget]
        if kind=='W': z.append(1-(r['wind_rms']/tol)**2)
        # Margin accounts for the peak falling between the 1601 sampled heights.
        z.append(kmax-1e-5-np.max(r['k']))
        return np.array(z)
    cons=[{'type':'eq','fun':eq},{'type':'ineq','fun':ineq}]
    rng=np.random.default_rng(517+(kind=='F'))
    vstarts=[base]+[base+np.r_[0.,rng.normal(0,spread,6)] for _ in range(starts-1)]
    allruns=[]
    for i,v in enumerate(vstarts):
        t=time.time();r=minimize(objective,v,method='SLSQP',bounds=[(.1,15.)]+[(-2.,2.)]*6,constraints=cons,
                                 options={'maxiter':250,'ftol':1e-10,'disp':False})
        ev=val(r.x);equal=eq(r.x);ie=ineq(r.x)
        okay=bool(np.max(np.abs(equal))<2e-7 and min(ie)>-2e-7 and ev['k'].max()<kmax+1e-4)
        item={'success':bool(r.success),'feasible':okay,'message':r.message,'nit':r.nit,'secs':round(time.time()-t,2),'A':float(r.x[0]),'a':r.x[1:].tolist(),
              'flux_change_percent':float(100*(abs(ev['q'][0])/abs(q0)-1)), 'veer_change_deg':float(np.degrees(ev['veer']-e.veer0)), 'q0':[float(ev['q'][0].real),float(ev['q'][0].imag)],
              'q_residual':float(abs(ev['q'][0]-q0)),'wind_rms':float(ev['wind_rms']),'integral_delta':float(ev['integral']),'l2':float(ev['l2']),'h1':float(ev['h1']),'self_residual':float(ev['self']),'maxk':float(ev['k'].max())}
        allruns.append(item);print(kind,sign,i,json.dumps(item),flush=True)
    good=[r for r in allruns if r['feasible']]
    if not good:return {'all':allruns,'best':None}
    k=('flux_change_percent' if kind=='W' else 'veer_change_deg')
    return {'all':allruns,'best':min(good,key=lambda r:sign*r[k])}

def main():
    p=argparse.ArgumentParser();p.add_argument('--level',type=int,default=2);p.add_argument('--output',default='results.json');p.add_argument('--starts',type=int,default=3);p.add_argument('--spread',type=float,default=.003);a=p.parse_args()
    e=Experiment(a.level);out={'assumptions':{'nu':NU,'K_r':KR,'G':G,'f':F,'delta':DELTA,'kappa':KAPPA,'wall_Aplus':APLUS,'epsilon':EPS,'max_k':2.0,'L2_budget':.1,'H1_budget':.5,'integral_constraint':True,'levels':len(e.grid)-1},'baseline':{'A':e.A0,'q':[float(e.q0.real),float(e.q0.imag)],'ustar':e.A0*KR/(KAPPA*DELTA),'veer_deg':float(np.degrees(e.veer0))},'searches':{}}
    for kind in ['W','F']:
      for sign in [1,-1]:
       label=kind+('_min' if sign==1 else '_max');out['searches'][label]=optimize(e,kind,sign,a.starts,spread=a.spread)
       with open(a.output,'w') as f:json.dump(out,f,indent=2)
if __name__=='__main__':main()
