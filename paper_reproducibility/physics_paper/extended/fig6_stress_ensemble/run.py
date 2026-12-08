"""Stress-conditioned ensemble around the existing six-layer DNS reconstruction.

Run from any directory with OPENBLAS_NUM_THREADS=1 python3 run.py. All bounds
and tolerances are deliberate design choices, not measurement uncertainty.
"""
from pathlib import Path
import json,sys,time
import numpy as np
from scipy.integrate import solve_ivp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(ROOT/'p1/code_v2'))
from dns_examples_v2 import LayerSolution

CASE='Ek10re08k_rev1'
SEED=20261205
SIGMA=.25
TARGET=10000
TOL=.12
LOW,HIGH=1/8000,.05
data=np.genfromtxt(ROOT/'p1/data_v2'/f'{CASE}.csv',delimiter=',',names=True)
x,z=data['y_over_h'],data['y_over_delta']
U=data['U_over_G']+1j*data['V_over_G']
Q=data['Qx_over_G2']+1j*data['Qy_over_G2']
row=next(r for r in json.loads((ROOT/'p1/results_v2/workflow_comparison_v2.json').read_text())['rows'] if r['case']==CASE and r['degree']==1 and r['layers']==6)
edges=np.asarray(row['edges']);baseline=np.asarray(row['stress_based_values'])
indices=np.arange(1,len(x)-1);test=indices[indices%4==3];train=indices[indices%2==0]
rng=np.random.default_rng(SEED)
values_out=[];wind_out=[];stress_out=[];stress_error=[];wind_test=[];wind_train=[]
n_proposed=0;n_bounded=0;max_matching_residual=0.;max_tail=0.
start=time.monotonic()
while len(values_out)<TARGET:
    values=np.exp(np.log(baseline)+rng.normal(0,SIGMA,len(baseline)))
    n_proposed+=1
    if np.any((values<LOW)|(values>HIGH)):continue
    n_bounded+=1
    sol=LayerSolution(edges,values,.1j,U[0]-1,U[-1]-1)
    w,q=sol.at(x);u=w+1
    err=float(np.linalg.norm(q-Q)/np.linalg.norm(Q))
    if err>TOL:continue
    values_out.append(values);wind_out.append(u);stress_out.append(q);stress_error.append(err)
    wind_test.append(float(np.sqrt(np.mean(abs(u[test]-U[test])**2))))
    wind_train.append(float(np.sqrt(np.mean(abs(u[train]-U[train])**2))))
    max_matching_residual=max(max_matching_residual,sol.linear_residual,sol.jump_value,sol.jump_flux)
    max_tail=max(max_tail,sol.tail)
    if len(values_out)%2000==0:print(f'{len(values_out)} accepted / {n_proposed} proposed',flush=True)
values_out=np.array(values_out);wind_out=np.array(wind_out);stress_out=np.array(stress_out)
stress_error=np.array(stress_error);wind_test=np.array(wind_test);wind_train=np.array(wind_train)
np.savez_compressed(HERE/'samples.npz',values=values_out,wind=wind_out,stress=stress_out,x=x,z=z,edges=edges,baseline=baseline,stress_error=stress_error,wind_test_rms=wind_test,wind_train_rms=wind_train)

def independent(v):
    def propagate(initial):
        state=np.asarray(initial,dtype=complex);out=np.empty((len(x),2),complex);out[0]=state
        for lo,hi,kl,kh in zip(edges[:-1],edges[1:],v[:-1],v[1:]):
            def rhs(t,y):return np.array([y[1]/(kl+(kh-kl)*(t-lo)/(hi-lo)),.1j*y[0]])
            sol=solve_ivp(rhs,(lo,hi),state,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
            if not sol.success:raise RuntimeError(sol.message)
            mask=(x>lo)&(x<=hi+1e-14);out[mask]=sol.sol(np.minimum(x[mask],hi)).T
            state=sol.y[:,-1]
        return out
    a=propagate([U[0]-1,0]);b=propagate([0,1]);q0=(U[-1]-1-a[-1,0])/b[-1,0]
    y=a+q0*b
    return y[:,0]+1,y[:,1]

# Select distinct cases representing low/median/high accepted stress errors.
checks=[]
for quant in (0,25,50,75,100):
    idx=int(np.argsort(stress_error)[round((len(stress_error)-1)*quant/100)])
    u,q=independent(values_out[idx])
    checks.append(dict(index=idx,stress_error_quantile=quant,stress_relative_error=float(stress_error[idx]),max_abs_wind_difference=float(np.max(abs(u-wind_out[idx]))),max_abs_stress_difference=float(np.max(abs(q-stress_out[idx])))))
assert max(c['max_abs_wind_difference'] for c in checks)<1e-7
assert max(c['max_abs_stress_difference'] for c in checks)<1e-8
assert np.all((values_out>=LOW)&(values_out<=HIGH)) and np.all(stress_error<=TOL)
base=LayerSolution(edges,baseline,.1j,U[0]-1,U[-1]-1);bw,bq=base.at(x)
def quantiles(a):return [float(v) for v in np.percentile(a,[5,50,95])]
out=dict(case=CASE,seed=SEED,n_proposed=n_proposed,n_bounded=n_bounded,n_accepted=TARGET,log_sigma=SIGMA,coefficient_bounds=[LOW,HIGH],stress_relative_l2_tolerance=TOL,n_stress_heights=len(x),n_wind_test=len(test),training_indices=train.tolist(),test_indices=test.tolist(),stress_relative_error_percent_quantiles=quantiles(100*stress_error),wind_test_rms_percent_quantiles=quantiles(100*wind_test),wind_train_rms_percent_quantiles=quantiles(100*wind_train),baseline_stress_relative_error_percent=float(100*np.linalg.norm(bq-Q)/np.linalg.norm(Q)),baseline_wind_test_rms_percent=float(100*np.sqrt(np.mean(abs(bw[test]+1-U[test])**2))),max_matching_residual=max_matching_residual,max_series_tail=max_tail,elapsed_seconds=time.monotonic()-start,independent_checks=checks,interpretation='DNS stress and endpoint winds are inputs. Independent normal perturbations of the seven baseline log-viscosity nodes are accepted within bounds and the full-height relative stress error tolerance. These are conditional design samples, not uncertainty intervals or a posterior; no independent stress prediction is claimed.')
(HERE/'summary.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2),flush=True)
