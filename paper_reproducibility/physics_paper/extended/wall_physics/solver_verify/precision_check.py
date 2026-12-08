"""Independently verify tightened wind constraints by continuous DOP853."""
from pathlib import Path
import json,sys
import numpy as np
from scipy.optimize import minimize_scalar
from check_experiment import independent
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'experiments'))
import model
r=json.loads((HERE.parent/'experiments'/'precision_confirm.json').read_text())
base=json.loads((HERE.parent/'experiments'/'results_1600.json').read_text())['baseline']
a0=np.zeros(6); A0=base['A']
_,_,q0=independent(A0,a0,np.array([0.]))
out={}
for name,case in r['cases'].items():
 out[name]={}; H=np.array(case['heights'])
 w0,_,_=independent(A0,a0,H)
 for mm in ['min','max']:
  v=case[mm]['best']; a=np.array(v['a']); A=v['A']
  w,_,q=independent(A,a,H)
  x=np.linspace(0,4,10001); k=model.profile(x,A,a); i=np.argmax(k)
  res=minimize_scalar(lambda xx:-model.profile(np.array([xx]),A,a)[0],bounds=(x[max(0,i-1)],x[min(len(x)-1,i+1)]),method='bounded')
  out[name][mm]={'A':A,'heights':case['heights'],'continuous_q0':[q.real,q.imag],
                 'q_change_percent':(abs(q)/abs(q0)-1)*100,
                 'wind_rms':np.sqrt(np.mean(abs(w-w0)**2)),
                 'self_consistency_residual':A-model.KAPPA*model.DELTA/model.KR*np.sqrt(model.SCALE*abs(q)),
                 'max_k':-float(res.fun)}
print(json.dumps(out,indent=2))
(HERE/'precision_confirm_independent.json').write_text(json.dumps(out,indent=2)+'\n')
