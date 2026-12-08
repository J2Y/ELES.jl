"""Compare optimized candidates with same-A continuous reference via DOP853."""
import json
from pathlib import Path
import numpy as np
from check_experiment import independent
HERE=Path(__file__).resolve().parent
c=json.loads((HERE/'experiment_candidates.json').read_text())
heights=np.array([.5,1.,1.5,2.]); zh=np.array([.75,1.5]); baseline=c[0]
w0,_,q0=independent(baseline['A'],baseline['a'],heights)
v0,_,_=independent(baseline['A'],baseline['a'],zh)
theta0=np.angle((v0[1]+1)*np.conj(v0[0]+1))
rs={}
for a in c:
 w,q,qi=independent(a['A'],a['a'],heights);v,_,_=independent(a['A'],a['a'],zh)
 theta=np.angle((v[1]+1)*np.conj(v[0]+1))
 rs[a['name']]={'q0_re':qi.real,'q0_im':qi.imag,'q_delta_complex':abs(qi-q0),'q_change_percent':(abs(qi)/abs(q0)-1)*100,'wind_rms':np.sqrt(np.mean(abs(w-w0)**2)),'veer_change_deg':np.rad2deg(theta-theta0)}
print(json.dumps(rs,indent=2))
(HERE/'continuous_experiment_metrics.json').write_text(json.dumps(rs,indent=2)+'\n')
