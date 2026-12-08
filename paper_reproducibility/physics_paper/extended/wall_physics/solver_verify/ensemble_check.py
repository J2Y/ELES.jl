"""Independent DOP853 checks of extrema and selected samples in F/W ensembles."""
from pathlib import Path
import json,sys
import numpy as np
from check_experiment import independent
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'experiments'))
import model
z=np.zeros(6);A0=model.consistent_A(z,model.mesh(2))
heights=np.array([.5,1.,1.5,2.]); zh=np.array([.75,1.5])
w0,_,q0=independent(A0,z,heights);v0,_,_=independent(A0,z,zh)
theta0=np.angle((v0[1]+1)*np.conj(v0[0]+1))
out={}
for kind in ['F','W']:
 file=HERE.parent/'ensemble'/f'sample_{kind}.npz'
 if not file.exists():continue
 data=np.load(file); coeff=data['coefficients']; m=data['metrics']; names=list(data['metric_names'])
 def index(k):return names.index(k)
 labels=(['veer_change_deg','fixed_flux_residual'] if kind=='F' else ['wall_flux','wind_rms'])
 chosen=[]
 for name in labels:
  col=m[:,index(name)];chosen.extend([int(np.argmin(col)),int(np.argmax(col))])
 for j in np.random.default_rng(1729).choice(len(coeff),8,replace=False):
  if len(chosen)>=10:break
  if int(j) not in chosen:chosen.append(int(j))
 rows=[]
 for j in chosen:
  A=coeff[j,0];a=coeff[j,1:]
  w,_,q=independent(A,a,heights);v,_,_=independent(A,a,zh)
  theta=np.angle((v[1]+1)*np.conj(v[0]+1))
  rows.append({'index':j,'q0_re':float(q.real),'q0_im':float(q.imag),
       'q_absolute_difference_from_ref':float(abs(q-q0)),
       'q_change_percent':float((abs(q)/abs(q0)-1)*100),
       'wind_rms':float(np.sqrt(np.mean(abs(w-w0)**2))),
       'veer_change_deg':float(np.rad2deg(theta-theta0)),
       'self_consistency_residual':float(A-model.KAPPA*model.DELTA/model.KR*np.sqrt(model.SCALE*abs(q)))})
 out[kind]={'source':str(file),'sample_count':len(coeff),'selected_count':len(rows),
            'baseline_A':float(A0),'baseline_continuous_q0':[float(q0.real),float(q0.imag)],'cases':rows}
print(json.dumps(out,indent=2))
(HERE/'ensemble_independent_check.json').write_text(json.dumps(out,indent=2)+'\n')
