"""Project the ELES AD veer gradient onto the F experiment constraint tangent.

Uses the 400-layer ELES 3x7 Jacobian generated at exactly the 400-layer
self-consistent reference. Includes the two flux components, integral and
self-consistency constraints. The integral gradient is analytical under the
same composite Gauss quadrature as experiments/model.py. A central finite-
difference directional check independently verifies the projected direction.
"""
from pathlib import Path
import sys,json
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'experiments'))
import model
J=np.loadtxt(HERE/'ad_wall_jac_400.csv',delimiter=',')
ex=model.Experiment(level=1)
A=ex.A0; xx=ex.xint; ww=ex.wint
k=model.profile(xx,A,np.zeros(6)); g=k-model.EPS
T=xx*A*model.KR/(model.APLUS*model.NU*model.KAPPA)
D=-np.expm1(-T)
dAd=xx*np.exp(-1.4*xx)*(D**2+2*D*np.exp(-T)*T)
dalpha=g[:,None]*np.sin(np.outer(xx,model.FREQ))
dI=np.r_[np.dot(ww,dAd),ww@dalpha]
q=ex.q0
C=model.KAPPA*model.DELTA/model.KR*np.sqrt(model.SCALE)
dQabs=(q.real*J[1]+q.imag*J[2])/abs(q)
dself=-C/(2*np.sqrt(abs(q)))*dQabs
dself[0]+=1.
constraints=np.array([J[1],J[2],dI,dself])
u,s,vh=np.linalg.svd(constraints,full_matrices=True)
tol=np.finfo(float).eps*max(constraints.shape)*s[0]
rank=int((s>tol).sum())
null=vh[rank:].T
projected=null@(null.T@J[0])
norm=float(np.linalg.norm(projected))
if norm<1e-14: raise RuntimeError('projected gradient is numerically zero')
direction=projected/norm

def quantities(v):
    d=ex.evaluate(v)
    return np.r_[d['veer'],d['q'][0].real,d['q'][0].imag,d['integral'],d['self']]
v0=ex.initial(); h=1e-5
fd=(quantities(v0+h*direction)-quantities(v0-h*direction))/(2*h)
ans={'description':'ELES AD gradient at 400-layer discrete self-consistent reference. Integral gradient is analytic under composite Gauss quadrature. Direction is normalized in parameter coordinates (A, a1..a6); these magnitudes are coordinate-dependent and local.',
'A_reference':float(A),'q_reference':[float(q.real),float(q.imag)],
'constraint_names':['Re q','Im q','viscosity integral','self consistency'],
'constraint_singular_values':s.tolist(),'constraint_rank':rank,'null_dimension':int(null.shape[1]),
'AD_veer_gradient':J[0].tolist(),'integral_gradient':dI.tolist(), 'self_consistency_gradient':dself.tolist(),
'projected_veer_gradient_norm_rad':norm,'projected_veer_gradient_norm_deg':float(np.degrees(norm)),
'unit_feasible_direction':direction.tolist(),'constraint_directional_products':(constraints@direction).tolist(),
'veer_AD_directional_derivative_rad':float(J[0]@direction),
'central_difference_step':h,'central_difference_veer_derivative_rad':float(fd[0]),
'central_difference_constraint_directional_derivatives':fd[1:].tolist()}
(HERE/'ad_wall_projection_400.json').write_text(json.dumps(ans,indent=2)+'\n')
print(json.dumps(ans,indent=2))
