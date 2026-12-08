"""Check asymptotic smooth-wall log intercept of the prescribed damping law.

The model here is the local constant-stress wall equation, not the full Ekman
column. Integration uses s=ln(1+y+) to avoid a finite-height log subtraction.
"""
from pathlib import Path
from scipy.integrate import quad
import json,numpy as np
HERE=Path(__file__).resolve().parent
kap=.4; ap=17.406894230421

def log_integrand(s):
    x=np.expm1(s)
    d=-np.expm1(-x/ap)
    return np.exp(s)/(1.+kap*x*d*d)-1./kap

rows={}
for upper in (20.,30.,40.):
    value,est=quad(log_integrand,0,upper,epsabs=1e-12,epsrel=1e-12,limit=200)
    rows[str(upper)]={'B':value,'quadrature_error_estimate':est}
out={'Aplus':ap,'kappa':kap,'target_B':5.2,'model':'constant-stress smooth-wall law with the specified damping; not a full Ekman solution','results':rows}
(HERE/'intercept_check.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
