"""Stress, shear and wind-turning diagnostics; no inverse refitting."""
from dns_examples_v2 import ROOT, DATA, OUT, FIG, table
import json
import numpy as np
from scipy.interpolate import CubicSpline
import matplotlib.pyplot as plt
rows=[]
fig,axs=plt.subplots(1,3,figsize=(11,4),sharey=True)
for path in sorted((DATA/'source').glob('*.dat')):
    s=path.read_text(); import re
    scalar=lambda p:float(re.search(p,s).group(1))
    re_g=scalar(r'\n\s*Re = ([0-9.eE+-]+)')
    ratio=scalar(r'\(delta_tau\)/h = ([0-9.eE+-]+)')
    ut=scalar(r'u_tau/G = ([0-9.eE+-]+)')
    m=table(s,'j   y/delta_tau      u_mean/G');t=table(s,'j   y/delta_tau    total_x/(G^2)')
    z=t[:,1]; x=z*ratio
    wind=CubicSpline(m[:,1]*ratio,m[:,2]-1j*m[:,3])
    a=wind(x);g=wind(x,1);q=-t[:,2]+1j*t[:,3]
    sel=(z>=.02)&(z<=1)&(abs(g)>1e-12)&(abs(q)>1e-12)
    z,x,a,g,q=[b[sel] for b in (z,x,a,g,q)]
    kp=np.real(q*np.conj(g))/abs(g)**2
    residual=q-kp*g
    err=100*np.linalg.norm(residual)/np.linalg.norm(q)
    # K-independent split of DNS shear into speed and direction changes.
    speedgrad=np.real(g*np.conj(a))/abs(a)
    turninggrad=np.imag(g*np.conj(a))/abs(a)
    turnshare=abs(turninggrad)/abs(g)
    identity=np.max(abs(abs(g)**2-speedgrad**2-turninggrad**2))
    rows.append(dict(case=path.stem,Re=int(re_g),utau_over_G=ut,
      orthogonal_stress_residual_percent=float(err),shear_split_identity_max_error=float(identity)))
    label=f'{int(re_g):,}'+(' wide' if 'kw' in path.stem else '')
    axs[0].plot(abs(q)/ut**2,z,label=label)
    axs[1].plot(abs(residual)/abs(q),z)
    axs[2].plot(turnshare,z)
axs[0].set(xlabel=r'$|Q|/(u_\tau/G)^2$',ylabel=r'$y/\delta_\tau$')
axs[1].set(xlabel=r'$|Q-k_{\rm proj} A_x|/|Q|$')
axs[2].set(xlabel=r'$|S\alpha_x|/|A_x|$')
for ax in axs:ax.grid(alpha=.25);ax.set_ylim(.02,1)
axs[0].legend(fontsize=7)
fig.tight_layout();fig.savefig(FIG/'physics_diagnostics_v2.pdf');fig.savefig(FIG/'physics_diagnostics_v2.png',dpi=180)
assert max(r['shear_split_identity_max_error'] for r in rows)<1e-9
(OUT/'physics_diagnostics_v2.json').write_text(json.dumps(rows,indent=2)+'\n')
print(json.dumps(rows,indent=2))
