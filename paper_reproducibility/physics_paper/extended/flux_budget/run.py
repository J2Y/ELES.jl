"""Diagnose momentum-flux residuals for the six existing wind-only DNS fits.

The outputs describe already fitted profiles, not new predictions.  Coordinates,
fluxes and forcing are those used by dns_examples_v2.py: x=y/h, Q/G^2 and
Q_x = i*0.1*(U/G-1).  No data-dependent offset is used to solve the model.
"""
from pathlib import Path
import csv
import json
import os
import sys

os.environ.setdefault('MPLCONFIGDIR', '/tmp/ekman-flux-budget-mpl')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.interpolate import PchipInterpolator

# The manuscript includes this figure at 0.90 of its 6.9-inch text width.
# Keep the PDF canvas at that width so labels and ticks retain their type size.
plt.rcParams.update({'font.family':'Times New Roman', 'font.size':9.8,
    'mathtext.fontset':'custom', 'mathtext.rm':'Times New Roman',
    'mathtext.it':'Times New Roman:italic', 'mathtext.bf':'Times New Roman:bold',
    'mathtext.default':'it', 'axes.labelsize':10, 'xtick.labelsize':9.2,
    'ytick.labelsize':9.2, 'legend.fontsize':9.2, 'pdf.fonttype':42,
    'ps.fonttype':42, 'axes.unicode_minus':False})

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / 'p1/code_v2'))
from dns_examples_v2 import LayerSolution

rows = json.loads((ROOT/'p1/results_v2/reynolds_sweep_v2.json').read_text())['rows']
CASES = ['Ek10re08k_rev1','Ek10re08kw_rev1','Ek10re13k',
         'Ek10re18k','Ek10re30k','Ek10re65k']
LABELS = ['8k','8k wide','13k','18k','30k','65k']
C = .1j

def pchip_integral(x, f):
    # Real and imaginary parts are interpolated independently.
    return (PchipInterpolator(x,f.real).antiderivative()(x)
            - PchipInterpolator(x,f.real).antiderivative()(x[0])
            + 1j*(PchipInterpolator(x,f.imag).antiderivative()(x)
            - PchipInterpolator(x,f.imag).antiderivative()(x[0])))

def independent_solution(edges, k, x, W):
    # Shooting from two fundamental IVPs; interfacewise integration accounts
    # for the derivative jumps of the piecewise-linear viscosity.
    def integrate(y0):
        state=np.array(y0,dtype=complex)
        result=np.empty((len(x),2),dtype=complex)
        result[0]=state
        for lo,hi,kl,kh in zip(edges[:-1],edges[1:],k[:-1],k[1:]):
            def ode(z,y):
                return [y[1]/(kl+(kh-kl)*(z-lo)/(hi-lo)), C*y[0]]
            v=solve_ivp(ode,(lo,hi),state,method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
            if not v.success: raise RuntimeError(v.message)
            mask=(x>lo)&(x<=hi+1e-14)
            result[mask]=v.sol(np.minimum(x[mask],hi)).T
            state=v.y[:,-1]
        return result
    a=integrate([W[0],0]); b=integrate([0,1])
    return a+(W[-1]-a[-1,0])/b[-1,0]*b

def metrics(x, dnsq, error, terms, weights):
    norm=lambda a: float(np.sqrt(np.sum(weights*np.abs(a)**2)))
    inner=lambda a,b: float(np.real(np.sum(weights*np.conj(a)*b)))
    e2=inner(error,error)
    # Projection coefficients sum to one; they may be negative or exceed one.
    projections=[inner(error,t)/e2 for t in terms]
    best=np.sum(weights*error)/np.sum(weights)
    return dict(error_relative=norm(error)/norm(dnsq),
                term_norm_over_error=[norm(t)/norm(error) for t in terms],
                signed_error_projections=projections,
                best_constant_real=float(best.real), best_constant_imag=float(best.imag),
                centered_error_relative=norm(error-best)/norm(dnsq))

out=[]
profiles={}
for case,label in zip(CASES,LABELS):
    d=np.genfromtxt(ROOT/'p1/data_v2'/f'{case}.csv',names=True,delimiter=',')
    x=d['y_over_h']; z=d['y_over_delta']
    W=d['U_over_G']-1+1j*d['V_over_G']; Q=d['Qx_over_G2']+1j*d['Qy_over_G2']
    fit=next(r for r in rows if r['case']==case and r['degree']==1 and r['layers']==6)
    edges=np.asarray(fit['edges']); k=np.asarray(fit['values'])
    sol=LayerSolution(edges,k,C,W[0],W[-1]); wm,qm=sol.at(x)
    independently=independent_solution(edges,k,x,W)
    verification=dict(max_abs_w=float(np.max(np.abs(wm-independently[:,0]))),
                      max_abs_q=float(np.max(np.abs(qm-independently[:,1]))))
    err=qm-Q
    I_m=pchip_integral(x,wm); I_d=pchip_integral(x,W)
    windterm=C*(I_m-I_d)
    dns_res=(Q-Q[0])-C*I_d
    model_res=(qm-qm[0])-C*I_m
    offset=np.full_like(err,err[0])
    terms=[offset,windterm,-dns_res,model_res]
    residual=np.max(np.abs(err-sum(terms)))
    assert residual<1e-14
    # Trapezoidal quadrature weights approximate dz-integrated squared norms;
    # no independence assumption for neighboring sample heights is made.
    weights=np.empty_like(x); weights[0]=(x[1]-x[0])/2; weights[-1]=(x[-1]-x[-2])/2
    weights[1:-1]=(x[2:]-x[:-2])/2
    # Both x=y/h and z=y/delta are linear in height within one case, so their
    # normalized vertical integral norms and projections agree.
    uniform=metrics(x,Q,err,terms,np.ones_like(x))
    vertical=metrics(x,Q,err,terms,weights)
    trap_m=C*cumulative_trapezoid(wm,x,initial=0)
    trap_d=C*cumulative_trapezoid(W,x,initial=0)
    norm=lambda v: float(np.sqrt(np.sum(weights*np.abs(v)**2)))
    checks=dict(identity_max_abs=float(residual),
                model_pchip_quadrature_residual_over_dns_norm=norm(model_res)/norm(Q),
                model_trap_quadrature_residual_over_dns_norm=norm((qm-qm[0])-trap_m)/norm(Q),
                dns_balance_pchip_over_dns_norm=norm(dns_res)/norm(Q),
                dns_balance_trap_over_dns_norm=norm((Q-Q[0])-trap_d)/norm(Q),
                independent_ivp=verification)
    out.append(dict(case=case,label=label,Re=fit['Re'],n_heights=len(x),
                    low_y_over_delta=float(z[0]), low_flux_error_over_dns=float(abs(err[0])/abs(Q[0])),
                    low_flux_error_real=float(err[0].real), low_flux_error_imag=float(err[0].imag),
                    sampled=uniform,vertical=vertical,checks=checks))
    profiles[case]=dict(z=z,err=err,terms=terms,Q=Q,qm=qm)

(HERE/'summary.json').write_text(json.dumps(out,indent=2)+'\n')
with (HERE/'summary.csv').open('w',newline='') as f:
    keys=['case','Re','n_heights','low_y_over_delta','low_flux_error_over_dns',
          'sample_error_relative','vertical_error_relative','sample_centered_error_relative',
          'vertical_centered_error_relative','vertical_offset_projection','vertical_wind_projection',
          'vertical_dns_residual_projection','vertical_model_quadrature_projection',
          'vertical_pchip_dns_balance_relative','vertical_trap_dns_balance_relative']
    wr=csv.DictWriter(f,fieldnames=keys);wr.writeheader()
    for v in out:
        wr.writerow(dict(case=v['case'],Re=v['Re'],n_heights=v['n_heights'],
            low_y_over_delta=v['low_y_over_delta'],low_flux_error_over_dns=v['low_flux_error_over_dns'],
            sample_error_relative=v['sampled']['error_relative'],vertical_error_relative=v['vertical']['error_relative'],
            sample_centered_error_relative=v['sampled']['centered_error_relative'],
            vertical_centered_error_relative=v['vertical']['centered_error_relative'],
            vertical_offset_projection=v['vertical']['signed_error_projections'][0],
            vertical_wind_projection=v['vertical']['signed_error_projections'][1],
            vertical_dns_residual_projection=v['vertical']['signed_error_projections'][2],
            vertical_model_quadrature_projection=v['vertical']['signed_error_projections'][3],
            vertical_pchip_dns_balance_relative=v['checks']['dns_balance_pchip_over_dns_norm'],
            vertical_trap_dns_balance_relative=v['checks']['dns_balance_trap_over_dns_norm']))

v=profiles[CASES[0]]; z=v['z']; err=v['err']; terms=v['terms']
fig,ax=plt.subplots(2,2,figsize=(6.21,5.8),sharey=True)
for col,(component,letter) in enumerate(zip([np.real,np.imag],['x','y'])):
    upper,lower=ax[:,col]
    for a in (upper,lower):
        a.axvline(0,color='0.65',lw=.7)
        a.xaxis.set_major_locator(MaxNLocator(nbins=4))
        a.grid(alpha=.2)
    # The agreement is an algebraic and quadrature check of the budget,
    # not a comparison between the model and DNS fluxes.
    upper.plot(1000*component(err),z,color='black',lw=2.2,label='Model $-$ DNS flux')
    upper.plot(1000*component(sum(terms)),z,color='#cc79a7',ls='--',lw=1.5,
               label='Sum of budget terms')
    upper.set_xlabel(r'$10^3\,\Delta Q_'+letter+r'$')
    for arr,name,color,style in [
        (terms[0],r'Lower-height flux difference $\Delta Q(a)$','#d55e00','--'),
        (terms[1],r'Integrated wind difference','#0072b2','-.'),
        (terms[2],r'Negative DNS balance residual','#009e73',':')]:
        lower.plot(1000*component(arr),z,color=color,ls=style,lw=1.6,label=name)
    lower.set_xlabel(r'$10^3\,$budget terms ($'+letter+r'$ component)')
ax[0,0].set_ylabel(r'$y/\delta_\tau$')
ax[1,0].set_ylabel(r'$y/\delta_\tau$')
h0,l0=ax[0,0].get_legend_handles_labels()
h1,l1=ax[1,0].get_legend_handles_labels()
fig.legend(h0+h1,l0+l1,loc='upper center',bbox_to_anchor=(.5,.995),
           ncol=2,frameon=False,columnspacing=1.4,handlelength=2)
fig.subplots_adjust(left=.10,right=.99,bottom=.09,top=.83,wspace=.26,hspace=.36)
fig.savefig(HERE/'flux_budget_profiles.pdf');fig.savefig(HERE/'flux_budget_profiles.png',dpi=240)

fig,ax=plt.subplots(figsize=(8.5,3.7))
xx=np.arange(len(out)); width=.21
for i,(label,col) in enumerate([('Lower-height offset','#d55e00'),('Integrated wind error','#0072b2'),('DNS balance residual','#009e73'),('Model quadrature residual','#777777')]):
    vals=[100*v['vertical']['signed_error_projections'][i] for v in out]
    ax.bar(xx+(i-1.5)*width,vals,width,label=label,color=col)
ax.axhline(0,color='black',lw=.6);ax.set_xticks(xx,LABELS);ax.set_ylabel('Signed projection onto flux error (%)')
ax.grid(axis='y',alpha=.2);ax.legend(ncol=2,frameon=False,fontsize=8)
fig.tight_layout();fig.savefig(HERE/'flux_budget_projection.pdf',bbox_inches='tight');fig.savefig(HERE/'flux_budget_projection.png',dpi=200,bbox_inches='tight')
print(json.dumps(out,indent=2))
