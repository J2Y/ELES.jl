"""Smooth log-viscosity inversion; fixed held-out heights, no stress fitting."""
from dns_examples_v2 import *
from scipy.interpolate import make_interp_spline
from scipy.optimize import least_squares
v=json.loads((OUT/'validation_v2.json').read_text());c=load(DATA/'source/Ek10re08k_rev1.dat')
x=c['x'];obs=c['W'];train=np.array(v['split']['train']);valid=np.array(v['split']['validation']);test=np.array(v['split']['test'])
# Resolve the near-wall variation with geometric physical layers.
edges=np.geomspace(x[0],x[-1],49);coordinate=lambda xx:np.log(xx/x[0])/np.log(x[-1]/x[0])
rows=[];solutions=[]
for n in (6,9,12):
    nodes=np.linspace(0,1,n);B=make_interp_spline(nodes,np.eye(n),k=3)(coordinate(edges))
    D=np.diff(np.eye(n),n=2,axis=0)
    for reg in (1e-5,1e-4,1e-3):
        def residual(theta):
            vals=np.exp(B@theta)
            sol=LayerSolution(edges,vals,c['gamma'],obs[0],obs[-1])
            r=(sol.at(x[train])[0]-obs[train])/np.sqrt(len(train)*np.mean(abs(obs[train])**2))
            return np.r_[r.real,r.imag,np.sqrt(reg)*(D@theta)]
        starts=[np.log(np.full(n,.003)),np.log(c['nu']+.008*np.sin(np.pi*(nodes*.85+.03))**2)]
        fits=[least_squares(residual,start,bounds=(np.log(c['nu']),np.log(.05)),max_nfev=200,ftol=1e-10,xtol=1e-10,gtol=1e-9) for start in starts]
        opt=min(fits,key=lambda z:np.linalg.norm(z.fun));vals=np.exp(B@opt.x)
        sol=LayerSolution(edges,vals,c['gamma'],obs[0],obs[-1]);pred=sol.at(x)[0]
        row=dict(parameters=n,reg=reg,validation_rms_percent=float(100*np.sqrt(np.mean(abs(pred[valid]-obs[valid])**2))),test_rms_percent=float(100*np.sqrt(np.mean(abs(pred[test]-obs[test])**2))),values=vals.tolist(),theta=opt.x.tolist(),success=bool(opt.success),**metrics(c,sol))
        rows.append(row);solutions.append(sol);print(n,reg,row['validation_rms_percent'],row['test_rms_percent'],flush=True)
# Within 0.05 percentage point of best validation, choose smallest curvature penalty norm.
bestval=min(r['validation_rms_percent'] for r in rows)
eligible=[i for i,r in enumerate(rows) if r['validation_rms_percent']<=bestval+.05]
index=min(eligible,key=lambda i:np.linalg.norm(np.diff(rows[i]['theta'],n=2))/(rows[i]['parameters']-1)**-1.5)
best=rows[index];fit=solutions[index]
err=float(np.max(abs(fit.at(x)[0]-independent(c,edges,np.array(best['values']),x))))
assert err<1e-8
out=dict(selection='minimum normalized log-viscosity curvature within 0.05 percentage point of minimum validation RMS',selected=best,candidates=rows,edges=edges.tolist(),independent_error=err,split=v['split'])
(OUT/'smooth_inversion_v2.json').write_text(json.dumps(out,indent=2)+'\n')
refdata=np.loadtxt(OUT/(c['name']+'_diagnostic_layers.csv'),delimiter=',',skiprows=1)
reference=LayerSolution(refdata[:,0],refdata[:,1],c['gamma'],obs[0],obs[-1])
# Keep existing figures intact; save a dedicated before/after comparison.
old=LayerSolution(np.linspace(x[0],x[-1],11),np.array(v['inversion_selected']['values']),c['gamma'],obs[0],obs[-1])
fig,axs=plt.subplots(1,4,figsize=(12,4))
for ax,fun,label in [(axs[0],np.real,'U/G'),(axs[1],np.imag,'V/G'),(axs[2],lambda a:np.degrees(np.angle(a)),'Wind angle (deg)')]:
    ax.plot(fun(c['U']),c['zdelta'],'ko',mfc='none',ms=3,label='DNS')
    ax.plot(fun(old.at(x)[0]+1),c['zdelta'],'--',label='previous fit')
    dense=np.geomspace(x[0],x[-1],350)
    ax.plot(fun(fit.at(dense)[0]+1),dense/c['delta_over_h'],label='smooth fit')
    ax.set(xlabel=label,ylabel=r'$y/\delta_\tau$');ax.grid(alpha=.2)
axs[0].legend(fontsize=7)
axs[3].plot(np.array(v['inversion_selected']['values']),old.original_edges/c['delta_over_h'],'--',label='previous fit')
axs[3].plot(best['values'],edges/c['delta_over_h'],label='smooth fit');axs[3].set(xscale='log',xlabel=r'$K_{tot}/(Gh)$');axs[3].grid(alpha=.2);axs[3].legend(fontsize=7)
fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'smooth_fit_v2.{ext}',dpi=200)
print('SELECTED',best['parameters'],best['reg'],best['test_rms_percent'],err,flush=True)
