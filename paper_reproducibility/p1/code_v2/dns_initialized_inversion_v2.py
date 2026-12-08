"""Test DNS-derived polynomial K as the start of the unchanged wind objective."""
from polynomial_layers_v2 import *
from scipy.optimize import least_squares
paired=json.loads((OUT/'workflow_comparison_v2.json').read_text())['rows']
prior=json.loads((OUT/'reynolds_sweep_v2.json').read_text())['rows']
lookup={(r['case'],r['degree'],r['layers']):r for r in prior}
cachepath=OUT/'dns_initialized_inversion_v2.json'
cache=json.loads(cachepath.read_text())['rows'] if cachepath.exists() else []
cached={(r['case'],r['degree'],r['layers']):r for r in cache if 'common_budget_generic_training_objective' in r}
rows=[];models={}
for a in paired:
    d=a['degree'];L=a['layers'];name=a['case']
    if (d,L) not in [(1,6),(2,3),(3,2),(3,6)]:continue
    c=load(DATA/'source'/(name+'.dat'));x=c['x'];obs=c['W'];ids=np.arange(len(x))[1:-1];train=ids[ids%2==0];valid=ids[ids%4==1];test=ids[ids%4==3]
    b=lookup[name,d,L];edges=np.array(a['edges']);theta0=np.log(a['stress_based_values']);n=len(theta0)
    if (name,d,L) in cached:
        row=cached[name,d,L];rows.append(row)
        models[name,d,L]=PolynomialLayers(edges,np.array(row['values']),d,c['gamma'],obs[0],obs[-1])
        print('CACHED',name,d,L,flush=True)
        continue
    def residual(theta):
        sol=PolynomialLayers(edges,np.exp(theta),d,c['gamma'],obs[0],obs[-1]);r=(sol.at(x[train])[0]-obs[train])/np.sqrt(len(train)*np.mean(abs(obs[train])**2))
        return np.r_[r.real,r.imag,np.sqrt(1e-7)*np.diff(theta,n=2)*max(n-1,1)**1.5]
    fit=least_squares(residual,theta0,bounds=(np.log(c['nu']),np.log(.05)),max_nfev=500,ftol=1e-11,xtol=1e-11,gtol=1e-10)
    sol=PolynomialLayers(edges,np.exp(fit.x),d,c['gamma'],obs[0],obs[-1]);pred,q=sol.at(x)
    old=PolynomialLayers(edges,np.array(b['values']),d,c['gamma'],obs[0],obs[-1]);oldpred,oldq=old.at(x)
    kd=np.maximum(c['nu'],c['Kdiag'])
    row=dict(case=name,Re=c['Re'],degree=d,layers=L,success=bool(fit.success),iterations=int(fit.nfev),initial_values=np.exp(theta0).tolist(),values=np.exp(fit.x).tolist(),edges=edges.tolist(),initial_wind_percent=a['stress_based_test_wind_percent'],initial_stress_percent=a['stress_based_stress_relative_error_percent'],generic_start_wind_percent=b['test_rms_percent'],generic_start_stress_percent=b['stress_relative_error_percent'],dns_start_wind_percent=float(100*np.sqrt(np.mean(abs(pred[test]-obs[test])**2))),dns_start_validation_percent=float(100*np.sqrt(np.mean(abs(pred[valid]-obs[valid])**2))),dns_start_stress_percent=metrics(c,sol)['stress_relative_error_percent'],generic_training_objective=float(np.sum(residual(np.log(b['values']))**2)),dns_start_training_objective=float(np.sum(residual(fit.x)**2)),max_wind_difference_from_generic_percent=float(100*np.max(abs(pred-oldpred))),max_stress_difference_from_generic=float(np.max(abs(q-oldq))),K_distance_from_diagnostic_percent=float(100*np.linalg.norm(sol.viscosity(x)-kd)/np.linalg.norm(kd)))
    polish=least_squares(residual,np.log(b['values']),bounds=(np.log(c['nu']),np.log(.05)),max_nfev=500,ftol=1e-11,xtol=1e-11,gtol=1e-10)
    assert polish.success
    common=PolynomialLayers(edges,np.exp(polish.x),d,c['gamma'],obs[0],obs[-1]);cp,cq=common.at(x)
    row.update(common_budget_generic_wind_percent=float(100*np.sqrt(np.mean(abs(cp[test]-obs[test])**2))),common_budget_generic_stress_percent=metrics(c,common)['stress_relative_error_percent'],common_budget_generic_training_objective=float(np.sum(residual(polish.x)**2)),max_wind_difference_common_budget_percent=float(100*np.max(abs(pred-cp))))
    row['independent_error']=float(np.max(abs(pred-sol.independent(x))))
    assert fit.success and row['independent_error']<1e-8
    rows.append(row);models[name,d,L]=sol
    print(name,d,L,row['dns_start_wind_percent'],row['dns_start_stress_percent'],row['max_wind_difference_from_generic_percent'],flush=True)
    (OUT/'dns_initialized_inversion_v2.json').write_text(json.dumps(dict(rows=rows,method='Unchanged wind-only objective, bounds and regularization; initial coefficients are the DNS stress/shear-derived bounded polynomial approximation. DNS-start and polished generic-start solutions use the same 500-evaluation budget and stricter tolerances than the earlier generic fits.'),indent=2)+'\n')
(OUT/'dns_initialized_inversion_v2.json').write_text(json.dumps(dict(rows=rows,method='Unchanged wind-only objective with DNS stress/shear-derived polynomial initialization; generic solutions polished under identical tolerances and budget.'),indent=2)+'\n')
fields=[k for k in rows[0] if k not in ['values','initial_values','edges']]
with (OUT/'dns_initialized_inversion_v2.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
name='Ek10re08k_rev1';d,L=1,6;c=load(DATA/'source'/(name+'.dat'));a=next(r for r in paired if (r['case'],r['degree'],r['layers'])==(name,d,L));b=lookup[name,d,L]
init=PolynomialLayers(np.array(a['edges']),np.array(a['stress_based_values']),d,c['gamma'],c['W'][0],c['W'][-1]);generic=PolynomialLayers(np.array(b['edges']),np.array(b['values']),d,c['gamma'],c['W'][0],c['W'][-1]);warm=models[name,d,L]
fig,axs=plt.subplots(1,4,figsize=(11,4));dense=np.geomspace(c['x'][0],c['x'][-1],350)
axs[0].plot(c['U'].real,c['zdelta'],'ko',mfc='none',ms=3);axs[1].plot(c['U'].imag,c['zdelta'],'ko',mfc='none',ms=3);axs[2].plot(c['Kdiag'],c['zdelta'],'k-',label='DNS stress/shear projection');axs[3].plot(abs(c['Q']),c['zdelta'],'ko',mfc='none',ms=3)
for sol,style,label in [(init,'--','DNS-derived initialization'),(generic,'-','generic-start optimum'),(warm,':','DNS-start optimum')]:
    w,q=sol.at(dense)
    for ax,vals in zip(axs,[(w+1).real,(w+1).imag,sol.viscosity(dense),abs(q)]):ax.plot(vals,dense/c['delta_over_h'],style,label=label)
for ax,label in zip(axs,['U/G','V/G',r'$k=K_{tot}/(Gh)$',r'$|Q|$']):ax.set(xlabel=label,ylabel=r'$y/\delta_\tau$');ax.grid(alpha=.2)
axs[2].set_xscale('log');axs[2].legend(fontsize=7);fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'dns_initialized_inversion_v2.{ext}',dpi=220)
