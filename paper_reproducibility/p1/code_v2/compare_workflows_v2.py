"""Stress/shear-projected K versus wind-inferred K in identical polynomial spaces."""
from polynomial_layers_v2 import *
from scipy.optimize import lsq_linear
v=json.loads((OUT/'reynolds_sweep_v2.json').read_text());rows=[];fits={}
for name in sorted({r['case'] for r in v['rows']}):
    c=load(DATA/'source'/(name+'.dat'));x=c['x'];ids=np.arange(len(x))[1:-1];test=ids[ids%4==3]
    kd=np.maximum(c['nu'],c['Kdiag'])
    for prior in [r for r in v['rows'] if r['case']==name]:
        d=prior['degree'];L=prior['layers'];edges=np.array(prior['edges']);n=prior['parameters']
        j=np.clip(np.searchsorted(edges,x,side='right')-1,0,L-1);t=(x-edges[j])/(edges[j+1]-edges[j])
        B=np.zeros((len(x),n))
        for a in range(d+1):
            col=j if d==0 else j*d+a
            B[np.arange(len(x)),col]+=comb(d,a)*t**a*(1-t)**(d-a)
        # Directly approximate the diagnostic K in the same positive Bernstein family.
        scale=np.sqrt(np.mean(kd**2));opt=lsq_linear(B/scale,kd/scale,bounds=(c['nu'],.05),tol=1e-12,max_iter=500)
        assert opt.success
        sol=PolynomialLayers(edges,opt.x,d,c['gamma'],c['W'][0],c['W'][-1]);pred,q=sol.at(x)
        inv=PolynomialLayers(edges,np.array(prior['values']),d,c['gamma'],c['W'][0],c['W'][-1])
        row=dict(case=name,Re=c['Re'],degree=d,layers=L,parameters=n,stress_based_values=opt.x.tolist(),edges=edges.tolist(),stress_based_test_wind_percent=float(100*np.sqrt(np.mean(abs(pred[test]-c['W'][test])**2))),stress_based_K_relative_percent=float(100*np.linalg.norm(B@opt.x-kd)/np.linalg.norm(kd)),wind_based_K_relative_percent=float(100*np.linalg.norm(inv.viscosity(x)-kd)/np.linalg.norm(kd)),wind_based_test_wind_percent=prior['test_rms_percent'],wind_based_stress_percent=prior['stress_relative_error_percent'],**{'stress_based_'+key:value for key,value in metrics(c,sol).items()})
        err=float(np.max(abs(pred-sol.independent(x))));assert err<1e-7
        row['stress_based_independent_error']=err;rows.append(row);fits[name,d,L]=(sol,inv)
    print('COMPLETE',name,flush=True)
(OUT/'workflow_comparison_v2.json').write_text(json.dumps(dict(rows=rows,method='A: bounded least-squares approximation of DNS stress/shear-projected K at all retained mean heights; B: existing wind-only training fits. Identical polynomial families, endpoints and bounds. A uses full DNS velocity-gradient and stress information and is not an independent prediction.'),indent=2)+'\n')
fields=['case','Re','degree','layers','parameters','stress_based_test_wind_percent','wind_based_test_wind_percent','stress_based_stress_relative_error_percent','wind_based_stress_percent','stress_based_K_relative_percent','wind_based_K_relative_percent']
with (OUT/'workflow_comparison_v2.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
# Same seven-parameter comparison, with each route shown on the same axes.
name='Ek10re08k_rev1';c=load(DATA/'source'/(name+'.dat'));dense=np.geomspace(c['x'][0],c['x'][-1],350)
fig,axs=plt.subplots(1,5,figsize=(14,4))
for ax,fun,label in [(axs[0],np.real,'U/G'),(axs[1],np.imag,'V/G'),(axs[2],lambda a:np.degrees(np.angle(a)),'Wind angle (deg)')]:
    ax.plot(fun(c['U']),c['zdelta'],'ko',mfc='none',ms=3,label='DNS');ax.set(xlabel=label)
axs[3].plot(c['Kdiag'],c['zdelta'],'k-',lw=1,label='DNS stress/shear projection');axs[3].set(xlabel=r'$k=K_{tot}/(Gh)$',xscale='log')
axs[4].plot(abs(c['Q']),c['zdelta'],'ko',mfc='none',ms=3,label='DNS');axs[4].set(xlabel=r'$|Q|$')
for color,(d,L) in zip(['C0','C1','C2'],[(1,6),(2,3),(3,2)]):
    a,b=fits[name,d,L]
    for sol,style,route in [(a,'--','stress-informed'),(b,'-','wind-inferred')]:
        wind,q=sol.at(dense);lab=f'd={d}, L={L}: {route}'
        for ax,fun in zip(axs[:3],[np.real,np.imag,lambda a:np.degrees(np.angle(a))]):ax.plot(fun(wind+1),dense/c['delta_over_h'],style,color=color,label=lab)
        axs[3].plot(sol.viscosity(dense),dense/c['delta_over_h'],style,color=color,label=lab)
        axs[4].plot(abs(q),dense/c['delta_over_h'],style,color=color,label=lab)
for tag,ax in zip('abcde',axs):ax.grid(alpha=.2);ax.set(ylabel=r'$y/\delta_\tau$');ax.set_title(f'({tag})')
handles,labels=axs[3].get_legend_handles_labels();dns_h,dns_l=axs[0].get_legend_handles_labels();handles=[dns_h[0]]+handles;labels=['DNS wind/stress']+labels;fig.legend(handles,labels,loc='lower center',ncol=4,fontsize=7,bbox_to_anchor=(.5,-.01))
fig.tight_layout(rect=(0,.19,1,1))
for ext in ('pdf','png'):fig.savefig(FIG/f'workflow_comparison_v2.{ext}',dpi=220,bbox_inches='tight')
print(json.dumps([r for r in rows if r['case']==name and (r['degree'],r['layers']) in [(1,6),(2,3),(3,2)]],indent=2),flush=True)
