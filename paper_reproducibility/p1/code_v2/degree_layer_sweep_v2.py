"""Compare layer count and polynomial degree under common fitting conditions."""
from polynomial_layers_v2 import *
from scipy.optimize import least_squares
c=load(DATA/'source/Ek10re08k_rev1.dat');v=json.loads((OUT/'validation_v2.json').read_text())
x=c['x'];obs=c['W'];train=np.array(v['split']['train']);valid=np.array(v['split']['validation']);test=np.array(v['split']['test'])
rows=[]
for degree in (0,1,2,3):
    for layers in range(1,7):
        edges=np.geomspace(x[0],x[-1],layers+1);n=layers if degree==0 else layers*degree+1
        coord=(np.arange(layers)+.5)/layers if degree==0 else np.linspace(0,1,n)
        starts=[np.log(np.full(n,.003)),np.log(c['nu']+.008*np.sin(np.pi*(coord*.85+.03))**2)]
        def residual(theta):
            sol=PolynomialLayers(edges,np.exp(theta),degree,c['gamma'],obs[0],obs[-1])
            r=(sol.at(x[train])[0]-obs[train])/np.sqrt(len(train)*np.mean(abs(obs[train])**2))
            # Common conservative penalty on ordered Bernstein controls.
            penalty=np.diff(theta,n=2)*max(n-1,1)**1.5
            return np.r_[r.real,r.imag,np.sqrt(1e-7)*penalty]
        fits=[least_squares(residual,z,bounds=(np.log(c['nu']),np.log(.05)),max_nfev=180,ftol=1e-9,xtol=1e-9,gtol=1e-8) for z in starts]
        fit=min(fits,key=lambda z:np.linalg.norm(z.fun));values=np.exp(fit.x)
        sol=PolynomialLayers(edges,values,degree,c['gamma'],obs[0],obs[-1]);pred=sol.at(x)[0]
        fine=PolynomialLayers(edges,values,degree,c['gamma'],obs[0],obs[-1],order=64)
        delta=float(np.max(abs(pred-fine.at(x)[0])))
        err=float(np.max(abs(pred-sol.independent(x))))
        assert delta<1e-9 and err<1e-7 and sol.tail<1e-10,(degree,layers,delta,err,sol.tail)
        row=dict(degree=degree,layers=layers,parameters=n,reg=1e-7,success=bool(fit.success),validation_rms_percent=float(100*np.sqrt(np.mean(abs(pred[valid]-obs[valid])**2))),test_rms_percent=float(100*np.sqrt(np.mean(abs(pred[test]-obs[test])**2))),values=values.tolist(),edges=edges.tolist(),order40_64_difference=delta,independent_error=err,**metrics(c,sol))
        rows.append(row);print(degree,layers,row['validation_rms_percent'],row['test_rms_percent'],err,flush=True)
        (OUT/'degree_layer_candidates_v2.json').write_text(json.dumps(rows,indent=2)+'\n')
# All model selection uses validation; test and stress are reported only.
lowest=min(r['validation_rms_percent'] for r in rows)
selected=min((r for r in rows if r['validation_rms_percent']<=lowest+.02),key=lambda r:(r['parameters'],r['degree'],r['layers']))
(OUT/'degree_layer_sweep_v2.json').write_text(json.dumps(dict(rows=rows,selected=selected,split=v['split'],selection='fewest parameters within 0.02 percentage point of minimum validation RMS; degree then layer count break ties'),indent=2)+'\n')
fields=['degree','layers','parameters','validation_rms_percent','test_rms_percent','stress_relative_error_percent','success','order40_64_difference','independent_error']
with (OUT/'degree_layer_sweep_v2.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
fig,ax=plt.subplots(1,2,figsize=(9,3.8))
for degree in range(4):
    rr=[r for r in rows if r['degree']==degree]
    ax[0].plot([r['layers'] for r in rr],[r['validation_rms_percent'] for r in rr],'o-',label=f'degree {degree}')
    ax[1].plot([r['parameters'] for r in rr],[r['validation_rms_percent'] for r in rr],'o-',label=f'degree {degree}')
ax[0].set(xlabel='Physical layers',ylabel='Validation wind RMS (% G)',xticks=range(1,7));ax[1].set(xlabel='Independent parameters',ylabel='Validation wind RMS (% G)')
for a in ax:a.grid(alpha=.2);a.legend(fontsize=8)
fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'degree_layer_sweep_v2.{ext}',dpi=200)
print('SELECTED',selected['degree'],selected['layers'],selected['parameters'],selected['test_rms_percent'],flush=True)
