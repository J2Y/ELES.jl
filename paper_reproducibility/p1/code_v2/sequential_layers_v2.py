"""Vary physical layer count AND independent log-viscosity node count."""
from dns_examples_v2 import *
from scipy.optimize import least_squares
c=load(DATA/'source/Ek10re08k_rev1.dat');v=json.loads((OUT/'validation_v2.json').read_text())
x=c['x'];obs=c['W'];train=np.array(v['split']['train']);valid=np.array(v['split']['validation']);test=np.array(v['split']['test'])
rows=[];bestrows=[]
for layers in (1,2,3,4,5,6):
    edges=np.geomspace(x[0],x[-1],layers+1);n=layers+1;t=np.linspace(0,1,n)
    # Normalize the discrete curvature to approximate an integral in log-height.
    # A single affine layer has no interior curvature penalty.
    D=np.diff(np.eye(n),n=2,axis=0)*(n-1)**1.5
    candidates=[]
    for reg in (1e-7,1e-5,1e-3):
        def residual(theta):
            sol=LayerSolution(edges,np.exp(theta),c['gamma'],obs[0],obs[-1])
            r=(sol.at(x[train])[0]-obs[train])/np.sqrt(len(train)*np.mean(abs(obs[train])**2))
            return np.r_[r.real,r.imag,np.sqrt(reg)*(D@theta)]
        starts=[np.log(np.full(n,.003)),np.log(c['nu']+.008*np.sin(np.pi*(t*.85+.03))**2)]
        opts=[least_squares(residual,z,bounds=(np.log(c['nu']),np.log(.05)),max_nfev=250,ftol=1e-10,xtol=1e-10,gtol=1e-9) for z in starts]
        opt=min(opts,key=lambda z:np.linalg.norm(z.fun));theta=opt.x
        sol=LayerSolution(edges,np.exp(theta),c['gamma'],obs[0],obs[-1]);pred=sol.at(x)[0]
        row=dict(layers=layers,parameters=n,reg=reg,success=bool(opt.success),curvature=float(np.linalg.norm(D@theta)),validation_rms_percent=float(100*np.sqrt(np.mean(abs(pred[valid]-obs[valid])**2))),test_rms_percent=float(100*np.sqrt(np.mean(abs(pred[test]-obs[test])**2))),values=np.exp(theta).tolist(),edges=edges.tolist(),**metrics(c,sol))
        rows.append(row);candidates.append(row)
        print(layers,reg,row['validation_rms_percent'],flush=True)
    low=min(r['validation_rms_percent'] for r in candidates)
    best=min((r for r in candidates if r['validation_rms_percent']<=low+.02),key=lambda r:r['curvature'])
    bestrows.append(best)
low=min(r['validation_rms_percent'] for r in bestrows)
selected=min((r for r in bestrows if r['validation_rms_percent']<=low+.02),key=lambda r:r['layers'])
sol=LayerSolution(np.array(selected['edges']),np.array(selected['values']),c['gamma'],obs[0],obs[-1])
err=float(np.max(abs(sol.at(x)[0]-independent(c,np.array(selected['edges']),np.array(selected['values']),x))))
assert err<1e-8
out=dict(candidates=rows,per_layer=bestrows,selected=selected,independent_error=err,split=v['split'],selection='per layer: minimum curvature within 0.02 percentage point of lowest validation RMS; across counts: smallest layer count within 0.02 percentage point of best retained validation RMS')
(OUT/'sequential_layers_v2.json').write_text(json.dumps(out,indent=2)+'\n')
fields=['layers','parameters','reg','validation_rms_percent','test_rms_percent','stress_relative_error_percent','curvature']
with (OUT/'sequential_layers_v2.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(bestrows)
fig,ax=plt.subplots(1,3,figsize=(11,3.7))
for key,label in [('validation_rms_percent','validation'),('test_rms_percent','test')]:ax[0].plot([r['layers'] for r in bestrows],[r[key] for r in bestrows],'o-',label=label)
ax[0].set_xticks(range(1,7))
ax[0].set(xlabel='Layers (independent viscosity nodes = layers + 1)',ylabel='Wind RMS error (% G)');ax[0].legend(fontsize=8)
ax[1].plot(c['U'].imag,c['zdelta'],'ko',mfc='none',ms=3,label='DNS')
for r in bestrows:
    solr=LayerSolution(np.array(r['edges']),np.array(r['values']),c['gamma'],obs[0],obs[-1])
    dense=np.geomspace(x[0],x[-1],250)
    if True:
        ax[1].plot((solr.at(dense)[0]+1).imag,dense/c['delta_over_h'],label=str(r['layers'])+' layers')
        ax[2].plot(r['values'],np.array(r['edges'])/c['delta_over_h'],label=str(r['layers'])+' layers')
ax[1].set(xlabel='V/G',ylabel=r'$y/\delta_\tau$');ax[1].legend(fontsize=7)
ax[2].set(xlabel=r'$K_{tot}/(Gh)$',xscale='log');ax[2].legend(fontsize=7)
for a in ax:a.grid(alpha=.2)
fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'sequential_layers_v2.{ext}',dpi=200)
print('SELECTED',selected['layers'],selected['test_rms_percent'],selected['stress_relative_error_percent'],err,flush=True)
