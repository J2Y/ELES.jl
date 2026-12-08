"""Refit smooth viscosity for each layer count; fixed 12 controls and data split."""
from dns_examples_v2 import *
from scipy.interpolate import make_interp_spline
from scipy.optimize import least_squares
c=load(DATA/'source/Ek10re08k_rev1.dat');prior=json.loads((OUT/'smooth_inversion_v2.json').read_text())
x=c['x'];obs=c['W'];split=prior['split'];train=np.array(split['train']);valid=np.array(split['validation']);test=np.array(split['test'])
n=12;reg=.001;nodes=np.linspace(0,1,n);D=np.diff(np.eye(n),n=2,axis=0)
rows=[];predictions=[];params=[]
for layers in (6,10,16,24,32,48,64,96):
    edges=np.geomspace(x[0],x[-1],layers+1)
    coord=np.log(edges/x[0])/np.log(x[-1]/x[0]);B=make_interp_spline(nodes,np.eye(n),k=3)(coord)
    def residual(theta):
        sol=LayerSolution(edges,np.exp(B@theta),c['gamma'],obs[0],obs[-1])
        r=(sol.at(x[train])[0]-obs[train])/np.sqrt(len(train)*np.mean(abs(obs[train])**2))
        return np.r_[r.real,r.imag,np.sqrt(reg)*(D@theta)]
    starts=[np.log(np.full(n,.003)),np.log(c['nu']+.008*np.sin(np.pi*(nodes*.85+.03))**2)]
    opts=[least_squares(residual,start,bounds=(np.log(c['nu']),np.log(.05)),max_nfev=250,ftol=1e-10,xtol=1e-10,gtol=1e-9) for start in starts]
    opt=min(opts,key=lambda z:np.linalg.norm(z.fun));values=np.exp(B@opt.x)
    sol=LayerSolution(edges,values,c['gamma'],obs[0],obs[-1]);pred,q=sol.at(x)
    row=dict(layers=layers,parameters=n,reg=reg,success=bool(opt.success),optimality=float(opt.optimality),training_rms_percent=float(100*np.sqrt(np.mean(abs(pred[train]-obs[train])**2))),validation_rms_percent=float(100*np.sqrt(np.mean(abs(pred[valid]-obs[valid])**2))),test_rms_percent=float(100*np.sqrt(np.mean(abs(pred[test]-obs[test])**2))),test_veer_rmse_deg=float(np.sqrt(np.mean(np.degrees(np.angle((pred[test]+1)*np.conj(c['U'][test])))**2))),**metrics(c,sol))
    # Hold the smooth control function fixed while checking its layer approximation.
    fineedges=np.geomspace(x[0],x[-1],193)
    fineB=make_interp_spline(nodes,np.eye(n),k=3)(np.log(fineedges/x[0])/np.log(x[-1]/x[0]))
    fine=LayerSolution(fineedges,np.exp(fineB@opt.x),c['gamma'],obs[0],obs[-1])
    row['fixed_profile_192layer_difference_percent']=float(100*np.max(abs(pred-fine.at(x)[0])))
    row['independent_error']=float(np.max(abs(pred-independent(c,edges,values,x))))
    assert row['independent_error']<1e-8
    rows.append(row);params.append(dict(layers=layers,edges=edges.tolist(),values=values.tolist(),theta=opt.x.tolist()));predictions.append(pred)
    print(json.dumps(row),flush=True)
with (OUT/'layer_sweep_v2.csv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
# Pick a practical resolution by validation performance and fixed-profile convergence.
minimum=min(r['validation_rms_percent'] for r in rows)
selected=next(r for r in rows if r['validation_rms_percent']<=minimum+.02 and r['fixed_profile_192layer_difference_percent']<.05)
(OUT/'layer_sweep_v2.json').write_text(json.dumps(dict(rows=rows,parameters=params,selected=selected,selection='smallest layer count within 0.02 percentage point of minimum validation error and <0.05 percent G fixed-profile difference from 192 layers',split=split),indent=2)+'\n')
fig,ax=plt.subplots(1,3,figsize=(11,3.6));L=[r['layers'] for r in rows]
for key,label in [('training_rms_percent','train'),('validation_rms_percent','validation'),('test_rms_percent','test')]:ax[0].plot(L,[r[key] for r in rows],'o-',label=label)
ax[0].set(xlabel='Affine layers',ylabel='Wind RMS error (% G)');ax[0].legend(fontsize=8)
ax[1].plot(L,[r['stress_relative_error_percent'] for r in rows],'o-');ax[1].set(xlabel='Affine layers',ylabel='Withheld stress error (%)')
ax[2].semilogy(L,[r['fixed_profile_192layer_difference_percent'] for r in rows],'o-');ax[2].axhline(.05,color='gray',ls='--');ax[2].set(xlabel='Affine layers',ylabel='Difference from 192 layers (% G)')
for a in ax:a.grid(alpha=.25);a.set_xscale('log',base=2)
fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'layer_sweep_v2.{ext}',dpi=200)
fig,ax=plt.subplots(1,2,figsize=(7,4))
for a,fun,label in [(ax[0],np.real,'U/G'),(ax[1],np.imag,'V/G')]:
    a.plot(fun(c['U']),c['zdelta'],'ko',mfc='none',ms=3,label='DNS')
    for i in (0,1,3,5,7):a.plot(fun(predictions[i]+1),c['zdelta'],label=f'{L[i]} layers')
    a.set(xlabel=label,ylabel=r'$y/\delta_\tau$');a.grid(alpha=.2)
ax[1].legend(fontsize=7);fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'layer_profiles_v2.{ext}',dpi=200)
print('SELECTED',selected['layers'])
