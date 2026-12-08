"""Public TUS Ekman DNS: engineering reconstruction and held-out inversion.

Run: OPENBLAS_NUM_THREADS=1 python3 p1/code_v2/dns_examples_v2.py
The layer ODE and midpoint recurrence are the p1 formulation. Local numerical
subdivisions retain the same affine viscosity and add no fit parameters.
"""
from pathlib import Path
import csv, hashlib, json, os, re
os.environ.setdefault('MPLCONFIGDIR','/tmp/ekman-v2-mpl')
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
from scipy.linalg import solve
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data_v2'; OUT=ROOT/'results_v2'; FIG=ROOT/'figures_v2'
for d in (DATA,OUT,FIG):d.mkdir(exist_ok=True)

def table(s,heading):
    lines=s[s.index(heading):].splitlines()[1:]; rows=[]
    for line in lines:
        tok=line.split()
        if not tok:
            if rows:break
            continue
        if not tok[0].isdigit():
            if rows:break
            continue
        rows.append(list(map(float,tok)))
    return np.array(rows)

def load(path):
    s=path.read_text(errors='replace')
    scalar=lambda pattern:float(re.search(pattern,s).group(1))
    Re=scalar(r'\n\s*Re = ([0-9.eE+-]+)')
    Ro=scalar(r'\n\s*Ro = ([0-9.eE+-]+)')
    ratio=scalar(r'\(delta_tau\)/h = ([0-9.eE+-]+)')
    r=scalar(r'u_tau/G = ([0-9.eE+-]+)')
    mean=table(s,'j   y/delta_tau      u_mean/G')
    stress=table(s,'j   y/delta_tau    total_x/(G^2)')
    x=mean[:,1]*ratio; zdelta=mean[:,1]
    # The original vertical coordinate is y, horizontal crossflow is w.
    # Set V=-w to use p1's right-handed gamma=+i/Ro convention.
    U=mean[:,2]-1j*mean[:,3]; W=U-1
    xf=stress[:,1]*ratio
    Q=-stress[:,2]+1j*stress[:,3]  # total viscosity * d(U+iV)/d(y/h)
    shear=CubicSpline(x,U).derivative()(xf)
    kproj=np.real(Q*np.conj(shear))/abs(shear)**2
    kmag=abs(Q)/abs(shear)
    cosine=np.real(Q*np.conj(shear))/np.maximum(abs(Q)*abs(shear),1e-20)
    sel=(zdelta>=.02)&(zdelta<=1.)
    xi=x[sel]; Ui=U[sel]
    qmean=PchipInterpolator(xf,Q.real)(xi)+1j*PchipInterpolator(xf,Q.imag)(xi)
    kd=PchipInterpolator(xf,kproj)(xi)
    # Independently inspect the mean-momentum sign and stress budget.
    dp=CubicSpline(xf,Q).derivative()(xi)
    budget=np.linalg.norm(dp-1j/Ro*(Ui-1))/np.linalg.norm(1j/Ro*(Ui-1))
    case=dict(name=path.stem,Re=int(Re),Ro=Ro,delta_over_h=ratio,
              utau_over_G=r,npoints=len(x),fitted_points=len(xi),
              source_url='https://www.rs.tus.ac.jp/t2lab/db/ekm/text/'+path.name,
              sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
              source_allows_use_with_citation='may be used without notification' in s,
              x=xi,U=Ui,W=Ui-1,Q=qmean,Kdiag=kd,nu=1/Re,gamma=1j/Ro,
              zdelta=zdelta[sel],
              alignment_median=float(np.median(np.interp(xi,xf,cosine))),
              stress_budget_relative_error=float(budget),
              Kdiag_clipped_nodes=int(np.sum(kd<1/Re)))
    np.savetxt(DATA/(path.stem+'.csv'),np.c_[xi,zdelta[sel],Ui.real,Ui.imag,qmean.real,qmean.imag,kd],
               delimiter=',',comments='',header='y_over_h,y_over_delta,U_over_G,V_over_G,Qx_over_G2,Qy_over_G2,Ktotal_over_Gh')
    return case

class LayerSolution:
    def __init__(self,edges,values,gamma,bottom,top,order=40,kind='linear'):
        self.original_edges=np.asarray(edges);self.values=np.asarray(values);self.kind=kind
        ee=[edges[0]];vv=[]
        for k in range(len(edges)-1):
            a=values[k];b=values[k+1] if kind=='linear' else a
            # Adjacent local endpoints differ by <=2, hence radius >=3.
            n=max(1,int(np.ceil(abs(np.log(b/a))/np.log(2.))))
            if a==b:xx=np.array([edges[k],edges[k+1]]);kk=np.array([a,b])
            else:
                kk=np.geomspace(a,b,n+1)
                xx=edges[k]+(kk-a)/(b-a)*(edges[k+1]-edges[k])
            ee.extend(xx[1:]);vv.extend(np.c_[kk[:-1],kk[1:]])
        self.edges=np.array(ee);v=np.asarray(vv);self.mid=(self.edges[:-1]+self.edges[1:])/2
        self.half=np.diff(self.edges)/2;self.k0=v.mean(1);self.k1=(v[:,1]-v[:,0])/2
        N=len(self.k0); c=np.zeros((N,order+1,2),complex);c[:,0,0]=1;c[:,1,1]=1
        for n in range(order-1):
            c[:,n+2]=(gamma*self.half[:,None]**2*c[:,n]-self.k1[:,None]*(n+1)**2*c[:,n+1])/(self.k0[:,None]*(n+1)*(n+2))
        self.c=c;self.order=order
        self.tail=float(np.max(abs(c[:,-2:,:])/np.maximum(np.max(abs(c),axis=1)[:,None,:],1e-300)))
        left=self._basis(np.arange(N),-np.ones(N));right=self._basis(np.arange(N),np.ones(N))
        M=np.zeros((2*N,2*N),complex);rhs=np.zeros(2*N,complex)
        M[0,:2]=left[0,:2];rhs[0]=bottom
        for k in range(N-1):
            M[2*k+1,2*k:2*k+2]=right[k,:2];M[2*k+1,2*k+2:2*k+4]=-left[k+1,:2]
            M[2*k+2,2*k:2*k+2]=v[k,1]*right[k,2:]
            M[2*k+2,2*k+2:2*k+4]=-v[k+1,0]*left[k+1,2:]
        M[-1,-2:]=right[-1,:2];rhs[-1]=top
        self.coef=solve(M,rhs,check_finite=False).reshape(N,2)
        self.linear_residual=float(np.max(abs(M@self.coef.ravel()-rhs)))
        self.jump_value=float(np.max(abs(np.sum(right[:-1,:2]*self.coef[:-1],axis=1)-np.sum(left[1:,:2]*self.coef[1:],axis=1)))) if N>1 else 0.
        self.jump_flux=float(np.max(abs(v[:-1,1]*np.sum(right[:-1,2:]*self.coef[:-1],axis=1)-v[1:,0]*np.sum(left[1:,2:]*self.coef[1:],axis=1)))) if N>1 else 0.

    def _basis(self,k,t):
        powers=t[:,None]**np.arange(self.order+1)
        vals=np.einsum('noi,no->ni',self.c[k],powers)
        deriv=np.einsum('noi,no->ni',self.c[k,1:],np.arange(1,self.order+1)*t[:,None]**np.arange(self.order))/self.half[k,None]
        return np.c_[vals,deriv]

    def at(self,x):
        x=np.asarray(x);k=np.clip(np.searchsorted(self.edges,x,side='right')-1,0,len(self.k0)-1)
        t=(x-self.mid[k])/self.half[k];basis=self._basis(k,t)
        W=np.sum(basis[:,:2]*self.coef[k],axis=1)
        Q=(self.k0[k]+self.k1[k]*t)*np.sum(basis[:,2:]*self.coef[k],axis=1)
        return W,Q

def metrics(c,sol):
    W,Q=sol.at(c['x']);U=W+1;ref=c['U']
    angle=np.degrees(np.angle(U*np.conj(ref)))
    return dict(velocity_rms_percent=100*np.linalg.norm(U-ref)/np.sqrt(len(U)),
                veer_rmse_deg=float(np.sqrt(np.mean(angle**2))),
                speed_max_error_percent=100*float(np.max(abs(abs(U)-abs(ref)))),
                stress_relative_error_percent=100*np.linalg.norm(Q-c['Q'])/np.linalg.norm(c['Q']),
                tail=sol.tail,interface_value_jump=sol.jump_value,interface_flux_jump=sol.jump_flux)

def independent(c,edges,values,x):
    # Flux-form DOP853 integration, independent of basis recurrence/matching.
    state=np.eye(2,dtype=complex); dense=[]
    for k in range(len(edges)-1):
        def fun(t,y):
            K=np.interp(t,edges[k:k+2],values[k:k+2])
            return (np.array([[0,1/K],[c['gamma'],0]])@y.reshape(2,2)).ravel()
        r=solve_ivp(fun,edges[k:k+2],state.ravel(),method='DOP853',rtol=2e-12,atol=2e-13,dense_output=True)
        assert r.success;dense.append(r.sol);state=r.y[:,-1].reshape(2,2)
    q0=(c['W'][-1]-state[0,0]*c['W'][0])/state[0,1]
    initial=np.array([c['W'][0],q0]);out=[]
    for t in x:
        k=min(np.searchsorted(edges,t,side='right')-1,len(edges)-2)
        out.append((dense[k](t).reshape(2,2)@initial)[0])
    return np.array(out)

def export_solution(c,sol,stem):
    endpoints=np.r_[sol.k0-sol.k1,(sol.k0+sol.k1)[-1]]
    np.savetxt(OUT/(stem+'_evaluation_layers.csv'),np.c_[sol.edges,endpoints],delimiter=',',
               comments='',header='y_over_h,Ktotal_over_Gh')
    W,Q=sol.at(c['x'])
    np.savetxt(OUT/(stem+'_prediction.csv'),np.c_[c['x'],W.real,W.imag,Q.real,Q.imag],
               delimiter=',',comments='',header='y_over_h,W_real,W_imag,Q_real,Q_imag')

def inversion(c):
    x=c['x'];obs=c['W'];edges=np.linspace(x[0],x[-1],11)
    ids=np.arange(len(x));inner=ids[1:-1]
    train=inner[inner%2==0];validation=inner[inner%4==1];test=inner[inner%4==3]
    assert not set(train)&set(test) and not set(validation)&set(test)
    norm=np.mean(abs(obs[train])**2);bounds=[(np.log(c['nu']),np.log(.05))]*11
    s=(edges-edges[0])/(edges[-1]-edges[0])
    starts=[np.full(11,np.log(.005)),np.full(11,np.log(.015)),np.log(c['nu']+.012*np.exp(-((s-.35)/.3)**2))]
    rows=[]
    for reg in (0.,1e-4,1e-3):
        def objective(th):
            try:sol=LayerSolution(edges,np.exp(th),c['gamma'],obs[0],obs[-1]);pred=sol.at(x[train])[0]
            except (ValueError,np.linalg.LinAlgError):return 1e6
            return np.mean(abs(pred-obs[train])**2)/norm+reg*np.sum(np.diff(th)**2)
        candidates=[]
        for start in starts:
            fit=minimize(objective,start,method='L-BFGS-B',bounds=bounds,
                         options=dict(maxiter=600,ftol=1e-13,gtol=1e-7,maxls=30))
            candidates.append(fit)
        fit=min(candidates,key=lambda r:r.fun);values=np.exp(fit.x)
        sol=LayerSolution(edges,values,c['gamma'],obs[0],obs[-1]);pred=sol.at(x)[0]
        row=dict(reg=reg,objective=float(fit.fun),success=bool(fit.success),message=str(fit.message),
                 iterations=int(fit.nit),parameters=11,
                 validation_rms_percent=100*float(np.sqrt(np.mean(abs(pred[validation]-obs[validation])**2))),
                 test_rms_percent=100*float(np.sqrt(np.mean(abs(pred[test]-obs[test])**2))),
                 test_veer_rmse_deg=float(np.sqrt(np.mean(np.degrees(np.angle((pred[test]+1)*np.conj(c['U'][test])))**2))),
                 values=values.tolist(),**metrics(c,sol))
        rows.append(row);print('inverse',reg,row['success'],row['validation_rms_percent'],flush=True)
    best=min(rows,key=lambda r:r['validation_rms_percent'])
    sol=LayerSolution(edges,np.array(best['values']),c['gamma'],obs[0],obs[-1])
    return best,rows,sol,edges,dict(train=train.tolist(),validation=validation.tolist(),test=test.tolist(),endpoints=[0,len(x)-1])

def projected_gradient(c,edges,values,split,reg):
    ids=np.asarray(split['train']);obs=c['W'];norm=np.mean(abs(obs[ids])**2)
    th=np.log(values);step=1e-5
    def objective(t):
        sol=LayerSolution(edges,np.exp(t),c['gamma'],obs[0],obs[-1])
        return np.mean(abs(sol.at(c['x'][ids])[0]-obs[ids])**2)/norm+reg*np.sum(np.diff(t)**2)
    eye=np.eye(len(th))
    grad=np.array([(objective(th+e*step)-objective(th-e*step))/(2*step) for e in eye])
    return float(np.max(abs(th-np.clip(th-grad,np.log(c['nu']),np.log(.05)))))

def render_plots(c,best,fit,reference):
    pred,q=fit.at(c['x']);refpred,refq=reference.at(c['x'])
    edges=fit.original_edges
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(1,3,figsize=(10,3.6))
    for a,part,label in [(ax[0],'real',r'$U/G$'),(ax[1],'imag',r'$V/G$')]:
        a.plot(getattr(c['U'],part),c['zdelta'],'ko',mfc='none',ms=3,label='DNS')
        a.plot(getattr(refpred+1,part),c['zdelta'],'--',label='stress-informed')
        a.plot(getattr(pred+1,part),c['zdelta'],'-',label='velocity-only fit')
        a.set(xlabel=label,ylabel=r'$y/\delta_\tau$');a.legend(frameon=False,fontsize=8)
    ax[2].plot(np.degrees(np.angle(c['U'])),c['zdelta'],'ko',mfc='none',ms=3,label='DNS')
    ax[2].plot(np.degrees(np.angle(refpred+1)),c['zdelta'],'--',label='stress-informed')
    ax[2].plot(np.degrees(np.angle(pred+1)),c['zdelta'],'-',label='velocity-only fit')
    ax[2].set(xlabel='turning angle (deg)',ylabel=r'$y/\delta_\tau$');ax[2].legend(frameon=False,fontsize=8)
    fig.tight_layout()
    for ext in ('pdf','png'):fig.savefig(FIG/f'dns_profiles_v2.{ext}',dpi=300,bbox_inches='tight')
    fig,ax=plt.subplots(1,2,figsize=(7,3.6))
    ax[0].plot(c['Kdiag'],c['zdelta'],'k-',label='stress projection')
    ax[0].plot(np.interp(c['x'],edges,best['values']),c['zdelta'],'-',label='velocity-only inference')
    ax[0].set(xlabel=r'$K_{\rm tot}/(Gh)$',ylabel=r'$y/\delta_\tau$',xscale='log');ax[0].legend(frameon=False,fontsize=8)
    ax[1].plot(abs(c['Q']),c['zdelta'],'ko',mfc='none',ms=3,label='withheld DNS stress')
    ax[1].plot(abs(q),c['zdelta'],'-',label='velocity-only inference')
    ax[1].set(xlabel=r'$|Q|/G^2$',ylabel=r'$y/\delta_\tau$');ax[1].legend(frameon=False,fontsize=8)
    fig.tight_layout()
    for ext in ('pdf','png'):fig.savefig(FIG/f'dns_transport_v2.{ext}',dpi=300,bbox_inches='tight')

def main():
    cases=[load(p) for p in sorted((DATA/'source').glob('Ek*.dat'))]
    rows=[];solutions={}
    for c in cases:
        edges=np.geomspace(c['x'][0],c['x'][-1],25)
        kval=np.maximum(c['nu'],PchipInterpolator(c['x'],c['Kdiag'])(edges))
        sol=LayerSolution(edges,kval,c['gamma'],c['W'][0],c['W'][-1])
        fine=LayerSolution(edges,kval,c['gamma'],c['W'][0],c['W'][-1],order=64)
        err=float(np.max(abs(sol.at(c['x'])[0]-fine.at(c['x'])[0])))
        odeerr=float(np.max(abs(sol.at(c['x'])[0]-independent(c,edges,kval,c['x']))))
        assert err<1e-9 and odeerr<1e-8 and sol.tail<1e-12
        row={k:v for k,v in c.items() if not isinstance(v,(np.ndarray,complex))}
        row.update(metrics(c,sol),order40_64_difference=err,independent_DOP853_error=odeerr,diagnostic_layers=24)
        rows.append(row);solutions[c['name']]=(sol,edges,kval)
        export_solution(c,sol,c['name'])
        print(c['name'],row['velocity_rms_percent'],row['veer_rmse_deg'],flush=True)
        np.savetxt(OUT/(c['name']+'_diagnostic_layers.csv'),np.c_[edges,kval],delimiter=',',comments='',header='y_over_h,Ktotal_over_Gh')
    with (OUT/'dns_forward_metrics.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    c=next(c for c in cases if c['name']=='Ek10re08k_rev1')
    best,inverse_rows,fit,edges,split=inversion(c)
    export_solution(c,fit,'inverse')
    pg=projected_gradient(c,edges,np.array(best['values']),split,best['reg'])
    assert pg<1e-6
    reference,refedges,refvalues=solutions[c['name']]
    independent_err=float(np.max(abs(fit.at(c['x'])[0]-independent(c,edges,np.array(best['values']),c['x']))))
    fine=LayerSolution(edges,np.array(best['values']),c['gamma'],c['W'][0],c['W'][-1],order=64)
    assert independent_err<1e-8 and np.max(abs(fit.at(c['x'])[0]-fine.at(c['x'])[0]))<1e-9
    np.savetxt(OUT/'inverse_parameters.csv',np.c_[edges,best['values']],delimiter=',',comments='',header='y_over_h,Ktotal_over_Gh')
    pred,q=fit.at(c['x']);refpred,refq=reference.at(c['x'])
    membership=np.full(len(c['x']),'endpoint',dtype=object)
    for name in ('train','validation','test'):membership[split[name]]=name
    with (OUT/'inverse_predictions.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['y_over_h','split','U_DNS','V_DNS','U_fit','V_fit','Qx_fit','Qy_fit'])
        w.writerows(zip(c['x'],membership,c['U'].real,c['U'].imag,(pred+1).real,(pred+1).imag,q.real,q.imag))
    report=dict(source_files=rows,representative_case=c['name'],
                inversion_selected=best,inversion_candidates=inverse_rows,
                split=split,selected_independent_error=independent_err,
                selected_projected_gradient_inf=pg,
                case_ordering='six files, five Reynolds numbers; two Re=8000 domain sizes',
                closure_test_scope='DNS-informed total-scalar-viscosity reconstruction; not blind validation',
                inverse_scope='Only training velocity enters fit; validation velocity selects lambda; test velocity and all stress profiles withheld',
                coordinate_convention='vertical y; p1 V=-DNS w; x=y/h; gamma=i/Ro; K includes molecular nu=1/Re',
                domain='0.02 <= y/delta_tau <= 1.0; DNS endpoint velocities prescribed',
                bounds='nu/(Gh)=1/Re <= viscosity node values <= 0.05',
                denominator='velocity RMS divided by prescribed geostrophic speed G, not velocity-defect norm')
    (OUT/'validation_v2.json').write_text(json.dumps(report,indent=2)+'\n')
    render_plots(c,best,fit,reference)
    print(json.dumps(best,indent=2))

if __name__=='__main__':main()
