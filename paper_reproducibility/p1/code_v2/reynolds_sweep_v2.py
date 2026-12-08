"""Run the identical 24-model comparison for every public DNS case.

Worker processes execute numerical calculations, with isolated output files.
The original Re=8000 results are reused. Splits follow the same index rule
on each native mean grid; a common-height diagnostic supplements native RMS.
"""
from pathlib import Path
import json,os,shutil,subprocess,sys
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results_v2';SRC=ROOT/'data_v2/source'

def worker(name):
    stem='Re_sweep_'+name
    target=OUT/(stem+'.json')
    if target.exists() and json.loads(target.read_text()).get('case')==name:return name
    script=(ROOT/'code_v2/degree_layer_sweep_v2.py').read_text()
    script=script.replace('Ek10re08k_rev1.dat',name+'.dat')
    script=script.replace("train=np.array(v['split']['train']);valid=np.array(v['split']['validation']);test=np.array(v['split']['test'])", "ids=np.arange(len(x))[1:-1];train=ids[ids%2==0];valid=ids[ids%4==1];test=ids[ids%4==3];v['split']={k:z.tolist() for k,z in [('train',train),('validation',valid),('test',test)]}")
    script=script.replace('degree_layer_candidates_v2',stem+'_candidates').replace('degree_layer_sweep_v2',stem)
    runner=OUT/(stem+'_runner.py');runner.write_text("import sys\nsys.path.insert(0,"+repr(str(ROOT/'code_v2'))+")\n"+script)
    run=subprocess.run([sys.executable,str(runner)],capture_output=True,text=True,env={**os.environ,'OPENBLAS_NUM_THREADS':'1'})
    (OUT/(stem+'.log')).write_text(run.stdout+run.stderr)
    run.check_returncode()
    payload=json.loads(target.read_text());payload['case']=name
    target.write_text(json.dumps(payload,indent=2)+'\n')
    return name

if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor,as_completed
    names=[p.stem for p in sorted(SRC.glob('Ek*.dat'))]
    baseline=OUT/'Re_sweep_Ek10re08k_rev1.json'
    base=json.loads((OUT/'degree_layer_sweep_v2.json').read_text());base['case']='Ek10re08k_rev1'
    baseline.write_text(json.dumps(base,indent=2)+'\n')
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures=[pool.submit(worker,n) for n in names]
        for f in as_completed(futures):print('COMPLETE',f.result(),flush=True)
    # Import numerical dependencies only after workers finish.
    sys.path.insert(0,str(ROOT/'code_v2'))
    from polynomial_layers_v2 import *
    from scipy.interpolate import CubicSpline
    allrows=[];summary=[]
    for name in names:
        c=load(SRC/(name+'.dat'));v=json.loads((OUT/('Re_sweep_'+name+'.json')).read_text())
        for r in v['rows']:
            assert np.allclose([r['edges'][0],r['edges'][-1]], [c['x'][0],c['x'][-1]],rtol=0,atol=1e-14),name
            sol=PolynomialLayers(np.array(r['edges']),np.array(r['values']),r['degree'],c['gamma'],c['W'][0],c['W'][-1])
            zz=np.geomspace(.03,.95,100);xx=zz*c['delta_over_h']
            assert min(xx)>=min(c['x']) and max(xx)<=max(c['x'])
            w,q=sol.at(xx);ref=CubicSpline(c['x'],c['W'])(xx)
            r.update(case=name,Re=c['Re'],common_height_wind_rms_percent=float(100*np.sqrt(np.mean(abs(w-ref)**2))),common_height_deficit_relative_percent=float(100*np.linalg.norm(w-ref)/np.linalg.norm(ref)))
            allrows.append(r)
        selected=next(r for r in v['rows'] if r['degree']==v['selected']['degree'] and r['layers']==v['selected']['layers'])
        flexible=next(r for r in v['rows'] if r['degree']==3 and r['layers']==6)
        fixed=next(r for r in v['rows'] if r['degree']==1 and r['layers']==6)
        best=min(v['rows'],key=lambda r:r['validation_rms_percent'])
        summary.append(dict(case=name,Re=c['Re'],retained_heights=len(c['x']),utau_over_G=c['utau_over_G'],selected_degree=selected['degree'],selected_layers=selected['layers'],selected_parameters=selected['parameters'],selected_test=selected['test_rms_percent'],selected_stress=selected['stress_relative_error_percent'],flexible_test=flexible['test_rms_percent'],flexible_stress=flexible['stress_relative_error_percent'],flexible_common_rms=flexible['common_height_wind_rms_percent'],flexible_common_deficit_relative=flexible['common_height_deficit_relative_percent'],linear6_test=fixed['test_rms_percent'],best_validation_test=best['test_rms_percent'],best_validation_stress=best['stress_relative_error_percent']))
    out=dict(summary=summary,rows=allrows,method='identical 24-model family, bounds, coefficient penalty, starts and index split rule; different native DNS height grids; common-height RMS supplements native test metrics')
    (OUT/'reynolds_sweep_v2.json').write_text(json.dumps(out,indent=2)+'\n')
    with (OUT/'reynolds_sweep_v2.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=list(summary[0]));wr.writeheader();wr.writerows(summary)
    fig,ax=plt.subplots(1,3,figsize=(11,3.7))
    main=[r for r in summary if 'kw' not in r['case']];wide=next(r for r in summary if 'kw' in r['case'])
    re=[r['Re'] for r in main]
    for key,label in [('selected_test','compact selection'),('flexible_test','cubic, 6 layers')]:
        ax[0].plot(re,[r[key] for r in main],'o-',label=label)
    ax[0].plot([wide['Re']],[wide['flexible_test']],'ks',mfc='none',label='wide box: cubic 6')
    ax[0].set(ylabel='Test wind RMS (% G)');ax[0].legend(fontsize=7)
    ax[1].plot(re,[r['selected_stress'] for r in main],'o-',label='compact selection');ax[1].plot(re,[r['flexible_stress'] for r in main],'o-',label='cubic, 6 layers');ax[1].set(ylabel='Withheld stress error (%)');ax[1].legend(fontsize=7)
    ax[2].plot(re,[r['selected_parameters'] for r in main],'o-');ax[2].set(ylabel='Selected independent parameters')
    for a in ax:
        a.set(xlabel=r'$Re_g$',xscale='log');a.set_xticks(re);a.set_xticklabels(['8k','13k','18k','30k','65k'],rotation=30);a.grid(alpha=.25)
    ax[2].set_yticks([6,7]);ax[2].set_ylim(5.8,7.2)
    fig.tight_layout()
    for ext in ('pdf','png'):fig.savefig(FIG/f'reynolds_sweep_v2.{ext}',dpi=220)
    print(json.dumps(summary,indent=2),flush=True)
