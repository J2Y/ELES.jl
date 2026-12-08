"""Paired routes over all degrees and layer counts; read saved results only."""
from dns_examples_v2 import *
v=json.loads((OUT/'workflow_comparison_v2.json').read_text());rows=[r for r in v['rows'] if r['case']=='Ek10re08k_rev1']
fig,ax=plt.subplots(1,2,figsize=(10,4))
for d in range(4):
    rr=sorted([r for r in rows if r['degree']==d],key=lambda r:r['layers'])
    for route,style in [('stress_based','--'),('wind_based','-')]:
        xx=[r['parameters'] for r in rr]
        wind=route+'_test_wind_percent';stress='stress_based_stress_relative_error_percent' if route=='stress_based' else 'wind_based_stress_percent'
        label=f'd={d}, '+('stress-informed' if route=='stress_based' else 'wind-inferred')
        ax[0].plot(xx,[r[wind] for r in rr],style+'o',color=f'C{d}',label=label,ms=3)
        ax[1].plot(xx,[r[stress] for r in rr],style+'o',color=f'C{d}',label=label,ms=3)
ax[0].set(ylabel='Wind RMS at test heights (% G)');ax[1].set(ylabel='Stress vector relative error (%)')
for a in ax:a.set(xlabel='Independent viscosity coefficients');a.grid(alpha=.2)
h,l=ax[0].get_legend_handles_labels();fig.legend(h,l,loc='lower center',ncol=4,fontsize=7)
fig.tight_layout(rect=(0,.13,1,1))
for ext in ('pdf','png'):fig.savefig(FIG/f'workflow_errors_v2.{ext}',dpi=220)
# Reynolds comparison with representation fixed to cubic six-layer in both routes.
rr=sorted([r for r in v['rows'] if r['degree']==3 and r['layers']==6 and 'kw' not in r['case']],key=lambda r:r['Re'])
fig,ax=plt.subplots(1,2,figsize=(9,3.8));re=[r['Re'] for r in rr]
for route,style,label in [('stress_based','--o','stress-informed'),('wind_based','-o','wind-inferred')]:
    ax[0].plot(re,[r[route+'_test_wind_percent'] for r in rr],style,label=label)
    key='stress_based_stress_relative_error_percent' if route=='stress_based' else 'wind_based_stress_percent'
    ax[1].plot(re,[r[key] for r in rr],style,label=label)
ax[0].set(ylabel='Wind RMS at test-height indices (% G)');ax[1].set(ylabel='Stress vector relative error (%)')
for a in ax:a.set_xscale('log');a.set(xlabel=r'$Re_g$');a.set_xticks(re);a.set_xticklabels(['8k','13k','18k','30k','65k'],rotation=30);a.grid(alpha=.2);a.legend(fontsize=8)
fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'reynolds_workflows_v2.{ext}',dpi=220)
