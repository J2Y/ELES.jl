"""Plot equally compact polynomial models; reuse saved fits without refitting."""
from polynomial_layers_v2 import *
c=load(DATA/'source/Ek10re08k_rev1.dat');v=json.loads((OUT/'degree_layer_sweep_v2.json').read_text())
fig,axs=plt.subplots(1,5,figsize=(14,4));dense=np.geomspace(c['x'][0],c['x'][-1],350)
for ax,fun,label in [(axs[0],np.real,'U/G'),(axs[1],np.imag,'V/G'),(axs[2],lambda a:np.degrees(np.angle(a)),'Wind angle (deg)')]:
    ax.plot(fun(c['U']),c['zdelta'],'ko',mfc='none',ms=3,label='DNS');ax.set(xlabel=label,ylabel=r'$y/\delta_\tau$')
axs[4].plot(abs(c['Q']),c['zdelta'],'ko',mfc='none',ms=3,label='DNS');axs[4].set(xlabel=r'$|Q|$',ylabel=r'$y/\delta_\tau$')
for d,L,style in [(1,6,'-'),(2,3,'--'),(3,2,':')]:
    r=next(r for r in v['rows'] if r['degree']==d and r['layers']==L)
    sol=PolynomialLayers(np.array(r['edges']),np.array(r['values']),d,c['gamma'],c['W'][0],c['W'][-1]);w,q=sol.at(dense);label=f'd={d}, L={L}'
    for ax,fun in zip(axs[:3],[np.real,np.imag,lambda a:np.degrees(np.angle(a))]):ax.plot(fun(w+1),dense/c['delta_over_h'],style,label=label)
    axs[3].plot(sol.viscosity(dense),dense/c['delta_over_h'],style,label=label)
    axs[4].plot(abs(q),dense/c['delta_over_h'],style,label=label)
axs[3].set(xlabel=r'$k=K_{tot}/(Gh)$',ylabel=r'$y/\delta_\tau$',xscale='log')
axs[3].legend(fontsize=7)
for tag,ax in zip('abcde',axs):
    ax.grid(alpha=.2);ax.set_title(f'({tag})',fontsize=10)
axs[0].legend(fontsize=7);fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'compact_models_v2.{ext}',dpi=220)
