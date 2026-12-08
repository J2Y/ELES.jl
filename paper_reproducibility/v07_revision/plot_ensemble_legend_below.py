"""Redraw the reviewed figures without altering the original ensemble artifacts.

Reads the stored W/F samples and optimized candidates; only styles and annotation
change. The six reviewed PDF/PNG files are written beside this script.
"""
import os
import tempfile
os.environ.setdefault('MPLCONFIGDIR', os.path.join(tempfile.gettempdir(), 'ekman-wall-ensemble-mpl'))
os.environ['OPENBLAS_NUM_THREADS']='1'
import json
from pathlib import Path
import shutil
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

HERE=Path(__file__).resolve().parent
WALL=HERE.parent/'physics_paper'/'extended'/'wall_physics'
SOURCE=WALL/'ensemble'
OUT=Path(tempfile.mkdtemp(prefix='ekman-wall-review-'))
sys.path.insert(0,str(WALL/'experiments'))
from model import profile

plt.rcParams.update({
    'font.family':'Times New Roman', 'mathtext.fontset':'custom',
    'mathtext.rm':'Times New Roman', 'mathtext.it':'Times New Roman:italic',
    'mathtext.bf':'Times New Roman:bold', 'mathtext.fallback':'stix',
    'font.size':9.4, 'axes.labelsize':9.4, 'xtick.labelsize':8.8,
    'ytick.labelsize':8.8, 'legend.fontsize':8.6, 'axes.linewidth':.7,
    'pdf.fonttype':42,'ps.fonttype':42, 'axes.unicode_minus':True,
})

W=np.load(SOURCE/'profiles_W.npz'); F=np.load(SOURCE/'profiles_F.npz')
fs=np.load(SOURCE/'sample_F.npz')
results=json.loads((WALL/'experiments'/'results_1600.json').read_text())
H=[.5,1.,1.5,2.]
shade='#4b9bb3'; blue='#176981'; red='#b64141'; amber='#9a681c'

def style(ax,i):
    ax.text(.02,1.015,f'({chr(97+i)})',transform=ax.transAxes,ha='left',va='bottom',fontsize=9.2,weight='bold')
    ax.grid(alpha=.16,lw=.5);ax.tick_params(width=.7,length=3)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.set_ylim(0,4)

def profile_band(ax,x,Q,ref,show_range=False):
    if show_range: ax.fill_betweenx(x,Q[0],Q[4],color=shade,alpha=.14,label='Sample range')
    ax.fill_betweenx(x,Q[1],Q[3],color=shade,alpha=.32,label='5–95% of cases')
    ax.plot(Q[2],x,color=blue,lw=1.0,label='Sample median')
    ax.plot(ref,x,'k--',lw=.85,label='Reference')

# Figure 1: retain article's seven-panel layout and physical scales.
x=W['x']; u0=W['u0']; q0=W['q0']
fig=plt.figure(figsize=(6.62,5.5))
gs=fig.add_gridspec(2,12,left=.105,right=.98,bottom=.19,top=.96,hspace=.50,wspace=.75)
axs=[fig.add_subplot(gs[0,3*i:3*i+3]) for i in range(4)]
axs += [fig.add_subplot(gs[1,4*i:4*i+4]) for i in range(3)]
Q=[W['k'],W['u'],W['v'],W['q'],W['du_pct'],W['dv_pct'],W['dq_pct']]
refs=[W['k0'],u0.real,u0.imag,abs(q0),np.zeros_like(x),np.zeros_like(x),np.zeros_like(x)]
labels=[r'$k=K/K_r$',r'$U/G$',r'$V/G$',r'$|q|$',r'$100(U-U_0)/G$',r'$100(V-V_0)/G$',r'$100(|q|-|q_0|)/|q_0(0)|$']
for i,(ax,q,ref,label) in enumerate(zip(axs,Q,refs,labels)):
    profile_band(ax,x,q,ref);style(ax,i);ax.set_xlabel(label)
    if i in (1,2,4,5):
        for h in H:ax.axhline(h,color='gray',lw=.45,ls=':',alpha=.55)
    if i not in (0,4):ax.tick_params(labelleft=False)
axs[0].set_ylabel(r'$x=z/\delta$');axs[4].set_ylabel(r'$x=z/\delta$')
handles,labs=axs[0].get_legend_handles_labels()
from matplotlib.lines import Line2D
handles.append(Line2D([0], [0], color='gray', lw=.7, ls=':'))
labs.append('Wind observation heights')
fig.legend(handles,labs,loc='lower center',bbox_to_anchor=(.5,.005),ncol=2,frameon=False,handlelength=1.6,columnspacing=1.3)
fig.savefig(OUT/'fig1_wind.pdf');fig.savefig(OUT/'fig1_wind.png',dpi=200);plt.close(fig)

# Figure 2: sample distribution is algorithmic, not an atmospheric probability.
x=F['x']; coeffs=fs['coefficients']; metrics=fs['metrics']
fig,axs=plt.subplots(1,2,figsize=(6.62,3.6),gridspec_kw={'width_ratios':[1.05,1.]})
fig.subplots_adjust(left=.09,right=.98,bottom=.25,top=.94,wspace=.32)
profile_band(axs[0],x,F['k'],F['k0'])
for key,color,linestyle,label in [('F_min',amber,'--','Local min.'),('F_max',red,'-','Local max.')]:
    b=results['searches'][key]['best'];axs[0].plot(profile(x,b['A'],b['a']),x,color=color,ls=linestyle,lw=1.2,label=label)
style(axs[0],0);axs[0].set_xlabel(r'$k=K/K_r$');axs[0].set_ylabel(r'$x=z/\delta$')
inset=inset_axes(axs[0],width='48%',height='37%',loc='upper right',borderpad=.5)
mask=(x>0)&(x<=.02)
inset.fill_betweenx(x[mask],F['k'][1,mask],F['k'][3,mask],color=shade,alpha=.32)
inset.plot(F['k0'][mask],x[mask],'k--',lw=.8)
inset.set_xscale('log');inset.set_yscale('log');inset.set_ylim(1e-9,.02)
inset.set_xlabel(r'$k$',fontsize=8.5,labelpad=-1);inset.set_ylabel(r'$x$',fontsize=8.5,labelpad=-2)
inset.tick_params(labelsize=8.5,length=2);inset.grid(alpha=.16,lw=.4)
vals=metrics[:,2]
axs[1].hist(vals,bins=40,weights=np.full(len(vals),100/len(vals)),color=shade,alpha=.58,edgecolor='white',linewidth=.25)
axs[1].axvline(0,color='black',ls='--',lw=.85,label='Reference')
for key,color,linestyle,label in [('F_min',amber,'--','Local min.'),('F_max',red,'-','Local max.')]:
    axs[1].axvline(results['searches'][key]['best']['veer_change_deg'],color=color,ls=linestyle,lw=1.2,label=label)
axs[1].set_xlabel(r'$\Delta(\Delta\theta)$ (degrees)');axs[1].set_ylabel('Sample fraction (%)')
axs[1].text(.02,1.015,'(b)',transform=axs[1].transAxes,fontsize=9.2,weight='bold',va='bottom')
axs[1].grid(alpha=.16,lw=.5);axs[1].tick_params(width=.7,length=3)
handles,labs=axs[0].get_legend_handles_labels()
fig.legend(handles,labs,loc='lower center',bbox_to_anchor=(.5,.005),ncol=3,frameon=False,handlelength=1.35,columnspacing=.8)
fig.savefig(OUT/'fig2_veer.pdf');fig.savefig(OUT/'fig2_veer.png',dpi=200);plt.close(fig)

# Figure 3: NaN at the wall avoids giving a direction to zero wind.
x=F['x'];fig,axs=plt.subplots(1,4,figsize=(6.62,3.20),sharey=True)
fig.subplots_adjust(left=.11,right=.985,bottom=.31,top=.94,wspace=.25)
qs=[F['k'],1000*F['speed'],F['angle_deg'],1000*F['qdelta']]
refs=[F['k0'],np.zeros_like(x),np.zeros_like(x),np.zeros_like(x)]
labels=[r'$k=K/K_r$',r'$10^3(|U|-|U_0|)/G$',r'$\theta-\theta_0$ (degrees)',r'$10^3(|q|-|q_0|)$']
for i,(ax,q,ref,label) in enumerate(zip(axs,qs,refs,labels)):
    if i==2:
        mask=x>=1e-4
        profile_band(ax,x[mask],q[:,mask],ref[mask],True)
    else:profile_band(ax,x,q,ref,True)
    style(ax,i);ax.set_xlabel(label)
axs[0].set_ylabel(r'$x=z/\delta$')
handles,labs=axs[0].get_legend_handles_labels()
fig.legend(handles,labs,loc='lower center',bbox_to_anchor=(.53,.005),ncol=2,frameon=False,handlelength=1.35,columnspacing=.9)
fig.savefig(OUT/'fig3_veer_response.pdf');fig.savefig(OUT/'fig3_veer_response.png',dpi=200);plt.close(fig)
for name in ('fig1_wind','fig2_veer','fig3_veer_response'):
    for ext in ('pdf','png'): shutil.copy2(OUT/f'{name}.{ext}',HERE/'figures'/f'{name}.{ext}')
shutil.rmtree(OUT)
print(f'Wrote three article-width PDF/PNG figures to {HERE / "figures"}.')
