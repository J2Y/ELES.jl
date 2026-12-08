"""Redraw every figure of manuscript_full.tex in one style.

All figures are 6.5 in wide (the text width) and are included at
width=\\textwidth, so the sizes below are the printed sizes: Times New Roman,
9 pt labels, 8 pt ticks and legends, variables in italic, upright units and
digits, panel letters (a), (b), ... above each panel. Only stored results are
read, except the forward-verification profile (Fig. 6), which is solved here by
the layered recurrence and by independent collocation.

  OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/figures/make_figures.py [fig1 ...]

Inputs: figure5_10000/profiles.npz, figure2_10000/cases.npz,
convergence_final/refinement*.json, fig6_*_ensemble/samples.npz,
p1/results_v2/{reynolds_sweep,workflow_comparison}_v2.json,
fig7_ensemble/percentiles.npz, p1/ExactLayerdEkmannSolver/data and
results/paper (inversion_curves_*.csv and inversion_selected_*.csv from
scripts/export_inversion_figure_data.jl).
"""
import os, sys, json
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MPLCONFIGDIR', '/tmp/ekman-figures-mpl')
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.legend_handler import HandlerTuple
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parent.parent
E = ROOT / 'physics_paper' / 'extended'
OUT = ROOT / 'v07_revision' / 'figures'
ELES = ROOT / 'p1' / 'ExactLayerdEkmannSolver'
sys.path.insert(0, str(ROOT / 'p1' / 'code_v2'))
sys.path.insert(0, str(ROOT / 'p1' / 'code'))

WIDTH = 6.5
plt.rcParams.update({
    'font.family': 'Times New Roman', 'font.size': 9,
    'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Times New Roman',
    'mathtext.it': 'Times New Roman:italic', 'mathtext.bf': 'Times New Roman:bold',
    'mathtext.default': 'it', 'axes.unicode_minus': True,
    'axes.linewidth': .6, 'lines.linewidth': 1.0,
    'xtick.major.width': .6, 'ytick.major.width': .6, 'xtick.major.size': 3, 'ytick.major.size': 3,
    'xtick.direction': 'out', 'ytick.direction': 'out',
    'legend.frameon': False, 'legend.handlelength': 1.8, 'legend.columnspacing': 1.2,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'savefig.dpi': 300,
})

# One palette for the whole paper.
BAND, MEDIAN, REF = '#9ecae1', '#3f3f3f', 'black'
LOW, HIGH = '#2166ac', '#b2182b'                 # lower / higher candidate
STRESS, WIND = '#2166ac', '#d55e00'              # stress-shear fit / wind-only fit
OFFSET, INTEG, RESID = '#d55e00', '#0072b2', '#009e73'
DEG = ['#7b3294', '#d6604d', '#1b7837']          # d = 0, 1, 2
DEGLS = ['-.', '--', '-']


def finish(ax, letter, grid=True):
    ax.text(0, 1.03, f'({letter})', transform=ax.transAxes, ha='left', va='bottom', fontsize=9, fontweight='bold')
    if grid:
        ax.grid(alpha=.15, lw=.5)


def save(fig, stem):
    fig.savefig(OUT / f'{stem}.pdf')
    fig.savefig(OUT / f'{stem}.png', dpi=200)
    plt.close(fig)
    print('wrote', stem, flush=True)


def baseline(x):
    return .25 + 2 * x * np.exp(-1.4 * x)


# ------------------------------------------------------------------ Fig. 1
def fig1():
    with np.load(E / 'figure5_10000' / 'profiles.npz') as d:
        x = d['x'].copy(); k = d['K']; w = d['wind']; q = d['flux']
        u0 = d['reference_wind'].copy(); q0 = d['reference_flux'].copy()
        top = [np.percentile(v, [5, 50, 95], axis=0) for v in (k, w.real, w.imag, abs(q))]
        bot = [np.percentile(v, [5, 50, 95], axis=0) for v in
               (100 * (w.real - u0.real), 100 * (w.imag - u0.imag), 100 * (abs(q) - abs(q0)) / abs(q0[0]))]
    fig = plt.figure(figsize=(WIDTH, 5.0))
    gs = fig.add_gridspec(2, 12, left=.085, right=.985, bottom=.085, top=.90, hspace=.48, wspace=1.6)
    axes = [fig.add_subplot(gs[0, 3 * j:3 * j + 3]) for j in range(4)]
    axes += [fig.add_subplot(gs[1, 4 * j:4 * j + 4]) for j in range(3)]
    for ax in axes[1:4]:
        ax.sharey(axes[0]); ax.tick_params(labelleft=False)
    for ax in axes[5:]:
        ax.sharey(axes[4]); ax.tick_params(labelleft=False)
    refs = [baseline(x), u0.real, u0.imag, abs(q0)]
    labels = [r'$k$', r'$U/G$', r'$V/G$', r'$|q|$',
              r'$100(U-U_0)/G$', r'$100(V-V_0)/G$', r'$100(|q|-|q_0|)/|q_0(0)|$']
    for j, ax in enumerate(axes):
        qq = (top + bot)[j]
        ax.fill_betweenx(x, qq[0], qq[2], color=BAND, alpha=.6, lw=0)
        ax.plot(qq[1], x, color=MEDIAN, ls=':', lw=1.2)
        ax.plot(refs[j] if j < 4 else np.zeros_like(x), x, color=REF, ls='--', lw=.9)
        if j in (1, 2) or j >= 4:
            for h in (.5, 1, 1.5, 2):
                ax.axhline(h, color='.55', lw=.5, ls=':')
        ax.set_xlabel(labels[j]); ax.set_ylim(0, 4)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4 if j < 4 else 5))
        finish(ax, 'abcdefg'[j])
    axes[0].set_ylabel(r'$x$'); axes[4].set_ylabel(r'$x$')
    handles = [Patch(color=BAND, alpha=.6, lw=0), Line2D([], [], color=MEDIAN, ls=':', lw=1.2),
               Line2D([], [], color=REF, ls='--', lw=.9), Line2D([], [], color='.55', lw=.5, ls=':')]
    fig.legend(handles, ['5–95% of profiles', 'Median', 'Reference', 'Constrained heights'],
               loc='upper center', ncol=4, bbox_to_anchor=(.5, 1.0))
    save(fig, 'fig1_wind')


# ------------------------------------------------------------------ Fig. 2 and 3
def fig2():
    d = np.load(E / 'figure2_10000' / 'cases.npz'); a = d['coefficients']
    freq = np.arange(1, 7) * np.pi / 4
    x = np.linspace(0, 4, 501); b = baseline(x)
    prof = b[None, :] + a @ np.sin(np.outer(x, freq)).T
    lo, med, hi = np.percentile(prof, [5, 50, 95], axis=0)
    runs = json.loads((E / 'convergence_final' / 'refinement.json').read_text())['runs']
    runs += json.loads((E / 'convergence_final' / 'refinement_192.json').read_text())['runs']
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.9))
    fig.subplots_adjust(left=.085, right=.985, bottom=.16, top=.80, wspace=.3)
    ax = axes[0]
    ax.fill_betweenx(x, lo, hi, color=BAND, alpha=.6, lw=0)
    ax.plot(med, x, color=MEDIAN, ls=':', lw=1.2)
    ax.plot(b, x, color=REF, ls='--', lw=.9)
    for j, c in enumerate((LOW, HIGH)):
        aa = np.array(runs[-1]['results'][j]['coefficients'])
        ax.plot(b + np.sin(np.outer(x, freq)) @ aa, x, color=c, lw=1.2)
        axes[1].plot([r['n'] for r in runs], [r['results'][j]['delta_deg'] for r in runs],
                     color=c, marker='o', ms=3.5, lw=1.1)
    axes[1].axhline(0, color='.6', lw=.6)
    ax.set(xlabel=r'$k$', ylabel=r'$x$', ylim=(0, 4))
    axes[1].set_xscale('log', base=2)
    axes[1].set_xticks([12, 24, 48, 96, 192], labels=['12', '24', '48', '96', '192'])
    axes[1].set(xlabel=r'Forward layers $N$', ylabel=r'$\Delta(\Delta\theta)$ (°)')
    finish(axes[0], 'a'); finish(axes[1], 'b')
    handles = [Patch(color=BAND, alpha=.6, lw=0), Line2D([], [], color=MEDIAN, ls=':', lw=1.2),
               Line2D([], [], color=REF, ls='--', lw=.9),
               Line2D([], [], color=LOW, lw=1.2, marker='o', ms=3.5),
               Line2D([], [], color=HIGH, lw=1.2, marker='o', ms=3.5)]
    fig.legend(handles, ['5–95% of profiles', 'Median', 'Reference', 'Lower-veer candidate',
                         'Higher-veer candidate'], loc='upper center', ncol=5, bbox_to_anchor=(.5, 1.0))
    save(fig, 'fig2_veer')


def fig3():
    from dns_examples_v2 import LayerSolution
    d = np.load(E / 'figure2_10000' / 'cases.npz')
    a, x = d['coefficients'], d['x']; u, q = d['wind'] + 1, d['flux']
    edges = np.linspace(0, 4, 193)
    w0, q0 = LayerSolution(edges, baseline(edges), 2j, -1 + 0j, 0j, order=40).at(x); u0 = 1 + w0
    f = np.arange(1, 7) * np.pi / 4
    k = baseline(x)[None, :] + a @ np.sin(np.outer(x, f)).T
    speed = abs(u) - abs(u0)
    angle = np.full_like(speed, np.nan)
    angle[:, 1:] = np.degrees(np.angle(u[:, 1:] * np.conj(u0[None, 1:])))
    flux = abs(q) - abs(q0)
    fig, axes = plt.subplots(1, 4, figsize=(WIDTH, 2.7), sharey=True)
    fig.subplots_adjust(left=.075, right=.985, bottom=.17, top=.80, wspace=.12)
    labels = [r'$k$', r'$|A|-|A_0|$', r'$\arg(A\overline{A_0})$ (°)', r'$|q|-|q_0|$']
    for j, (ax, v, ref) in enumerate(zip(axes, (k, speed, angle, flux),
                                         (baseline(x), 0 * x, 0 * x, 0 * x))):
        qq = np.nanpercentile(v[:, 1:], [0, 5, 95, 100], axis=0)
        ax.fill_betweenx(x[1:], qq[0], qq[3], color=BAND, alpha=.3, lw=0)
        ax.fill_betweenx(x[1:], qq[1], qq[2], color=BAND, alpha=.8, lw=0)
        ax.plot(ref, x, color=REF, lw=.9)
        ax.set_xlabel(labels[j]); ax.set_ylim(0, 4)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
        finish(ax, 'abcd'[j])
    axes[0].set_ylabel(r'$x$')
    handles = [Patch(color=BAND, alpha=.3, lw=0), Patch(color=BAND, alpha=.8, lw=0),
               Line2D([], [], color=REF, lw=.9)]
    fig.legend(handles, ['Sample range', '5–95% of profiles', 'Reference'],
               loc='upper center', ncol=3, bbox_to_anchor=(.5, 1.0))
    save(fig, 'fig3_veer_response')


# ------------------------------------------------------------------ Fig. 4
def fig4():
    from dns_examples_v2 import LayerSolution
    data = np.genfromtxt(ROOT / 'p1/data_v2/Ek10re08k_rev1.csv', names=True, delimiter=',')
    x, h = data['y_over_h'], data['y_over_delta']
    u = data['U_over_G'] + 1j * data['V_over_G']; q = data['Qx_over_G2'] + 1j * data['Qy_over_G2']
    wind = np.load(E / 'fig6_wind_ensemble/samples.npz'); stress = np.load(E / 'fig6_stress_ensemble/samples.npz')
    rows = json.loads((ROOT / 'p1/results_v2/reynolds_sweep_v2.json').read_text())['rows']
    wf = next(r for r in rows if r['case'] == 'Ek10re08k_rev1' and r['degree'] == 1 and r['layers'] == 6)
    rows = json.loads((ROOT / 'p1/results_v2/workflow_comparison_v2.json').read_text())['rows']
    sf = next(r for r in rows if r['case'] == 'Ek10re08k_rev1' and r['degree'] == 1 and r['layers'] == 6)

    def ref(edges, values):
        w, flux = LayerSolution(np.array(edges), np.array(values), .1j, u[0] - 1, u[-1] - 1).at(x)
        return w + 1, flux
    uw, qw = ref(wf['edges'], wf['values']); us, qs = ref(sf['edges'], sf['stress_based_values'])
    fig, axes = plt.subplots(1, 4, figsize=(WIDTH, 3.1), sharey=True)
    fig.subplots_adjust(left=.085, right=.985, bottom=.27, top=.90, wspace=.15)
    panels = [(u.real, us.real, uw.real, stress['wind'].real, wind['wind'].real, r'$U/G$', 1.),
              (u.imag, us.imag, uw.imag, stress['wind'].imag, wind['wind'].imag, r'$V/G$', 1.),
              (q.real, qs.real, qw.real, stress['stress'].real, wind['stress'].real, r'$10^3Q_x$', 1e3),
              (q.imag, qs.imag, qw.imag, stress['stress'].imag, wind['stress'].imag, r'$10^3Q_y$', 1e3)]
    for j, (ax, (t, bs, bw, ss, sw, lab, sc)) in enumerate(zip(axes, panels)):
        for smp, c in ((ss, STRESS), (sw, WIND)):
            lo, hi = np.percentile(smp, [5, 95], axis=0)
            ax.fill_betweenx(h, sc * lo, sc * hi, color=c, alpha=.18, lw=0)
        ax.plot(sc * bs, h, color=STRESS, ls='--', lw=1.1)
        ax.plot(sc * bw, h, color=WIND, lw=1.1)
        ax.plot(sc * t, h, 'o', color='black', mfc='white', mew=.6, ms=2.2)
        ax.set_xlabel(lab); ax.set_ylim(.02, 1)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
        finish(ax, 'abcd'[j])
    axes[0].set_ylabel(r'$y/\delta_\tau$')
    handles = [Line2D([], [], color='black', marker='o', mfc='white', mew=.6, ms=3, ls='none'),
               (Patch(color=STRESS, alpha=.18, lw=0), Line2D([], [], color=STRESS, ls='--', lw=1.1)),
               (Patch(color=WIND, alpha=.18, lw=0), Line2D([], [], color=WIND, lw=1.1))]
    fig.legend(handles, ['DNS', 'Stress–shear fit', 'Wind-only fit'],
               handler_map={tuple: HandlerTuple(ndivide=1)}, loc='lower center', ncol=3,
               bbox_to_anchor=(.5, .01))
    save(fig, 'fig4_dns')


# ------------------------------------------------------------------ Fig. 5
def fig5():
    a = np.load(E / 'fig7_ensemble' / 'percentiles.npz'); z = a['z']
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 5.4), sharey=True)
    fig.subplots_adjust(left=.085, right=.985, bottom=.22, top=.95, wspace=.12, hspace=.42)
    for col, (part, comp, sub) in enumerate((('real', np.real, 'x'), ('imag', np.imag, 'y'))):
        up, lo_ax = axes[:, col]
        lo, _, hi = a[f'error_{part}']
        up.fill_betweenx(z, 1e3 * lo, 1e3 * hi, color='.4', alpha=.2, lw=0)
        up.plot(1e3 * comp(a['baseline_error']), z, color='black', lw=1.3)
        up.set_xlabel(r'$10^3\Delta Q_' + sub + '$')
        for name, key, c, ls in (('offset', 'baseline_offset', OFFSET, '--'), ('wind', 'baseline_wind', INTEG, '-.')):
            lo, _, hi = a[f'{name}_{part}']
            lo_ax.fill_betweenx(z, 1e3 * lo, 1e3 * hi, color=c, alpha=.15, lw=0)
            lo_ax.plot(1e3 * lo, z, color=c, lw=.4, alpha=.7); lo_ax.plot(1e3 * hi, z, color=c, lw=.4, alpha=.7)
            lo_ax.plot(1e3 * comp(a[key]), z, color=c, ls=ls, lw=1.2)
        lo_ax.plot(1e3 * comp(a['dns_term']), z, color=RESID, ls=':', lw=1.5)
        lo_ax.set_xlabel(r'$10^3\times$ term, ' + r'$' + sub + '$' + ' component')
        for r, ax in enumerate((up, lo_ax)):
            ax.axvline(0, color='.6', lw=.6, zorder=0)
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
            finish(ax, 'abcd'[2 * r + col])
    axes[0, 0].set_ylabel(r'$y/\delta_\tau$'); axes[1, 0].set_ylabel(r'$y/\delta_\tau$')
    handles = [(Patch(color='.4', alpha=.2, lw=0), Line2D([], [], color='black', lw=1.3)),
               (Patch(color=OFFSET, alpha=.15, lw=0), Line2D([], [], color=OFFSET, ls='--', lw=1.2)),
               (Patch(color=INTEG, alpha=.15, lw=0), Line2D([], [], color=INTEG, ls='-.', lw=1.2)),
               Line2D([], [], color=RESID, ls=':', lw=1.5)]
    fig.legend(handles, [r'Flux error $\Delta Q$', r'Offset $\Delta Q(\eta_a)$',
                         'Integrated wind error', r'DNS residual $-R_d$'],
               handler_map={tuple: HandlerTuple(ndivide=1)}, loc='lower center', ncol=2,
               bbox_to_anchor=(.5, .01))
    save(fig, 'fig5_budget')


# ------------------------------------------------------------------ Fig. 6
def fig6():
    from explore_general_degree import solve_layered, collocate
    p = np.genfromtxt(ELES / 'data' / 'figure1_profile.csv', delimiter=',', names=True)
    edges = np.r_[p['z_lower'], p['z_upper'][-1]]
    coeffs = []
    for r in p:
        L, M, R = r['K_left'], r['K_mid'], r['K_right']
        coeffs.append([M] if r['degree'] == 0 else [M, (R - L) / 2] if r['degree'] == 1
                      else [M, (R - L) / 2, (R + L) / 2 - M])
    C = np.array([np.pad(c, (0, 3 - len(c))) for c in coeffs])
    def K(z):
        z = np.atleast_1d(np.asarray(z, dtype=float))
        k = np.clip(np.searchsorted(edges, z, 'right') - 1, 0, len(coeffs) - 1)
        t = (2 * z - edges[k] - edges[k + 1]) / (edges[k + 1] - edges[k])
        return C[k, 0] + C[k, 1] * t + C[k, 2] * t * t
    z = np.linspace(0, 1, 401); zc = np.linspace(0, 1, 26)
    W = solve_layered(edges, coeffs, 1j, -1j, 0j, z)
    Wc = collocate(K, zc, tol=1e-8)
    print(f'  fig6: max |layered - collocation| = {np.max(abs(solve_layered(edges, coeffs, 1j, -1j, 0j, zc) - Wc)):.1e}')
    u, v = W.real, W.imag + 1; uc, vc = Wc.real, Wc.imag + 1
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.7))
    fig.subplots_adjust(left=.075, right=.985, bottom=.17, top=.80, wspace=.38)
    axes[0].plot(K(z), z, color='black', lw=1.1)
    for e in edges[1:-1]:
        axes[0].axhline(e, color='.6', lw=.4, ls=':')
    axes[0].set(xlabel=r'$K$', ylabel=r'$z$', ylim=(0, 1))
    axes[1].plot(u, z, color=LOW, lw=1.1); axes[1].plot(v, z, color=HIGH, lw=1.1)
    axes[1].plot(uc, zc, 'o', color=LOW, mfc='none', ms=3, mew=.7)
    axes[1].plot(vc, zc, 'o', color=HIGH, mfc='none', ms=3, mew=.7)
    axes[1].text(-.17, .55, r'$u$', color=LOW, fontsize=9); axes[1].text(.86, .55, r'$v$', color=HIGH, fontsize=9)
    axes[1].set(xlabel=r'$u$, $v$', ylabel=r'$z$', ylim=(0, 1))
    axes[2].plot(u, v, color='black', lw=1.1)
    axes[2].plot(uc, vc, 'o', color='black', mfc='none', ms=3, mew=.7)
    axes[2].plot(0, 1, '*', color='black', ms=7)
    axes[2].set(xlabel=r'$u$', ylabel=r'$v$')
    for j, ax in enumerate(axes):
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4)); finish(ax, 'abc'[j])
    handles = [Line2D([], [], color='black', lw=1.1),
               Line2D([], [], color='black', marker='o', mfc='none', ms=3, mew=.7, ls='none'),
               Line2D([], [], color='black', marker='*', ms=7, ls='none')]
    fig.legend(handles, ['Layered solution', 'Collocation', 'Geostrophic velocity'],
               loc='upper center', ncol=3, bbox_to_anchor=(.5, 1.0))
    save(fig, 'fig6_verification')


# ------------------------------------------------------------------ Fig. 7
def fig7():
    res = ELES / 'results' / 'paper'
    data = np.genfromtxt(ELES / 'data' / 'synthetic_velocity.csv', delimiter=',', names=True)
    s = data['z']
    kinds = ('constant', 'linear', 'quadratic')
    table = np.genfromtxt(res / 'table3_inversion.csv', delimiter=',', names=True)
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.7))
    fig.subplots_adjust(left=.075, right=.985, bottom=.17, top=.72, wspace=.38)
    axes[0].plot(data['K_true'], s, color='black', lw=1.6)
    axes[2].plot(data['u_obs'], s, 'o', color='.55', ms=1.6, mew=0)
    axes[2].plot(data['v_obs'], s, 's', color='.75', ms=1.6, mew=0)
    i05 = int(np.argmin(abs(s - .5)))
    for d, kind in enumerate(kinds):
        c = np.genfromtxt(res / f'inversion_curves_{kind}.csv', delimiter=',', names=True)
        sel = np.loadtxt(res / f'inversion_selected_{kind}.csv', delimiter=',')
        axes[0].fill_betweenx(s, c['lower95'], c['upper95'], color=DEG[d], alpha=.15, lw=0)
        axes[0].plot(c['K_fit'], s, color=DEG[d], ls=DEGLS[d], lw=1.1)
        axes[1].hist(sel, bins=60, density=True, histtype='step', color=DEG[d], ls=DEGLS[d], lw=1.0)
        axes[2].plot(c['u_fit'], s, color=DEG[d], ls=DEGLS[d], lw=1.0)
        axes[2].plot(c['v_fit'], s, color=DEG[d], ls=DEGLS[d], lw=1.0)
    axes[1].axvline(data['K_true'][i05], color='black', lw=1.2)
    axes[0].set(xlabel=r'$K$', ylabel=r'$s$', ylim=(0, 1))
    axes[1].set(xlabel=r'$K(0.5^+)$', ylabel='Probability density')
    axes[2].set(xlabel=r'$\mathrm{Re}\,\phi$, $\mathrm{Im}\,\phi$', ylabel=r'$s$', ylim=(0, 1))
    axes[2].text(-.16, .08, r'$\mathrm{Re}\,\phi$', fontsize=8); axes[2].text(-.93, .30, r'$\mathrm{Im}\,\phi$', fontsize=8)
    for j, ax in enumerate(axes):
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4)); finish(ax, 'abc'[j])
    handles = [Line2D([], [], color='black', lw=1.6)]
    labels = [r'True $K^*$']
    for d in range(3):
        handles.append(Line2D([], [], color=DEG[d], ls=DEGLS[d], lw=1.1))
        labels.append(rf'$d={d}$ ($E_K$ = {100 * table["E_K"][d]:.2f}%)')
    handles += [Line2D([], [], color='.55', marker='o', ms=3, ls='none'),
                Line2D([], [], color='.75', marker='s', ms=3, ls='none')]
    labels += [r'Observed $\mathrm{Re}\,\phi$', r'Observed $\mathrm{Im}\,\phi$']
    fig.legend(handles, labels, loc='upper center', ncol=3, bbox_to_anchor=(.5, 1.0))
    save(fig, 'fig7_inversion')


if __name__ == '__main__':
    todo = sys.argv[1:] or ['fig4', 'fig5']
    if any(name not in ('fig4', 'fig5') for name in todo):
        raise ValueError('Only the revised DNS figures fig4 and fig5 may be generated by this script.')
    for name in todo:
        globals()[name]()
