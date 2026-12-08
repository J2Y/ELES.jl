"""Plot the wind-conditioned flux-budget ensemble in Figure 7.

Run after run.py has written percentiles.npz in this directory. Each
component's band is its own marginal 5th–95th percentile, not a summable bound.
The fixed DNS residual and the baseline fit are not ensemble percentiles.
"""
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/ekman-fig7-mpl')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
from pathlib import Path
from io import BytesIO
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.legend_handler import HandlerTuple
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
plt.rcParams.update({
    'font.family': 'Times New Roman', 'font.size': 9.8,
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Times New Roman',
    'mathtext.it': 'Times New Roman:italic', 'mathtext.bf': 'Times New Roman:bold',
    'mathtext.default': 'it', 'axes.labelsize': 10, 'xtick.labelsize': 9.2,
    'ytick.labelsize': 9.2, 'legend.fontsize': 9.0, 'pdf.fonttype': 42,
    'ps.fonttype': 42, 'axes.unicode_minus': False,
})

a = np.load(HERE / 'percentiles.npz')
z = a['z']
assert np.array_equal(a['quantiles'], [5, 50, 95])
for key in ('error', 'offset', 'wind', 'model_residual'):
    for part in ('real', 'imag'):
        assert a[f'{key}_{part}'].shape == (3, len(z))
        assert np.isfinite(a[f'{key}_{part}']).all()
base_sum = a['baseline_offset'] + a['baseline_wind'] + a['dns_term'] + a['baseline_model_residual']
assert np.max(np.abs(base_sum - a['baseline_error'])) < 1e-12

# Baseline wind fit = original best-fit profile, not an ensemble median.
# Each shadow separately describes marginal quantiles at each height.
fig, axes = plt.subplots(2, 2, figsize=(6.21, 5.8), sharey=True)
color_total, color_offset, color_wind, color_dns = '#555555', '#d55e00', '#0072b2', '#009e73'
for col, (part, letter, comp) in enumerate((('real', 'x', np.real), ('imag', 'y', np.imag))):
    upper, lower = axes[:, col]
    for row, ax in enumerate((upper, lower)):
        ax.axvline(0, color='0.70', lw=.65, zorder=0)
        ax.grid(alpha=.16, lw=.55)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.text(.025, .96, f'({chr(ord("a") + row * 2 + col)})',
                transform=ax.transAxes, ha='left', va='top', fontsize=9.5)
    lo, _, hi = a[f'error_{part}']
    upper.fill_betweenx(z, 1000*lo, 1000*hi, color=color_total, alpha=.20, lw=0, zorder=1)
    upper.plot(1000*comp(a['baseline_error']), z, color='black', lw=2.0, zorder=3)
    upper.plot(1000*comp(base_sum), z, color='#cc79a7', ls='--', lw=1.3, zorder=4)
    upper.set_xlabel(r'$10^3\,\Delta Q_'+letter+r'$')
    for name, key, color, ls in [('offset', 'baseline_offset', color_offset, '--'),
                                  ('wind', 'baseline_wind', color_wind, '-.')]:
        lo, _, hi = a[f'{name}_{part}']
        lower.fill_betweenx(z, 1000*lo, 1000*hi, color=color, alpha=.19, lw=0, zorder=1)
        lower.plot(1000*comp(a[key]), z, color=color, ls=ls, lw=1.5, zorder=3)
    lower.plot(1000*comp(a['dns_term']), z, color=color_dns, ls=':', lw=1.8, zorder=4)
    lower.set_xlabel(r'$10^3\,$budget terms ($'+letter+r'$ component)')
axes[0,0].set_ylabel(r'$y/\delta_\tau$')
axes[1,0].set_ylabel(r'$y/\delta_\tau$')

# Combined patch/line handles emphasize that shaded terms are ranges but the
# overlaid curves are the baseline wind fit; the DNS residual is one fixed line.
def range_handle(color, linestyle='-', linewidth=1.5):
    return (Patch(facecolor=color, alpha=.19, edgecolor='none'),
            Line2D([], [], color=color, ls=linestyle, lw=linewidth))
handles = [range_handle('black', '-', 1.8),
           range_handle(color_offset, '--'),
           range_handle(color_wind, '-.'),
           Line2D([], [], color='#cc79a7', ls='--', lw=1.3),
           Line2D([], [], color=color_dns, ls=':', lw=1.8)]
labels = ['Flux difference', 'Lower-height flux difference', 'Integrated wind difference',
          'Baseline budget sum', 'Fixed DNS balance residual']
fig.legend(handles, labels, handler_map={tuple: HandlerTuple(ndivide=1)},
           loc='upper center', bbox_to_anchor=(.5, .995), ncol=2,
           frameon=False, columnspacing=1.35, handlelength=2.2,
           handletextpad=.55, labelspacing=.48)
fig.subplots_adjust(left=.105, right=.965, bottom=.095, top=.82, wspace=.27, hspace=.39)
for name, fmt, options in [('flux_budget_ensemble.pdf', 'pdf', {}),
                           ('flux_budget_ensemble.png', 'png', {'dpi': 240})]:
    buf = BytesIO()
    fig.savefig(buf, format=fmt, **options)
    (HERE / name).write_bytes(buf.getvalue())
print('Figure 7: 10,000 wind-conditioned cases; componentwise 5–95% bands.')
