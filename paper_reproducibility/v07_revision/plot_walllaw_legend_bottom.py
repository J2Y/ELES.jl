"""Compare the self-consistent Ekman wall profile with ideal wall asymptotes.

The dashed log law and the constant-stress integral are theoretical reference
curves, not DNS or an independent validation. The viscosity damping constant
is calibrated to a selected asymptotic intercept B=5.2 in the constant-stress
idealization, rather than a universal measurement for this Ekman flow.

Run from any directory: OPENBLAS_NUM_THREADS=1 python3 path/to/evaluate.py
"""
from pathlib import Path
import json
import os
import shutil
import sys

import tempfile
os.environ.setdefault('MPLCONFIGDIR', os.path.join(tempfile.gettempdir(), 'ekman-walllaw-mpl'))
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUTPUT = Path(__file__).resolve().parent / 'figures'
HERE = Path(__file__).resolve().parent.parent / 'physics_paper/extended/wall_physics/walllaw'
sys.path.insert(0, str(HERE.parent / 'experiments'))
sys.path.insert(0, str(HERE.parent / 'wall_review'))
from model import (Experiment, forward, profile, APLUS, EPS, NU, KR, G,
                   DELTA, KAPPA)
from calibrate_log_intercept import intercept_infinite, intercept_at, slope

LEVEL = 4  # 1,600 layers
NOMINAL_B = 5.2


def main():
    exp = Experiment(level=LEVEL)
    amplitude = exp.A0
    ustar = amplitude * KR / (KAPPA * DELTA)
    qwall = exp.q0
    wall_unit = qwall / abs(qwall)
    # Augment the plotting grid with the exact requested verification values.
    yplus = np.unique(np.r_[np.geomspace(0.1, 1e5, 400), 100., 1000., 1e5])
    x = yplus * NU / (ustar * DELTA)
    wind, flux = forward(amplitude, np.zeros(6), exp.grid, x)
    up_parallel = np.real(G * (wind + 1) * np.conj(wall_unit)) / ustar
    kt_over_nu = (profile(x, amplitude, np.zeros(6)) - EPS) / EPS
    up_constant_stress = np.array([
        quad(lambda s: slope(s, APLUS), 0, yp, epsabs=1e-9, epsrel=1e-10,
             limit=300)[0] for yp in yplus
    ])
    log_ref = np.log(yplus) / KAPPA + NOMINAL_B
    nearwall_ref = KAPPA * yplus**3 / APLUS**2
    outer_ref = KAPPA * yplus

    checks = {}
    for requested in (100., 1000., 100000.):
        idx = int(np.argmin(np.abs(yplus - requested)))
        theoretical_u, theoretical_b = intercept_at(APLUS, requested)
        checks[str(requested)] = {
            'uplus_parallel_ekman': float(up_parallel[idx]),
            'apparent_B_ekman': float(up_parallel[idx] - np.log(requested)/KAPPA),
            'uplus_constant_stress': float(theoretical_u),
            'apparent_B_constant_stress': float(theoretical_b),
            'flux_relative_difference_from_wall': float(abs(flux[idx]-qwall)/abs(qwall)),
            'eddy_viscosity_over_nu': float(kt_over_nu[idx]),
        }
    data = {
        'parameters': {'kappa': KAPPA, 'Aplus': APLUS, 'nu_m2_s': NU,
                       'Kref_m2_s': KR, 'geostrophic_speed_m_s': G,
                       'delta_m': float(DELTA), 'graded_layers': len(exp.grid)-1},
        'reference': {'amplitude': float(amplitude), 'ustar_m_s': float(ustar),
                      'wall_flux': [float(qwall.real), float(qwall.imag)],
                      'constant_stress_asymptotic_B': float(intercept_infinite(APLUS))},
        'height_checks': checks,
        'note': ('Theoretical viscous and logarithmic asymptotes and a '
                 'constant-stress integral are modelling references, not DNS '
                 'or independent validation. The target B=5.2 is prescribed.'),
    }
    OUTPUT.mkdir(exist_ok=True, parents=True)

    plt.rcParams.update({
        'font.family': 'Times New Roman', 'mathtext.fontset': 'custom',
        'mathtext.rm': 'Times New Roman', 'mathtext.it': 'Times New Roman:italic',
        'mathtext.bf': 'Times New Roman:bold', 'mathtext.fallback': 'stix',
        'font.size': 9.4, 'axes.labelsize': 9.4, 'xtick.labelsize': 8.8,
        'ytick.labelsize': 8.8, 'legend.fontsize': 8.2, 'axes.linewidth': .7,
        'pdf.fonttype': 42, 'ps.fonttype': 42,
    })
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.62, 4.3))
    fig.subplots_adjust(left=.105, right=.985, bottom=.40, top=.91, wspace=.33)
    left.semilogx(yplus, up_parallel, color='#176981', lw=1.45,
                  label='Ekman solution')
    left.semilogx(yplus, up_constant_stress, color='#b46b35', lw=1.05,
                  ls='-.', label='Constant-stress model')
    mask = yplus <= 20
    left.semilogx(yplus[mask], yplus[mask], color='0.2', lw=.9, ls=':',
                  label=r'$U^+=z^+$')
    mask = yplus >= 30
    left.semilogx(yplus[mask], log_ref[mask], color='0.2', lw=.9, ls='--',
                  label=r'$\kappa^{-1}\ln z^++5.2$')
    left.set_xlim(.1, 1e5)
    left.set_ylim(0, 35)
    left.set_xlabel(r'$z^+=u_* z/\nu$')
    left.set_ylabel(r'$U_\parallel^+=U_\parallel/u_*$')
    left.legend(loc='upper left', bbox_to_anchor=(0, -.32),
                borderaxespad=0, frameon=False, handlelength=1.7)
    right.loglog(yplus, kt_over_nu, color='#176981', lw=1.45,
                 label=r'Prescribed $K_t/\nu$')
    mask = yplus <= 1
    right.loglog(yplus[mask], nearwall_ref[mask], color='0.2', lw=.9, ls=':',
                 label=r'$\kappa(z^+)^3/(A^+)^2$')
    mask = yplus >= 100
    right.loglog(yplus[mask], outer_ref[mask], color='0.2', lw=.9, ls='--',
                 label=r'$\kappa z^+$')
    right.set_xlim(.1, 1e5)
    right.set_xlabel(r'$z^+=u_* z/\nu$')
    right.set_ylabel(r'$K_t/\nu$')
    right.legend(loc='upper left', bbox_to_anchor=(0, -.32),
                 borderaxespad=0, frameon=False, handlelength=1.7)
    for i, ax in enumerate((left, right)):
        ax.text(.02, 1.025, f'({chr(97+i)})', transform=ax.transAxes,
                ha='left', va='bottom', weight='bold')
        ax.grid(alpha=.16, lw=.5, which='both')
        ax.tick_params(width=.7, length=3)
    temporary = Path(tempfile.gettempdir()) / 'ekman_walllaw_legend_bottom'
    temporary.mkdir(exist_ok=True, parents=True)
    fig.savefig(temporary/'fig1_walllaw_legend_bottom.pdf')
    fig.savefig(temporary/'fig1_walllaw_legend_bottom.png', dpi=200)
    for suffix in ('pdf', 'png'):
        name = 'fig1_walllaw_legend_bottom.' + suffix
        shutil.copyfile(temporary/name, OUTPUT/name)
    plt.close(fig)
    print(json.dumps(data, indent=2))


if __name__ == '__main__':
    main()
