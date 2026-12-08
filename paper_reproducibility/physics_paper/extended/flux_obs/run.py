"""Two DNS experiments on the wind-only six-layer reconstruction.

D1  Add ONE DNS stress observation to the wind-only fit and ask whether it removes
    the flux offset (the manuscript's prediction from Eq. integral).
D2  Move the lower end of the retained interval (y/delta_tau = 0.01..0.10) in the
    wind-only fit and ask how the stress error and the offset respond.

The fit replicates p1/code_v2/degree_layer_sweep_v2.py for degree 1, six
geometric layers: bounds 1/Re..0.05 on seven nodal values, the 1e-7*(n-1)^3
penalty on second differences of log k, two starts, training heights = even
interior indices, validation 1 mod 4, test 3 mod 4. With no stress term and the
original interval it must reproduce Table (wind-only) of the manuscript.

Run from the repository root:
  OPENBLAS_NUM_THREADS=1 python3 physics_paper/extended/flux_obs/run.py [case]
"""
import os, sys, json, re
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline, PchipInterpolator

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / 'p1' / 'code_v2'))
from dns_examples_v2 import table                      # noqa: E402
from polynomial_layers_v2 import PolynomialLayers      # noqa: E402

SRC = ROOT / 'p1' / 'data_v2' / 'source'
CASES = ['Ek10re08k_rev1', 'Ek10re08kw_rev1', 'Ek10re13k',
         'Ek10re18k', 'Ek10re30k', 'Ek10re65k']


def load_case(name, zmin=.02, zmax=1.):
    """dns_examples_v2.load with an adjustable retained interval."""
    s = (SRC / (name + '.dat')).read_text(errors='replace')
    scalar = lambda p: float(re.search(p, s).group(1))
    Re = scalar(r'\n\s*Re = ([0-9.eE+-]+)'); Ro = scalar(r'\n\s*Ro = ([0-9.eE+-]+)')
    ratio = scalar(r'\(delta_tau\)/h = ([0-9.eE+-]+)')
    mean = table(s, 'j   y/delta_tau      u_mean/G')
    stress = table(s, 'j   y/delta_tau    total_x/(G^2)')
    x = mean[:, 1] * ratio; zd = mean[:, 1]
    U = mean[:, 2] - 1j * mean[:, 3]
    xf = stress[:, 1] * ratio
    Q = -stress[:, 2] + 1j * stress[:, 3]
    sel = (zd >= zmin) & (zd <= zmax)
    xi = x[sel]
    q = PchipInterpolator(xf, Q.real)(xi) + 1j * PchipInterpolator(xf, Q.imag)(xi)
    return dict(name=name, Re=int(Re), x=xi, zd=zd[sel], W=U[sel] - 1, Q=q,
                nu=1 / Re, gamma=1j / Ro)


def fit(c, stress_index=None, lam=1.):
    x, obs = c['x'], c['W']
    ids = np.arange(len(x))[1:-1]
    train, valid, test = ids[ids % 2 == 0], ids[ids % 4 == 1], ids[ids % 4 == 3]
    layers, degree = 6, 1; n = layers * degree + 1
    edges = np.geomspace(x[0], x[-1], layers + 1)
    coord = np.linspace(0, 1, n)
    starts = [np.log(np.full(n, .003)),
              np.log(c['nu'] + .008 * np.sin(np.pi * (coord * .85 + .03)) ** 2)]
    wnorm = np.sqrt(len(train) * np.mean(abs(obs[train]) ** 2))

    def residual(th):
        sol = PolynomialLayers(edges, np.exp(th), degree, c['gamma'], obs[0], obs[-1])
        r = (sol.at(x[train])[0] - obs[train]) / wnorm
        out = [r.real, r.imag, np.sqrt(1e-7) * np.diff(th, n=2) * (n - 1) ** 1.5]
        if stress_index is not None:
            qs = sol.at(x[[stress_index]])[1][0]
            rq = np.sqrt(lam) * (qs - c['Q'][stress_index]) / abs(c['Q'][stress_index])
            out.append(np.array([rq.real, rq.imag]))
        return np.concatenate(out)

    fits = [least_squares(residual, z, bounds=(np.log(c['nu']), np.log(.05)),
                          max_nfev=180, ftol=1e-9, xtol=1e-9, gtol=1e-8) for z in starts]
    best = min(fits, key=lambda z: np.linalg.norm(z.fun))
    sol = PolynomialLayers(edges, np.exp(best.x), degree, c['gamma'], obs[0], obs[-1])
    W, Qm = sol.at(x)
    dQ = Qm - c['Q']
    # Vertical weights: np.gradient spacing of the sample heights. Interior weights equal
    # the trapezoid weights of flux_budget/run.py; the two end weights are twice as large.
    w = np.gradient(x)
    def rel(e, wt): return float(np.sqrt(np.sum(wt * abs(e) ** 2) / np.sum(wt * abs(c['Q']) ** 2)))
    def centered(wt):
        k = np.sum(wt * dQ) / np.sum(wt)
        return rel(dQ - k, wt)
    return dict(success=bool(best.success), values=np.exp(best.x).tolist(),
                test_wind_percent=float(100 * np.sqrt(np.mean(abs(W[test] - obs[test]) ** 2))),
                valid_wind_percent=float(100 * np.sqrt(np.mean(abs(W[valid] - obs[valid]) ** 2))),
                stress_percent=100 * rel(dQ, np.ones_like(w)),
                stress_vertical_percent=100 * rel(dQ, w),
                centered_vertical_percent=100 * centered(w),
                offset_bottom_percent=float(100 * abs(dQ[0]) / abs(c['Q'][0])),
                offset_top_over_bottom_flux_percent=float(100 * abs(dQ[-1]) / abs(c['Q'][0])),
                tail=float(sol.tail), n_train=int(len(train)), n_heights=int(len(x)))


def stress_heights(c):
    """Lowest retained height, and the heights nearest y/delta_tau = 0.1 and 0.5."""
    return {'lowest': 0,
            'y/dtau=0.1': int(np.argmin(abs(c['zd'] - .1))),
            'y/dtau=0.5': int(np.argmin(abs(c['zd'] - .5)))}


def run_case(name):
    out = {'case': name, 'D1': [], 'D2': []}
    c = load_case(name)
    base = fit(c); base.update(experiment='wind only'); out['D1'].append(base)
    print(name, 'wind only', f"{base['test_wind_percent']:.3f}", f"{base['stress_percent']:.2f}", flush=True)
    for label, i in stress_heights(c).items():
        r = fit(c, stress_index=i); r.update(experiment='wind + stress at ' + label,
                                             stress_height_y_over_dtau=float(c['zd'][i]))
        out['D1'].append(r)
        print(name, label, f"{r['test_wind_percent']:.3f}", f"{r['stress_percent']:.2f}", flush=True)
    for zmin in (.01, .02, .05, .1):
        cz = load_case(name, zmin=zmin)
        r = fit(cz); r.update(zmin=zmin, lowest_y_over_dtau=float(cz['zd'][0]))
        out['D2'].append(r)
        print(name, 'zmin', zmin, f"{r['test_wind_percent']:.3f}", f"{r['stress_percent']:.2f}",
              f"offset {r['offset_bottom_percent']:.1f}", flush=True)
    (HERE / f'{name}.json').write_text(json.dumps(out, indent=2))
    return out


if __name__ == '__main__':
    names = sys.argv[1:] or CASES
    for n in names:
        run_case(n)
