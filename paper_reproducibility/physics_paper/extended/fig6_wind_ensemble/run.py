"""Generate a reproducible wind-conditioned Figure 6 ensemble.

Run from any directory: OPENBLAS_NUM_THREADS=1 python run.py REPO_ROOT OUTPUT_DIR
The accepted draws are conditional on this proposal and fixed design threshold;
they are not samples from a posterior or an estimate of confidence coverage.
"""
import json
import os
from pathlib import Path
import sys
from multiprocessing import Pool

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np
from scipy.integrate import solve_ivp

ROOT, OUT = map(Path, sys.argv[1:3])
sys.path.insert(0, str(ROOT / 'p1/code_v2'))
from dns_examples_v2 import LayerSolution

CASE = 'Ek10re08k_rev1'
SEED = 20261204
TARGET = 10000
BATCH = 10000
SIGMA = .25
TOLERANCE = .015
LOWER, UPPER = 1 / 8000, .05
D = np.genfromtxt(ROOT / 'p1/data_v2' / (CASE + '.csv'), delimiter=',', names=True)
X, Z = D['y_over_h'], D['y_over_delta']
U = D['U_over_G'] + 1j * D['V_over_G']
Q = D['Qx_over_G2'] + 1j * D['Qy_over_G2']
ROWS = json.loads((ROOT / 'p1/results_v2/reynolds_sweep_v2.json').read_text())['rows']
FIT = next(r for r in ROWS if r['case'] == CASE and r['degree'] == 1 and r['layers'] == 6)
EDGES, BASE = np.asarray(FIT['edges']), np.asarray(FIT['values'])
INNER = np.arange(1, len(X) - 1)
TRAIN = INNER[INNER % 2 == 0]
TEST = INNER[INNER % 4 == 3]

def evaluate(v):
    if np.any((v < LOWER) | (v > UPPER)):
        return None
    s = LayerSolution(EDGES, v, .1j, U[0] - 1, U[-1] - 1)
    w, q = s.at(X)
    u = w + 1
    err = float(np.sqrt(np.mean(abs(u[TRAIN] - U[TRAIN]) ** 2)))
    if err > TOLERANCE:
        return None
    return (v, u, q, err, float(np.sqrt(np.mean(abs(u[TEST] - U[TEST]) ** 2))),
            float(np.linalg.norm(q - Q) / np.linalg.norm(Q)),
            max(s.linear_residual, s.jump_value, s.jump_flux), s.tail)

def independent(v):
    """Segmented direct integration of wind and flux, independent of recurrence."""
    def propagate(initial):
        state = np.array(initial, dtype=complex)
        out = np.empty((len(X), 2), dtype=complex)
        out[0] = state
        for lo, hi, kl, kh in zip(EDGES[:-1], EDGES[1:], v[:-1], v[1:]):
            def rhs(z, y):
                k = kl + (kh - kl) * (z - lo) / (hi - lo)
                return np.array([y[1] / k, .1j * y[0]])
            s = solve_ivp(rhs, (lo, hi), state, method='DOP853',
                          rtol=2e-12, atol=2e-13, dense_output=True)
            if not s.success:
                raise RuntimeError(s.message)
            mask = (X > lo) & (X <= hi + 1e-14)
            out[mask] = s.sol(np.minimum(X[mask], hi)).T
            state = s.y[:, -1]
        return out
    a = propagate([U[0] - 1, 0])
    b = propagate([0, 1])
    q0 = (U[-1] - 1 - a[-1, 0]) / b[-1, 0]
    y = a + q0 * b
    return 1 + y[:, 0], y[:, 1]

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    accepted = []
    total_proposed = 0
    with Pool(processes=8) as pool:
        while len(accepted) < TARGET:
            proposal = np.exp(np.log(BASE)[None, :] + rng.normal(0, SIGMA, (BATCH, len(BASE))))
            for result in pool.imap(evaluate, proposal, chunksize=32):
                total_proposed += 1
                if result is not None:
                    accepted.append(result)
                    if len(accepted) == TARGET:
                        break
            print('accepted', len(accepted), 'proposals consumed', total_proposed, flush=True)
    values, wind, stress = (np.asarray([r[i] for r in accepted]) for i in range(3))
    tr, te, se, residual, tail = (np.asarray([r[i] for r in accepted]) for i in range(3, 8))
    # Sample tails and center of all three diagnostics as well as node extremes.
    check_ids = set()
    for metric in [tr, te, se, *values.T]:
        order = np.argsort(metric)
        for fraction in (.01, .1, .5, .9, .99):
            check_ids.add(int(order[round(fraction * (TARGET - 1))]))
    checks = []
    for i in sorted(check_ids):
        wu, wq = independent(values[i])
        checks.append(dict(index=i, max_wind_abs=float(np.max(abs(wu - wind[i]))),
                           max_flux_abs=float(np.max(abs(wq - stress[i])))))
    assert max(c['max_wind_abs'] for c in checks) < 1e-8
    assert max(c['max_flux_abs'] for c in checks) < 1e-9
    assert np.all(tr <= TOLERANCE) and np.all(values >= LOWER) and np.all(values <= UPPER)
    np.savez_compressed(OUT / 'samples.npz', values=values, wind=wind, stress=stress,
                        x=X, z=Z, edges=EDGES, baseline=BASE, train_error=tr,
                        test_error=te, stress_relative_error=se)
    p = lambda v: np.percentile(v, [5, 50, 95], axis=0).tolist()
    np.savez_compressed(OUT / 'percentiles.npz', levels=np.array([5, 50, 95]),
                        values=np.percentile(values, [5, 50, 95], axis=0),
                        wind_real=np.percentile(wind.real, [5, 50, 95], axis=0),
                        wind_imag=np.percentile(wind.imag, [5, 50, 95], axis=0),
                        stress_real=np.percentile(stress.real, [5, 50, 95], axis=0),
                        stress_imag=np.percentile(stress.imag, [5, 50, 95], axis=0))
    metadata = dict(case=CASE, seed=SEED, count_accepted=TARGET,
                    proposals_consumed=total_proposed, batch_size=BATCH, workers=8,
                    coefficient_bounds=[LOWER, UPPER], log_sigma=SIGMA,
                    tolerance_wind_rms_over_G=TOLERANCE,
                    training_indices=TRAIN.tolist(), test_indices=TEST.tolist(),
                    wind_train_rms_over_G_5_50_95=p(tr),
                    wind_test_rms_over_G_5_50_95=p(te),
                    stress_relative_error_5_50_95=p(se),
                    maximum_matching_residual=float(np.max(residual)),
                    maximum_series_tail=float(np.max(tail)),
                    independent_checks=checks,
                    method='Seven independent normal perturbations of baseline log-viscosity with standard deviation 0.25; reject out-of-bounds nodes and complex wind training RMS > 0.015 G. Draws consumed in seed order. DNS stress never enters the acceptance criterion. DNS winds imposed at both retained-domain endpoints; lower endpoint is above the surface. Pointwise 5–95 percentiles depend on the proposal and threshold and are not posterior or confidence intervals.')
    (OUT / 'metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(json.dumps({k:v for k,v in metadata.items() if k != 'independent_checks'}, indent=2), flush=True)
    print('independent checks', len(checks), 'max wind', max(c['max_wind_abs'] for c in checks),
          'max flux', max(c['max_flux_abs'] for c in checks), flush=True)

if __name__ == '__main__':
    main()
