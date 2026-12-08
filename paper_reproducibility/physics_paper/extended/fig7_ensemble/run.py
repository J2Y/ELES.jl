"""Reproduce the Figure 7 budget for the existing wind-constrained ensemble.

No sampling or fitting is performed here. All arrays are dimensionless; the
plot alone may multiply the stress-like quantities by 1000.
"""
from pathlib import Path
import json
import os
import shutil
import sys
import tempfile

import numpy as np
from scipy.interpolate import PchipInterpolator

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / 'p1/code_v2'))
from dns_examples_v2 import LayerSolution

C = 0.1j
quantiles = np.array([5, 50, 95])
case = 'Ek10re08k_rev1'
src = HERE.parent / 'fig6_wind_ensemble'
d = np.genfromtxt(ROOT / 'p1/data_v2' / f'{case}.csv', names=True, delimiter=',')
x, z = d['y_over_h'], d['y_over_delta']
wd = d['U_over_G'] - 1 + 1j * d['V_over_G']
qd = d['Qx_over_G2'] + 1j * d['Qy_over_G2']
with np.load(src / 'samples.npz') as data:
    assert np.array_equal(x, data['x']) and np.array_equal(z, data['z'])
    wm, qm = data['wind'] - 1, data['stress']
    values, edges, baseline = data['values'], data['edges'], data['baseline']
    train_error = data['train_error']
assert wm.shape == qm.shape == (10000, len(x))
meta = json.loads((src / 'metadata.json').read_text())
assert np.all(values >= meta['coefficient_bounds'][0])
assert np.all(values <= meta['coefficient_bounds'][1])
recomputed_train = np.sqrt(np.mean(np.abs(wm[:, meta['training_indices']] - wd[meta['training_indices']])**2, axis=1))
assert np.max(np.abs(recomputed_train - train_error)) < 1e-12
assert np.max(recomputed_train) <= meta['tolerance_wind_rms_over_G'] + 1e-12
assert np.max(np.abs(wm[:, [0, -1]] - wd[[0, -1]])) < 1e-12

def integrate(values):
    """Integrate componentwise PCHIPs for each profile, from x[0]."""
    def part(y):
        anti = PchipInterpolator(x, y, axis=-1).antiderivative()
        return anti(x) - np.expand_dims(anti(x[0]), -1)
    return part(values.real) + 1j * part(values.imag)

idns = integrate(wd)
imodel = integrate(wm)
for index in (0, len(wm)//2, len(wm)-1):
    assert np.max(np.abs(imodel[index] - integrate(wm[index]))) < 1e-14
error = qm - qd
offset = np.broadcast_to(error[:, :1], error.shape)
wind = C * (imodel - idns)
dns_term = -(qd - qd[0] - C * idns)
model_residual = qm - qm[:, :1] - C * imodel
total = offset + wind + dns_term + model_residual
identity_max = np.max(np.abs(error - total))
assert identity_max < 1e-14

sol = LayerSolution(edges, baseline, C, wd[0], wd[-1])
baseline_wm, baseline_qm = sol.at(x)
baseline_im = integrate(baseline_wm)
baseline_error = baseline_qm - qd
baseline_offset = np.full_like(baseline_error, baseline_error[0])
baseline_wind = C * (baseline_im - idns)
baseline_model_residual = baseline_qm - baseline_qm[0] - C * baseline_im
assert np.max(np.abs(baseline_error - (baseline_offset + baseline_wind + dns_term + baseline_model_residual))) < 1e-14

profiles = dict(error=error, offset=offset, wind=wind, model_residual=model_residual)
percentile_data = dict(x=x, z=z, quantiles=quantiles, dns_term=dns_term,
    baseline_error=baseline_error, baseline_offset=baseline_offset,
    baseline_wind=baseline_wind, baseline_model_residual=baseline_model_residual)
for name, arr in profiles.items():
    for component in ('real', 'imag'):
        p = np.percentile(getattr(arr, component), quantiles, axis=0)
        assert np.all(p[0] <= p[1]) and np.all(p[1] <= p[2])
        percentile_data[f'{name}_{component}'] = p
np.savez_compressed(HERE / 'percentiles.npz', **percentile_data)
# Stage the large archive locally before copying it to cloud-synchronized storage.
with tempfile.TemporaryDirectory(prefix='ekman-fig7-') as scratch:
    staged = Path(scratch) / 'derived_samples.npz'
    np.savez_compressed(staged, x=x, z=z, dns_term=dns_term, **profiles)
    destination = HERE / 'derived_samples.tmp.npz'
    shutil.copyfile(staged, destination)
    os.replace(destination, HERE / 'derived_samples.npz')

# Height-integral weights match flux_budget/run.py; each vertical projection
# is signed, may exceed one, and the four projections sum to one per profile.
weights = np.empty_like(x)
weights[0], weights[-1] = (x[1] - x[0])/2, (x[-1] - x[-2])/2
weights[1:-1] = (x[2:] - x[:-2])/2
inner = lambda a, b: np.real(np.sum(weights * np.conj(a) * b, axis=-1))
norm = lambda a: np.sqrt(inner(a, a))
error_sq = inner(error, error)
relative = norm(error)/norm(qd)
best_constant = np.sum(weights * error, axis=-1)/np.sum(weights)
centered = norm(error - best_constant[:, None])/norm(qd)
terms = [offset, wind, np.broadcast_to(dns_term, error.shape), model_residual]
projections = np.stack([inner(error, term)/error_sq for term in terms], axis=-1)
assert np.max(np.abs(np.sum(projections, axis=-1) - 1)) < 1e-12
model_quadrature = norm(model_residual)/norm(qd)
original = json.loads((HERE.parent / 'flux_budget/summary.json').read_text())[0]
assert original['case'] == case
assert abs(norm(baseline_error)/norm(qd) - original['vertical']['error_relative']) < 1e-12
assert abs(norm(baseline_error-np.sum(weights*baseline_error)/np.sum(weights))/norm(qd) - original['vertical']['centered_error_relative']) < 1e-12
percent = lambda v: [float(t) for t in np.percentile(v, quantiles)]
summary = {
    'case': case, 'sample_count': len(error), 'n_heights': len(x),
    'quantiles': quantiles.tolist(),
    'vertical_error_relative_5_50_95': percent(relative),
    'vertical_centered_error_relative_5_50_95': percent(centered),
    'vertical_offset_projection_5_50_95': percent(projections[:, 0]),
    'vertical_wind_projection_5_50_95': percent(projections[:, 1]),
    'vertical_dns_term_projection_5_50_95': percent(projections[:, 2]),
    'vertical_model_residual_projection_5_50_95': percent(projections[:, 3]),
    'model_quadrature_residual_over_dns_norm_5_50_95': percent(model_quadrature),
    'model_quadrature_residual_over_dns_norm_max': float(np.max(model_quadrature)),
    'maximum_budget_identity_residual': float(identity_max),
    'maximum_projection_sum_error': float(np.max(np.abs(np.sum(projections, axis=-1)-1))),
    'maximum_train_error_recomputation_difference': float(np.max(np.abs(recomputed_train-train_error))),
    'max_training_error': float(np.max(recomputed_train)),
    'baseline_vertical_error_relative': float(norm(baseline_error)/norm(qd)),
    'baseline_vertical_centered_error_relative': float(norm(baseline_error-np.sum(weights*baseline_error)/np.sum(weights))/norm(qd)),
    'independent_forward_checks_count': len(meta['independent_checks']),
    'independent_forward_max_wind_abs': max(c['max_wind_abs'] for c in meta['independent_checks']),
    'independent_forward_max_flux_abs': max(c['max_flux_abs'] for c in meta['independent_checks']),
    'interpretation': 'Percentiles are pointwise descriptive summaries of this selected proposal ensemble, not posterior, confidence, or simultaneous bounds. Percentiles of terms do not sum to the percentile of their sum. Centering is an a posteriori diagnostic, not a corrected solution.'}
(HERE / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2))
