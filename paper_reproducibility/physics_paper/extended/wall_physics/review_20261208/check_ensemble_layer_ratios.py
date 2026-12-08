"""Check the endpoint viscosity ratio of every saved W/F layered profile."""
from pathlib import Path
import hashlib
import json
import os
import sys

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np

HERE = Path(__file__).resolve().parent
WALL = HERE.parent
sys.path.insert(0, str(WALL / 'experiments'))
from model import mesh, EPS, APLUS, NU, KAPPA, KR, FREQ

x = mesh(2)
sin_values = np.sin(np.outer(x, FREQ))
results = {}
for mode in ('W', 'F'):
    file = WALL / 'ensemble' / f'sample_{mode}.npz'
    coeffs = np.load(file)['coefficients']
    maximum = 0.0
    min_k = float('inf')
    max_k = 0.0
    for start in range(0, len(coeffs), 100):
        p = coeffs[start:start+100]
        amplitude = p[:, 0, None]
        xv = APLUS * NU * KAPPA / (amplitude * KR)
        damp = -np.expm1(-x[None, :] / xv)
        k = (EPS + amplitude * x[None, :] * np.exp(-1.4*x[None, :]) * damp**2
             * np.exp(p[:, 1:] @ sin_values.T))
        maximum = max(maximum, float(np.max(np.maximum(k[:, 1:]/k[:, :-1],
                                                       k[:, :-1]/k[:, 1:]))))
        min_k = min(min_k, float(np.min(k)))
        max_k = max(max_k, float(np.max(k)))
    results[mode] = {'samples': int(len(coeffs)), 'layers': int(len(x)-1),
                     'max_adjacent_endpoint_ratio': maximum,
                     'min_endpoint_viscosity': min_k, 'max_endpoint_viscosity': max_k,
                     'sample_sha256': hashlib.sha256(file.read_bytes()).hexdigest()}
    assert len(coeffs) == 10000 and maximum < 1.082 and min_k >= EPS
(HERE / 'ensemble_layer_ratios.json').write_text(json.dumps(results, indent=2) + '\n')
print(json.dumps(results, indent=2))
