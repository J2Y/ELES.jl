"""Check first accepted case per worker against a proposed historical seed.

This tests the hypothesis for both archived 16-worker samples. It does not
reproduce all 10,000 accepted cases or assert a previously unrecorded seed.
"""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parent
ENSEMBLE = HERE.parent / 'ensemble'
SEED = 20261207
WORKERS = 16

def main():
    env = os.environ.copy()
    env['OPENBLAS_NUM_THREADS'] = '1'
    env['OMP_NUM_THREADS'] = '1'
    report = {'proposed_base_seed': SEED, 'workers': WORKERS,
              'comparison': 'first accepted coefficient vector from each worker; 625 cases per saved worker',
              'qualification': 'consistent with the proposed seed; neither recorded original metadata nor an all-case reproduction',
              'modes': {}}
    with tempfile.TemporaryDirectory(prefix='wall-seed-review-') as tmp:
        for mode in ('W', 'F'):
            prefix = Path(tmp) / mode
            command = ['python3', str(ENSEMBLE/'run.py'), '--mode', mode,
                       '--count', str(WORKERS), '--workers', str(WORKERS),
                       '--level', '2', '--radius', '0.3', '--kmax', '2',
                       '--seed', str(SEED), '--output', str(prefix)]
            subprocess.run(command, env=env, stdout=subprocess.DEVNULL, check=True)
            generated = np.load(str(prefix) + '.npz')['coefficients']
            saved_path = ENSEMBLE / f'sample_{mode}.npz'
            saved = np.load(saved_path)['coefficients']
            first_per_worker = saved[::625]
            differences = np.max(np.abs(generated - first_per_worker), axis=1)
            report['modes'][mode] = {
                'saved_count': int(len(saved)), 'workers_compared': int(len(generated)),
                'per_worker_max_abs_difference': differences.tolist(),
                'overall_max_abs_difference': float(differences.max()),
                'all_match_at_1e-9': bool(np.all(differences < 1e-9)),
                'saved_sha256': hashlib.sha256(saved_path.read_bytes()).hexdigest(),
            }
    (HERE/'seed_reconstruction_check.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))

if __name__ == '__main__':
    main()
