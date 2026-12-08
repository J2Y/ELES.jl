"""Benchmark self-consistent forward solves; no physical ensemble is produced.

The illustrative coefficient family matches the positive, damped profile under
development in wall_physics/experiments. Runs here estimate cost only: the
random test vectors are not constrained, calibrated, or manuscript results.
"""
import sys
import time
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'solver_verify'))
from check import grid, layered, DELTA

G, KREF, NU, KAPPA, APLUS = 10., 5., 1.5e-5, .4, 26.
N = int(sys.argv[1]) if len(sys.argv) > 1 else 384
COUNT = int(sys.argv[2]) if len(sys.argv) > 2 else 100
nodes = grid(N)
heights = np.array([0., .5, .75, 1., 1.5, 2., 4.])
freq = np.arange(1, 7) * np.pi / 4
basis = np.sin(np.outer(nodes, freq))
outer = nodes * np.exp(-1.4 * nodes)
last_calls = []

def profile(ustar, a):
    damp = -np.expm1(-ustar * DELTA * nodes / (APLUS * NU))
    return NU / KREF + (KAPPA * ustar * DELTA / KREF) * outer * damp**2 * np.exp(basis @ a)

def calculate(a):
    count = 0
    def residual(ustar):
        nonlocal count
        count += 1
        _, _, q = layered(nodes, profile(ustar, a), heights)
        return ustar**2 - (G * KREF / DELTA) * abs(q)
    u = brentq(residual, .01, .8, xtol=1e-10)
    last_calls.append(count)
    return u

rng = np.random.default_rng(7736)
start = time.perf_counter()
for _ in range(COUNT):
    calculate(rng.normal(0., .02, 6))
elapsed = time.perf_counter() - start
print('diagnostic samples:', COUNT, 'layers:', N)
print('wall seconds:', round(elapsed, 3), 'milliseconds per sample:', round(1000*elapsed/COUNT, 3))
print('root forward calls mean:', np.mean(last_calls), 'max:', max(last_calls))
