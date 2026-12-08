"""Sample the wall-resolved viscosity family under W and F constraints.

The six log-viscosity modes retain no-slip-wall damping and positivity. All
samples are conditional on the proposal, model, boundaries and finite grid;
they are not draws from an atmospheric uncertainty distribution. Both the
friction velocity and viscosity amplitude are constrained self-consistently.
"""
import argparse
import json
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import root

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'experiments'))
from model import Experiment, forward, profile

def gradients(exp):
    h = 2e-5
    eye = np.eye(6)
    def constraints_F(a):
        d = exp.evaluate(np.r_[exp.A0, a])
        dq = d['q'][0]-exp.q0
        return np.array([d['integral'], dq.real, dq.imag])
    def integral_W(a):
        a0 = exp.self_A(a)
        return exp.evaluate(np.r_[a0, a])['integral']
    jf = np.column_stack([(constraints_F(h*e)-constraints_F(-h*e))/(2*h) for e in eye])
    jw = np.array([(integral_W(h*e)-integral_W(-h*e))/(2*h) for e in eye])[None, :]
    return jw, jf

def geometry(j):
    z = null_space(j)
    m = j.T @ np.linalg.inv(j @ j.T)
    return z, m

def worker(task):
    mode, count, seed, level, radius, attempt_factor, kmax = task
    exp = Experiment(level=level)
    jw, jf = gradients(exp)
    j = jw if mode == 'W' else jf
    z, m = geometry(j)
    rng = np.random.default_rng(seed)
    accepted, attempts, rejects = [], 0, {'root': 0, 'bounds': 0, 'wind': 0}
    start = time.perf_counter()
    while len(accepted) < count and attempts < attempt_factor*count:
        attempts += 1
        direction = rng.normal(size=z.shape[1])
        direction /= np.linalg.norm(direction)
        a0 = z @ (radius * rng.random()**(1/z.shape[1]) * direction)
        def equations(y):
            if mode == 'W':
                A, t = y[0], y[1:]
            else:
                A, t = exp.A0, y
            a = a0 + m @ t
            try:
                d = exp.evaluate(np.r_[A, a])
                if mode == 'W':
                    return np.array([d['self'], d['integral']])
                dq = d['q'][0]-exp.q0
                return np.array([d['integral'], dq.real, dq.imag])
            except (FloatingPointError, AssertionError, OverflowError, ValueError):
                return np.full(2 if mode == 'W' else 3, 1e6)
        guess = np.r_[exp.A0, 0.] if mode == 'W' else np.zeros(3)
        sol = root(equations, guess, tol=1e-9)
        if not sol.success or np.linalg.norm(equations(sol.x)) > 1e-8:
            rejects['root'] += 1
            continue
        A, t = (sol.x[0], sol.x[1:]) if mode == 'W' else (exp.A0, sol.x)
        a = a0 + m @ t
        d = exp.evaluate(np.r_[A, a])
        # Same 1e-5 sampled-grid margin used in the local optimization.
        if not (d['l2'] <= .1 and d['h1'] <= .5 and np.max(d['k']) <= kmax-1e-5 and A > 0):
            rejects['bounds'] += 1
            continue
        if mode == 'W' and d['wind_rms'] > .0098:
            rejects['wind'] += 1
            continue
        accepted.append(np.r_[A, a])
    return {'seed': seed, 'mode': mode, 'requested': count, 'accepted': np.asarray(accepted).reshape(-1, 7),
            'attempts': attempts, 'rejects': rejects, 'seconds': time.perf_counter()-start}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mode', choices=['W','F'], required=True)
    parser.add_argument('--count', type=int, default=100)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--level', type=int, default=2)
    parser.add_argument('--radius', type=float, default=.15)
    parser.add_argument('--kmax', type=float, default=2.)
    parser.add_argument('--max-attempt-factor', type=int, default=100)
    parser.add_argument('--seed', type=int, default=20261207)
    parser.add_argument('--output', default='pilot')
    args = parser.parse_args()
    n = args.count // args.workers
    counts = [n + (i < args.count % args.workers) for i in range(args.workers)]
    tasks = [(args.mode, counts[i], args.seed+i, args.level, args.radius, args.max_attempt_factor,args.kmax)
             for i in range(args.workers) if counts[i]]
    t = time.perf_counter()
    if args.workers == 1:
        results = [worker(tasks[0])]
    else:
        with mp.get_context('spawn').Pool(args.workers) as pool:
            results = pool.map(worker, tasks)
    coeffs = np.concatenate([r['accepted'] for r in results])
    exp = Experiment(level=args.level)
    observations = []
    for v in coeffs:
        d = exp.evaluate(v)
        observations.append([d['wind_rms'], abs(d['q'][0]), np.degrees(d['veer']-exp.veer0), d['integral'], d['l2'], d['h1'], d['self'], np.max(d['k']), abs(d['q'][0]-exp.q0)])
    obs = np.asarray(observations).reshape(-1, 9)
    prefix = HERE/args.output
    np.savez_compressed(str(prefix)+'.npz', coefficients=coeffs, metrics=obs,
                        metric_names=np.array(['wind_rms','wall_flux','veer_change_deg','integral','l2','h1','self','kmax','fixed_flux_residual']))
    info = {'mode': args.mode, 'requested': args.count, 'accepted': len(coeffs), 'level': args.level, 'radius': args.radius,'kmax':args.kmax,
            'base_seed': args.seed, 'worker_seeds': [r['seed'] for r in results],
            'workers': args.workers, 'attempts': sum(r['attempts'] for r in results),
            'rejects': {k: sum(r['rejects'][k] for r in results) for k in ['root','bounds','wind']},
            'total_seconds': time.perf_counter()-t, 'worker_seconds': [r['seconds'] for r in results],
            'A0': exp.A0, 'q0': [exp.q0.real, exp.q0.imag],
            'percentiles_metric_0_5_50_95_100': np.percentile(obs, [0,5,50,95,100], axis=0).tolist() if len(obs) else [],
            'note': 'conditional proposal-induced sample; neither a probability distribution nor a global bound'}
    Path(str(prefix)+'.json').write_text(json.dumps(info, indent=2)+'\n')
    print(json.dumps(info, indent=2), flush=True)
    if len(coeffs) != args.count: raise SystemExit('not enough accepted proposals')

if __name__ == '__main__': main()
