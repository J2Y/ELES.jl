"""Evaluate the retained samples and store exact pointwise sample quantiles."""
import argparse
import multiprocessing as mp
import os
import sys
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['OMP_NUM_THREADS'] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'experiments'))
from model import Experiment, forward, profile

X = np.unique(np.r_[0., np.geomspace(1e-9,.02,100), np.linspace(0.,4.,401)])

def batch(task):
    coeffs, level = task
    exp = Experiment(level=level)
    n = len(coeffs)
    k = np.empty((n,len(X)), np.float64)
    w = np.empty((n,len(X)), np.complex128)
    q = np.empty((n,len(X)), np.complex128)
    for i,v in enumerate(coeffs):
        A,a=v[0],v[1:]
        k[i]=profile(X,A,a)
        w[i],q[i]=forward(A,a,exp.grid,X)
    return k,w,q

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--mode',choices=['W','F'],required=True)
    parser.add_argument('--workers',type=int,default=16)
    parser.add_argument('--level',type=int,default=2)
    args=parser.parse_args()
    vals=np.load(HERE/f'sample_{args.mode}.npz')['coefficients']
    if len(vals)!=10000:raise ValueError('expected exactly 10,000 accepted cases')
    tasks=[(v,args.level) for v in np.array_split(vals,args.workers) if len(v)]
    with mp.get_context('spawn').Pool(args.workers) as pool:
        out=pool.map(batch,tasks)
    k=np.concatenate([v[0] for v in out]); w=np.concatenate([v[1] for v in out]); q=np.concatenate([v[2] for v in out]); del out
    exp=Experiment(level=args.level)
    u0,q0=forward(exp.A0,np.zeros(6),exp.grid,X);u0=u0+1
    k0=profile(X,exp.A0,np.zeros(6))
    quant=lambda values: np.percentile(values,[0,5,50,95,100],axis=0)
    u=w+1
    if args.mode=='W':
        quantities={'k':quant(k),'u':quant(u.real),'v':quant(u.imag),'q':quant(abs(q)),
                    'du_pct':quant(100*(u.real-u0.real)),'dv_pct':quant(100*(u.imag-u0.imag)),
                    'dq_pct':quant(100*(abs(q)-abs(q0))/abs(q0[0]))}
    else:
        angle=np.degrees(np.angle(u[:,1:]*np.conj(u0[None,1:])))
        angle_q=np.full((5,len(X)),np.nan);angle_q[:,1:]=quant(angle)
        quantities={'k':quant(k),'speed':quant(abs(u)-abs(u0)),'angle_deg':angle_q,'qdelta':quant(abs(q)-abs(q0))}
    np.savez_compressed(HERE/f'profiles_{args.mode}.npz',x=X,k0=k0,u0=u0,q0=q0,
                        percentiles=np.array([0,5,50,95,100]), **quantities)
    print(f'{args.mode}: {len(vals)} sample profiles, {len(X)} heights; saved exact pointwise sample percentiles',flush=True)

if __name__=='__main__':main()
