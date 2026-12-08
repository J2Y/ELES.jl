"""Repeat reference experiments with stress-free q(4)=0 instead of W(4)=0."""
import argparse,ctypes,json
import numpy as np
import model
from optimize import optimize
p=argparse.ArgumentParser();p.add_argument('--level',type=int,default=2);p.add_argument('--starts',type=int,default=3);p.add_argument('--output',default='top_boundary.json');args=p.parse_args()
model.LIB=ctypes.CDLL(str(model.HERE/'forward_top.so'));model.LIB.solve_profile.argtypes=[model.P,model.P,ctypes.c_int,model.P,ctypes.c_int,model.P]
e=model.Experiment(args.level)
w,q=model.forward(e.A0,np.zeros(6),e.grid,[0.,4.])
out={'boundary':'q(L)=0','level':args.level,'wall_Aplus':model.APLUS,'max_k':2.0,'h1_budget':.5,'baseline':{'A':e.A0,'q0':[q[0].real,q[0].imag],'qtop':[q[-1].real,q[-1].imag],'Wtop':[w[-1].real,w[-1].imag],'ustar':e.A0*model.KR/(model.KAPPA*model.DELTA),'veer_deg':np.degrees(e.veer0)},'searches':{}}
for kind in ['W','F']:
 for sign in [1,-1]:
  name=kind+('_min' if sign==1 else '_max');out['searches'][name]=optimize(e,kind,sign,args.starts)
  with open(args.output,'w') as f:json.dump(out,f,indent=2)
