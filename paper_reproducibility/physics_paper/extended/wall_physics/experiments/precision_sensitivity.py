"""How tighter wind tolerances interact with observation heights."""
import argparse,json
from model import Experiment, APLUS
from optimize import optimize
H={'lower':[.25,.5,.75,1.], 'reference':[.5,1.,1.5,2.], 'upper':[1.5,2.,2.5,3.]}

def main():
 p=argparse.ArgumentParser();p.add_argument('--level',type=int,default=2);p.add_argument('--starts',type=int,default=3);p.add_argument('--output',default='precision_sensitivity.json');args=p.parse_args()
 out={'level':args.level,'wall_Aplus':APLUS,'max_k':2.0,'h1_budget':.5,'cases':{}}
 for tol in [.001,.002,.003]:
  for name,h in H.items():
   e=Experiment(args.level,tuple(h),tol);label=f'{name}_{tol:.3f}'
   out['cases'][label]={'heights':h,'tolerance':tol,'min':optimize(e,'W',1,args.starts),'max':optimize(e,'W',-1,args.starts)}
   with open(args.output,'w') as f:json.dump(out,f,indent=2)
   print('CASE',label,'DONE',flush=True)
if __name__=='__main__':main()
