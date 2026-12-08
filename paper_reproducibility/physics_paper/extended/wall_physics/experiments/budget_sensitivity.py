"""H1 budget and K upper-bound sensitivity at fixed wind observation settings."""
import argparse,json
from model import Experiment, APLUS
from optimize import optimize
CASES=[('h1_0.25',.25,2.),('reference',.5,2.),('h1_1.0',1.,2.),('kmax_1.5',.5,1.5),('kmax_2.5',.5,2.5)]

def main():
 p=argparse.ArgumentParser();p.add_argument('--level',type=int,default=2);p.add_argument('--starts',type=int,default=3);p.add_argument('--output',default='budget_sensitivity.json');args=p.parse_args()
 out={'level':args.level,'wall_Aplus':APLUS,'cases':{}}
 for name,h1,kmax in CASES:
  e=Experiment(args.level)
  data={'h1_budget':h1,'max_k':kmax}
  for kind in ['W','F']:
   for sign in [1,-1]: data[kind+('_min' if sign==1 else '_max')]=optimize(e,kind,sign,args.starts,h1,kmax)
  out['cases'][name]=data
  with open(args.output,'w') as f:json.dump(out,f,indent=2)
  print('CASE',name,'DONE',flush=True)
if __name__=='__main__':main()
