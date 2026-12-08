"""One-at-a-time wind-constraint sensitivity for physically regularized wall model."""
import argparse,json
from model import Experiment, APLUS
from optimize import optimize

CASES=[('reference',[.5,1.,1.5,2.],.01),('tolerance_0.005',[.5,1.,1.5,2.],.005),('tolerance_0.02',[.5,1.,1.5,2.],.02),('two',[.75,1.5],.01),('eight',[.25,.5,.75,1.,1.25,1.5,1.75,2.],.01),('lower',[.25,.5,.75,1.],.01),('upper',[1.5,2.,2.5,3.],.01)]

def main():
 p=argparse.ArgumentParser();p.add_argument('--level',type=int,default=2);p.add_argument('--starts',type=int,default=2);p.add_argument('--output',default='sensitivity.json');args=p.parse_args()
 out={'level':args.level,'wall_Aplus':APLUS,'max_k':2.0,'h1_budget':.5,'cases':{}}
 for name,h,t in CASES:
  e=Experiment(args.level,tuple(h),t)
  data={'heights':h,'tolerance':t,'A0':e.A0,'min':optimize(e,'W',1,args.starts),'max':optimize(e,'W',-1,args.starts)}
  out['cases'][name]=data
  with open(args.output,'w') as f:json.dump(out,f,indent=2)
  print('CASE',name,'DONE',flush=True)
if __name__=='__main__':main()
