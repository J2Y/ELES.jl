"""1600-layer rerun of the 0.001 wind-RMS cases, with discretization margin."""
import argparse,json
from model import Experiment, APLUS
from optimize import optimize
H={'lower':[.25,.5,.75,1.], 'reference':[.5,1.,1.5,2.], 'upper':[1.5,2.,2.5,3.]}

def main():
 p=argparse.ArgumentParser();p.add_argument('--level',type=int,default=4);p.add_argument('--starts',type=int,default=3);p.add_argument('--output',default='precision_confirm.json');args=p.parse_args()
 out={'level':args.level,'wall_Aplus':APLUS,'max_k':2.0,'h1_budget':.5,'actual_tolerance':.001,'enforced_tolerance':.000995,'cases':{}}
 for name,h in H.items():
  e=Experiment(args.level,tuple(h),.000995)
  out['cases'][name]={'heights':h,'tolerance':.000995,'min':optimize(e,'W',1,args.starts),'max':optimize(e,'W',-1,args.starts)}
  with open(args.output,'w') as f:json.dump(out,f,indent=2)
  print('CASE',name,'DONE',flush=True)
if __name__=='__main__':main()
