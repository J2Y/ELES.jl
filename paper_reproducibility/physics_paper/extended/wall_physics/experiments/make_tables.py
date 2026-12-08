from pathlib import Path
import json
P=Path(__file__).resolve().parent
j=lambda x:json.loads((P/x).read_text())
ref=j('results_1600.json'); prec=j('precision_confirm.json'); sens=j('sensitivity.json'); bud=j('budget_sensitivity.json')

def rng(d):
 a=d['min']['best'];b=d['max']['best'];return f"${a['flux_change_percent']:+.2f}$ & ${b['flux_change_percent']:+.2f}$"
rows=[]
for name,lab in [('lower','Lower, $x=0.25$--$1$'),('reference','Reference, $x=0.5$--$2$'),('upper','Upper, $x=1.5$--$3$')]:
 rows.append(f"{lab} & $0.001$ & 1600 & {rng(prec['cases'][name])} " + r'\\')
for name,lab in [('lower','Lower, $x=0.25$--$1$'),('reference','Reference, $x=0.5$--$2$'),('upper','Upper, $x=1.5$--$3$')]:
 rows.append(f"{lab} & $0.01$ & 800 & {rng(sens['cases'][name])} " + r'\\')
(P/'table_observation.tex').write_text('\n'.join(rows)+'\n')
rows=[]
for name,label in [('h1_0.25','$0.25$ & $2.0$'),('reference','$0.5$ & $2.0$'),('h1_1.0','$1.0$ & $2.0$'),('kmax_1.5','$0.5$ & $1.5$'),('kmax_2.5','$0.5$ & $2.5$')]:
 d=bud['cases'][name];v=[d[k]['best'] for k in ['W_min','W_max','F_min','F_max']]
 rows.append(label+' & '+' & '.join([f"${v[i]['flux_change_percent']:+.2f}$" if i<2 else f"${v[i]['veer_change_deg']:+.3f}$" for i in range(4)])+r' \\')
(P/'table_budget.tex').write_text('\n'.join(rows)+'\n')
print('wrote table_observation.tex and table_budget.tex')
