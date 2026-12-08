"""Write the two LaTeX tables for the flux-observation (D1) and lower-boundary (D2) experiments."""
import json
from pathlib import Path
H = Path(__file__).resolve().parent
CASES = [('Ek10re08k_rev1','8k'),('Ek10re08kw_rev1','8k wide'),('Ek10re13k','13k'),
         ('Ek10re18k','18k'),('Ek10re30k','30k'),('Ek10re65k','65k')]
d1 = [r'\begin{tabular}{lrrrrrrrr}\toprule',
      r' & \multicolumn{2}{c}{Winds only} & \multicolumn{2}{c}{+ stress at $\eta_a$} & \multicolumn{2}{c}{+ at $0.1\delta_\tau$} & \multicolumn{2}{c}{+ at $0.5\delta_\tau$}\\',
      r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}',
      r'Case & wind & stress & wind & stress & wind & stress & wind & stress\\\midrule']
d2 = [r'\begin{tabular}{lrrrrrrrr}\toprule',
      r' & \multicolumn{4}{c}{Stress error (\%)} & \multicolumn{4}{c}{Held-out wind RMS (\% of $G$)}\\',
      r'\cmidrule(lr){2-5}\cmidrule(lr){6-9}',
      r'Case & $0.01$ & $0.02$ & $0.05$ & $0.10$ & $0.01$ & $0.02$ & $0.05$ & $0.10$\\\midrule']
for stem, lab in CASES:
    r = json.loads((H / f'{stem}.json').read_text())
    a = r['D1']; assert all(x['success'] for x in a + r['D2'])
    d1.append(lab + ' & ' + ' & '.join(f"{x['test_wind_percent']:.2f} & {x['stress_percent']:.1f}" for x in a) + r'\\')
    b = r['D2']
    d2.append(lab + ' & ' + ' & '.join(f"{x['stress_percent']:.1f}" for x in b) + ' & '
              + ' & '.join(f"{x['test_wind_percent']:.2f}" for x in b) + r'\\')
for t in (d1, d2): t.append(r'\bottomrule\end{tabular}')
(H / 'table_D1.tex').write_text('\n'.join(d1) + '\n')
(H / 'table_D2.tex').write_text('\n'.join(d2) + '\n')
print('\n'.join(d1)); print('\n'.join(d2))
