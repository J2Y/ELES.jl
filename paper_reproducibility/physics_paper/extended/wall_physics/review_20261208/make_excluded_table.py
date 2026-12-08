"""Generate the held-out-stress score table from the saved independent check."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
data = json.loads((HERE / 'excluded_stress_score.json').read_text())
labels = {
    'Ek10re08k_rev1': '8k', 'Ek10re08kw_rev1': '8k wide',
    'Ek10re13k': '13k', 'Ek10re18k': '18k',
    'Ek10re30k': '30k', 'Ek10re65k': '65k',
}
rows = [r'\begin{tabular}{lrrr}\toprule',
        r'Case & Scored heights & Wind only & Wind + one stress\\\midrule']
for case in data['cases']:
    scores = case['scores']
    a = scores['wind_only']['excluding_observed_height_percent']
    b = scores['wind_plus_lowest_stress']['excluding_observed_height_percent']
    rows.append(f"{labels[case['case']]} & {case['scored_heights_excluding_observation']} & {a:.2f} & {b:.2f}\\\\")
rows.append(r'\bottomrule\end{tabular}')
(HERE / 'table_excluded_stress.tex').write_text('\n'.join(rows) + '\n')
