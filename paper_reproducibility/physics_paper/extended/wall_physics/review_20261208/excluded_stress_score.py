"""Score stored DNS reconstructions excluding the fitted stress observation.

Run from any directory: python3 path/to/excluded_stress_score.py
This performs no fit and only writes excluded_stress_score.json beside itself.
"""
import importlib.util
import json
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/ekman-physics-mpl")
import numpy as np

HERE = Path(__file__).resolve().parent
EXTENDED = HERE.parents[1]
source = EXTENDED / "flux_obs" / "run.py"
spec = importlib.util.spec_from_file_location("flux_obs_review_source", source)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def relative_error(model, dns, mask):
    """Equal-height-weighted complex-vector norm, percent of DNS norm."""
    return float(100 * np.linalg.norm((model - dns)[mask]) / np.linalg.norm(dns[mask]))


rows = []
for name in module.CASES:
    case = module.load_case(name)
    saved = json.loads((source.parent / (name + ".json")).read_text())
    wind_only, wind_plus_stress = saved["D1"][:2]
    assert wind_only["experiment"] == "wind only"
    assert wind_plus_stress["experiment"] == "wind + stress at lowest"
    x = case["x"]
    assert wind_only["n_heights"] == wind_plus_stress["n_heights"] == len(x)
    assert np.isclose(case["zd"][0], wind_plus_stress["stress_height_y_over_dtau"])
    edges = np.geomspace(x[0], x[-1], 7)
    retained = np.ones(len(x), dtype=bool)
    held_out = retained.copy()
    held_out[0] = False
    scores = {}
    for key, row in (("wind_only", wind_only), ("wind_plus_lowest_stress", wind_plus_stress)):
        assert row["success"] and len(row["values"]) == 7
        sol = module.PolynomialLayers(edges, np.array(row["values"]), 1,
                                      case["gamma"], case["W"][0], case["W"][-1])
        _, q_model = sol.at(x)
        included = relative_error(q_model, case["Q"], retained)
        excluded = relative_error(q_model, case["Q"], held_out)
        assert abs(included - row["stress_percent"]) < 1e-6, (name, key, included, row["stress_percent"])
        scores[key] = {"all_heights_percent": included,
                       "excluding_observed_height_percent": excluded,
                       "all_heights_saved_percent": row["stress_percent"],
                       "saved_nodal_k": row["values"]}
    rows.append({"case": name, "Re_g": case["Re"],
                 "observed_stress_index_zero_based": 0,
                 "observed_stress_height_y_over_delta_tau": float(case["zd"][0]),
                 "observed_stress_height_y_over_h": float(x[0]),
                 "retained_heights_total": int(len(x)),
                 "scored_heights_excluding_observation": int(held_out.sum()),
                 "scores": scores})

summary = {}
for key in ("wind_only", "wind_plus_lowest_stress"):
    for metric in ("all_heights_percent", "excluding_observed_height_percent"):
        v = [r["scores"][key][metric] for r in rows]
        summary[key + "_" + metric] = {"min": min(v), "max": max(v)}
out = {
    "metric": "100 * sqrt(sum_j |Q_model(j)-Q_DNS(j)|^2 / sum_j |Q_DNS(j)|^2); equal weights at retained sample heights. Q is the complex total (molecular plus turbulent) momentum flux normalized by G^2. The excluded score uses the same sum with the lowest retained height omitted from numerator and denominator for BOTH reconstructions.",
    "procedure": "Read seven stored positive nodal diffusivities per reconstruction, use the original six geometric linear layers and the original DNS endpoint winds, reconstruct Q and score it. No parameter is estimated or refitted for this check. The wind-plus-stress coefficients were originally fitted using the lowest retained complex DNS stress, with weight 1 relative to the entire normalized wind term. The wind-only coefficients use no stress.",
    "limitations": "Both reconstructions are assessed against the same mean DNS profile used for their wind fit. Excluding the single stress-observation height avoids directly scoring that observation but the remaining heights are correlated and are not an independent flow realization or a surface-stress prediction. The scores are sample-height weighted, not height-integrated.",
    "source_saved_fits": "physics_paper/extended/flux_obs/<case>.json, D1 wind only and wind + stress at lowest",
    "summary_percent": summary,
    "cases": rows,
}
(HERE / "excluded_stress_score.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(summary, indent=2))
