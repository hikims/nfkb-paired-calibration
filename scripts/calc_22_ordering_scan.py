"""[calc 22] Structural check of P1: with the reference input proportions (q_p65 = 1), does the model ever
predict weaker suppression of p65 than of the IkBa release signal?  Over a (s, kappa) grid spanning the fit bounds
and concentrations 25-300 ug/mL, record the predicted ratios and the minimum of (IkBa ratio - p65 ratio).
Predictions do not depend on the error model.  Optional --hill adds the common Hill exponent (P1h).
input : config/study.json   output: results/ordering_scan.csv, results/ordering_scan_summary.json
run   : python3 scripts/calc_22_ordering_scan.py --points 15 --replicates 512
"""
import argparse
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--points", type=int, default=15); ap.add_argument("--replicates", type=int, default=512)
ap.add_argument("--hill", type=float, default=1.0); ap.add_argument("--doses", default="25,50,75,100,150,200,300"); ap.add_argument("--min-effect", type=float, default=0.02)
a = ap.parse_args(); cfg, df, metadata = study("study.json", a.replicates); P = Predictor(cfg, Engine())
doses = np.array([float(x) for x in a.doses.split(",")]); b = cfg["fit"]["bounds"]
s_grid = np.exp(np.linspace(np.log(b["s"][0]), np.log(b["s"][1]), a.points)); k_grid = np.exp(np.linspace(np.log(b["kappa"][0]), np.log(b["kappa"][1]), a.points))
rows = []
for s in s_grid:
    for k in k_grid:
        pred = P.predict(doses, {"s": s, "kappa": k, "p65_scale": 1.0, "hill": a.hill})      # columns follow cfg readouts (p65, ikba)
        j65, jik = cfg["observations"]["readouts"].index("p65"), cfg["observations"]["readouts"].index("ikba")
        diff = pred[:, jik] - pred[:, j65]
        rows.append({"s": s, "kappa": k, "hill": a.hill, "min_ikba_minus_p65": float(diff.min()), "max_ikba_minus_p65": float(diff.max()),
                     "p65_ratio_200": float(pred[doses == 200.0, j65][0]) if 200.0 in doses else np.nan, "ikba_ratio_200": float(pred[doses == 200.0, jik][0]) if 200.0 in doses else np.nan,
                     "effect_at_max_dose": float(1 - pred[-1, jik]), **{f"p65_{d:g}": pred[i, j65] for i, d in enumerate(doses)}, **{f"ikba_{d:g}": pred[i, jik] for i, d in enumerate(doses)}})
    print(f"s = {s:.3g} done", flush=True)
out = pd.DataFrame(rows); out.to_csv(RESULTS / "ordering_scan.csv", index=False)
active = out[out.effect_at_max_dose >= a.min_effect]
summary = {"grid_points": len(out), "hill": a.hill, "doses": doses.tolist(), "replicates": a.replicates,
           "active_points (IkBa suppression >= min_effect at max dose)": int(len(active)), "min_effect": a.min_effect,
           "active_points_with_p65_ratio_above_ikba_ratio_at_any_dose": int((active.max_ikba_minus_p65 < 0).sum()),
           "all_points_with_p65_ratio_above_ikba_ratio_at_any_dose": int((out.max_ikba_minus_p65 < 0).sum()),
           "largest_excess_of_p65_over_ikba_ratio": float((-out.max_ikba_minus_p65).max()),
           "note": "p65 ratio > IkBa ratio means weaker predicted suppression of p65 than of the upstream IkBa signal"}
(RESULTS / "ordering_scan_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8"); print(json.dumps(summary, indent=2))
