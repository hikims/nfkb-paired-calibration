"""[calc 6] Compare fits: Q, dof, approx. p, AIC/AICc, residual pattern; spread of predictions at new doses.
input : results/<prefix>_summary.json, _residuals.csv, _curve.csv for each prefix
output: results/model_comparison.csv, results/new_dose_spread.csv
run   : python3 scripts/calc_06_compare_fits.py --fits fit_P1 fit_P2 fit_P3 fit_P4 --doses 25,75,150
"""
import argparse
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fits", nargs="+", required=True); ap.add_argument("--doses", default="25,75,150"); a = ap.parse_args()
rows, curves = [], []
for name in a.fits:
    s = read_summary(name); res = pd.read_csv(result_path(name, "residuals.csv"))
    signs = " ".join(f"{ro}:" + "".join("+" if v > 0 else "-" for v in g.log_residual_model_minus_obs) for ro, g in res.groupby("readout", sort=False))
    rows.append({"fit": name, "variant": s["variant"], "n_params": s["n_params"], "Q": s["Q"], "dof": s["dof"], "Q_per_dof": s["Q_per_dof"],
                 "chi2_tail_prob_approx": s["chi2_tail_prob_approx"], "AIC": s["AIC"], "AICc": s["AICc"],
                 "max_abs_std_residual": res.standardized_residual.abs().max(), "residual_signs": signs,
                 "near_bounds": ",".join(s["near_bounds"]) or "-", "readout_nodes": json.dumps(s["readout_nodes"]), "scenario": s["scenario"],
                 **{f"theta_{k}": v for k, v in s["theta"].items()}})
    c = pd.read_csv(result_path(name, "curve.csv")); c["fit"] = name; curves.append(c)
comp = pd.DataFrame(rows).sort_values(["AICc", "Q"]); comp.to_csv(RESULTS / "model_comparison.csv", index=False)
curve = pd.concat(curves); doses = [float(x) for x in a.doses.split(",")]
sd = pd.read_csv(RESULTS / "observed_ratios.csv").groupby("readout").sd_log.mean()
spread = []
for col in [c for c in curve.columns if c.startswith("model_ratio_")]:
    ro = col.replace("model_ratio_", "")
    for d in doses:
        g = curve[np.isclose(curve.dose_ug_ml, d)]
        if g.empty: continue
        lg = np.log(g[col])
        spread.append({"readout": ro, "dose_ug_ml": d, "spread_log": float(lg.max() - lg.min()), "spread_over_measurement_sd": float((lg.max() - lg.min()) / sd[ro]),
                       "most_suppressed": g.loc[lg.idxmin(), "fit"], "least_suppressed": g.loc[lg.idxmax(), "fit"]})
sp = pd.DataFrame(spread).sort_values("spread_over_measurement_sd", ascending=False); sp.to_csv(RESULTS / "new_dose_spread.csv", index=False)
print(comp[["fit", "n_params", "Q", "dof", "chi2_tail_prob_approx", "AICc", "max_abs_std_residual", "residual_signs", "near_bounds"]].round(3).to_string(index=False))
print(); print(sp.round(3).to_string(index=False)); print("->", RESULTS / "model_comparison.csv", RESULTS / "new_dose_spread.csv")
