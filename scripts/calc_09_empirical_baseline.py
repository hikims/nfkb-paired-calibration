"""[calc 9] Empirical baseline: separate Emax curves per readout (Imax, IC50 each; 4 parameters in total), fitted
jointly with the SAME GLS covariance as the network fits. Reference point for "how well can 4 free numbers do
without any shared mechanism".
input : config/study.json, data/western_blot.csv     output: results/empirical_parameters.csv, empirical_curve.csv, empirical_summary.json
run   : python3 scripts/calc_09_empirical_baseline.py
"""
from nfkb_common import *  # noqa
from nfkb_inference import empirical_fit
from scipy.stats import chi2
import argparse
ap = argparse.ArgumentParser(); ap.add_argument("--shared-hill", action="store_true", help="sigmoid Emax with one Hill exponent shared by the readouts (2n+1 parameters)"); a = ap.parse_args()
tag = "empirical_hill" if a.shared_hill else "empirical"

cfg, df, metadata = study()
curve = [0, 5, 10, 25, 50, 75, 100, 125, 150, 175, 200, 250, 300]
pars, pred = empirical_fit(df, cfg, curve, shared_hill=a.shared_hill)
pars.to_csv(RESULTS / f"{tag}_parameters.csv", index=False)
wide = pred.pivot(index="dose_ug_ml", columns="readout", values="predicted_ratio").reset_index()
wide.columns = ["dose_ug_ml"] + [f"model_ratio_{c}" for c in wide.columns[1:]]
wide.to_csv(RESULTS / f"{tag}_curve.csv", index=False)
q = float(pars.joint_objective.iloc[0]); n_obs = len(cfg["fit"]["train_doses"]) * len(cfg["observations"]["readouts"]); n_par = int(pars.n_parameters_total.iloc[0]); dof = n_obs - n_par
summary = {"Q": q, "n_obs": n_obs, "n_params": n_par, "dof": dof, "chi2_tail_prob_approx": float(chi2.sf(q, dof)) if dof > 0 else None,
           "AIC": q + 2 * n_par, "AICc": q + 2 * n_par + (2 * n_par * (n_par + 1) / (n_obs - n_par - 1) if n_obs - n_par - 1 > 0 else float("nan")),
           "parameters": pars.to_dict("records")}
(RESULTS / f"{tag}_summary.json").write_text(json.dumps(summary, indent=2, default=float), encoding="utf-8")
print(pars.round(4).to_string(index=False)); print(f"Q = {q:.3f}, dof = {dof} (compare with fit_P4: same number of parameters, shared mechanism)  ->", RESULTS / f"{tag}_*")
