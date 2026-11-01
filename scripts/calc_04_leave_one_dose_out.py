"""[calc 4] Leave-one-dose-out: refit without one dose, predict it (internal check, not validation).
input : results/<prefix>_result.json        output: results/<prefix>_lodo.csv
run   : python3 scripts/calc_04_leave_one_dose_out.py --fit fit_P1
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--replicates", type=int, default=None); ap.add_argument("--multistarts", type=int, default=None); a = ap.parse_args()
fit, df = load_fit(a.fit); r = fit.result; readouts = r["readouts"]; doses = [float(d) for d in r["train_doses"]]
rows = []
for held in doses:
    c = deepcopy(r["config"]); c["fit"]["train_doses"] = [d for d in doses if d != held]
    if a.replicates: c["model"]["replicates"] = a.replicates
    if a.multistarts: c["fit"]["multistarts"] = a.multistarts
    S, _ = covariance_for(df, c, c.get("error_model", {}).get("name", "paired")); c["fit"]["log_ratio_covariance"] = S.tolist()   # held-out dose excluded from the variance too
    f = fit_model(df, c, r["variant"], engine=fit.predictor.engine)
    pred = f.predictor.predict(np.array([held]), f.result["theta"])[0]; obs = observed_vector(df, readouts, [held])
    for j, ro in enumerate(readouts):
        rows.append({"held_out_dose": held, "readout": ro, "observed_ratio": obs[j], "predicted_ratio": float(pred[j]),
                     "log_error": float(np.log(obs[j]) - np.log(pred[j])), **{f"theta_{k}": v for k, v in f.result["theta"].items()}})
out = pd.DataFrame(rows); out.to_csv(result_path(a.fit, "lodo.csv"), index=False)
print(out.round(4).to_string(index=False)); print(f"RMS log error = {np.sqrt((out.log_error**2).mean()):.4f}  ->", result_path(a.fit, "lodo.csv"))
