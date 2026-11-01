"""[calc 13] Fixed-parameter reference points (no fitting): Q of (a) the manuscript's illustrative setting
qh = 1, K = 50 with the reference ratios, (b) the calibrated P2 solution with the direct p65 term removed,
(c) P2 with the direct term at the reference strength (p65_scale = 1). These anchor the calibration against the
original paper's parameters and show what each term contributes.
input : results/fit_P2_result.json      output: results/reference_points.csv
run   : python3 scripts/calc_13_reference_parameters.py --fit fit_P2
"""
import argparse
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", default="fit_P2"); a = ap.parse_args()
fit, df = load_fit(a.fit); r = fit.result; doses = np.array([float(d) for d in r["train_doses"]])
S = np.asarray(r["config"]["fit"]["log_ratio_covariance"], float); L = np.linalg.cholesky(S)
y = np.log(observed_vector(df, r["readouts"], doses.tolist())); t = r["theta"]
points = {"manuscript_default (qh=1, K=50, p65_scale=1)": dict(qh=1.0, K=50.0, p65_scale=1.0),
          "calibrated_P2": dict(qh=t["qh"], K=t["K"], p65_scale=t["p65_scale"]),
          "calibrated_P2_without_direct_term (p65_scale=0)": dict(qh=t["qh"], K=t["K"], p65_scale=0.0),
          "calibrated_P2_reference_direct_term (p65_scale=1)": dict(qh=t["qh"], K=t["K"], p65_scale=1.0)}
rows = []
for label, theta in points.items():
    pred = np.log(fit.predictor.predict(doses, theta)).T.ravel(); e = np.linalg.solve(L, pred - y)
    rows.append({"point": label, **theta, "Q": float(e @ e), "max_abs_std_residual": float(np.max(np.abs((pred - y) / np.sqrt(np.diag(S))))),
                 **{f"pred_{ro}_{d:g}": float(np.exp(pred[j * len(doses) + i])) for j, ro in enumerate(r["readouts"]) for i, d in enumerate(doses)}})
out = pd.DataFrame(rows); out.to_csv(RESULTS / "reference_points.csv", index=False)
print(out[["point", "Q", "max_abs_std_residual"]].round(3).to_string(index=False)); print("->", RESULTS / "reference_points.csv")
