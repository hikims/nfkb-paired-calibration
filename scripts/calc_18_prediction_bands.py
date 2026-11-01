"""[calc 18] Mean-response bands and new-observation prediction intervals from parametric-bootstrap refits
(results/bootstrap_<null>[_vs_<alt>].csv from calc_11). Conditional on the working error model.
  mean-response band : quantiles of the model ratio over the bootstrap parameter draws
  prediction interval: the same plus new-measurement noise, log-SD = pooled sd / sqrt(n_new)
input : results/<prefix>_result.json, results/bootstrap_<tag>.csv     output: results/<prefix>_prediction_intervals.csv
run   : python3 scripts/calc_18_prediction_bands.py --fit fit_P2 --bootstrap bootstrap_fit_P1_vs_fit_P2 --doses 0,5,10,25,50,75,100,150,200,300 --n-new 3
"""
import argparse
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--bootstrap", required=True, help="bootstrap CSV stem whose null_* columns are draws for this fit's parameters")
ap.add_argument("--doses", default="0,5,10,25,50,75,100,150,200,300"); ap.add_argument("--n-new", type=int, default=3); ap.add_argument("--max-draws", type=int, default=200)
a = ap.parse_args(); fit, df = load_fit(a.fit); r = fit.result; boot = pd.read_csv(RESULTS / f"{a.bootstrap}.csv")
cols = [c for c in boot.columns if c.startswith("null_")]; names = [c[5:] for c in cols]
if set(names) != set(r["free_parameters"]): raise SystemExit(f"bootstrap draws {names} do not match the free parameters {r['free_parameters']} of {a.fit}")
doses = np.array([float(x) for x in a.doses.split(",")]); draws = boot[cols].to_numpy()[: a.max_draws]
sd_pooled = pd.read_csv(RESULTS / "observed_ratios.csv").groupby("readout").sd_log.mean()
preds = np.array([np.log(fit.predictor.predict(doses, dict(zip(names, d)))) for d in draws])   # (draws, doses, readouts)
best = np.log(fit.predictor.predict(doses, r["theta"])); rows = []
for j, ro in enumerate(r["readouts"]):
    s_new = float(sd_pooled[ro]) * np.sqrt(3.0 / a.n_new)     # pooled sd was for 3 columns -> rescale to n_new
    for i, d in enumerate(doses):
        m = preds[:, i, j]; lo, med, hi = np.quantile(m, [0.025, 0.5, 0.975]); sd_mean = m.std(ddof=1)
        rows.append({"readout": ro, "dose_ug_ml": d, "best_fit_ratio": float(np.exp(best[i, j])), "mean_band_low": float(np.exp(lo)), "mean_band_high": float(np.exp(hi)),
                     "mean_band_sd_log": float(sd_mean), "prediction_interval_low": float(np.exp(med - 1.96 * np.sqrt(sd_mean ** 2 + s_new ** 2))),
                     "prediction_interval_high": float(np.exp(med + 1.96 * np.sqrt(sd_mean ** 2 + s_new ** 2))), "n_new": a.n_new,
                     "in_calibration_range": bool(50 <= d <= 200), "n_draws": len(draws)})
out = pd.DataFrame(rows); out.to_csv(result_path(a.fit, "prediction_intervals.csv"), index=False)
print(out.round(4).to_string(index=False)); print("->", result_path(a.fit, "prediction_intervals.csv"))
