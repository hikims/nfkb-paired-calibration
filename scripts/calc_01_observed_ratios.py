"""[calc 1] Observed data: per-condition mean/SD, ratio to LPS-only, log-ratio, working error covariance.
input : data/western_blot.csv          output: results/observed_summary.csv, observed_ratios.csv, observed_covariance.csv
run   : python3 scripts/calc_01_observed_ratios.py
"""
from nfkb_common import *  # noqa

cfg, df, metadata = study()
RESULTS.mkdir(parents=True, exist_ok=True)
summarize(df).to_csv(RESULTS / "observed_summary.csv", index=False)
readouts, doses = cfg["observations"]["readouts"], [float(d) for d in cfg["fit"]["train_doses"]]
obs = observed_vector(df, readouts, doses); S = np.asarray(cfg["fit"]["log_ratio_covariance"], float)
labels = [f"{r}@{d:g}" for r in readouts for d in doses]
pd.DataFrame({"readout": [r for r in readouts for _ in doses], "dose_ug_ml": doses * len(readouts), "ratio_to_lps": obs,
              "log_ratio": np.log(obs), "sd_log": np.sqrt(np.diag(S))}).to_csv(RESULTS / "observed_ratios.csv", index=False)
pd.DataFrame(S, index=labels, columns=labels).to_csv(RESULTS / "observed_covariance.csv")
print(pd.read_csv(RESULTS / "observed_ratios.csv").round(4).to_string(index=False)); print("->", RESULTS)
