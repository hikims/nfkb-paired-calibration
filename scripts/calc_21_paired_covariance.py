"""[calc 21] Working covariance under the confirmed paired design (one table for the supplement).
Per readout: within-experiment residual SD sigma (two-way additive model on log values over LPS + treated conditions),
its df, the SD of the mean log-ratio, experiment effects, and the mean paired log-ratio versus the fitted estimand
log(mean treated / mean LPS). Also the marginal SDs of the alternative covariance constructions.
input : data/western_blot.csv, config/study.json   output: results/paired_covariance.csv, paired_covariance_alternatives.csv
run   : python3 scripts/calc_21_paired_covariance.py
"""
from nfkb_common import *  # noqa
from nfkb_data import ERROR_MODELS

cfg, df, metadata = study()
info = cfg["fit"]["covariance_description"]["paired"]; doses = [float(d) for d in cfg["fit"]["train_doses"]]
obs = observed_vector(df, cfg["observations"]["readouts"], doses); rows = []
for j, ro in enumerate(cfg["observations"]["readouts"]):
    k = {"p65": "p_p65_over_p65", "ikba": "p_IkBa_over_IkBa"}[ro]; d = info[k]
    for i, c in enumerate(doses):
        rows.append({"readout": ro, "dose_ug_ml": c, "ratio_of_means": obs[j * len(doses) + i], "geometric_mean_paired_ratio": float(np.exp(d["paired_log_ratio_mean"][i])),
                     "sigma_within_log": d["sigma_within"], "df_sigma": d["df"], "sd_mean_log_ratio": d["sd_mean_log_ratio"], "cov_between_doses": d["sigma_within"] ** 2 / 3,
                     **{f"experiment_effect_log_{m+1}": v for m, v in enumerate(d["experiment_effects_log"])}})
out = pd.DataFrame(rows); out.to_csv(RESULTS / "paired_covariance.csv", index=False); print(out.round(4).to_string(index=False))
alt = []
for em in ERROR_MODELS:
    try:
        S, _ = covariance_for(df, cfg, em, 0.10); sd = np.sqrt(np.diag(S))
        alt.append({"error_model": em, **{f"sd_{ro}@{c:g}": sd[j * len(doses) + i] for j, ro in enumerate(cfg["observations"]["readouts"]) for i, c in enumerate(doses)}})
    except Exception as exc:
        alt.append({"error_model": em, "error": str(exc)})
alt = pd.DataFrame(alt); alt.to_csv(RESULTS / "paired_covariance_alternatives.csv", index=False); print(alt.round(4).to_string(index=False)); print("-> results/paired_covariance*.csv")
