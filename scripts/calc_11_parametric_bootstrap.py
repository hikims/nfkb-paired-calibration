"""[calc 11] Parametric bootstrap under a fitted null model (no new data needed).
Synthetic observation vectors y* ~ N(yhat_null, Sigma) are generated from the fitted null variant with the working
covariance, the null variant (and optionally an alternative variant) is refitted to each, and the distribution of
  Q*_null            -> Monte-Carlo goodness-of-fit p-value for the observed Q (instead of the chi-square approximation)
  dQ* = Q*_null - Q*_alt  -> Monte-Carlo p-value for the observed improvement of the alternative
  joint threshold    -> 95% quantile of (Q* at the generating theta) - Q*_refit: calibrated cut-off for the JOINT region
                        of all free parameters (compare with chi2 with n_params dof)
  profile threshold  -> with --profile-cal: per parameter, 95% quantile of (Q* with that parameter fixed at its generating
                        value) - Q*_refit: calibrated 1-D profile cut-off (compare with 3.84)
input : results/<null>_result.json, optional results/<alt>_result.json
output: results/bootstrap_<null>[_vs_<alt>].csv (per replicate), results/bootstrap_<null>[_vs_<alt>]_summary.json
run   : python3 scripts/calc_11_parametric_bootstrap.py --null fit_P1 --alt fit_P2 --n 200 --replicates 128
        python3 scripts/calc_11_parametric_bootstrap.py --null fit_P2 --alt fit_P2_p65off --n 200 --replicates 128 --only 12,87 --multistarts 6
            (recompute only the listed replicates, e.g. those with dQ < 0, and update the stored table/summary)
        python3 scripts/calc_11_parametric_bootstrap.py --null fit_P2 --alt fit_P4a --n 200 --replicates 128
Resampling level (--resample):
  ratios  (old) : y* ~ N(yhat, Sigma) with the working covariance; refits keep the FIXED working covariance. With
                  --variance-df the generating covariance is rescaled by chi2_df/df, but the denominator of Q* stays fixed,
                  so the reference distribution is Q ~ chi2 * (chi2_df/df) instead of chi2 / (chi2_df/df): too narrow.
  columns (new) : the experiment-level log values are regenerated from the fitted null model with the estimated
                  within-experiment SD, log Z*[c,k] = mu_c + a_k + sigma * N(0,1); the ratio of means AND the paired
                  working covariance are then re-estimated from every synthetic data set and used in its refits, exactly
                  as in the observed-data analysis. This reproduces the sampling variability of the plug-in variance in
                  the denominator of Q (studentized reference distribution). Output tag: ..._cols.
Notes : refits use --replicates paths (smaller than the main fit for speed; the surface is smooth under common random
        numbers) and --multistarts starts; the bootstrap assumes the working covariance is correct.
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser()
ap.add_argument("--null", required=True); ap.add_argument("--alt", default=None)
ap.add_argument("--n", type=int, default=200); ap.add_argument("--replicates", type=int, default=128)
ap.add_argument("--multistarts", type=int, default=2); ap.add_argument("--seed", type=int, default=2026)
ap.add_argument("--profile-cal", action="store_true", help="also calibrate the 1-D profile cut-off: fix each parameter at its generating value and refit the others")
ap.add_argument("--variance-df", type=int, default=0, help="propagate the uncertainty of the plug-in covariance: for each synthetic set the generating covariance is scaled per readout block by chi2_df/df (df = residual df of the within-experiment variance, 6 for the paired model); the refits keep the fixed working covariance, as in the observed-data analysis")
ap.add_argument("--resample", choices=["ratios", "columns"], default="ratios", help="ratios: draw the log-ratio vector and keep the fixed working covariance (old behaviour); columns: regenerate the experiment-level values, then re-estimate the ratios and the paired covariance from every synthetic set and refit with that covariance (recommended; do not combine with --variance-df)")
ap.add_argument("--range", nargs=2, type=int, default=None, metavar=("B0", "B1"), help="compute replicates B0 <= b < B1 only; the RNG replay keeps the synthetic sets identical to those of a full run, the rows go to bootstrap_<tag>_part<B0>-<B1>.csv and no summary is written (merge with calc_25_merge_bootstrap.py)")
ap.add_argument("--tag", default="", help="suffix of the output files (after the automatic tag)")
ap.add_argument("--only", default=None, help="comma-separated replicate indices to recompute (same synthetic data via RNG replay); the existing CSV/summary are updated in place")
a = ap.parse_args()

fit0, df = load_fit(a.null); r0 = fit0.result
FIX0 = dict(r0.get("fixed_profile_parameters") or {})          # e.g. {"p65_scale": 0} for the candidate without a direct p65 input
FREE_F = bool(r0["config"]["fit"].get("free_p65_offset", False))
cfg = deepcopy(r0["config"]); cfg["model"]["replicates"] = a.replicates; cfg["fit"]["multistarts"] = a.multistarts
S = np.asarray(cfg["fit"]["log_ratio_covariance"], float); L = np.linalg.cholesky(S)
readouts, doses = r0["readouts"], [float(d) for d in r0["train_doses"]]
alt = None
if a.alt:
    fita, _ = load_fit(a.alt); alt = fita.result; FIXA = dict(alt.get("fixed_profile_parameters") or {})
    cfg_alt = deepcopy(alt["config"]); cfg_alt["model"]["replicates"] = a.replicates; cfg_alt["fit"]["multistarts"] = a.multistarts
    cfg_alt["fit"]["free_p65_offset"] = bool(alt["config"]["fit"].get("free_p65_offset", False))

engine = Engine()
# the null model re-evaluated at the bootstrap path count (its own Q is the reference for the profile threshold)
pred0 = Predictor(cfg, engine)
yhat = np.log(pred0.predict(np.array(doses), r0["theta"])).T.ravel()
if FREE_F: yhat = yhat + np.log(r0["p65_offset_factor"]) * np.array([ro == "p65" for ro in readouts for _ in doses])   # the generator is the full fitted model, including the observation scale factor f
y_obs = np.log(observed_vector(df, readouts, doses))
q_obs_null = r0["objective"]; q_obs_alt = alt["objective"] if alt else None

cols_mode = a.resample == "columns"
if cols_mode:
    if a.variance_df > 0: raise SystemExit("--resample columns already propagates the variance uncertainty; drop --variance-df")
    err = cfg.get("error_model", {}); err_name, shrink = err.get("name", "independent_pooled"), err.get("paired_shrinkage", .10)
    if err_name != "paired": raise SystemExit(f"--resample columns is implemented for the paired error model only (config has {err_name})")
    if alt and alt["config"].get("error_model", {}).get("name") != err_name: raise SystemExit("null and alternative fits use different error models")
    S_check, _ = covariance_for(df, cfg, err_name, shrink)
    if not np.allclose(S_check, S, rtol=1e-9, atol=1e-14): raise SystemExit("stored working covariance differs from the one recomputed from data/western_blot.csv")
    # per readout: experiment (column) ids, LPS log level, experiment effects a_k and within-experiment SD of the two-way model
    gen = {}
    for j, ro in enumerate(readouts):
        sub = df[(df.readout == ro) & ((df.condition == "LPS") | ((df.condition == "treated") & df.dose_ug_ml.isin(doses)))]
        ids = sorted(sub[sub.condition == "LPS"].column_id); n_col = len(ids)
        logZ = np.log(np.vstack([sub[sub.condition == "LPS"].sort_values("column_id").value.to_numpy(float)] +
                                [sub[(sub.condition == "treated") & np.isclose(sub.dose_ug_ml, d)].sort_values("column_id").value.to_numpy(float) for d in doses]))
        sigma = float(np.sqrt(n_col * S[j * len(doses), j * len(doses) + 1])) if len(doses) > 1 else float(np.sqrt(n_col * S[j, j] / 2))   # Cov = sigma^2 / n
        gen[ro] = {"ids": ids, "mu_lps": float(np.log(sub[sub.condition == "LPS"].value.mean())),
                   "effects": logZ.mean(axis=0) - logZ.mean(), "sigma": sigma}
    print("column-level generator:", {ro: {"sigma_within": round(g["sigma"], 5), "n_experiments": len(g["ids"])} for ro, g in gen.items()}, flush=True)


def synthetic_columns(rng) -> pd.DataFrame:
    """Experiment-level synthetic data under the fitted null model: log Z*[c,k] = mu_c + a_k + sigma N(0,1), with
    mu_LPS the observed LPS level, mu_c = mu_LPS + log(model ratio) and a_k the observed experiment effects (they cancel
    in the ratios and in the two-way residual variance)."""
    d = df.copy()
    for j, ro in enumerate(readouts):
        g = gen[ro]
        for i, dose in enumerate([None] + doses):
            mu = g["mu_lps"] + (0.0 if dose is None else float(yhat[j * len(doses) + i - 1]))
            noise = g["sigma"] * rng.standard_normal(len(g["ids"]))
            for k, cid in enumerate(g["ids"]):
                m = (d.readout == ro) & (d.column_id == cid) & ((d.condition == "LPS") if dose is None else ((d.condition == "treated") & np.isclose(d.dose_ug_ml, dose)))
                d.loc[m, "value"] = float(np.exp(mu + g["effects"][k] + noise[k]))
    return d


def synthetic_df(y_star: np.ndarray) -> pd.DataFrame:
    """Scale the treated columns so that log(mean treated / mean LPS) equals y_star exactly."""
    d = df.copy(); k = 0
    for ro in readouts:
        for dose in doses:
            m = (d.readout == ro) & (d.condition == "treated") & np.isclose(d.dose_ug_ml, dose)
            factor = float(np.exp(y_star[k] - y_obs[k]))
            d.loc[m, "value"] = d.loc[m, "value"] * factor
            if "phospho_intensity" in d.columns: d.loc[m, "phospho_intensity"] = d.loc[m, "phospho_intensity"] * factor
            k += 1
    return d


rng = np.random.default_rng(a.seed); rows = []
only = set(int(x) for x in a.only.split(",")) if a.only else None
tag = a.null + (f"_vs_{a.alt}" if a.alt else "") + (f"_vdf{a.variance_df}" if a.variance_df > 0 else "") + ("_cols" if cols_mode else "") + a.tag
def wanted(b): return (only is None or b in only) and (a.range is None or a.range[0] <= b < a.range[1])
if only:
    prev = pd.read_csv(RESULTS / f"bootstrap_{tag}.csv")
    if len(prev) != a.n: raise SystemExit(f"--n must equal the stored replicate count ({len(prev)}) so that the RNG replay matches")
block = np.array([ro for ro in readouts for _ in doses])     # readout of each response (variance blocks)
for b in range(a.n):
    if cols_mode:
        d_star = synthetic_columns(rng)                         # drawn before the --only test so that the RNG replay matches
        if not wanted(b): continue
        y_star = np.log(observed_vector(d_star, readouts, doses))
        S_b, _ = covariance_for(d_star, cfg, err_name, shrink)  # paired covariance re-estimated from this synthetic set
        L_b = np.linalg.cholesky(S_b); cfg_b = deepcopy(cfg); cfg_b["fit"]["log_ratio_covariance"] = S_b.tolist()
        if alt: cfg_alt_b = deepcopy(cfg_alt); cfg_alt_b["fit"]["log_ratio_covariance"] = S_b.tolist()
    else:
        z = L @ rng.standard_normal(len(yhat))
        if a.variance_df > 0:                                     # scale each readout block by an independent chi2_df/df factor
            scale = {ro: np.sqrt(rng.chisquare(a.variance_df) / a.variance_df) for ro in readouts}
            z = z * np.array([scale[ro] for ro in block])
        y_star = yhat + z
        if not wanted(b): continue
        d_star = synthetic_df(y_star); L_b = L; cfg_b = cfg
        if alt: cfg_alt_b = cfg_alt
    f_null = fit_model(d_star, cfg_b, r0["variant"], engine=engine, initial=warm_start(r0["theta"]), fixed=FIX0 or None)      # warm start at the generating parameters (plus perturbed starts)
    e_true = np.linalg.solve(L_b, (yhat - y_star)); q_true = float(e_true @ e_true)          # Q at the generating theta (with this set's covariance)
    row = {"replicate": b, "Q_null_refit": f_null.result["objective"], "Q_null_true_theta": q_true,
           "delta_joint": q_true - f_null.result["objective"],
           **{f"null_{k}": v for k, v in f_null.result["theta"].items() if k in r0["free_parameters"]}}
    if FREE_F: row["null_f"] = f_null.result["p65_offset_factor"]
    if a.profile_cal:
        for p_ in r0["free_parameters"]:
            f_p = fit_model(d_star, cfg_b, r0["variant"], engine=engine, fixed={**FIX0, p_: r0["theta"][p_]}, initial=warm_start(f_null.result["theta"]))
            row[f"delta_profile_{p_}"] = f_p.result["objective"] - f_null.result["objective"]
        if FREE_F:   # the observation scale factor: hold log f at its generating value and refit the network parameters
            cfg_f = deepcopy(cfg_b); cfg_f["fit"]["fixed_log_f_p65"] = float(np.log(r0["p65_offset_factor"]))
            f_p = fit_model(d_star, cfg_f, r0["variant"], engine=engine, fixed=FIX0 or None, initial=warm_start(f_null.result["theta"]))
            row["delta_profile_f"] = f_p.result["objective"] - f_null.result["objective"]
    if alt:
        f_alt = fit_model(d_star, cfg_alt_b, alt["variant"], engine=engine, initial=warm_start(alt["theta"]), fixed=FIXA or None)
        row["Q_alt_refit"] = f_alt.result["objective"]; row["dQ"] = row["Q_null_refit"] - row["Q_alt_refit"]
    if cols_mode:
        for j, ro in enumerate(readouts): row[f"sigma_within_{ro}"] = float(np.sqrt(len(gen[ro]["ids"]) * S_b[j * len(doses), j * len(doses)] / 2))
    rows.append(row)
    if (b + 1) % 10 == 0: print(f"{b + 1}/{a.n} done", flush=True)

out = pd.DataFrame(rows)
if a.range:
    part = RESULTS / f"bootstrap_{tag}_part{a.range[0]}-{a.range[1]}.csv"; out.to_csv(part, index=False); print("->", part); raise SystemExit(0)
if only:   # merge the recomputed rows into the stored table (a lower Q for either model replaces the old value)
    prev = prev.set_index("replicate"); new = out.set_index("replicate")
    for b in new.index:
        for col in new.columns:
            if col in prev.columns and col.startswith("Q_") and np.isfinite(prev.loc[b, col]): prev.loc[b, col] = min(prev.loc[b, col], new.loc[b, col])
            else: prev.loc[b, col] = new.loc[b, col]
        if alt: prev.loc[b, "dQ"] = prev.loc[b, "Q_null_refit"] - prev.loc[b, "Q_alt_refit"]
        prev.loc[b, "delta_joint"] = prev.loc[b, "Q_null_true_theta"] - prev.loc[b, "Q_null_refit"]
    out = prev.reset_index()
out.to_csv(RESULTS / f"bootstrap_{tag}.csv", index=False)
summary = bootstrap_summary(out, r0, alt, a.null, a.alt, a.n, a.replicates, a.variance_df, a.resample, a.profile_cal, len(yhat))
(RESULTS / f"bootstrap_{tag}_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print(json.dumps(summary, indent=2)); print("->", RESULTS / f"bootstrap_{tag}_summary.json")
