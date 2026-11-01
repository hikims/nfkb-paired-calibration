"""[calc 19] Virtual experiment design (SYNTHETIC; no real data are produced).
For each generating model (fitted P2, P4a, P2+offset), synthetic data sets are drawn from the working error model with
the CURRENT design plus a candidate extension (new doses, replicate count, optional re-measured LPS reference for p65),
the competing variants are refitted, and the frequency with which the ΔQ rule selects the generating model is recorded
together with the width of the s profile-free proxy (bootstrap SD of s). Reports Monte-Carlo SE of every frequency.
input : results/fit_P2_result.json, fit_P4a_result.json, [fit_P2_p65off_result.json]
output: results/design_gain.csv (rows = design x generating model), results/design_gain_draws.csv
run   : python3 scripts/calc_19_virtual_design.py --designs "current" "10,25" "10,25,75,150" --n-rep 3 --n-sets 100 --replicates 128
Selection rule: P4a preferred over P2 if dQ = Q_P2 - Q_P4a > threshold (default 6.0, the calibrated joint value; pass --threshold).
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser()
ap.add_argument("--designs", nargs="+", default=["current", "10,25", "10,25,75,150"], help='"current" or comma-separated added doses')
ap.add_argument("--n-rep", type=int, default=3); ap.add_argument("--n-sets", type=int, default=100); ap.add_argument("--replicates", type=int, default=128)
ap.add_argument("--threshold", type=float, default=6.0); ap.add_argument("--seed", type=int, default=7); ap.add_argument("--multistarts", type=int, default=2)
ap.add_argument("--generators", nargs="+", default=["fit_P2", "fit_P4a"])
ap.add_argument("--variants", nargs=2, default=["P2", "P4a"], metavar=("NULL", "ALT"), help="restricted and extended variant refitted to every synthetic set; the generator named fit_<ALT> counts as the ALT model")
ap.add_argument("--tag", default="", help="suffix for the output files (design_gain<tag>.csv), so that designs can run in parallel processes")
ap.add_argument("--warm-start", action="store_true", help="start each refit at that variant's real-data fit (fit_<variant>_result.json), as calc_11 does; cuts the run time several-fold")
a = ap.parse_args(); engine = Engine(); rng = np.random.default_rng(a.seed)
fits = {}
for g in a.generators:
    f, df = load_fit(g); fits[g] = f
base_df = df; sd_pooled = pd.read_csv(RESULTS / "observed_ratios.csv").groupby("readout").sd_log.mean()
# sd_log in observed_ratios.csv is tau, the SD of the mean log-ratio (tau = sigma * sqrt(2/3) for 3 experiments), so
# tau * sqrt(3/2) = sigma, the within-experiment log-SD of a single value (0.065 for p65, 0.036 for IkBa)
cv_lognormal = {ro: float(sd_pooled[ro]) * np.sqrt(3.0) / np.sqrt(2.0) for ro in sd_pooled.index}


def make_synthetic(gen_fit, added_doses):
    """Synthetic long-format data: existing doses + added doses, n_rep columns each, lognormal column noise."""
    r = gen_fit.result; readouts = r["readouts"]; doses = sorted(set([float(d) for d in r["train_doses"]] + list(added_doses)))
    pred = gen_fit.predictor.predict(np.array(doses), r["theta"]); f_off = r.get("p65_offset_factor") or 1.0
    rows = []
    for j, ro in enumerate(readouts):
        lps = base_df[(base_df.readout == ro) & (base_df.condition == "LPS")]; lps_mean = float(lps.value.mean())
        for k in range(a.n_rep):
            rows.append({"readout": ro, "condition": "Con", "dose_ug_ml": 0.0, "lps_ug_ml": 0, "column_id": f"column_{k+1}", "value": 1.0})
            rows.append({"readout": ro, "condition": "LPS", "dose_ug_ml": 0.0, "lps_ug_ml": 1, "column_id": f"column_{k+1}",
                         "value": lps_mean * np.exp(rng.normal(0, cv_lognormal[ro]))})
        for i, d in enumerate(doses):
            mean_ratio = pred[i, j] * (f_off if ro == "p65" else 1.0)
            for k in range(a.n_rep):
                rows.append({"readout": ro, "condition": "treated", "dose_ug_ml": float(d), "lps_ug_ml": 1, "column_id": f"column_{k+1}",
                             "value": lps_mean * mean_ratio * np.exp(rng.normal(0, cv_lognormal[ro]))})
    return pd.DataFrame(rows), doses


warm = {}
if a.warm_start:
    for v in a.variants:
        warm[v] = fits[f"fit_{v}"].result["theta"] if f"fit_{v}" in fits else load_fit(f"fit_{v}")[0].result["theta"]
    print("warm starts:", {v: {k: round(x, 6) for k, x in th.items()} for v, th in warm.items()}, flush=True)
rows, draws = [], []
for design in a.designs:
    added = [] if design == "current" else [float(x) for x in design.split(",")]
    for g, gen_fit in fits.items():
        sel = 0; s_vals = []; fails = 0
        for b in range(a.n_sets):
            d_star, doses = make_synthetic(gen_fit, added)
            # base config: the one with the most complete bounds (fit_P4a if present), plus defaults for anything missing
            cfg = deepcopy(fits[f"fit_{a.variants[1]}"].result["config"]) if f"fit_{a.variants[1]}" in fits else deepcopy(next(iter(fits.values())).result["config"]); cfg["model"]["replicates"] = a.replicates; cfg["fit"]["multistarts"] = a.multistarts
            for k, (lo, hi, init) in {"A_p65": (1e-4, 1000.0, 0.5), "kappa_p65": (1e-6, 1.0, 0.02), "K_p65": (1.0, 1e6, 50.0), "p65_scale": (0.0, 5.0, 1.0), "hill": (0.3, 6.0, 1.0)}.items():
                cfg["fit"]["bounds"].setdefault(k, [lo, hi]); cfg["fit"]["initial"].setdefault(k, init)
            cfg["fit"]["train_doses"] = doses; cfg["fit"].pop("free_p65_offset", None)
            try:
                S, _ = covariance_for(d_star, cfg, cfg.get("error_model", {}).get("name", "paired"), 0.10); cfg["fit"]["log_ratio_covariance"] = S.tolist()
                f2 = fit_model(d_star, cfg, a.variants[0], engine=engine, initial=warm.get(a.variants[0])); f4 = fit_model(d_star, cfg, a.variants[1], engine=engine, initial=warm.get(a.variants[1]))
            except Exception as exc:
                fails += 1
                if fails <= 2:
                    import traceback; print(f"[design {design} | generator {g} | set {b}] fit failed:", flush=True); traceback.print_exc()
                if fails >= 3 and sel == 0 and not s_vals:
                    raise SystemExit("the first three synthetic sets all failed - fix the error above before running the full design")
                continue
            dq = f2.result["objective"] - f4.result["objective"]; chosen = a.variants[1] if dq > a.threshold else a.variants[0]
            sel += int(chosen == (a.variants[1] if g == f"fit_{a.variants[1]}" else a.variants[0])); s_vals.append(f2.result["theta"].get("s", float("nan")))
            draws.append({"design": design, "generator": g, "set": b, "Q_P2": f2.result["objective"], "Q_P4a": f4.result["objective"], "dQ": dq, "chosen": chosen, "s_P2": f2.result["theta"].get("s", float("nan"))})
            if (b + 1) % 10 == 0: print(f"  [design {design} | generator {g}] {b+1}/{a.n_sets} sets, correct so far {sel}", flush=True)
        n_ok = a.n_sets - fails; p_sel = sel / n_ok if n_ok else float("nan")
        rows.append({"design": design, "added_doses": design if design != "current" else "-", "n_rep": a.n_rep, "generator": g, "n_sets": n_ok, "fit_failures": fails,
                     "p_correct_selection": p_sel, "mc_se": float(np.sqrt(p_sel * (1 - p_sel) / n_ok)) if n_ok else float("nan"),
                     "s_sd_log": float(np.std(np.log(s_vals), ddof=1)) if len(s_vals) > 1 else float("nan"), "SYNTHETIC": True})
        print(f"design {design} | generator {g}: correct selection {p_sel:.2f} (n={n_ok}), log-s SD {rows[-1]['s_sd_log']:.3f}", flush=True)
        pd.DataFrame(rows).to_csv(RESULTS / f"design_gain{a.tag}.csv", index=False); pd.DataFrame(draws).to_csv(RESULTS / f"design_gain_draws{a.tag}.csv", index=False)   # partial save after each block
# design-specific calibration: the selection threshold of each design is the 95% quantile of dQ in the sets generated
# from the restricted (NULL) variant under THAT design (the residual df of the paired variance changes with the number
# of doses, so one threshold taken from the main analysis does not hold the 5% level for every design)
D = pd.DataFrame(draws); out = pd.DataFrame(rows); null_gen, alt_gen = f"fit_{a.variants[0]}", f"fit_{a.variants[1]}"
for design in out.design.unique():
    dn = D[(D.design == design) & (D.generator == null_gen)].dQ; da = D[(D.design == design) & (D.generator == alt_gen)].dQ
    if len(dn) < 20: continue
    thr = float(np.quantile(dn, 0.95)); m = out.design == design
    out.loc[m, "threshold_fixed"] = a.threshold; out.loc[m, "threshold_design_calibrated"] = thr
    out.loc[m & (out.generator == null_gen), "false_selection_fixed"] = float(np.mean(dn > a.threshold))
    if len(da): out.loc[m & (out.generator == alt_gen), "alt_selected_fixed"] = float(np.mean(da > a.threshold)); out.loc[m & (out.generator == alt_gen), "alt_selected_calibrated"] = float(np.mean(da > thr))
out.to_csv(RESULTS / f"design_gain{a.tag}.csv", index=False); D.to_csv(RESULTS / f"design_gain_draws{a.tag}.csv", index=False)
print(out.round(3).to_string(index=False)); print("-> results/design_gain.csv (SYNTHETIC)")
