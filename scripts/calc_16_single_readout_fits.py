"""[calc 16] Fit each readout on its own (P1: s, kappa) and profile s. If the two readouts give the same upstream
slope independently, the shared upstream mechanism is supported by each of them, not only by the joint fit.
input : config/study.json, data/western_blot.csv     output: results/single_<readout>_*.csv/json, results/single_readout_summary.csv
run   : python3 scripts/calc_16_single_readout_fits.py --replicates 512 --points 11
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--replicates", type=int, default=None); ap.add_argument("--dt", type=float, default=None)
ap.add_argument("--points", type=int, default=11); ap.add_argument("--variant", default="P1", choices=["P1", "P2", "P1h", "P2h"]); ap.add_argument("--config", default="study.json")
a = ap.parse_args(); cfg0, df, metadata = study(a.config, a.replicates, a.dt); engine = Engine(); rows = []
for ro in ("p65", "ikba"):
    cfg = deepcopy(cfg0); cfg["observations"]["readouts"] = [ro]
    S, notes = covariance_for(df, cfg, cfg.get("error_model", {}).get("name", "independent_pooled"), 0.10)
    cfg["fit"]["log_ratio_covariance"] = S.tolist(); cfg["fit"]["covariance_description"] = notes
    f = fit_model(df, cfg, a.variant, engine=engine); prefix = f"single_{ro}"
    s = save_fit(prefix, f, note=f"readout {ro} only")
    prof = profile_fit(df, f, points=a.points); prof.to_csv(result_path(prefix, "profile.csv"), index=False)
    ps = prof[prof.parameter == ("a" if "a" in f.result["free_parameters"] else "s")]; inside = ps[ps.objective <= s["Q"] + 6.0]
    rows.append({"readout": ro, "Q": s["Q"], "dof": s["dof"], "near_bounds_hill": "hill" in s["near_bounds"], **{f"theta_{k}": v for k, v in s["theta"].items() if k in f.result["free_parameters"]},
                 "s_range_dQ6_low": float(inside.fixed_value.min()), "s_range_dQ6_high": float(inside.fixed_value.max()), "near_bounds": ",".join(s["near_bounds"]) or "-"})
    print(f"{ro}: Q = {s['Q']:.3f}, s = {s['theta']['s']:.4g}, hill = {s['theta'].get('hill', 1.0):.3g} (dQ<=6 range {inside.fixed_value.min():.3g}-{inside.fixed_value.max():.3g})", flush=True)
out = pd.DataFrame(rows); out.to_csv(RESULTS / "single_readout_summary.csv", index=False)
print(out.round(5).to_string(index=False)); print("-> results/single_readout_summary.csv (profiles: results/single_<readout>_profile.csv; plot with plot_04 --fit single_p65)")
