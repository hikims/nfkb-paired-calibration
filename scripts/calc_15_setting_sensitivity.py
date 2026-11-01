"""[calc 15] Sensitivity of the calibration to fixed model settings that the data do not determine:
comparison time (horizon T), intrinsic noise sigma, Waller-Kraft r, receptor stimulus level.
Refit one variant at each alternative value and tabulate Q and the free parameters.
input : results/<prefix>_result.json     output: results/<prefix>_setting_sensitivity.csv
run   : python3 scripts/calc_15_setting_sensitivity.py --fit fit_P2 --horizons 20,40,80 --sigmas 0,0.01,0.05 --rbs 0.6,0.75,0.9 --stimulus 0.5,1.0
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True)
ap.add_argument("--horizons", default="20,40,80"); ap.add_argument("--sigmas", default="0,0.01,0.05")
ap.add_argument("--rbs", default="0.6,0.75,0.9"); ap.add_argument("--stimulus", default="0.5,1.0"); ap.add_argument("--replicates", type=int, default=None)
a = ap.parse_args(); fit, df = load_fit(a.fit); r = fit.result; base = r["config"]
cases = [("baseline", {})]
cases += [("horizon", {"horizon": float(x)}) for x in a.horizons.split(",") if a.horizons]
cases += [("sigma", {"sigma": float(x)}) for x in a.sigmas.split(",") if a.sigmas]
cases += [("rb", {"rb": float(x)}) for x in a.rbs.split(",") if a.rbs]
cases += [("stimulus_level", {"stimulus_level": float(x)}) for x in a.stimulus.split(",") if a.stimulus]
rows = []
for kind, change in cases:
    cfg = deepcopy(base); cfg["model"].update(change)
    if a.replicates: cfg["model"]["replicates"] = a.replicates
    if kind == "baseline" or any(abs(cfg["model"][k] - base["model"][k]) > 1e-12 for k in change):
        f = fit_model(df, cfg, r["variant"], engine=fit.predictor.engine); rr = f.result
    else:
        rr = r
    rows.append({"setting": kind, **change, "Q": rr["objective"], "near_bounds": ",".join(rr.get("near_bounds", [])) or "-",
                 **{f"theta_{k}": v for k, v in rr["theta"].items() if k in r["free_parameters"]}})
    print(f"{kind} {change}: Q = {rr['objective']:.3f}, " + ", ".join(f"{k}={v:.4g}" for k, v in rr["theta"].items() if k in r["free_parameters"]), flush=True)
out = pd.DataFrame(rows); out.to_csv(result_path(a.fit, "setting_sensitivity.csv"), index=False)
print(out.round(4).to_string(index=False)); print("->", result_path(a.fit, "setting_sensitivity.csv"))
