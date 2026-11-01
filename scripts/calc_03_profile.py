"""[calc 3] Profile: fix each free parameter on a grid, refit the others, record Q.
input : results/<prefix>_result.json        output: results/<prefix>_profile.csv
run   : python3 scripts/calc_03_profile.py --fit fit_P1 --points 11
"""
import argparse
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--points", type=int, default=11)
ap.add_argument("--replicates", type=int, default=None, help="profile at a different path count; the optimum is then re-evaluated at that count so that delta_objective is consistent")
a = ap.parse_args()
fit, df = load_fit(a.fit)
if a.replicates and a.replicates != fit.result["config"]["model"]["replicates"]:
    from copy import deepcopy
    cfg = deepcopy(fit.result["config"]); cfg["model"]["replicates"] = a.replicates
    fit = fit_model(df, cfg, fit.result["variant"], engine=fit.predictor.engine, initial=fit.result["theta"], multistarts=1)
    print(f"optimum re-evaluated at {a.replicates} paths: Q = {fit.result['objective']:.4f}", flush=True)
# profile one coordinate at a time and save after each, so that a failure late in the grid does not lose the rest
parts = []
for name in fit.result["free_parameters"]:
    r1 = dict(fit.result); r1["free_parameters"] = [name]
    try:
        parts.append(profile_fit(df, Fit(r1, fit.predictor), points=a.points))
    except Exception as exc:
        print(f"{name}: profile failed ({exc})", flush=True)
    pd.concat(parts).to_csv(result_path(a.fit, "profile.csv"), index=False) if parts else None
    print(f"{name}: done", flush=True)
prof = pd.concat(parts)
for p, g in prof.groupby("parameter"):
    print(f"{p}: Q range {g.objective.min():.3f}-{g.objective.max():.3f} (optimum {fit.result['objective']:.3f})")
print("->", result_path(a.fit, "profile.csv"))
