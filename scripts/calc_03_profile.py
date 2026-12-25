"""[calc 3] Profile: fix each free parameter on a grid, refit the others, record Q.
input : results/<prefix>_result.json        output: results/<prefix>_profile<tag>.csv
run   : python3 scripts/calc_03_profile.py --fit fit_P1 --points 11
        python3 scripts/calc_03_profile.py --fit fit_P4ah --params hill --points 31 --replicates 2048 --continuation \
                --refine-jump 2 --refine-levels 4 --tag _hill_fine      (revision: one parameter per process)
"""
import argparse
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--points", type=int, default=11)
ap.add_argument("--replicates", type=int, default=None, help="profile at a different path count; the optimum is then re-evaluated at that count so that delta_objective is consistent")
ap.add_argument("--params", nargs="+", default=None, help="profile only these free parameters (default: all)")
ap.add_argument("--tag", default="", help="suffix of the output file, results/<fit>_profile<tag>.csv")
ap.add_argument("--continuation", action="store_true", help="also warm-start every grid point from its neighbour towards the optimum and keep the lower Q")
ap.add_argument("--refine-jump", type=float, default=None, help="bisect intervals whose delta Q differs by more than this (see profile_fit)")
ap.add_argument("--refine-max-delta", type=float, default=20.0); ap.add_argument("--refine-levels", type=int, default=0)
a = ap.parse_args()
fit, df = load_fit(a.fit)
if a.replicates and a.replicates != fit.result["config"]["model"]["replicates"]:
    from copy import deepcopy
    cfg = deepcopy(fit.result["config"]); cfg["model"]["replicates"] = a.replicates
    fit = fit_model(df, cfg, fit.result["variant"], engine=fit.predictor.engine, initial=fit.result["theta"], multistarts=1)
    print(f"optimum re-evaluated at {a.replicates} paths: Q = {fit.result['objective']:.4f}", flush=True)
names = a.params or fit.result["free_parameters"]
unknown = set(names) - set(fit.result["free_parameters"])
if unknown: raise SystemExit(f"not free parameters of {a.fit}: {sorted(unknown)}")
out_path = result_path(a.fit, f"profile{a.tag}.csv")
# profile one coordinate at a time and save after each, so that a failure late in the grid does not lose the rest
parts = []
for name in names:
    r1 = dict(fit.result); r1["free_parameters"] = [name]
    try:
        parts.append(profile_fit(df, Fit(r1, fit.predictor), points=a.points, continuation=a.continuation,
                                 refine_jump=a.refine_jump, refine_max_delta=a.refine_max_delta, refine_levels=a.refine_levels))
    except Exception as exc:
        print(f"{name}: profile failed ({exc})", flush=True)
    pd.concat(parts).to_csv(out_path, index=False) if parts else None
    print(f"{name}: done ({len(parts[-1]) if parts else 0} points)", flush=True)
prof = pd.concat(parts)
for p, g in prof.groupby("parameter"):
    print(f"{p}: Q range {g.objective.min():.3f}-{g.objective.max():.3f} (optimum {fit.result['objective']:.3f}, {len(g)} points, {int(g.refined.sum())} refined)")
print("->", out_path)
