"""[calc 26] Profile of the treated-p65 observation scale factor f of a "+f" candidate.
f is profiled analytically inside every fit, so calc_03 cannot profile it; here log f is held at grid values (config
fit.fixed_log_f_p65) and the network parameters are refitted, with the same continuation starts and bisection
refinement as profile_fit.
input : results/<fit>_result.json (a fit with free_p65_offset)     output: results/<fit>_profile_f.csv
run   : python3 scripts/calc_26_profile_offset.py --fit fit_P2h_p65off --points 31 --replicates 2048 --refine-jump 2 --refine-levels 4
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--points", type=int, default=31)
ap.add_argument("--range", nargs=2, type=float, default=[0.4, 1.6], metavar=("FMIN", "FMAX")); ap.add_argument("--replicates", type=int, default=None)
ap.add_argument("--refine-jump", type=float, default=None); ap.add_argument("--refine-max-delta", type=float, default=20.0); ap.add_argument("--refine-levels", type=int, default=0)
ap.add_argument("--tag", default="")
a = ap.parse_args()
fit, df = load_fit(a.fit); r = fit.result
if not r["config"]["fit"].get("free_p65_offset"): raise SystemExit(f"{a.fit} has no free p65 offset")
fixed0 = dict(r.get("fixed_profile_parameters") or {})
cfg = deepcopy(r["config"])
if a.replicates and a.replicates != cfg["model"]["replicates"]: cfg["model"]["replicates"] = a.replicates
engine = fit.predictor.engine
opt = fit_model(df, cfg, r["variant"], engine=engine, initial=r["theta"], multistarts=1, fixed=fixed0 or None)
q0 = opt.result["objective"]; f0 = opt.result["p65_offset_factor"]
print(f"optimum re-evaluated at {cfg['model']['replicates']} paths: Q = {q0:.4f}, f = {f0:.4f}", flush=True)
def solve(fval, starts):
    c = deepcopy(cfg); c["fit"]["fixed_log_f_p65"] = float(np.log(fval)); best = None
    for th in starts:
        g = fit_model(df, c, r["variant"], engine=engine, initial=th, multistarts=1, fixed=fixed0 or None)
        if best is None or g.result["objective"] < best.result["objective"]: best = g
    return best
def row(fval, g, refined):
    return {"parameter": "f", "fixed_value": float(fval), "objective": g.result["objective"], "delta_objective": g.result["objective"] - q0,
            "optimizer_success": g.result["optimizer_success"], "refined": refined, **g.result["theta"]}
grid = np.unique(np.r_[np.exp(np.linspace(np.log(a.range[0]), np.log(a.range[1]), a.points)), f0]); sol = {}; rows = []
i0 = int(np.argmin(np.abs(grid - f0)))
for i in list(range(i0, len(grid))) + list(range(i0 - 1, -1, -1)):
    starts = [opt.result["theta"]]; prev = i - 1 if i > i0 else i + 1
    if i != i0 and grid[prev] in sol: starts.append(sol[grid[prev]].result["theta"])
    sol[grid[i]] = solve(grid[i], starts)
for v in grid: rows.append(row(v, sol[v], False))
if a.refine_jump and a.refine_levels > 0:
    intervals = [(grid[i], grid[i + 1], 0) for i in range(len(grid) - 1)]
    while intervals:
        lo, hi, level = intervals.pop(); da = sol[lo].result["objective"] - q0; db = sol[hi].result["objective"] - q0
        if level >= a.refine_levels or abs(da - db) <= a.refine_jump or min(da, db) > a.refine_max_delta: continue
        m = float(np.exp(0.5 * (np.log(lo) + np.log(hi))))
        if m in sol: continue
        sol[m] = solve(m, [opt.result["theta"], sol[lo].result["theta"], sol[hi].result["theta"]]); rows.append(row(m, sol[m], True))
        intervals += [(lo, m, level + 1), (m, hi, level + 1)]
out = pd.DataFrame(rows).sort_values("fixed_value").reset_index(drop=True); path = result_path(a.fit, f"profile_f{a.tag}.csv"); out.to_csv(path, index=False)
print(f"f: Q range {out.objective.min():.3f}-{out.objective.max():.3f} (optimum {q0:.3f}, f = {f0:.4f}, {len(out)} points, {int(out.refined.sum())} refined)"); print("->", path)
