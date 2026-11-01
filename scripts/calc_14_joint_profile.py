"""[calc 14] Joint (2-D) profile of two free parameters: fix both on a grid, refit the rest, record Q.
Shows whether the two are jointly identified (closed contour) or trade off along a ridge.
input : results/<prefix>_result.json     output: results/<prefix>_joint_<p1>_<p2>.csv
run   : python3 scripts/calc_14_joint_profile.py --fit fit_P2 --params s p65_scale --points 15 --range1 0.001 0.05 --range2 0 1.5
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa
from nfkb_inference import transform, inverse

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--params", nargs=2, required=True); ap.add_argument("--points", type=int, default=9)
ap.add_argument("--range1", nargs=2, type=float, default=None, help="min max for the first parameter (default: config bounds)")
ap.add_argument("--range2", nargs=2, type=float, default=None, help="min max for the second parameter")
ap.add_argument("--ridge-c0", type=float, default=None, help="if set, the first coordinate is h0 = a * c0**hill (the Hill input magnitude at concentration c0, in units of q_h-free input) instead of a; --params must be a hill and --range1 is in h0 units. Output columns: h0, a, hill")
ap.add_argument("--replicates", type=int, default=None, help="evaluate at a different path count (optimum re-evaluated for a consistent delta_Q)")
a = ap.parse_args(); fit, df = load_fit(a.fit)
if a.replicates and a.replicates != fit.result["config"]["model"]["replicates"]:
    cfg0 = deepcopy(fit.result["config"]); cfg0["model"]["replicates"] = a.replicates
    fit = fit_model(df, cfg0, fit.result["variant"], engine=fit.predictor.engine, initial=fit.result["theta"], multistarts=1)
    print(f"optimum re-evaluated at {a.replicates} paths: Q = {fit.result['objective']:.4f}", flush=True)
r = fit.result; cfg = deepcopy(r["config"]); cfg["fit"]["multistarts"] = 1
for p in a.params:
    if p not in r["free_parameters"]: raise SystemExit(f"{p} is not a free parameter of {a.fit}: {r['free_parameters']}")
if a.ridge_c0 and (a.params != ["a", "hill"] or not a.range1): raise SystemExit("--ridge-c0 needs --params a hill and --range1 (h0 range)")
def grid(p, rng=None):
    lo, hi = rng if rng else cfg["fit"]["bounds"][p]
    if p not in ("p65_scale",) and lo <= 0: raise SystemExit(f"{p} range must be positive")
    vals = np.array([inverse(p, v) for v in np.linspace(transform(p, lo), transform(p, hi), a.points)])
    return np.clip(vals, lo + 1e-9 * max(abs(lo), 1e-12), hi - 1e-9 * max(abs(hi), 1e-12))   # keep strictly inside the bounds
if a.ridge_c0:   # ridge-aligned grid: h0 log-spaced over --range1, a = h0 / c0**hill
    grids = [np.exp(np.linspace(np.log(a.range1[0]), np.log(a.range1[1]), a.points)), grid(a.params[1], a.range2)]
else:
    grids = [grid(a.params[0], a.range1), grid(a.params[1], a.range2)]
rows = []
for v1 in grids[0]:
    for v2 in grids[1]:
        a_val = float(v1) / a.ridge_c0 ** float(v2) if a.ridge_c0 else float(v1)
        f = fit_model(df, cfg, r["variant"], engine=fit.predictor.engine, fixed={a.params[0]: a_val, a.params[1]: float(v2)}, initial=r["theta"])
        row = {a.params[0]: a_val, a.params[1]: float(v2), "Q": f.result["objective"], "delta_Q": f.result["objective"] - r["objective"]}
        if a.ridge_c0: row = {"h0": float(v1), **row}
        rows.append(row)
    print(f"{'h0' if a.ridge_c0 else a.params[0]} = {v1:.4g} done", flush=True)
out = pd.DataFrame(rows); first = "h0" if a.ridge_c0 else a.params[0]; name = f"joint_{first}_{a.params[1]}.csv"; out.to_csv(result_path(a.fit, name), index=False)
print(out.pivot(index=a.params[1], columns=first, values="delta_Q").round(2).to_string()); print("->", result_path(a.fit, name))
