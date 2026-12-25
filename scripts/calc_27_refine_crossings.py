"""[calc 27] Bisect the cut-off crossings of an existing profile until each is bracketed to a stated resolution.

calc_03/calc_26 refine an interval only when its two end points differ by more than --refine-jump, so a crossing on a
gently sloping part of the profile can stay bracketed by a full grid interval. This script takes the stored profile,
finds every interval whose end points lie on opposite sides of the calibrated cut-off, and bisects just those intervals
(in the transformed coordinate) until the bracket is at most (base grid spacing)/2**--levels. Only the new points are
refitted, warm-started from the stored solutions of the bracketing points, and appended to the same table.

input : results/<fit>_profile<--profile-tag>.csv, results/bootstrap_<fit>_cols_summary.json (cut-offs)
output: the same CSV, with the new rows (refined = True)
run   : python3 scripts/calc_27_refine_crossings.py --fit fit_P4ah --params hill --replicates 2048 --levels 4
        python3 scripts/calc_27_refine_crossings.py --fit fit_P2h_p65off --offset --replicates 2048 --levels 4
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa
from nfkb_inference import transform, inverse

ap = argparse.ArgumentParser()
ap.add_argument("--fit", required=True)
ap.add_argument("--params", nargs="+", default=None, help="parameters to treat (default: every parameter in the table)")
ap.add_argument("--offset", action="store_true", help="the table is the f profile of calc_26 (log f held fixed, network parameters refitted)")
ap.add_argument("--profile-tag", default=None, help="suffix of the table (default: _fine for a parameter profile, _f for --offset)")
ap.add_argument("--cut", default=None, help="cut-off: one number for all parameters, or NAME=VALUE,... (default: the bootstrap-calibrated 95%% cut-offs of this fit)")
ap.add_argument("--levels", type=int, default=4, help="target resolution: (base grid spacing) / 2**levels")
ap.add_argument("--replicates", type=int, default=None, help="path count of the profile (the optimum is re-evaluated at it, as in calc_03/calc_26)")
ap.add_argument("--max-points", type=int, default=200, help="stop after this many new fits")
ap.add_argument("--out", default=None, help="write the new rows to results/<fit>_<out>.csv instead of appending them to the profile table, so that several parameters can be refined in parallel processes")
a = ap.parse_args()

fit, df = load_fit(a.fit); r = fit.result
fixed0 = dict(r.get("fixed_profile_parameters") or {})
cfg = deepcopy(r["config"])
if a.replicates: cfg["model"]["replicates"] = a.replicates
engine = fit.predictor.engine
# one predictor at the profile's own path count: fit_model keeps the predictor it is given, so
# passing the loaded fit's predictor would silently run the refits at the path count of the main fit
pred = Predictor(cfg, fit.predictor.engine)
opt = fit_model(df, cfg, r["variant"], engine=engine, initial=warm_start(r["theta"]), multistarts=1, fixed=fixed0 or None, predictor=pred)
q0 = opt.result["objective"]
print(f"optimum at {cfg['model']['replicates']} paths: Q = {q0:.4f}" + (f", f = {opt.result['p65_offset_factor']:.4f}" if a.offset else ""), flush=True)

tag = a.profile_tag if a.profile_tag is not None else ("_f" if a.offset else "_fine")
path = result_path(a.fit, f"profile{tag}.csv")
prof = pd.read_csv(path)
cuts = {}
if a.cut and "=" not in a.cut: cuts = {p: float(a.cut) for p in prof.parameter.unique()}
elif a.cut: cuts = {k: float(v) for k, v in (kv.split("=") for kv in a.cut.split(","))}
else:
    s = json.loads((RESULTS / f"bootstrap_{a.fit}_cols_summary.json").read_text())["profile_threshold_95_mc"]
    if isinstance(s, str): raise SystemExit("the bootstrap summary has no profile cut-offs; pass --cut")
    cuts = {k: float(v) for k, v in s.items()}

LOG_SCALE = a.offset   # the f grid is geometric; parameter grids use the fit's own transform
def tr(name, v): return float(np.log(v)) if LOG_SCALE else transform(name, v)
def inv(name, t): return float(np.exp(t)) if LOG_SCALE else inverse(name, t)

def solve(name, value, starts):
    best = None
    for th in starts:
        if a.offset:
            c = deepcopy(cfg); c["fit"]["fixed_log_f_p65"] = float(np.log(value))
            g = fit_model(df, c, r["variant"], engine=engine, initial=th, multistarts=1, fixed=fixed0 or None, predictor=pred)
        else:
            g = fit_model(df, cfg, r["variant"], engine=engine, fixed={**fixed0, name: float(value)}, initial=th, multistarts=1, predictor=pred)
        if best is None or g.result["objective"] < best.result["objective"]: best = g
    return best

new_rows, n_fits = [], 0
for name in (a.params or list(prof.parameter.unique())):
    g = prof[prof.parameter == name].sort_values("fixed_value")
    if name not in cuts: print(f"{name}: no cut-off, skipped", flush=True); continue
    cut = cuts[name]
    base = g[~g.refined.astype(bool)].fixed_value.to_numpy(float)
    spacing = float(np.median(np.diff([tr(name, v) for v in base])))
    target = spacing / 2 ** a.levels
    theta_cols = [c for c in g.columns if c not in ("parameter", "fixed_value", "objective", "delta_objective", "optimizer_success", "refined")]
    pts = {float(v): (float(d), {k: float(x) for k, x in zip(theta_cols, row)}) for v, d, row in zip(g.fixed_value, g.delta_objective, g[theta_cols].to_numpy())}
    q_base = float(np.median(g.objective.to_numpy(float) - g.delta_objective.to_numpy(float)))
    if abs(q_base - q0) > 0.05:
        raise SystemExit(f"{name}: stored baseline {q_base:.4f} differs from the re-evaluated optimum {q0:.4f} by more than 0.05; check the path count")
    print(f"{name}: stored baseline Q = {q_base:.4f} (re-evaluated optimum {q0:.4f}); increments use the stored baseline", flush=True)
    while n_fits < a.max_points:
        xs = sorted(pts); done = True
        for lo, hi in zip(xs, xs[1:]):
            dlo, dhi = pts[lo][0], pts[hi][0]
            if (dlo - cut) * (dhi - cut) >= 0: continue                      # no crossing in this interval
            if tr(name, hi) - tr(name, lo) <= target * 1.0000001: continue   # already fine enough
            m = inv(name, 0.5 * (tr(name, lo) + tr(name, hi)))
            if m in pts: continue
            f = solve(name, m, [warm_start(pts[lo][1]), warm_start(pts[hi][1]), warm_start(r["theta"])]); n_fits += 1
            d = f.result["objective"] - q_base
            pts[float(m)] = (d, f.result["theta"])
            new_rows.append({"parameter": name, "fixed_value": float(m), "objective": f.result["objective"], "delta_objective": d,
                             "optimizer_success": f.result["optimizer_success"], "refined": True, **f.result["theta"]})
            print(f"  {name}: {m:.6g} -> dQ {d:.3f} (bracket {tr(name,hi)-tr(name,lo):.4g}, target {target:.4g})", flush=True)
            done = False
            break
        if done: break
    xs = sorted(pts)
    widths = [tr(name, hi) - tr(name, lo) for lo, hi in zip(xs, xs[1:]) if (pts[lo][0] - cut) * (pts[hi][0] - cut) < 0]
    print(f"{name}: cut {cut:.3f}, base spacing {spacing:.4g}, crossings now bracketed to " +
          ", ".join(f"{w/spacing:.4f} base" for w in widths), flush=True)
    if any(w > target * 1.0000001 for w in widths):
        raise SystemExit(f"{name}: a crossing is still wider than the target {target:.4g} "
                         f"(--max-points reached after {n_fits} fits); rerun with a larger --max-points")

if new_rows:
    if a.out:
        dest = result_path(a.fit, f"{a.out}.csv"); pd.DataFrame(new_rows).to_csv(dest, index=False)
    else:
        dest = path; pd.concat([prof, pd.DataFrame(new_rows)]).sort_values(["parameter", "fixed_value"]).reset_index(drop=True).to_csv(dest, index=False)
    print(f"{len(new_rows)} new points ->", dest)
else:
    print("nothing to refine")
