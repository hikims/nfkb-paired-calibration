"""[calc 23] Re-optimize isolated profile grid points whose objective exceeds both neighbours by more than --jump
(optimizer failures), starting from each neighbour's solution; the lower objective replaces the stored point.
input : results/<prefix>_profile.csv, _result.json   output: the same profile CSV (updated in place) + _profile_spikes.csv
run   : python3 scripts/calc_23_profile_spike_fix.py --fit fit_P4ah --replicates 1024 --jump 5
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--replicates", type=int, default=None); ap.add_argument("--jump", type=float, default=5.0)
a = ap.parse_args(); fit, df = load_fit(a.fit); cfg = deepcopy(fit.result["config"])
if a.replicates: cfg["model"]["replicates"] = a.replicates
pred = Predictor(cfg, fit.predictor.engine); prof = pd.read_csv(result_path(a.fit, "profile.csv")); log = []
theta_cols = [c for c in prof.columns if c not in ("parameter", "fixed_value", "objective", "delta_objective", "optimizer_success")]
for par in prof.parameter.unique():
    idx = prof.index[prof.parameter == par]; g = prof.loc[idx].sort_values("fixed_value"); ii = list(g.index)
    for k in range(1, len(ii) - 1):
        q, ql, qr = g.loc[ii[k], "objective"], g.loc[ii[k-1], "objective"], g.loc[ii[k+1], "objective"]
        if q > max(ql, qr) + a.jump:
            best = None
            for nb in (ii[k-1], ii[k+1]):
                init = {c: float(g.loc[nb, c]) for c in theta_cols if c in cfg["fit"]["bounds"]}
                f = fit_model(df, cfg, fit.result["variant"], engine=fit.predictor.engine, fixed={par: float(g.loc[ii[k], "fixed_value"])}, initial=init, multistarts=1, predictor=pred)
                if best is None or f.result["objective"] < best.result["objective"]: best = f
            log.append({"parameter": par, "fixed_value": g.loc[ii[k], "fixed_value"], "Q_old": q, "Q_new": best.result["objective"]})
            if best.result["objective"] < q:
                prof.loc[ii[k], "objective"] = best.result["objective"]; prof.loc[ii[k], "optimizer_success"] = best.result["optimizer_success"]
                for c in theta_cols:
                    if c in best.result["theta"]: prof.loc[ii[k], c] = best.result["theta"][c]
            print(f"{par} = {g.loc[ii[k], 'fixed_value']:.4g}: Q {q:.2f} -> {best.result['objective']:.2f}", flush=True)
qbest = prof.objective.min(); prof["delta_objective"] = prof.objective - qbest
prof.to_csv(result_path(a.fit, "profile.csv"), index=False); pd.DataFrame(log).to_csv(result_path(a.fit, "profile_spikes.csv"), index=False)
print(f"{len(log)} point(s) re-optimized ->", result_path(a.fit, "profile.csv"))
