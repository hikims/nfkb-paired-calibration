"""[calc 2] Fit one model variant.
variants: P1 shared inhibition input (s, kappa) | P2 + p65 relative strength | P3 + p65 dose scale kappa_p65 | P4 both
          P4a = P4 with the direct term parameterised by its saturated amplitude A_p65 (identifiable when the upstream input is linear)
option  : --free-p65-offset adds a p65-specific multiplicative offset of the LPS reference (tests whether the P4 gain is a normalisation artefact)
input : config/study.json, data/western_blot.csv
output: results/<prefix>_parameters.csv, _residuals.csv, _curve.csv, _summary.json, _result.json  (prefix = fit_<variant>[_<mapping>][_<scenario>])
run   : python3 scripts/calc_02_fit_model.py --variant P3 --replicates 512 --dt 0.01
        python3 scripts/calc_02_fit_model.py --variant P2 --mapping ikba_to_ikk
"""
import argparse
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser()
ap.add_argument("--variant", default="P1", choices=["P1", "P2", "P3", "P4", "P4a", "P1h", "P2h", "P4ah"])
ap.add_argument("--free-p65-offset", action="store_true", help="fit a p65-specific multiplicative offset of the LPS reference (observation nuisance parameter)")
ap.add_argument("--config", default="study.json")
ap.add_argument("--mapping", default="default", choices=list(MAPPINGS))
ap.add_argument("--scenario", default=None, help="canonical | il1r_only | tnfr_only | combined")
ap.add_argument("--replicates", type=int, default=None); ap.add_argument("--dt", type=float, default=None); ap.add_argument("--horizon", type=float, default=None)
ap.add_argument("--prefix", default=None)
ap.add_argument("--init-from", default=None, help="results prefix whose fitted theta is used as the starting point (e.g. fit_P2 for a nested extension)")
ap.add_argument("--multistarts", type=int, default=None)
ap.add_argument("--fix", action="append", default=[], metavar="NAME=VALUE", help="hold a parameter of the variant fixed (repeatable), e.g. --fix p65_scale=0 for the candidate without a direct p65 input; use --prefix to name the result")
a = ap.parse_args()
cfg, df, metadata = study(a.config, a.replicates, a.dt, a.horizon, a.mapping, a.scenario)
cfg["fit"]["free_p65_offset"] = bool(a.free_p65_offset)
prefix = a.prefix or "fit_" + a.variant + ("" if a.mapping == "default" else "_" + a.mapping) + ("" if not a.scenario else "_" + a.scenario) + ("_p65off" if a.free_p65_offset else "")
print(f"{a.variant}: free parameters {variant_parameters(a.variant, cfg['fit']['parameterization'])}, "
      f"paths {cfg['model']['replicates']}, dt {cfg['model']['dt']}, T {cfg['model']['horizon']}")
init = None
if a.init_from:
    init = {k: v for k, v in read_summary(a.init_from)["theta"].items() if k in cfg["fit"]["bounds"]}
    init = {k: min(max(v, cfg["fit"]["bounds"][k][0]), cfg["fit"]["bounds"][k][1]) for k, v in init.items()}
fixed = {k: float(v) for k, v in (x.split("=", 1) for x in a.fix)}
fit = fit_model(df, cfg, a.variant, engine=Engine(), initial=init, multistarts=a.multistarts, fixed=fixed or None)
s = save_fit(prefix, fit, note=f"config={a.config}, mapping={a.mapping}, scenario={a.scenario or cfg['model']['scenario']}, init_from={a.init_from}")
print(f"theta = {s['theta']}\nQ = {s['Q']:.4f}, dof = {s['dof']}, approx p = {s['chi2_tail_prob_approx']:.4f}, AICc = {s['AICc']:.2f}, near bounds = {s['near_bounds']}"
      + (f", p65 offset factor = {s['p65_offset_factor']:.4f}" if s.get('p65_offset_factor') else ""))
print(pd.read_csv(result_path(prefix, "residuals.csv")).round(4).to_string(index=False)); print("->", RESULTS / (prefix + "_*"))
