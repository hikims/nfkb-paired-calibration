"""[calc 12] Error-model sensitivity: refit one variant under the four working covariances
(independent/paired x pooled/per-dose) and report Q, dof and the parameters. Shows whether the conclusions depend on
the unverified replicate structure of the three columns.
input : config/study.json, data/western_blot.csv     output: results/error_model_sensitivity_<variant>.csv
run   : python3 scripts/calc_12_error_model_sensitivity.py --variant P2 --replicates 512
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa
from nfkb_data import ERROR_MODELS

ap = argparse.ArgumentParser(); ap.add_argument("--variant", default="P2", choices=["P1", "P2", "P3", "P4", "P4a", "P1h", "P2h", "P4ah"])
ap.add_argument("--config", default="study.json"); ap.add_argument("--replicates", type=int, default=None); ap.add_argument("--dt", type=float, default=None); ap.add_argument("--free-p65-offset", action="store_true")
a = ap.parse_args()
cfg0, df, metadata = study(a.config, a.replicates, a.dt); engine = Engine(); rows = []
for em in ERROR_MODELS:
    cfg = deepcopy(cfg0)
    try:
        S, notes = covariance_for(df, cfg, em, 0.10)
    except Exception as exc:
        rows.append({"error_model": em, "status": f"not positive definite: {exc}"}); continue
    cfg["fit"]["log_ratio_covariance"] = S.tolist(); cfg["fit"]["free_p65_offset"] = bool(a.free_p65_offset)
    f = fit_model(df, cfg, a.variant, engine=engine); r = f.result
    n_par = len(r["free_parameters"]) + len(r.get("extra_parameters", [])); dof = len(r["observed_ratios"]) - n_par
    rows.append({"error_model": em, "status": "ok", "Q": r["objective"], "dof": dof, "near_bounds": ",".join(r.get("near_bounds", [])) or "-",
                 "p65_offset_factor": r.get("p65_offset_factor"), **{f"theta_{k}": v for k, v in r["theta"].items() if k in r["free_parameters"]}})
    print(f"{em}: Q = {r['objective']:.3f}, theta = {{{', '.join(f'{k}={v:.4g}' for k, v in r['theta'].items() if k in r['free_parameters'])}}}")
out = pd.DataFrame(rows); name = f"error_model_sensitivity_{a.variant}{'_p65off' if a.free_p65_offset else ''}.csv"
out.to_csv(RESULTS / name, index=False); print(out.round(4).to_string(index=False)); print("->", RESULTS / name)
