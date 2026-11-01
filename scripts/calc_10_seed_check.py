"""[calc 10] Seed check: refit one variant with different random seeds at the same numerical setting.
Shows how much theta_hat and Q move with the Monte Carlo sample (not with the data).
input : results/<prefix>_result.json      output: results/<prefix>_seed_check.csv
run   : python3 scripts/calc_10_seed_check.py --fit fit_P4 --seeds 1,2,3
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--seeds", default="1,2,3"); a = ap.parse_args()
fit, df = load_fit(a.fit); r = fit.result
rows = [{"seed": r["config"]["model"]["seed"], "Q": r["objective"], **{f"theta_{k}": v for k, v in r["theta"].items()}, "near_bounds": ",".join(r.get("near_bounds", [])) or "-", "source": "original fit"}]
for seed in [int(s) for s in a.seeds.split(",")]:
    c = deepcopy(r["config"]); c["model"]["seed"] = seed
    f = fit_model(df, c, r["variant"], engine=fit.predictor.engine)
    rows.append({"seed": seed, "Q": f.result["objective"], **{f"theta_{k}": v for k, v in f.result["theta"].items()}, "near_bounds": ",".join(f.result.get("near_bounds", [])) or "-", "source": "refit"})
    print(f"seed {seed}: Q = {f.result['objective']:.4f}, theta = {f.result['theta']}")
out = pd.DataFrame(rows); out.to_csv(result_path(a.fit, "seed_check.csv"), index=False)
print(out.round(4).to_string(index=False)); print("->", result_path(a.fit, "seed_check.csv"))
