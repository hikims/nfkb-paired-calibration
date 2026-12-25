"""[calc 25] Merge the shards of a parametric bootstrap run with calc_11 --range into one table and its summary.
input : results/bootstrap_<tag>_part*.csv (same --null/--alt/--resample/--seed in every shard)
output: results/bootstrap_<tag>.csv, results/bootstrap_<tag>_summary.json
run   : python3 scripts/calc_25_merge_bootstrap.py --null fit_P2h --alt fit_P4ah --resample columns --replicates 1024 --tag _m1024
"""
import argparse, glob
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser()
ap.add_argument("--null", required=True); ap.add_argument("--alt", default=None)
ap.add_argument("--replicates", type=int, required=True); ap.add_argument("--variance-df", type=int, default=0)
ap.add_argument("--resample", choices=["ratios", "columns"], default="ratios"); ap.add_argument("--profile-cal", action="store_true")
ap.add_argument("--tag", default=""); ap.add_argument("--keep-parts", action="store_true")
a = ap.parse_args()
tag = a.null + (f"_vs_{a.alt}" if a.alt else "") + (f"_vdf{a.variance_df}" if a.variance_df > 0 else "") + ("_cols" if a.resample == "columns" else "") + a.tag
parts = sorted(glob.glob(str(RESULTS / f"bootstrap_{tag}_part*.csv")))
if not parts: raise SystemExit(f"no shards bootstrap_{tag}_part*.csv")
out = pd.concat([pd.read_csv(p) for p in parts]).sort_values("replicate").reset_index(drop=True)
if out.replicate.duplicated().any(): raise SystemExit("duplicate replicate indices across shards")
missing = sorted(set(range(int(out.replicate.max()) + 1)) - set(out.replicate))
if missing: print(f"warning: replicates missing: {missing[:20]}{'...' if len(missing) > 20 else ''}")
fit0, df = load_fit(a.null); r0 = fit0.result; alt = load_fit(a.alt)[0].result if a.alt else None
n_obs = len(r0["readouts"]) * len(r0["train_doses"])
out.to_csv(RESULTS / f"bootstrap_{tag}.csv", index=False)
summary = bootstrap_summary(out, r0, alt, a.null, a.alt, len(out), a.replicates, a.variance_df, a.resample, a.profile_cal, n_obs)
summary["shards"] = [Path(p).name for p in parts]
(RESULTS / f"bootstrap_{tag}_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print(json.dumps(summary, indent=2)); print("->", RESULTS / f"bootstrap_{tag}_summary.json")
