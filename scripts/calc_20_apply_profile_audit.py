"""[calc 20] Apply the profile audit: replace every stored profile objective by the lower value found from
neighbouring starts (results/<prefix>_profile_consistency.csv from calc_17). The original file is kept as *_profile_raw.csv.
run   : python3 scripts/calc_20_apply_profile_audit.py --fit fit_P4a
"""
import argparse, shutil
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); a = ap.parse_args()
prof, audit = result_path(a.fit, "profile.csv"), result_path(a.fit, "profile_consistency.csv")
p = pd.read_csv(prof); c = pd.read_csv(audit)
raw = result_path(a.fit, "profile_raw.csv")
if not raw.exists(): shutil.copy2(prof, raw)
theta_cols = [k for k in c.columns if k.startswith("theta_")]
m = p.merge(c[["parameter", "fixed_value", "Q_best_after_audit"] + theta_cols], on=["parameter", "fixed_value"], how="left")
better = (m.Q_best_after_audit < m.objective - 1e-6).to_numpy(); changed = int(better.sum())
for k in theta_cols:                       # write the improved solution back so later audits/plots start from it
    name = k[6:]
    if name in p.columns: p.loc[better, name] = m.loc[better, k].to_numpy()
p["objective"] = m[["objective", "Q_best_after_audit"]].min(axis=1).to_numpy(); p.to_csv(prof, index=False)
print(f"{changed} profile point(s) lowered; original kept as {raw.name} ->", prof)
