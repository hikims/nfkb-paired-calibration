"""Report the 95% profile ranges of a fit.

A range is the set of grid values whose delta_objective stays at or below the
bootstrap-calibrated cut-off of that parameter; the endpoints are interpolated
linearly between the last point inside and the first point outside.  Run
calc_27_refine_crossings.py first so that the crossings are resolved finely.
"""
import argparse
import json

import pandas as pd

from nfkb_common import result_path

ap = argparse.ArgumentParser()
ap.add_argument("--fit", required=True)
ap.add_argument("--profile", default="profile_fine", help="profile table, without the fit prefix")
ap.add_argument("--bootstrap", required=True, help="bootstrap summary json with profile_threshold_95_mc")
ap.add_argument("--merge", action="store_true", help="merge <fit>_cross_<param>.csv files into the profile table first")
a = ap.parse_args()

path = result_path(a.fit, f"{a.profile}.csv")
prof = pd.read_csv(path)

if a.merge:
    added = []
    for param in sorted(prof["parameter"].unique()):
        extra = result_path(a.fit, f"cross_{param}.csv")
        if extra.exists():
            prof = pd.concat([prof, pd.read_csv(extra)])
            added.append(param)
    # keep the better of any duplicated grid point, so that merging twice is harmless
    prof = (prof.sort_values(["parameter", "fixed_value", "objective"])
                .drop_duplicates(["parameter", "fixed_value"], keep="first")
                .reset_index(drop=True))
    prof.to_csv(path, index=False)
    print(f"merged refined crossings for {', '.join(added)} into {path.name}")

cuts = json.loads(result_path(a.bootstrap, "summary.json").read_text())["profile_threshold_95_mc"]

for param, block in prof.groupby("parameter"):
    block = block.sort_values("fixed_value").reset_index(drop=True)
    cut = cuts[param]
    xs = block["fixed_value"].to_numpy(float)
    ds = block["delta_objective"].to_numpy(float)
    inside = ds <= cut
    if not inside.any():
        print(f"{param:>10}: no computed point within the cut-off {cut:.3f}")
        continue

    def cross(i, j):
        """cut-off crossing between the computed points i (inside) and j (outside), linear in the parameter"""
        return xs[i] + (cut - ds[i]) * (xs[j] - xs[i]) / (ds[j] - ds[i])

    # connected runs of accepted points; a run that reaches the end of the grid is open on that side
    runs, k = [], 0
    while k < len(xs):
        if not inside[k]:
            k += 1; continue
        lo = k
        while k + 1 < len(xs) and inside[k + 1]:
            k += 1
        runs.append((lo, k)); k += 1

    parts = []
    for lo, hi in runs:
        left = f"{cross(lo, lo - 1):.6g}" if lo > 0 else f"<= {xs[0]:.6g} (open)"
        right = f"{cross(hi, hi + 1):.6g}" if hi + 1 < len(xs) else f">= {xs[-1]:.6g} (open)"
        parts.append(f"{left} .. {right}")
    note = "" if len(runs) == 1 else f"   WARNING: {len(runs)} separate accepted intervals, not one range"
    print(f"{param:>10}: cut {cut:.3f}  range " + "  |  ".join(parts) +
          f"   [{len(xs)} computed points, {int((~inside).sum())} above the cut-off]" + note)
