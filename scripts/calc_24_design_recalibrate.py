"""[calc 24] Design-specific selection thresholds from the stored virtual-design draws (no simulation).
For each design, the threshold is the 95% quantile of dQ = Q_null - Q_alt in the sets generated from the restricted
variant under that design; the selection frequency of the extended variant is then re-counted with that threshold.
input : results/design_gain_draws<tag>.csv (calc_19)        output: results/design_recalibrated.csv
run   : python3 scripts/calc_24_design_recalibrate.py --tags _current _1025 _102575150 --null fit_P2h --alt fit_P4ah --fixed 2.79
"""
import argparse
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--tags", nargs="+", default=["_current", "_1025", "_102575150"])
ap.add_argument("--null", default="fit_P2h"); ap.add_argument("--alt", default="fit_P4ah"); ap.add_argument("--fixed", type=float, default=2.79)
a = ap.parse_args(); rows = []
for tag in a.tags:
    D = pd.read_csv(RESULTS / f"design_gain_draws{tag}.csv")
    for design, g in D.groupby("design", sort=False):
        dn, da = g[g.generator == a.null].dQ, g[g.generator == a.alt].dQ; thr = float(np.quantile(dn, 0.95))
        rows.append({"design": design, "n_null": len(dn), "n_alt": len(da), "threshold_fixed": a.fixed, "false_selection_fixed": float(np.mean(dn > a.fixed)),
                     "alt_selected_fixed": float(np.mean(da > a.fixed)), "threshold_design_calibrated": thr, "alt_selected_calibrated": float(np.mean(da > thr)),
                     "alt_dQ_min": float(da.min()), "alt_dQ_median": float(da.median())})
out = pd.DataFrame(rows); out.to_csv(RESULTS / "design_recalibrated.csv", index=False); print(out.round(3).to_string(index=False)); print("->", RESULTS / "design_recalibrated.csv")
