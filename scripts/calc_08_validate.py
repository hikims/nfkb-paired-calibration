"""[calc 8] Validation: compare a NEW experiment with the stored predictions (no refit).
input : results/<prefix>_predictions.json, new CSV in the format of data/new_experiment_TEMPLATE.csv (must include its own LPS-only rows)
output: results/<prefix>_validation.csv
run   : python3 scripts/calc_08_validate.py --fit fit_P3 --new-data data/validation_2026-XX.csv --tolerance-log 0.15
"""
import argparse
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--new-data", required=True); ap.add_argument("--tolerance-log", type=float, required=True); a = ap.parse_args()
locked = json.loads(result_path(a.fit, "predictions.json").read_text(encoding="utf-8")); summ = summarize(load_data(Path(a.new_data)))
rows = []
for p in locked["predictions"]:
    g = summ[(summ.readout == p["readout"]) & (summ.condition == "treated") & np.isclose(summ.dose_ug_ml, p["dose_ug_ml"])]
    if g.empty: rows.append({**p, "status": "no data"}); continue
    obs = float(g.ratio_to_lps.iloc[0]); err = float(np.log(obs) - np.log(p["predicted_ratio"]))
    rows.append({**p, "observed_ratio_new": obs, "log_error": err, "within_tolerance": abs(err) <= a.tolerance_log, "status": "evaluated"})
out = pd.DataFrame(rows); out.to_csv(result_path(a.fit, "validation.csv"), index=False)
print(out.round(4).to_string(index=False)); print(f"tolerance |log error| <= {a.tolerance_log} (fixed before the experiment)  ->", result_path(a.fit, "validation.csv"))
