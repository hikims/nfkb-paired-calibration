"""[calc 5] Predict new concentrations (run BEFORE the validation experiment; keep the JSON unchanged afterwards).
input : results/<prefix>_result.json        output: results/<prefix>_predictions.csv, _predictions.json (hash + timestamp)
run   : python3 scripts/calc_05_predict_new_doses.py --fit fit_P3 --doses 25,75,150
"""
import argparse, hashlib
from datetime import datetime, timezone
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--doses", default="25,75,150"); a = ap.parse_args()
fit, df = load_fit(a.fit); r = fit.result; doses = np.array([float(x) for x in a.doses.split(",")])
pred, det = fit.predictor.predict(doses, r["theta"], return_details=True)
f_off = r.get("p65_offset_factor") or 1.0        # treated-p65 scale factor of the +f specifications applies to every positive dose
if f_off != 1.0: pred = pred * np.array([f_off if ro == "p65" else 1.0 for ro in r["readouts"]])[None, :]
rows = [{"readout": ro, "dose_ug_ml": float(d), "predicted_ratio": float(pred[i, j]), "mc_se_ratio": float(det["mc_se"][i, j]),
         "used_for_calibration": float(d) in [float(x) for x in r["train_doses"]]} for j, ro in enumerate(r["readouts"]) for i, d in enumerate(doses)]
out = pd.DataFrame(rows); out.to_csv(result_path(a.fit, "predictions.csv"), index=False)
payload = {"fit": a.fit, "variant": r["variant"], "theta": r["theta"], "locked_at_utc": datetime.now(timezone.utc).isoformat(),
           "result_sha256": hashlib.sha256(result_path(a.fit, "result.json").read_bytes()).hexdigest(), "predictions": rows}
result_path(a.fit, "predictions.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
print(out.round(4).to_string(index=False)); print("->", result_path(a.fit, "predictions.json"), "(keep this file; do not edit after the experiment)")
