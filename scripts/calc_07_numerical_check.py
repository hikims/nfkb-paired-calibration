"""[calc 7] Numerical error at the fitted parameters, separated from parameter uncertainty.
  paths   : B, 2B, 4B with common random numbers, plus 3 independent seeds at B
  dt      : dt/2 and dt/4 with COUPLED Brownian increments (fine increments summed -> same path), via nfkb_refine
  horizon : T and 2T end-point ratios (steady-state assumption)
For every setting the response ratios and the fixed-parameter Q are recorded.
input : results/<prefix>_result.json      output: results/<prefix>_numerical_stability.csv
run   : python3 scripts/calc_07_numerical_check.py --fit fit_P2 --seeds 11,22,33
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--seeds", default="11,22,33")
ap.add_argument("--path-multipliers", default="2,4"); ap.add_argument("--dt-factors", default="2,4"); ap.add_argument("--horizon-multipliers", default="2")
a = ap.parse_args(); fit, df = load_fit(a.fit); r = fit.result; cfg0 = r["config"]; theta = r["theta"]
readouts, doses = r["readouts"], [float(d) for d in r["train_doses"]]; engine = fit.predictor.engine
S = np.asarray(cfg0["fit"]["log_ratio_covariance"], float); L = np.linalg.cholesky(S)
y = np.log(observed_vector(df, readouts, doses)); sd = np.sqrt(np.diag(S))
node_ids = fit.predictor.node_ids; f_off = r.get("p65_offset_factor") or 1.0
offset = np.array([f_off if ro == "p65" else 1.0 for ro in readouts])


def ratios_from_endpoints(ep_by_dose):
    """ep_by_dose[dose] -> (replicates, 22); returns (n_doses, n_readouts) ratios to dose 0."""
    ref = ep_by_dose[0.0].mean(axis=0)
    return np.array([[ep_by_dose[d].mean(axis=0)[n] / ref[n] for n in node_ids] for d in doses]) * offset[None, :]


def q_of(ratio):
    e = np.linalg.solve(L, np.log(ratio).T.ravel() - y); return float(e @ e)


rows = []
def record(setting, value, ratio, base=None):
    q = q_of(ratio)
    for j, ro in enumerate(readouts):
        for i, d in enumerate(doses):
            rows.append({"setting": setting, "value": value, "readout": ro, "dose_ug_ml": d, "ratio": float(ratio[i, j]),
                         "diff_vs_baseline": float(ratio[i, j] - base[i, j]) if base is not None else 0.0,
                         "diff_over_measurement_sd": float((np.log(ratio[i, j]) - np.log(base[i, j])) / sd[j * len(doses) + i]) if base is not None else 0.0,
                         "Q_fixed_theta": q})
    return q

def simulate_ratio(cfg, seed=None):
    c = deepcopy(cfg)
    if seed is not None: c["model"]["seed"] = seed
    sim = engine.simulate(c["model"], theta, [0.0] + doses)
    return ratios_from_endpoints({float(d): sim.endpoints[i] for i, d in enumerate([0.0] + doses)})

base = simulate_ratio(cfg0); q0 = record("baseline", cfg0["model"]["replicates"], base)
print(f"baseline Q at fixed theta = {q0:.4f} (fit reported {r['objective']:.4f})")
for m in [int(x) for x in a.path_multipliers.split(",") if x]:
    c = deepcopy(cfg0); c["model"]["replicates"] = cfg0["model"]["replicates"] * m
    print(f"paths x{m}: Q = {record('paths', c['model']['replicates'], simulate_ratio(c), base):.4f}")
for sd_ in [int(x) for x in a.seeds.split(",") if x]:
    print(f"seed {sd_}: Q = {record('seed', sd_, simulate_ratio(cfg0, sd_), base):.4f}")
for fct in [int(x) for x in a.dt_factors.split(",") if x]:
    ep, auc, diag = engine.refine(cfg0["model"], {**fit.predictor.shape, **__import__('nfkb_inference').engine_theta(theta)}, [0.0] + doses, factor=fct)
    coarse = ratios_from_endpoints({float(d): ep[i, 0] for i, d in enumerate([0.0] + doses)})
    fine = ratios_from_endpoints({float(d): ep[i, 1] for i, d in enumerate([0.0] + doses)})
    print(f"dt/{fct} (coupled paths): coarse Q = {q_of(coarse):.4f}, fine Q = {record('dt_coupled', cfg0['model']['dt'] / fct, fine, coarse):.4f}, "
          f"max |dratio| = {np.abs(fine - coarse).max():.5f}")
for m in [int(x) for x in a.horizon_multipliers.split(",") if x]:
    c = deepcopy(cfg0); c["model"]["horizon"] = cfg0["model"]["horizon"] * m
    print(f"horizon x{m}: Q = {record('horizon', c['model']['horizon'], simulate_ratio(c), base):.4f}")
out = pd.DataFrame(rows); out.to_csv(result_path(a.fit, "numerical_stability.csv"), index=False)
print(out.groupby(["setting", "value"]).agg(max_abs_diff=("diff_vs_baseline", lambda v: np.abs(v).max()),
      max_diff_over_sd=("diff_over_measurement_sd", lambda v: np.abs(v).max()), Q=("Q_fixed_theta", "first")).round(4).to_string())
print("->", result_path(a.fit, "numerical_stability.csv"))
