"""Shared helpers for calc_*.py and plot_*.py (paths, config loading, fit save/load).

Layout (project root = code/):
  src/        C++ model, C ABI, CLI drivers          scripts/   Python (this folder)
  config/     study.json, higher_resolution.json     data/      western_blot.csv, metadata.json
  results/    flat CSV/JSON, one prefix per fit      figure/    PNG per fit + figure_index.txt
"""
from __future__ import annotations
import json, sys
from copy import deepcopy
from pathlib import Path
import numpy as np
import pandas as pd

SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS))
ROOT = SCRIPTS.parent
CONFIG, DATA, RESULTS, FIGURE = ROOT / "config", ROOT / "data", ROOT / "results", ROOT / "figure"

from nfkb_data import load_data, summarize, observed_vector, covariance_for     # noqa: E402
from nfkb_inference import load_config, fit_model, profile_fit, Predictor, Fit, variant_parameters  # noqa: E402
from nfkb_native import Engine, native_config                                      # noqa: E402

MAPPINGS = {"default": {}, "ikba_to_ikk": {"ikba": "NEMO_IKKa_IKKb"}}


def study(config_name: str = "study.json", replicates: int | None = None, dt: float | None = None,
          horizon: float | None = None, mapping: str = "default", scenario: str | None = None):
    """Load config + data, apply overrides, and attach the fixed GLS covariance. Returns (cfg, df, metadata)."""
    cfg = load_config(CONFIG / config_name)
    df = load_data(DATA / "western_blot.csv")
    metadata = json.loads((DATA / "metadata.json").read_text(encoding="utf-8"))
    for key, val in (("replicates", replicates), ("dt", dt), ("horizon", horizon)):
        if val is not None:
            cfg["model"][key] = val
    if scenario:
        cfg["model"]["scenario"] = scenario
    cfg["observations"]["readout_nodes"] = dict(MAPPINGS[mapping])
    native_config(cfg["model"], cfg["fit"]["initial"])          # validates time grid / horizon
    error = cfg.get("error_model", {"name": "independent_pooled", "paired_shrinkage": .10})
    S, notes = covariance_for(df, cfg, error["name"], error.get("paired_shrinkage", .10))
    cfg["fit"]["objective"] = "gls_log_ratio"
    cfg["fit"]["log_ratio_covariance"] = S.tolist()
    cfg["fit"]["covariance_description"] = notes
    return cfg, df, metadata


def result_path(prefix: str, suffix: str) -> Path:
    RESULTS.mkdir(parents=True, exist_ok=True)
    return RESULTS / f"{prefix}_{suffix}"


def fig_dir(name: str) -> Path:
    d = FIGURE / name
    d.mkdir(parents=True, exist_ok=True)
    return d


def save_fit(prefix: str, fit: Fit, note: str = "") -> dict:
    """Write results/<prefix>_parameters.csv, _residuals.csv, _curve.csv, _summary.json, _result.json."""
    r = fit.result
    theta = r["theta"]
    doses = [float(d) for d in r["train_doses"]]
    readouts = r["readouts"]
    obs = np.asarray(r["observed_ratios"], float)
    pred = fit.predictor.predict(np.array(doses), theta)
    f = r.get("p65_offset_factor") or 1.0
    if f != 1.0: pred = pred * np.array([f if ro == "p65" else 1.0 for ro in readouts])[None, :]
    sd = np.sqrt(np.diag(np.asarray(r["config"]["fit"]["log_ratio_covariance"], float)))
    rows, k = [], 0
    for j, ro in enumerate(readouts):
        for i, d in enumerate(doses):
            e = float(np.log(pred[i, j]) - np.log(obs[k]))
            rows.append({"readout": ro, "dose_ug_ml": d, "observed_ratio": obs[k], "model_ratio": float(pred[i, j]),
                         "log_residual_model_minus_obs": e, "measurement_sd_log": float(sd[k]), "standardized_residual": e / sd[k]})
            k += 1
    pd.DataFrame(rows).to_csv(result_path(prefix, "residuals.csv"), index=False)
    pd.DataFrame([{"parameter": p, "value": theta[p], "free": p in r["free_parameters"]} for p in theta]).to_csv(result_path(prefix, "parameters.csv"), index=False)
    curve = np.array([0, 5, 10, 25, 50, 75, 100, 125, 150, 175, 200, 250, 300], float)
    cp = fit.predictor.predict(curve, theta)
    if f != 1.0: cp = cp * np.array([f if ro == "p65" else 1.0 for ro in readouts])[None, :]
    pd.DataFrame({"dose_ug_ml": curve, **{f"model_ratio_{ro}": cp[:, j] for j, ro in enumerate(readouts)}}).to_csv(result_path(prefix, "curve.csv"), index=False)
    from scipy.stats import chi2
    n_obs, n_par = len(obs), len(r["free_parameters"]) + len(r.get("extra_parameters", [])); dof = n_obs - n_par
    summary = {"prefix": prefix, "variant": r["variant"], "free_parameters": r["free_parameters"], "theta": theta,
               "Q": r["objective"], "n_obs": n_obs, "n_params": n_par, "dof": dof,
               "Q_per_dof": r["objective"] / dof if dof > 0 else None,
               "chi2_tail_prob_approx": float(chi2.sf(r["objective"], dof)) if dof > 0 else None,
               "AIC": r["objective"] + 2 * n_par,
               "AICc": r["objective"] + 2 * n_par + (2 * n_par * (n_par + 1) / (n_obs - n_par - 1) if n_obs - n_par - 1 > 0 else float("nan")),
               "near_bounds": r.get("near_bounds", []), "optimizer_success": r.get("optimizer_success"),
               "readout_nodes": r.get("readout_nodes"), "scenario": r["config"]["model"]["scenario"],
               "replicates": r["config"]["model"]["replicates"], "dt": r["config"]["model"]["dt"],
               "horizon": r["config"]["model"]["horizon"], "parameterization": r.get("parameterization"),
               "p65_offset_factor": r.get("p65_offset_factor"), "extra_parameters": r.get("extra_parameters", []), "note": note}
    result_path(prefix, "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    result_path(prefix, "result.json").write_text(json.dumps(r, indent=2, default=float), encoding="utf-8")
    return summary


def load_fit(prefix: str):
    """Rebuild (Fit, df) from results/<prefix>_result.json (the predictor re-simulates as needed)."""
    r = json.loads(result_path(prefix, "result.json").read_text(encoding="utf-8"))
    df = load_data(DATA / "western_blot.csv")
    obs = observed_vector(df, r["readouts"], r["train_doses"])
    if not np.allclose(obs, r["observed_ratios"], rtol=1e-12, atol=1e-14):
        raise ValueError(f"data/western_blot.csv changed since {prefix} was fitted")
    return Fit(r, Predictor(r["config"])), df


def read_summary(prefix: str) -> dict:
    return json.loads(result_path(prefix, "summary.json").read_text(encoding="utf-8"))


def write_figure_index() -> None:
    """figure/figure_index.txt: every PNG relative to figure/ (same convention as the simulator repo)."""
    FIGURE.mkdir(parents=True, exist_ok=True)
    items = sorted(str(p.relative_to(FIGURE)) for p in FIGURE.rglob("*.png"))
    (FIGURE / "figure_index.txt").write_text("\n".join(items) + ("\n" if items else ""), encoding="utf-8")
