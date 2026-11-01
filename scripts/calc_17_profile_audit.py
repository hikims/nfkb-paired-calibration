"""[calc 17] Profile audit: are the stored optimum and the 1-D / 2-D profiles mutually consistent?
  (a) Q recomputed at the stored optimum vs the reported Q
  (b) 1-D profiles: every grid point re-optimised from both neighbouring solutions; a lower Q means the stored point was not a minimum
  (c) 2-D grid: delta_Q at the optimum must be 0; for each column, min over the second parameter is compared with the 1-D profile
  (d) optional reparameterisation check: predictions of fit_P4 mapped to A_p65 vs fit_P4a at the same inhibition input
input : results/<prefix>_result.json, _profile.csv, _joint_<p1>_<p2>.csv
output: results/<prefix>_profile_consistency.csv, _joint_profile_audit.csv, reparameterization_check.csv
run   : python3 scripts/calc_17_profile_audit.py --fit fit_P2 --joint s p65_scale --compare fit_P4 fit_P4a
"""
import argparse
from copy import deepcopy
from nfkb_common import *  # noqa
from nfkb_inference import engine_theta, derived_theta

ap = argparse.ArgumentParser(); ap.add_argument("--fit", required=True); ap.add_argument("--joint", nargs=2, default=None)
ap.add_argument("--compare", nargs=2, default=None, help="two fits of the same model in different parameterisations (e.g. fit_P4 fit_P4a)")
ap.add_argument("--params", nargs="+", default=None, help="audit only these profile parameters (default: all); results are written after each parameter")
a = ap.parse_args(); fit, df = load_fit(a.fit); r = fit.result; cfg = deepcopy(r["config"]); cfg["fit"]["multistarts"] = 1
S = np.asarray(cfg["fit"]["log_ratio_covariance"], float); L = np.linalg.cholesky(S)
y = np.log(observed_vector(df, r["readouts"], r["train_doses"])); doses = np.array([float(d) for d in r["train_doses"]])

def q_at(theta):
    pred = np.log(fit.predictor.predict(doses, theta)).T.ravel()
    f = r.get("p65_offset_factor") or 1.0
    if f != 1.0: pred = pred + np.log(f) * np.array([ro == "p65" for ro in r["readouts"] for _ in doses], float)
    e = np.linalg.solve(L, pred - y); return float(e @ e)

q_opt = q_at(r["theta"]); print(f"(a) Q at stored optimum: recomputed {q_opt:.5f}, reported {r['objective']:.5f}")
rows = []
prof_path = result_path(a.fit, "profile.csv")
if prof_path.exists():
    prof = pd.read_csv(prof_path); free = r["free_parameters"]
    out_path = result_path(a.fit, "profile_consistency.csv")
    if a.params and out_path.exists():   # keep earlier results for parameters not audited now
        rows = pd.read_csv(out_path); rows = rows[~rows.parameter.isin(a.params)].to_dict("records")
    for p, g in prof.groupby("parameter"):
        if a.params and p not in a.params: continue
        g = g.sort_values("fixed_value").reset_index(drop=True)
        best_th = [{k: float(g.loc[i, k]) for k in free} for i in range(len(g))]
        q_orig = g.objective.to_numpy().astype(float)
        # do not trust the stored objective: re-evaluate every stored solution, so that a point whose Q was lowered
        # without its solution (earlier audit-apply) is audited from its real Q and its solution gets replaced
        best_q = np.array([q_at({**best_th[i], p: float(g.loc[i, "fixed_value"])}) for i in range(len(g))])
        source = ["stored"] * len(g)
        # continuation: sweep up and down, starting every point from its neighbours' current best solutions,
        # until a full pass finds no improvement (max 6 passes)
        for sweep in range(6):
            improved = False
            order = range(len(g)) if sweep % 2 == 0 else range(len(g) - 1, -1, -1)
            for i in order:
                for j in (i - 1, i + 1):
                    if 0 <= j < len(g):
                        try:
                            f = fit_model(df, cfg, r["variant"], engine=fit.predictor.engine, fixed={p: float(g.loc[i, "fixed_value"])}, initial=best_th[j])
                        except Exception as exc:
                            source[i] = f"error: {exc}"; continue
                        if f.result["objective"] < best_q[i] - 1e-6:
                            best_q[i] = f.result["objective"]; best_th[i] = {k: float(f.result["theta"][k]) for k in free}
                            source[i] = f"neighbour {j} (sweep {sweep})"; improved = True
            if not improved: break
        for i in range(len(g)):
            rows.append({"parameter": p, "fixed_value": g.loc[i, "fixed_value"], "Q_stored": q_orig[i], "Q_best_after_audit": best_q[i],
                         "improvement": q_orig[i] - best_q[i], "source": source[i], **{f"theta_{k}": v for k, v in best_th[i].items()}})
        print(f"(b) {p}: max improvement found by continuation = {float(np.max(q_orig - best_q)):.4f}", flush=True)
        pd.DataFrame(rows).to_csv(out_path, index=False)   # written after every parameter, so a crash loses at most one
if a.joint:
    jp = result_path(a.fit, f"joint_{a.joint[0]}_{a.joint[1]}.csv")
    if jp.exists():
        J = pd.read_csv(jp); audit = []
        # optimum on the grid: fix both at the stored optimum -> delta_Q must be ~0
        f = fit_model(df, cfg, r["variant"], engine=fit.predictor.engine, fixed={a.joint[0]: r["theta"][a.joint[0]], a.joint[1]: r["theta"][a.joint[1]]}, initial=r["theta"])
        audit.append({"check": "delta_Q at stored optimum", "value": f.result["objective"] - r["objective"]})
        if prof_path.exists():
            p1 = prof[prof.parameter == a.joint[0]]
            for _, row in p1.iterrows():
                col = J[np.isclose(J[a.joint[0]], row.fixed_value, rtol=0.05)]
                if len(col): audit.append({"check": f"1D vs min over grid column at {a.joint[0]}={row.fixed_value:.4g}", "value": float(col.Q.min() - row.objective)})
        pd.DataFrame(audit).to_csv(result_path(a.fit, f"joint_profile_audit.csv"), index=False)
        print("(c) joint audit (values should be >= ~0 and ~0 at the optimum):"); print(pd.DataFrame(audit).round(4).to_string(index=False))
if a.compare:
    fa, _ = load_fit(a.compare[0]); fb, _ = load_fit(a.compare[1]); ta, tb = fa.result["theta"], fb.result["theta"]
    ea, eb = engine_theta(ta), engine_theta(tb); grid = np.array([0, 1, 5, 10, 25, 50, 100, 200, 300], float)
    pa, pb = fa.predictor.predict(grid, ea), fb.predictor.predict(grid, eb)
    pd.DataFrame({"dose_ug_ml": grid, **{f"{a.compare[0]}_{ro}": pa[:, j] for j, ro in enumerate(fa.result["readouts"])},
                  **{f"{a.compare[1]}_{ro}": pb[:, j] for j, ro in enumerate(fb.result["readouts"])}}).to_csv(RESULTS / "reparameterization_check.csv", index=False)
    print(f"(d) {a.compare[0]} -> engine (qh={ea['qh']:.4g}, K={ea['K']:.4g}, p65_scale={ea['p65_scale']:.4g}, K_p65={ea.get('K_p65')}) ; "
          f"{a.compare[1]} -> engine (qh={eb['qh']:.4g}, K={eb['K']:.4g}, p65_scale={eb['p65_scale']:.4g}, K_p65={eb.get('K_p65')}) ; "
          f"max |prediction difference| = {np.abs(pa - pb).max():.4f}, Q {fa.result['objective']:.3f} vs {fb.result['objective']:.3f}")
print("->", RESULTS)
