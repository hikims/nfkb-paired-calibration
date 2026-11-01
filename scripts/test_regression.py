"""Regression tests (run: python3 scripts/test_regression.py or make test).
1. nfkb_sim with default options reproduces the manuscript executable built from src/original/ bit for bit
   (sigma 0.01 and 0, doses 0 and 100, 1 and 3 threads).
2. The Python engine gives identical results for NFKB_THREADS=1 and 4.
3. Parameter bookkeeping of the P1-P4 variants.
"""
import os, subprocess, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; ROOT = HERE.parent; sys.path.insert(0, str(HERE))

def run(cmd):
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
    if r.returncode: sys.exit(r.stdout + r.stderr)

def main():
    ref, sim = ROOT / "nfkb_sim_original", ROOT / "nfkb_sim"
    for exe in (ref, sim):
        if not exe.exists(): sys.exit(f"missing {exe}: run `make all`")
    common = ["--scenario", "canonical", "--weights", "random", "--steps", "2000", "--dt", "0.001", "--save-every", "2000", "--mc", "6", "--seed", "777", "--write-timecourse", "0", "--write-replicates", "1"]
    with tempfile.TemporaryDirectory() as td:
        for sigma in ("0.01", "0"):
            for dose in ("0", "100"):
                run([ref, *common, "--sigma", sigma, "--fucox", dose, "--out-prefix", f"{td}/ref"])
                a = pd.read_csv(f"{td}/ref_summary.csv").set_index("node")
                for threads in ("1", "3"):
                    run([sim, *common, "--sigma", sigma, "--dose", dose, "--threads", threads, "--out-prefix", f"{td}/new"])
                    b = pd.read_csv(f"{td}/new_summary.csv").set_index("node")
                    d = np.abs(a[["final_mean", "final_sd", "auc_mean", "auc_sd"]].to_numpy() - b[["final_mean", "final_sd", "auc_mean", "auc_sd"]].to_numpy()).max()
                    assert d == 0.0, f"mismatch sigma={sigma} dose={dose} threads={threads}: {d}"
                    print(f"[sigma={sigma} dose={dose} threads={threads}] identical to the manuscript executable")
    from nfkb_native import Engine
    settings = {"horizon": 2.0, "dt": 0.01, "replicates": 6, "seed": 99, "weights": "random", "fixed_weight": .5, "rb": .75, "sigma": .01,
                "alpha_scale": 1., "beta_scale": 1., "scenario": "canonical", "feedback_on": False, "isolate_branches": False, "cross_branch_scale": 0.}
    e = Engine(); theta = dict(qh=1.3, K=80., p65_scale=.7)
    os.environ["NFKB_THREADS"] = "1"; x = e.simulate(settings, theta, [0., 100.]).endpoints
    os.environ["NFKB_THREADS"] = "4"; y = e.simulate(settings, theta, [0., 100.]).endpoints
    assert np.array_equal(x, y); print("[engine] NFKB_THREADS=1 and 4 identical")
    from nfkb_inference import variant_parameters, engine_theta
    assert variant_parameters("P4", "slope_curvature") == ["s", "kappa", "p65_scale", "kappa_p65"]
    t = engine_theta({"s": 0.01, "kappa": 0.001, "kappa_p65": 0.05}); assert abs(t["K_p65"] - 20) < 1e-9 and abs(t["qh"] - 10) < 1e-9
    print("[variants] parameter bookkeeping ok\nAll regression tests passed.")

if __name__ == "__main__":
    main()
