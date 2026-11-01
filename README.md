# nfkb-paired-calibration

Calibration of a bounded stochastic extended Boolean NF-κB model to paired Western-blot
dose–response data (p-p65/p65 and p-IκBα/IκBα ratios in LPS-stimulated RAW 264.7 macrophages
treated with 50, 100 and 200 µg mL⁻¹ of an *Artemisia fukudo* extract, three paired experiments).

The repository holds the simulator (C++), the calibration, profile-likelihood and bootstrap
scripts (Python), the configuration files, the quantified data, and every fitted result and
profile reported in

> C. R. Hong, J. Shin, M. S. Kim, S.-C. Hong, M. Kim. *Calibrating a bounded stochastic Boolean
> NF-κB model to paired Western-blot dose–response data: bootstrap-calibrated identifiability and
> an observation-scale ambiguity.* Submitted to the Bulletin of Mathematical Biology (2026).

The network model, its update rules and the bounded stochastic framework are those of the
preceding paper (M. Kim, Mathematical Biosciences, accepted 2026); the archived sources are in
`src/original/` and the regression test checks that the new executable reproduces them bit for bit.

## Layout

```
src/        C++17: nfkb_model.hpp/.cpp (22-node network, treatment inputs), main_nfkb.cpp -> nfkb_sim,
            dose_scan.cpp -> nfkb_dose_scan, calibration_api.cpp -> build/libnfkb_calibration.* (engine
            loaded by Python through ctypes); src/original/ = archived preceding-paper sources
scripts/    calc_01 … calc_24 (one calculation each), plot_01 … plot_08 (figures), nfkb_*.py (shared modules),
            test_regression.py
config/     study.json (hyperbolic input: s = q_h/K, kappa = 1/K), study_hill.json (Hill input: a, kappa, n_H),
            higher_resolution.json, smoke.json
data/       western_blot.csv (band intensities and ratios of all experiments; Table S1), mtt_viability.csv (Fig. S1),
            metadata.json, western_blot.source.json, new_experiment_TEMPLATE.csv
results/    flat CSV/JSON, one prefix per fit: fit_P4ah_summary.json, fit_P4ah_parameters.csv,
            profile_fit_P4ah_*.csv, joint_profile_fit_P4ah_a_hill.csv, bootstrap_fit_P4ah_cols_*.csv, …
figure/     written by scripts/plot_*.py (figure_index.txt lists the manuscript figures)
logs/       written by run_paired_pipeline.sh
```

## Requirements

* a C++17 compiler (clang or gcc) and GNU make
* Python ≥ 3.10 with `numpy`, `scipy`, `pandas`, `matplotlib` (`pip install -r requirements.txt`)

```bash
make          # nfkb_sim, nfkb_dose_scan, nfkb_sim_original and build/libnfkb_calibration.*
make test     # regression against the archived executable, thread invariance
```

`NFKB_THREADS=0` uses all cores (default in the pipeline: 8).

## Model variants

| Variant | Upstream input | Direct p65 term | Free parameters |
|---|---|---|---|
| P1 | hyperbolic, shared | reference proportions | s, κ |
| P2 | hyperbolic | relative strength q_p65 | s, κ, q_p65 |
| P4a | hyperbolic | saturated amplitude A_p65, scale κ_p65 | s, κ, A_p65, κ_p65 |
| P1h, P2h | Hill (power-curvature) | as P1, P2 | a, κ, n_H (+ q_p65) |
| P4ah | Hill | as P4a | a, κ, A_p65, κ_p65, n_H |
| … + f (`--free-p65-offset`) | | treated-p65 observation-scale factor f | + f |

P4ah is the preferred candidate of the paper; P2h + f is the observation-scale alternative that the
data cannot distinguish from it.

## Reproducing the paper

All stages are in `run_paired_pipeline.sh` (paired working covariance, GLS objective, 4096 paths per
main fit, 2048 per profile point, 512 per bootstrap refit, B = 200). Run them in order:

```bash
./run_paired_pipeline.sh A1   # hyperbolic family: P1, P2, P4a, P1+f, P2+f
./run_paired_pipeline.sh A2   # Hill family: P1h, P2h, P4ah, P2h+f, mapping and IL-1R-only alternatives,
                              # empirical Hill baselines, observed ratios and paired covariance (calc_01, calc_21)
./run_paired_pipeline.sh B    # profiles of P4ah and P2h (calc_03) and the joint (a, n_H) profile (calc_14)
./run_paired_pipeline.sh C2   # parametric bootstraps with experiment-level resampling (calc_11 --resample columns):
                              # goodness of fit, ΔQ contrasts, profile cut-offs, prediction bands, design thresholds
./run_paired_pipeline.sh D    # leave-one-dose-out, numerical checks, setting and error-model sensitivity,
                              # single-readout fits, ordering scan, predictions, virtual design
./paper_figures.sh            # Figures 2–6 and S1, S3, S4 from results/ (no simulation)
```

Stage C (plug-in variance propagation, `--variance-df 6`) is kept for comparison; the paper reports
stage C2. A full run takes several hours on 8 cores; `config/smoke.json` gives a quick check.
Every `calc_*.py` and `plot_*.py` script is single-purpose and documents its options with `--help`,
for example

```bash
python3 scripts/calc_02_fit_model.py --variant P4ah --config study_hill.json --replicates 4096 --multistarts 4
python3 scripts/calc_03_profile.py --fit fit_P4ah --points 11 --replicates 2048
python3 scripts/calc_11_parametric_bootstrap.py --null fit_P2h --alt fit_P4ah --n 200 --replicates 512 --resample columns
```

The `results/` folder already contains the outputs of the complete run used in the manuscript, so the
figures and tables can be regenerated without any simulation.

## Data

`data/western_blot.csv` lists, for every experiment, lane and antibody, the ImageJ band intensity and the
derived ratios; `data/mtt_viability.csv` holds the MTT viability assay; `data/metadata.json` records the experimental conditions. A new experiment can be added by
filling `data/new_experiment_TEMPLATE.csv` and running `scripts/calc_08_validate.py`.

## Licence and citation

MIT licence (see `LICENSE`). Please cite the manuscript above and, for the model, the preceding paper;
`CITATION.cff` carries the metadata.
