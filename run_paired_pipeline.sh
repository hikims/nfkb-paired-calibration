#!/bin/zsh
# Reanalysis under the paired working covariance (2026-10-08). Stages: A1 hyperbolic main fits, A2 Hill main fits,
# A3 alternatives + comparators, B profiles, C bootstraps, D supporting checks, E figures.  Logs in logs/.
set -u
cd "$(dirname "$0")"
MAIN=${MAIN:-4096}; PROF=${PROF:-2048}; BOOT=${BOOT:-512}; NBOOT=${NBOOT:-200}; T=${T:-8}
PY="python3"; export NFKB_THREADS=$T
fit() { $PY scripts/calc_02_fit_model.py "$@" --replicates $MAIN; }
stage=${1:-help}
case $stage in
A1)  # hyperbolic family (study.json, slope-curvature)
  fit --variant P1 > logs/fit_P1.log 2>&1 &
  fit --variant P2 > logs/fit_P2.log 2>&1 &
  fit --variant P4a > logs/fit_P4a.log 2>&1 &
  wait
  fit --variant P2 --free-p65-offset --init-from fit_P2 --multistarts 4 > logs/fit_P2_p65off.log 2>&1 &
  fit --variant P1 --free-p65-offset --init-from fit_P1 --multistarts 4 > logs/fit_P1_p65off.log 2>&1 &
  wait ;;
A2)  # Hill family (study_hill.json, power-curvature)
  fit --variant P1h --config study_hill.json > logs/fit_P1h.log 2>&1 &
  fit --variant P2h --config study_hill.json > logs/fit_P2h.log 2>&1 &
  fit --variant P4ah --config study_hill.json --multistarts 4 > logs/fit_P4ah.log 2>&1 &
  wait
  fit --variant P2h --config study_hill.json --free-p65-offset --init-from fit_P2h --multistarts 4 > logs/fit_P2h_p65off.log 2>&1 &
  fit --variant P4ah --config study_hill.json --mapping ikba_to_ikk --init-from fit_P4ah --multistarts 4 > logs/fit_P4ah_ikba_to_ikk.log 2>&1 &
  fit --variant P4ah --config study_hill.json --scenario il1r_only --init-from fit_P4ah --multistarts 4 > logs/fit_P4ah_il1r_only.log 2>&1 &
  wait
  $PY scripts/calc_09_empirical_baseline.py > logs/baseline.log 2>&1; $PY scripts/calc_09_empirical_baseline.py --shared-hill >> logs/baseline.log 2>&1
  $PY scripts/calc_01_observed_ratios.py > logs/observed.log 2>&1; $PY scripts/calc_21_paired_covariance.py > logs/paired_covariance.log 2>&1 ;;
B)   # profiles of the two Hill candidates at PROF paths (relative to a re-evaluated optimum)
  $PY scripts/calc_03_profile.py --fit fit_P4ah --points 11 --replicates $PROF > logs/profile_P4ah.log 2>&1 &
  $PY scripts/calc_03_profile.py --fit fit_P2h --points 11 --replicates $PROF > logs/profile_P2h.log 2>&1 &
  $PY scripts/calc_14_joint_profile.py --fit fit_P4ah --params a hill --points 9 --replicates $PROF > logs/joint_P4ah_a_hill.log 2>&1 &
  wait ;;
C)   # parametric bootstraps with the plug-in-variance uncertainty (df 6) propagated; BOOT paths, 2 starts, two at a time
  b11() { $PY scripts/calc_11_parametric_bootstrap.py --replicates $BOOT --variance-df 6 "$@"; }
  b11 --null fit_P4ah --n $NBOOT --profile-cal > logs/boot_P4ah_gof.log 2>&1 &
  b11 --null fit_P2h --alt fit_P4ah --n $NBOOT > logs/boot_P2h_vs_P4ah.log 2>&1 &
  wait
  b11 --null fit_P2h --alt fit_P2h_p65off --n ${NBOOT2:-100} > logs/boot_P2h_vs_P2h_p65off.log 2>&1 &
  b11 --null fit_P4a --alt fit_P4ah --n ${NBOOT2:-100} > logs/boot_P4a_vs_P4ah.log 2>&1 &
  wait
  b11 --null fit_P1 --alt fit_P2 --n ${NBOOT2:-100} > logs/boot_P1_vs_P2.log 2>&1 &
  b11 --null fit_P2h --n ${NBOOT2:-100} > logs/boot_P2h_gof.log 2>&1 &
  wait ;;
C2)  # (2026-10-10) bootstraps with experiment-level resampling: the ratios AND the paired covariance are re-estimated
     # from every synthetic data set and used in its refits (studentized reference distribution). Replaces stage C.
  b11() { $PY scripts/calc_11_parametric_bootstrap.py --replicates $BOOT --resample columns "$@"; }
  b11 --null fit_P4ah --n $NBOOT --profile-cal > logs/boot_cols_P4ah_gof.log 2>&1 &
  b11 --null fit_P2h --alt fit_P4ah --n $NBOOT > logs/boot_cols_P2h_vs_P4ah.log 2>&1 &
  wait
  b11 --null fit_P2h --alt fit_P2h_p65off --n $NBOOT > logs/boot_cols_P2h_vs_P2h_p65off.log 2>&1 &
  b11 --null fit_P4a --alt fit_P4ah --n $NBOOT > logs/boot_cols_P4a_vs_P4ah.log 2>&1 &
  wait
  b11 --null fit_P1 --alt fit_P2 --n $NBOOT > logs/boot_cols_P1_vs_P2.log 2>&1 &
  b11 --null fit_P2h --n $NBOOT > logs/boot_cols_P2h_gof.log 2>&1 &
  wait
  # after C2: prediction bands from the new P4ah draws, and design thresholds re-calibrated per design (no simulation)
  $PY scripts/calc_18_prediction_bands.py --fit fit_P4ah --bootstrap bootstrap_fit_P4ah_cols --n-new 3 > logs/bands_cols.log 2>&1
  $PY scripts/calc_24_design_recalibrate.py --tags _current _1025 _102575150 --null fit_P2h --alt fit_P4ah --fixed 2.79 > logs/design_recalibrated.log 2>&1 ;;
D)   # supporting checks for the preferred candidate
  $PY scripts/calc_04_leave_one_dose_out.py --fit fit_P4ah > logs/lodo_P4ah.log 2>&1 &
  $PY scripts/calc_07_numerical_check.py --fit fit_P4ah --seeds 11,22,33 > logs/numerics_P4ah.log 2>&1 &
  $PY scripts/calc_15_setting_sensitivity.py --fit fit_P4ah --horizons 20,40,80 --sigmas 0,0.01,0.05 --rbs 0.6,0.75,0.9 --stimulus 0.5,1.0 --replicates $PROF > logs/settings_P4ah.log 2>&1 &
  wait
  $PY scripts/calc_12_error_model_sensitivity.py --variant P4ah --config study_hill.json --replicates $PROF > logs/errmodel_P4ah.log 2>&1 &
  $PY scripts/calc_12_error_model_sensitivity.py --variant P2h --config study_hill.json --replicates $PROF > logs/errmodel_P2h.log 2>&1 &
  $PY scripts/calc_16_single_readout_fits.py --variant P1h --config study_hill.json --replicates $PROF --points 11 > logs/single_readout.log 2>&1 &
  wait
  $PY scripts/calc_22_ordering_scan.py --points 15 --replicates 512 --hill $(python3 -c "import json;print(round(json.load(open('results/fit_P4ah_summary.json'))['theta']['hill'],3))") > logs/ordering_scan_hill.log 2>&1
  $PY scripts/calc_05_predict_new_doses.py --fit fit_P4ah --doses 5,10,25,75,150 > logs/predict.log 2>&1
  $PY scripts/calc_05_predict_new_doses.py --fit fit_P2h_p65off --doses 5,10,25,75,150 >> logs/predict.log 2>&1
  $PY scripts/calc_18_prediction_bands.py --fit fit_P4ah --bootstrap bootstrap_fit_P4ah_vdf6 --n-new 3 > logs/bands.log 2>&1
  $PY scripts/calc_19_virtual_design.py --designs current "10,25" "10,25,75,150" --n-rep 3 --n-sets 100 --replicates $BOOT --threshold ${DQ:-3.0} --generators fit_P2h fit_P4ah --variants P2h P4ah > logs/design.log 2>&1 ;;
*) echo "usage: $0 {A1|A2|B|C|C2|D}"; exit 1 ;;
esac
echo "stage $stage finished $(date)" >> logs/pipeline.log
