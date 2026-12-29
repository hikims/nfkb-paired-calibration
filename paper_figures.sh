#!/bin/zsh
# Regenerates the manuscript figures from results/ (no simulation needed; EPS+PDF+PNG into figure/).
# Thresholds are the bootstrap-calibrated 95% profile cut-offs (results/bootstrap_fit_P4ah_*_summary.json).
cd "$(dirname "$0")"
PANEL=(--width 3.2 --height 2.5 --font 8)
python3 scripts/plot_08_experimental_data.py --pdf --eps                                    # Fig 2b-c, Fig S1
python3 scripts/plot_02_fit_dose_response.py --fits fit_P1 fit_P4a fit_P4ah --baseline --baseline-prefix empirical_hill --out paper "${PANEL[@]}" --pdf --eps   # Fig 3
python3 scripts/plot_03_residuals.py --fits fit_P1 fit_P4a fit_P2h fit_P4ah --out paper --pdf --eps                                                     # Fig 4
python3 scripts/plot_04_profiles.py --fit fit_P4ah --threshold a=5.7,kappa=2.8,A_p65=4.7,kappa_p65=4.3,hill=4.7 --ymax 60 "${PANEL[@]}" --no-title --pdf --eps   # Fig 5a-e
python3 scripts/plot_05_joint_profile.py --fit fit_P4ah --params h0 hill --threshold 12.6 "${PANEL[@]}" --no-title --pdf --eps                                  # Fig 5f
python3 scripts/plot_02_fit_dose_response.py --fits fit_P2h fit_P4ah fit_P2h_p65off --out paper_offset "${PANEL[@]}" --pdf --eps                               # Fig 6
python3 scripts/plot_07_single_readout_profiles.py --param a --joint fit_P4ah --threshold 5.7 --width 5.2 --height 3.2 --font 8 --no-title --pdf --eps  # Fig S2
python3 scripts/plot_06_prediction_bands.py --fit fit_P4ah --width 3.4 --height 2.6 --font 8 --no-title --pdf --eps                                     # Fig S3
