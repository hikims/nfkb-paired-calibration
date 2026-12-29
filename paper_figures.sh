#!/bin/zsh
# Regenerates the manuscript figures from results/ (no simulation needed; EPS+PDF+PNG into figure/).
# Thresholds are the bootstrap-calibrated 95% profile cut-offs (results/bootstrap_fit_P4ah_cols_summary.json).
cd "$(dirname "$0")"
PANEL=(--width 3.2 --height 2.5 --font 8)
python3 scripts/plot_08_experimental_data.py "${PANEL[@]}" --pdf --eps                                    # Fig 2b-c, Fig S1
python3 scripts/plot_02_fit_dose_response.py --fits fit_P1 fit_P4a fit_P4ah --baseline --baseline-prefix empirical_hill --out paper "${PANEL[@]}" --pdf --eps   # Fig 3
python3 scripts/plot_03_residuals.py --fits fit_P1 fit_P4a fit_P2h fit_P4ah --out paper --pdf --eps                                                     # Fig 4
python3 scripts/plot_04_profiles.py --fit fit_P4ah --profile profile_fine.csv --threshold a=4.826,kappa=2.822,A_p65=5.827,kappa_p65=3.216,hill=5.063 --ymax 60 "${PANEL[@]}" --no-title --pdf --eps   # Fig 5a-e
python3 scripts/plot_05_joint_profile.py --fit fit_P4ah --params h0 hill --threshold 18.65 "${PANEL[@]}" --no-title --pdf --eps                                  # Fig 5f
python3 scripts/plot_02_fit_dose_response.py --fits fit_P2h fit_P4ah fit_P2h_p65off --out paper_offset "${PANEL[@]}" --pdf --eps                               # Fig 6
python3 scripts/plot_07_single_readout_profiles.py --param a --joint fit_P4ah --threshold 4.83 --width 5.5 --height 4.0 --font 9 --no-title --pdf --eps  # Fig S2
python3 scripts/plot_06_prediction_bands.py --fit fit_P4ah "${PANEL[@]}" --no-title --pdf --eps                                     # Fig S3
