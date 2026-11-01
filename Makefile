# NF-kB experimental calibration -- flat layout (src/ C++, scripts/ Python, results/, figure/)
CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -pedantic -pthread
PYTHON ?= python3
THREADS ?= 0            # 0 = all cores (results are identical for any thread count)
REPLICATES ?= 512
DT ?= 0.01

SRC = src/nfkb_model.cpp
HDR = src/nfkb_model.hpp src/cli_common.hpp
BIN = nfkb_sim
SCAN = nfkb_dose_scan
REF = nfkb_sim_original

.PHONY: audit-apply bootstrap-fix paper-figures audit bands profile-cal design support support2 all lib clean test observed fit_P1 fit_P2 fit_P3 fit_P4 fit_P4a fit_offset fit_all fit_ikk fit_alt profile lodo numerics compare predict baseline seeds extra figures

all: $(BIN) $(SCAN) $(REF) lib

$(BIN): src/main_nfkb.cpp $(SRC) $(HDR)
	$(CXX) $(CXXFLAGS) -Isrc src/main_nfkb.cpp $(SRC) -o $(BIN)

$(SCAN): src/dose_scan.cpp $(SRC) $(HDR)
	$(CXX) $(CXXFLAGS) -Isrc src/dose_scan.cpp $(SRC) -o $(SCAN)

# manuscript executable from the archived original sources (regression reference)
$(REF): src/original/main_nfkb.cpp src/original/nfkb_model.cpp src/original/nfkb_model.hpp
	$(CXX) $(CXXFLAGS) -Isrc/original src/original/main_nfkb.cpp src/original/nfkb_model.cpp -o $(REF)

# shared library for the Python engine (built by scripts/nfkb_native.py into build/)
lib:
	$(PYTHON) -c "import sys; sys.path.insert(0,'scripts'); from nfkb_native import build; print(build())"

test: all
	$(PYTHON) scripts/test_regression.py

clean:
	rm -f $(BIN) $(SCAN) $(REF)
	rm -rf build scripts/__pycache__

# ---- calculations -> results/ ---------------------------------------------
observed:
	$(PYTHON) scripts/calc_01_observed_ratios.py

fit_P1 fit_P2 fit_P3 fit_P4: lib
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_02_fit_model.py --variant $(subst fit_,,$@) --replicates $(REPLICATES) --dt $(DT)

fit_all: observed fit_P1 fit_P2 fit_P3 fit_P4

# observation-mapping alternative: p-IkBa/IkBa compared with the NEMO-IKK node
fit_ikk: lib
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_02_fit_model.py --variant P3 --mapping ikba_to_ikk --replicates $(REPLICATES) --dt $(DT)

FIT ?= fit_P3
profile:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_03_profile.py --fit $(FIT) --points 11
lodo:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_04_leave_one_dose_out.py --fit $(FIT)
numerics:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_07_numerical_check.py --fit $(FIT)
DOSES ?= 5,10,25,75,150
predict:
	$(PYTHON) scripts/calc_05_predict_new_doses.py --fit $(FIT) --doses $(DOSES)
compare:
	$(PYTHON) scripts/calc_06_compare_fits.py --fits fit_P1 fit_P2 fit_P3 fit_P4 --doses $(DOSES)
baseline:
	$(PYTHON) scripts/calc_09_empirical_baseline.py
seeds:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_10_seed_check.py --fit $(FIT) --seeds 1,2,3

# alternative observation mapping / stimulus for the best variant (robustness of the structural conclusion)
fit_alt: lib
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_02_fit_model.py --variant P4 --mapping ikba_to_ikk --replicates $(REPLICATES) --dt $(DT)
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_02_fit_model.py --variant P4 --scenario il1r_only --replicates $(REPLICATES) --dt $(DT)
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_02_fit_model.py --variant P2 --mapping ikba_to_ikk --replicates $(REPLICATES) --dt $(DT)

# identifiable parameterisation of P4 (amplitude of the saturated direct term) and the
# observation-offset control (is the P4 gain a p65-specific bias of the LPS reference?)
fit_P4a: lib
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_02_fit_model.py --variant P4a --replicates $(REPLICATES) --dt $(DT)
fit_offset: lib
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_02_fit_model.py --variant P2 --free-p65-offset --replicates $(REPLICATES) --dt $(DT)
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_02_fit_model.py --variant P1 --free-p65-offset --replicates $(REPLICATES) --dt $(DT)

# the additional simulations recommended after the first P1-P4 fits (run after fit_all)
extra: fit_alt baseline fit_P4a fit_offset
	$(MAKE) profile FIT=fit_P4a
	$(MAKE) profile FIT=fit_P4
	$(MAKE) profile FIT=fit_P2
	$(MAKE) numerics FIT=fit_P4
	$(MAKE) lodo FIT=fit_P4
	$(MAKE) lodo FIT=fit_P2
	$(MAKE) seeds FIT=fit_P4
	$(PYTHON) scripts/calc_05_predict_new_doses.py --fit fit_P4 --doses $(DOSES)
	$(PYTHON) scripts/calc_05_predict_new_doses.py --fit fit_P4a --doses $(DOSES)
	$(PYTHON) scripts/calc_06_compare_fits.py --fits fit_P1 fit_P2 fit_P3 fit_P4 fit_P4a fit_P2_p65off fit_P1_p65off fit_P4_ikba_to_ikk fit_P4_il1r_only fit_P2_ikba_to_ikk --doses $(DOSES)

# ---- computations that support the paper's claims with the existing data only ----
NBOOT ?= 200
BOOT_REPLICATES ?= 128
support:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_13_reference_parameters.py --fit fit_P2
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_12_error_model_sensitivity.py --variant P1 --replicates $(REPLICATES) --dt $(DT)
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_12_error_model_sensitivity.py --variant P2 --replicates $(REPLICATES) --dt $(DT)
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_11_parametric_bootstrap.py --null fit_P1 --alt fit_P2 --n $(NBOOT) --replicates $(BOOT_REPLICATES)
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_11_parametric_bootstrap.py --null fit_P2 --alt fit_P4a --n $(NBOOT) --replicates $(BOOT_REPLICATES)
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_11_parametric_bootstrap.py --null fit_P2 --alt fit_P2_p65off --n $(NBOOT) --replicates $(BOOT_REPLICATES)
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_14_joint_profile.py --fit fit_P2 --params s p65_scale --points 9
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_14_joint_profile.py --fit fit_P2 --params s kappa --points 9
	$(PYTHON) scripts/plot_05_joint_profile.py --fit fit_P2 --params s p65_scale
	$(PYTHON) scripts/plot_05_joint_profile.py --fit fit_P2 --params s kappa

# second round: setting sensitivity, per-readout consistency, refined joint profiles (after `support`)
THRESHOLD ?= 6.0
support2:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_15_setting_sensitivity.py --fit fit_P2 --horizons 20,40,80 --sigmas 0,0.01,0.05 --rbs 0.6,0.75,0.9 --stimulus 0.5,1.0
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_16_single_readout_fits.py --replicates $(REPLICATES) --dt $(DT) --points 11
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_14_joint_profile.py --fit fit_P2 --params s p65_scale --points 15 --range1 0.001 0.05 --range2 0 1.5
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_14_joint_profile.py --fit fit_P2 --params s kappa --points 15 --range1 0.001 0.05 --range2 0.000001 0.1
	$(PYTHON) scripts/plot_05_joint_profile.py --fit fit_P2 --params s p65_scale --threshold $(THRESHOLD)
	$(PYTHON) scripts/plot_05_joint_profile.py --fit fit_P2 --params s kappa --threshold $(THRESHOLD)
	$(PYTHON) scripts/plot_04_profiles.py --fit single_p65 --threshold $(THRESHOLD)
	$(PYTHON) scripts/plot_04_profiles.py --fit single_ikba --threshold $(THRESHOLD)

# review round (2026-09-17): audits, numerical stability, prediction bands, virtual design
audit:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_17_profile_audit.py --fit fit_P2 --joint s p65_scale --compare fit_P4 fit_P4a
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_17_profile_audit.py --fit fit_P4a
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_07_numerical_check.py --fit fit_P2 --seeds 11,22,33
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_07_numerical_check.py --fit fit_P4a --seeds 11,22,33
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_07_numerical_check.py --fit fit_P2_p65off --seeds 11,22,33
bands:
	$(PYTHON) scripts/calc_18_prediction_bands.py --fit fit_P2 --bootstrap bootstrap_fit_P2_vs_fit_P4a --n-new 3
	$(PYTHON) scripts/plot_06_prediction_bands.py --fit fit_P2
profile-cal:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_11_parametric_bootstrap.py --null fit_P2 --n 100 --replicates $(BOOT_REPLICATES) --profile-cal
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_11_parametric_bootstrap.py --null fit_P4a --n 100 --replicates $(BOOT_REPLICATES) --profile-cal
NSETS ?= 100
design:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_19_virtual_design.py --designs current "10,25" "10,25,75,150" --n-rep 3 --n-sets $(NSETS) --replicates $(BOOT_REPLICATES) --threshold $(THRESHOLD)

audit-apply:
	$(PYTHON) scripts/calc_20_apply_profile_audit.py --fit fit_P4a

# recompute selected bootstrap replicates (e.g. dQ<0 rows) with more starts; ONLY = comma-separated indices
ONLY ?=
bootstrap-fix:
	NFKB_THREADS=$(THREADS) $(PYTHON) scripts/calc_11_parametric_bootstrap.py --null fit_P2 --alt fit_P2_p65off --n $(NBOOT) --replicates $(BOOT_REPLICATES) --only $(ONLY) --multistarts 6

# ---- figures -> figure/ ------------------------------------------------------
# the manuscript set, written to figure/paper/ (PNG + PDF + EPS); thresholds are the bootstrap-calibrated 1-D values
# (make profile-cal); PANEL sizes the figures shown two per row at 0.49\textwidth (A4, 24 mm margins) at ~1:1 scale
P2_THRESHOLDS ?= s=3.9,kappa=3.0,p65_scale=5.5
P4A_THRESHOLDS ?= s=4.7,kappa=4.2,A_p65=5.2,kappa_p65=3.1
PANEL ?= --width 3.2 --height 2.5 --font 8
paper-figures:
	$(PYTHON) scripts/plot_01_observed_dose_response.py --pdf --eps
	$(PYTHON) scripts/plot_02_fit_dose_response.py --fits fit_P1 fit_P2 fit_P4a --baseline --out paper $(PANEL) --pdf --eps
	$(PYTHON) scripts/plot_03_residuals.py --fits fit_P1 fit_P2 fit_P4a --out paper --pdf --eps
	$(PYTHON) scripts/plot_02_fit_dose_response.py --fits fit_P2 fit_P4a fit_P2_p65off --out paper_offset $(PANEL) --pdf --eps
	$(PYTHON) scripts/plot_04_profiles.py --fit fit_P2 --threshold $(P2_THRESHOLDS) $(PANEL) --no-title --pdf --eps
	$(PYTHON) scripts/plot_05_joint_profile.py --fit fit_P2 --params s p65_scale --threshold 7.8 $(PANEL) --no-title --pdf --eps
	$(PYTHON) scripts/plot_07_single_readout_profiles.py --joint fit_P2 --threshold 3.9 --pdf --eps
	-$(PYTHON) scripts/plot_04_profiles.py --fit fit_P4a --threshold $(P4A_THRESHOLDS) $(PANEL) --no-title --pdf --eps
	-$(PYTHON) scripts/plot_06_prediction_bands.py --fit fit_P2 $(PANEL) --pdf --eps

figures:
	$(PYTHON) scripts/plot_01_observed_dose_response.py
	$(PYTHON) scripts/plot_02_fit_dose_response.py --fits fit_P1 fit_P2 fit_P3 fit_P4 --baseline
	$(PYTHON) scripts/plot_03_residuals.py --fits fit_P1 fit_P2 fit_P3 fit_P4
	-$(PYTHON) scripts/plot_04_profiles.py --fit fit_P4a --threshold $(THRESHOLD)
	-$(PYTHON) scripts/plot_04_profiles.py --fit fit_P2 --threshold $(THRESHOLD)
	-$(PYTHON) scripts/plot_02_fit_dose_response.py --fits fit_P2 fit_P4a fit_P2_p65off --baseline --out compare_P2_P4a_offset
