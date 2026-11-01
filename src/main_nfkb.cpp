#include "cli_common.hpp"
#include "nfkb_model.hpp"

#include <cstdint>

using nfkb::NFkBModel;
using nfkb::SimulationConfig;

namespace {

void print_help() {
    std::cout << R"HELP(
NF-kB calibration simulator (single run)

This executable is the paper's NF-kB bounded-SDE code (identical to the
manuscript executable nfkb_revision_sim when every new option is left at its
default; see `make regression-check`) with a calibratable treatment inhibition
input and additional effective-stimulus scenarios for the follow-up study.

Usage:
  nfkb_calib_sim [options]
)HELP" << nfkb_cli::shared_options_help() << R"HELP(
Output controls:
  --write-timecourse 0|1        default: 1
  --write-replicates 0|1        default: 0
  --out-prefix PREFIX           default: results/nfkb

Files:
  PREFIX_summary.csv       ensemble final/AUC statistics
  PREFIX_diagnostics.csv   run parameters (incl. inhibition parameters) and projection diagnostics
  PREFIX_replicates.csv    optional replicate-level final/AUC values
  PREFIX_mean.csv          optional mean time course
  PREFIX_sd.csv            optional SD time course
  PREFIX_rep0.csv          optional representative trajectory
  PREFIX_network.csv       network topology
  PREFIX_targets.csv       effective inhibition targets (node, rho, K, hill)

Example (manuscript-equivalent run):
  ./nfkb_calib_sim --scenario canonical --weights random --mc 100 \
    --steps 50000 --dt 0.001 --save-every 50000 --dose 100 \
    --write-timecourse 0 --write-replicates 1 --out-prefix results/example

Example (calibrated inhibition input):
  ./nfkb_calib_sim --scenario canonical --weights random --mc 100 \
    --steps 50000 --dt 0.001 --save-every 50000 --dose 100 \
    --inhib-scale 1.3 --inhib-K 120 --out-prefix results/example_calibrated
)HELP";
}

void write_targets_csv(const std::string& filename, const NFkBModel& model) {
    std::ofstream out(filename);
    if (!out) throw std::runtime_error("Cannot open " + filename);
    out << "target_node,rho_effective,dose_scale_K,hill,label\n";
    out << std::setprecision(12);
    for (const auto& t : model.compound_targets()) {
        out << model.nodes()[t.to].name << ',' << t.rho << ',' << t.ic50 << ','
            << t.hill << ',' << t.label << '\n';
    }
}

} // namespace

int main(int argc, char** argv) {
    if (nfkb_cli::has_arg(argc, argv, "--help") || nfkb_cli::has_arg(argc, argv, "-h")) {
        print_help();
        return 0;
    }

    try {
        SimulationConfig cfg;
        nfkb_cli::parse_shared_options(argc, argv, cfg);
        cfg.out_prefix = nfkb_cli::get_arg(argc, argv, "--out-prefix", cfg.out_prefix);
        cfg.write_timecourse = nfkb_cli::to_bool(
            nfkb_cli::get_arg(argc, argv, "--write-timecourse", cfg.write_timecourse ? "1" : "0"));
        cfg.write_replicates = nfkb_cli::to_bool(
            nfkb_cli::get_arg(argc, argv, "--write-replicates", cfg.write_replicates ? "1" : "0"));

        if (!cfg.random_weights && std::abs(cfg.rb - 0.75) > 1e-14) {
            std::cerr
                << "[warning] With identical fixed scalar edge weights, changing r can be "
                << "numerically degenerate. Use --weights random for the r sensitivity scan.\n";
        }

        NFkBModel model(cfg);
        const auto result = model.run();

        if (cfg.write_timecourse) {
            nfkb::write_timecourse_csv(cfg.out_prefix + "_mean.csv", result.node_names,
                                       result.time, result.mean);
            nfkb::write_timecourse_csv(cfg.out_prefix + "_sd.csv", result.node_names,
                                       result.time, result.sd);
            nfkb::write_timecourse_csv(cfg.out_prefix + "_rep0.csv", result.node_names,
                                       result.time, result.rep0);
        }
        nfkb::write_summary_csv(cfg.out_prefix + "_summary.csv", result);
        nfkb::write_diagnostics_csv(cfg.out_prefix + "_diagnostics.csv", cfg, result);
        if (cfg.write_replicates) {
            nfkb::write_replicates_csv(cfg.out_prefix + "_replicates.csv", result);
        }
        nfkb::write_network_csv(cfg.out_prefix + "_network.csv", model.nodes(), model.edges());
        write_targets_csv(cfg.out_prefix + "_targets.csv", model);

        const double violation_rate = result.diagnostics.predictor_values > 0
            ? static_cast<double>(result.diagnostics.predictor_violations) /
              static_cast<double>(result.diagnostics.predictor_values)
            : 0.0;

        std::cout << "Simulation complete.\n"
                  << "Scenario: " << cfg.scenario << " (stimulus level " << cfg.stimulus_level << ")\n"
                  << "Dose: " << cfg.fucoxanthin
                  << ", inhibition scale q_h: " << cfg.inhib.scale
                  << ", K: " << cfg.inhib.K
                  << ", hill: " << cfg.inhib.hill << "\n"
                  << "Replicates: " << cfg.replicates
                  << ", steps: " << cfg.steps
                  << ", dt: " << cfg.dt
                  << ", final time: " << cfg.steps * cfg.dt << "\n"
                  << "Predictor violations before projection: "
                  << result.diagnostics.predictor_violations << " / "
                  << result.diagnostics.predictor_values
                  << " (rate=" << violation_rate << ")\n"
                  << "Output prefix: " << cfg.out_prefix << "\n";
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n\n";
        print_help();
        return 1;
    }

    return 0;
}
