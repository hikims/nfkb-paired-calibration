// nfkb_dose_scan: paired dose-response evaluation of the NF-kB bounded SDE for a
// list of inhibition-parameter sets.
//
// For every parameter set theta (one row of --params-file) and every dose c in
// --doses the full model is simulated with the SAME master seed.  Because the
// per-replicate stream seed depends only on the replicate index, all
// (theta, dose) combinations share identical interaction-weight realisations
// and Brownian streams (common random numbers), so ratios such as
// E[X(T0; c)] / E[X(T0; 0)] and differences between parameter sets are paired
// and vary smoothly with theta.  This is the simulation back-end of the
// calibration pipeline (scripts/run_dose_scan.py, scripts/fit_calibration.py).

#include "cli_common.hpp"
#include "nfkb_model.hpp"

#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

using nfkb::NFkBModel;
using nfkb::SimulationConfig;

namespace {

struct ParamRow {
    std::string param_id;
    std::map<std::string, std::string> values;  // column -> raw text
};

void print_help() {
    std::cout << R"HELP(
NF-kB dose scan (paired dose response for many inhibition parameter sets)

Usage:
  nfkb_dose_scan --params-file FILE --doses 0,50,100,200 --save-times 20,50 [options]

Scan options:
  --params-file FILE      CSV with a param_id column and any of the columns
                          inhib_scale, inhib_K, inhib_hill, rho_release, rho_p65,
                          rho_ikk, K_release, K_p65, K_ikk, stimulus_level, scenario.
                          Missing columns/empty cells keep the command-line value.
  --doses LIST            comma-separated treatment concentrations (dose 0 = stimulus only)
  --save-times LIST       comma-separated model times T0 at which ensemble statistics
                          (and optional replicate values) are recorded; default: final time
  --nodes LIST            node names to report (default: all nodes)
  --write-replicates 0|1  also write replicate-level values of the reported nodes at
                          every save time (default: 0)
  --out-prefix PREFIX     default: results/dose_scan/scan
)HELP" << nfkb_cli::shared_options_help() << R"HELP(
Files:
  PREFIX_means.csv        param_id,dose,time,node,mean,sd,se,n
  PREFIX_replicates.csv   param_id,dose,time,replicate,node,value   (optional)
  PREFIX_diagnostics.csv  one row per (param_id, dose): effective parameters and projection diagnostics
  PREFIX_settings.csv     the shared numerical settings of this scan
)HELP";
}

std::vector<ParamRow> read_params_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open params file " + path);
    std::string line;
    if (!std::getline(in, line)) throw std::runtime_error("Empty params file " + path);
    if (!line.empty() && line.back() == '\r') line.pop_back();
    const auto header = nfkb_cli::split_csv(line);
    int id_col = -1;
    for (std::size_t i = 0; i < header.size(); ++i) {
        if (header[i] == "param_id") id_col = static_cast<int>(i);
    }
    if (id_col < 0) throw std::runtime_error("params file must contain a param_id column");

    std::vector<ParamRow> rows;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.find_first_not_of(" \t") == std::string::npos) continue;
        const auto cells = nfkb_cli::split_csv(line);
        if (cells.size() != header.size()) {
            throw std::runtime_error("params file row has " + std::to_string(cells.size()) +
                                     " cells but header has " + std::to_string(header.size()));
        }
        ParamRow row;
        row.param_id = cells[static_cast<std::size_t>(id_col)];
        for (std::size_t i = 0; i < header.size(); ++i) {
            if (static_cast<int>(i) == id_col) continue;
            if (!cells[i].empty()) row.values[header[i]] = cells[i];
        }
        rows.push_back(row);
    }
    if (rows.empty()) throw std::runtime_error("params file contains no parameter rows");
    return rows;
}

SimulationConfig apply_row(const SimulationConfig& base, const ParamRow& row) {
    SimulationConfig cfg = base;
    auto num = [&](const std::string& key, double& target) {
        const auto it = row.values.find(key);
        if (it != row.values.end()) target = nfkb_cli::to_double(it->second);
    };
    num("inhib_scale", cfg.inhib.scale);
    num("inhib_K", cfg.inhib.K);
    num("inhib_hill", cfg.inhib.hill);
    num("rho_release", cfg.inhib.rho_release);
    num("rho_p65", cfg.inhib.rho_p65);
    num("rho_ikk", cfg.inhib.rho_ikk);
    num("K_release", cfg.inhib.K_release);
    num("K_p65", cfg.inhib.K_p65);
    num("K_ikk", cfg.inhib.K_ikk);
    num("stimulus_level", cfg.stimulus_level);
    const auto sc = row.values.find("scenario");
    if (sc != row.values.end()) cfg.scenario = sc->second;
    for (const auto& kv : row.values) {
        static const std::vector<std::string> known = {
            "inhib_scale", "inhib_K", "inhib_hill", "rho_release", "rho_p65", "rho_ikk",
            "K_release", "K_p65", "K_ikk", "stimulus_level", "scenario"};
        bool ok = false;
        for (const auto& k : known) ok = ok || (k == kv.first);
        if (!ok) {
            std::cerr << "[warning] ignoring unknown params column '" << kv.first << "'\n";
        }
    }
    return cfg;
}

} // namespace

int main(int argc, char** argv) {
    if (nfkb_cli::has_arg(argc, argv, "--help") || nfkb_cli::has_arg(argc, argv, "-h") || argc == 1) {
        print_help();
        return argc == 1 ? 1 : 0;
    }

    try {
        SimulationConfig base;
        base.write_timecourse = false;
        base.write_replicates = false;
        nfkb_cli::parse_shared_options(argc, argv, base);

        const std::string params_path = nfkb_cli::get_arg(argc, argv, "--params-file", "");
        if (params_path.empty()) throw std::invalid_argument("--params-file is required");
        const std::vector<double> doses =
            nfkb_cli::parse_double_list(nfkb_cli::get_arg(argc, argv, "--doses", "0,50,100,200"));
        if (doses.empty()) throw std::invalid_argument("--doses must contain at least one value");
        const double final_time = base.steps * base.dt;
        std::vector<double> save_times = nfkb_cli::parse_double_list(
            nfkb_cli::get_arg(argc, argv, "--save-times", ""));
        if (save_times.empty()) save_times = {final_time};
        const bool write_replicates = nfkb_cli::to_bool(
            nfkb_cli::get_arg(argc, argv, "--write-replicates", "0"));
        const std::string out_prefix = nfkb_cli::get_arg(argc, argv, "--out-prefix", "results/dose_scan/scan");
        const std::vector<std::string> requested_nodes =
            nfkb_cli::split_csv(nfkb_cli::get_arg(argc, argv, "--nodes", ""));

        // Snapshot steps for the requested times (rounded to the step grid).
        std::vector<int> snapshot_steps;
        for (double t : save_times) {
            if (t < 0.0 || t > final_time + 1e-12) {
                throw std::invalid_argument("--save-times must lie within [0, steps*dt]");
            }
            const int step = static_cast<int>(std::llround(t / base.dt));
            snapshot_steps.push_back(std::min(step, base.steps));
        }
        base.replicate_snapshot_steps = snapshot_steps;

        const auto rows = read_params_file(params_path);

        // Resolve node subset with a throw-away model.
        NFkBModel probe(base);
        std::vector<int> node_ids;
        if (requested_nodes.empty() || (requested_nodes.size() == 1 && requested_nodes[0].empty())) {
            for (std::size_t i = 0; i < probe.node_count(); ++i) node_ids.push_back(static_cast<int>(i));
        } else {
            for (const auto& name : requested_nodes) {
                const int id = probe.node_index(name);
                if (id < 0) throw std::invalid_argument("Unknown node name in --nodes: " + name);
                node_ids.push_back(id);
            }
        }

        // Open outputs.
        const std::string means_path = out_prefix + "_means.csv";
        const std::string reps_path = out_prefix + "_replicates.csv";
        const std::string diag_path = out_prefix + "_diagnostics.csv";
        const std::string settings_path = out_prefix + "_settings.csv";

        nfkb::ensure_output_dir(settings_path);
        std::ofstream settings(settings_path, std::ios::trunc);
        if (!settings) throw std::runtime_error("Cannot open " + settings_path);
        settings << "scenario,stimulus_level,steps,dt,final_time,replicates,seed,random_weights,fixed_weight,r,"
                 << "alpha_scale,beta_scale,sigma_base,sigma_scale,sigma_effective,feedback_on,"
                 << "clamp_receptors,projected_em,saturating_inputs,doses,save_times,write_replicates,params_file\n";
        settings << std::setprecision(12) << base.scenario << ',' << base.stimulus_level << ',' << base.steps << ','
                 << base.dt << ',' << final_time << ',' << base.replicates << ',' << base.seed << ','
                 << (base.random_weights ? 1 : 0) << ',' << base.fixed_weight << ',' << base.rb << ','
                 << base.alpha_scale << ',' << base.beta_scale << ',' << base.sigma << ',' << base.sigma_scale << ','
                 << base.sigma * base.sigma_scale << ',' << (base.feedback_on ? 1 : 0) << ','
                 << (base.clamp_receptors ? 1 : 0) << ',' << (base.projected_em ? 1 : 0) << ','
                 << (base.saturating_inputs ? 1 : 0) << ',';
        for (std::size_t i = 0; i < doses.size(); ++i) settings << (i ? ";" : "") << doses[i];
        settings << ',';
        for (std::size_t i = 0; i < save_times.size(); ++i) settings << (i ? ";" : "") << save_times[i];
        settings << ',' << (write_replicates ? 1 : 0) << ',' << params_path << '\n';
        settings.close();

        std::ofstream means(means_path);
        if (!means) throw std::runtime_error("Cannot open " + means_path);
        means << "param_id,dose,time,node,mean,sd,se,n\n" << std::setprecision(12);

        std::ofstream reps;
        if (write_replicates) {
            reps.open(reps_path);
            if (!reps) throw std::runtime_error("Cannot open " + reps_path);
            reps << "param_id,dose,time,replicate,node,value\n" << std::setprecision(12);
        }

        std::ofstream diag(diag_path);
        if (!diag) throw std::runtime_error("Cannot open " + diag_path);
        diag << "param_id,dose,scenario,stimulus_level,inhib_scale,inhib_K,inhib_hill,"
             << "rho_release,rho_p65,rho_ikk,K_release_eff,K_p65_eff,K_ikk_eff,"
             << "predictor_violations,predictor_values,violation_rate,"
             << "max_lower_overshoot,max_upper_overshoot\n" << std::setprecision(12);

        const double root_n = std::sqrt(static_cast<double>(base.replicates));
        std::size_t done = 0;
        for (const auto& row : rows) {
            SimulationConfig cfg = apply_row(base, row);
            for (double dose : doses) {
                cfg.fucoxanthin = dose;
                NFkBModel model(cfg);
                const auto result = model.run();

                // Map snapshot steps to time indices.
                for (std::size_t k = 0; k < result.snapshot_steps.size(); ++k) {
                    const double t = result.snapshot_steps[k] * cfg.dt;
                    int tidx = -1;
                    for (std::size_t s = 0; s < result.time.size(); ++s) {
                        if (std::abs(result.time[s] - t) < 0.5 * cfg.dt) { tidx = static_cast<int>(s); break; }
                    }
                    if (tidx < 0) throw std::runtime_error("internal error: snapshot time not saved");
                    for (int id : node_ids) {
                        const double m = result.mean[static_cast<std::size_t>(tidx)][static_cast<std::size_t>(id)];
                        const double sd = result.sd[static_cast<std::size_t>(tidx)][static_cast<std::size_t>(id)];
                        means << row.param_id << ',' << dose << ',' << t << ',' << result.node_names[static_cast<std::size_t>(id)]
                              << ',' << m << ',' << sd << ',' << sd / root_n << ',' << cfg.replicates << '\n';
                    }
                    if (write_replicates) {
                        for (int rep = 0; rep < cfg.replicates; ++rep) {
                            for (int id : node_ids) {
                                reps << row.param_id << ',' << dose << ',' << t << ',' << rep << ','
                                     << result.node_names[static_cast<std::size_t>(id)] << ','
                                     << result.replicate_snapshots[k][static_cast<std::size_t>(rep)][static_cast<std::size_t>(id)]
                                     << '\n';
                            }
                        }
                    }
                }

                const auto& tg = model.compound_targets();
                const double violation_rate = result.diagnostics.predictor_values > 0
                    ? static_cast<double>(result.diagnostics.predictor_violations) /
                      static_cast<double>(result.diagnostics.predictor_values)
                    : 0.0;
                diag << row.param_id << ',' << dose << ',' << cfg.scenario << ',' << cfg.stimulus_level << ','
                     << cfg.inhib.scale << ',' << cfg.inhib.K << ',' << cfg.inhib.hill << ','
                     << cfg.inhib.rho_release << ',' << cfg.inhib.rho_p65 << ',' << cfg.inhib.rho_ikk << ','
                     << tg[0].ic50 << ',' << tg[1].ic50 << ',' << tg[2].ic50 << ','
                     << result.diagnostics.predictor_violations << ',' << result.diagnostics.predictor_values << ','
                     << violation_rate << ',' << result.diagnostics.max_lower_overshoot << ','
                     << result.diagnostics.max_upper_overshoot << '\n';
            }
            ++done;
            if (base.progress_every > 0 && (done % static_cast<std::size_t>(base.progress_every) == 0 || done == rows.size())) {
                std::cout << "Progress: " << done << " / " << rows.size() << " parameter sets" << std::endl;
            }
        }

        std::cout << "Dose scan complete: " << rows.size() << " parameter sets x "
                  << doses.size() << " doses, " << base.replicates << " replicates each, T="
                  << final_time << "\nOutput prefix: " << out_prefix << "\n";
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }
    return 0;
}
