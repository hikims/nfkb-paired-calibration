#ifndef CALIBRATION_CLI_COMMON_HPP
#define CALIBRATION_CLI_COMMON_HPP

#include "nfkb_model.hpp"

#include <cstdint>
#include <sstream>
#include <string>
#include <vector>

namespace nfkb_cli {

inline bool has_arg(int argc, char** argv, const std::string& key) {
    for (int i = 1; i < argc; ++i) {
        if (argv[i] == key) return true;
    }
    return false;
}

inline std::string get_arg(int argc, char** argv, const std::string& key,
                           const std::string& default_value) {
    for (int i = 1; i + 1 < argc; ++i) {
        if (argv[i] == key) return argv[i + 1];
    }
    return default_value;
}

inline int to_int(const std::string& value) { return std::stoi(value); }
inline double to_double(const std::string& value) { return std::stod(value); }
inline std::uint64_t to_uint64(const std::string& value) { return std::stoull(value); }

inline bool to_bool(const std::string& value) {
    return value == "1" || value == "true" || value == "TRUE" ||
           value == "on" || value == "yes";
}

inline std::vector<std::string> split_csv(const std::string& text) {
    std::vector<std::string> out;
    std::stringstream ss(text);
    std::string token;
    while (std::getline(ss, token, ',')) {
        // trim spaces
        const auto b = token.find_first_not_of(" \t\r\n");
        const auto e = token.find_last_not_of(" \t\r\n");
        if (b == std::string::npos) { out.push_back(""); continue; }
        out.push_back(token.substr(b, e - b + 1));
    }
    return out;
}

inline std::vector<double> parse_double_list(const std::string& text) {
    std::vector<double> out;
    for (const auto& tok : split_csv(text)) {
        if (!tok.empty()) out.push_back(to_double(tok));
    }
    return out;
}

// Options shared by nfkb_calib_sim and nfkb_dose_scan.  The inhibition
// parameters have the manuscript values as defaults so that every executable
// reproduces the original code unless a parameter is changed explicitly.
inline void parse_shared_options(int argc, char** argv, nfkb::SimulationConfig& cfg) {
    cfg.scenario = get_arg(argc, argv, "--scenario", cfg.scenario);
    cfg.steps = to_int(get_arg(argc, argv, "--steps", std::to_string(cfg.steps)));
    cfg.dt = to_double(get_arg(argc, argv, "--dt", std::to_string(cfg.dt)));
    cfg.save_every = to_int(get_arg(argc, argv, "--save-every", std::to_string(cfg.save_every)));
    cfg.replicates = to_int(get_arg(argc, argv, "--mc", std::to_string(cfg.replicates)));
    cfg.progress_every = to_int(get_arg(argc, argv, "--progress-every", std::to_string(cfg.progress_every)));
    cfg.seed = to_uint64(get_arg(argc, argv, "--seed", std::to_string(cfg.seed)));
    cfg.threads = to_int(get_arg(argc, argv, "--threads", std::to_string(cfg.threads)));

    cfg.alpha_scale = to_double(get_arg(argc, argv, "--alpha-scale", std::to_string(cfg.alpha_scale)));
    cfg.beta_scale = to_double(get_arg(argc, argv, "--beta-scale", std::to_string(cfg.beta_scale)));
    cfg.sigma = to_double(get_arg(argc, argv, "--sigma", std::to_string(cfg.sigma)));
    cfg.sigma_scale = to_double(get_arg(argc, argv, "--sigma-scale", std::to_string(cfg.sigma_scale)));
    cfg.rb = to_double(get_arg(argc, argv, "--rb", std::to_string(cfg.rb)));

    cfg.fixed_weight = to_double(get_arg(argc, argv, "--fixed-weight", std::to_string(cfg.fixed_weight)));
    cfg.feedback_on = to_bool(get_arg(argc, argv, "--feedback", cfg.feedback_on ? "1" : "0"));
    cfg.clamp_receptors = to_bool(get_arg(argc, argv, "--clamp-receptors", cfg.clamp_receptors ? "1" : "0"));
    cfg.projected_em = to_bool(get_arg(argc, argv, "--projected-em", cfg.projected_em ? "1" : "0"));
    cfg.saturating_inputs = to_bool(get_arg(argc, argv, "--saturating-inputs", cfg.saturating_inputs ? "1" : "0"));
    cfg.isolate_branches = to_bool(get_arg(argc, argv, "--isolate-branches", cfg.isolate_branches ? "1" : "0"));
    cfg.cross_branch_scale = to_double(get_arg(argc, argv, "--cross-branch-scale", std::to_string(cfg.cross_branch_scale)));
    cfg.stimulus_level = to_double(get_arg(argc, argv, "--stimulus-level", std::to_string(cfg.stimulus_level)));

    // --dose is the follow-up name; --fucox is kept for backward compatibility.
    cfg.fucoxanthin = to_double(get_arg(argc, argv, "--fucox", std::to_string(cfg.fucoxanthin)));
    cfg.fucoxanthin = to_double(get_arg(argc, argv, "--dose", std::to_string(cfg.fucoxanthin)));

    nfkb::InhibitionConfig& h = cfg.inhib;
    h.scale = to_double(get_arg(argc, argv, "--inhib-scale", std::to_string(h.scale)));
    h.K = to_double(get_arg(argc, argv, "--inhib-K", std::to_string(h.K)));
    h.hill = to_double(get_arg(argc, argv, "--inhib-hill", std::to_string(h.hill)));
    h.rho_release = to_double(get_arg(argc, argv, "--rho-release", std::to_string(h.rho_release)));
    h.rho_p65 = to_double(get_arg(argc, argv, "--rho-p65", std::to_string(h.rho_p65)));
    h.rho_ikk = to_double(get_arg(argc, argv, "--rho-ikk", std::to_string(h.rho_ikk)));
    h.K_release = to_double(get_arg(argc, argv, "--K-release", std::to_string(h.K_release)));
    h.K_p65 = to_double(get_arg(argc, argv, "--K-p65", std::to_string(h.K_p65)));
    h.K_ikk = to_double(get_arg(argc, argv, "--K-ikk", std::to_string(h.K_ikk)));

    const std::string weight_mode = get_arg(argc, argv, "--weights", cfg.random_weights ? "random" : "fixed");
    if (weight_mode == "fixed") {
        cfg.random_weights = false;
    } else if (weight_mode == "random") {
        cfg.random_weights = true;
    } else {
        throw std::invalid_argument("--weights must be fixed or random");
    }

    if (cfg.steps <= 0) throw std::invalid_argument("--steps must be positive");
    if (cfg.dt <= 0.0) throw std::invalid_argument("--dt must be positive");
    if (cfg.save_every <= 0) throw std::invalid_argument("--save-every must be positive");
    if (cfg.replicates <= 0) throw std::invalid_argument("--mc must be positive");
    if (cfg.progress_every < 0) throw std::invalid_argument("--progress-every cannot be negative");
}

inline const char* shared_options_help() {
    return R"HELP(
Shared model options (defaults reproduce the manuscript implementation):
  --scenario canonical|noncanonical|combined|il1r_only|tnfr_only|none   default: canonical
  --stimulus-level S            clamp value of stimulated receptors in [0,1], default: 1
  --steps N                     default: 1000
  --dt DT                       default: 0.01
  --save-every N                default: 1
  --mc N                        default: 1
  --progress-every N            default: 0
  --seed N                      default: 12345
  --threads N                   worker threads for the replicate loop (0 = all cores), default: 1
  --alpha-scale X  --beta-scale X  --sigma S  --sigma-scale X  --rb R
  --weights fixed|random        default: fixed
  --fixed-weight W  --feedback 0|1  --clamp-receptors 0|1  --projected-em 0|1
  --saturating-inputs 0|1  --isolate-branches 0|1  --cross-branch-scale X

Treatment (inhibition-input) parameters, h_j(c) = scale * rho_j * c^hill / (K_j^hill + c^hill):
  --dose C                      treatment concentration (alias: --fucox), default: 0
  --inhib-scale Q               common strength multiplier q_h, default: 1
  --inhib-K K                   shared dose scale, default: 50
  --inhib-hill N                dose-function exponent, default: 1
  --rho-release R  --rho-p65 R  --rho-ikk R      reference relative strengths (0.5, 0.8, 0.3)
  --K-release K  --K-p65 K  --K-ikk K            target-specific dose scales (<=0: use --inhib-K)
)HELP";
}

} // namespace nfkb_cli

#endif // CALIBRATION_CLI_COMMON_HPP
