#ifndef REVISION_NFKB_MODEL_HPP
#define REVISION_NFKB_MODEL_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace nfkb {

// Node indexing is identical to the NF-kB implementation used for the paper.
enum NodeId : int {
    TNFR = 0,
    IL1R,
    CD40,
    LTB,
    BAFFR,
    TRAF25,
    TRAF6,
    TRAF23,
    BTX,
    TAK1_TAB,
    IKK_COMPLEX,
    IKBA,
    P50_P65,
    TNFA,
    P100,
    PHENOTYPE_CAN,
    NIK,
    IKKA,
    P100_RELB,
    P52,
    BAFF,
    PHENOTYPE_NONCAN,
    NODE_COUNT
};

enum class EdgeType {
    Activation,
    Inhibition
};

enum class EdgeRole {
    Core,
    NoncanonicalToCanonical,
    CanonicalToNoncanonical
};

struct Node {
    std::string name;
    double alpha = 1.0;
    double beta = 1.0;
    double sigma = 0.01;
    double basal_activation = 0.0;
    double basal_deactivation = 0.05;
    bool receptor = false;
};

struct Edge {
    int from = -1;
    int to = -1;
    EdgeType type = EdgeType::Activation;
    EdgeRole role = EdgeRole::Core;
    std::vector<double> weights;
    bool feedback = false;
    std::string label;
};

struct CompoundTarget {
    int to = -1;
    double rho = 0.0;
    double ic50 = 50.0;
    double hill = 1.0;
    std::string label;
};

// Calibratable parameterisation of the treatment inhibition input.
//
// The manuscript adds h_j(C) = rho_j * C / (K + C) to the pre-saturation
// deactivation input of three canonical nodes (IkBa release signal, p50/p65,
// NEMO-IKK) with (rho_release, rho_p65, rho_ikk) = (0.50, 0.80, 0.30) and a
// dimensionless dose scale K = 50.  The follow-up study keeps this position and
// functional form and re-expresses it as
//
//     h_j(c) = scale * rho_ref_j * c^hill / (K_j^hill + c^hill),
//
// where c is now the experimental concentration (e.g. ug/mL), `scale` is the
// common strength multiplier q_h, K_j is the dose scale (shared K unless a
// target-specific override is positive), and `hill` is the dose-function
// exponent (1 in the manuscript).  With the defaults below the model is
// numerically identical to the manuscript implementation.
struct InhibitionConfig {
    double scale = 1.0;        // q_h  (common strength multiplier, >= 0)
    double K = 50.0;           // shared half-saturation dose scale (> 0)
    double hill = 1.0;         // dose-function exponent (> 0)
    double rho_release = 0.50; // reference relative strength: IkBa release signal
    double rho_p65 = 0.80;     // reference relative strength: p50/p65
    double rho_ikk = 0.30;     // reference relative strength: NEMO-IKK complex
    double K_release = -1.0;   // target-specific dose scales; <= 0 means "use K"
    double K_p65 = -1.0;
    double K_ikk = -1.0;
};

struct SimulationConfig {
    int steps = 1000;
    int replicates = 1;
    int save_every = 1;
    int progress_every = 0;

    // Number of worker threads for the replicate loop (0 = all hardware threads).
    // Replicates are simulated in batches on private model copies with the same
    // per-replicate stream seeds and reduced in replicate order, so the results
    // are bit-identical for every thread count.
    int threads = 1;
    double dt = 0.01;

    // Baseline model parameters and global sensitivity multipliers.
    double rb = 0.75;
    double fixed_weight = 0.5;
    double sigma = 0.01;
    double alpha_scale = 1.0;
    double beta_scale = 1.0;
    double sigma_scale = 1.0;

    bool random_weights = false;
    bool feedback_on = false;
    bool clamp_receptors = true;
    bool projected_em = true;
    bool saturating_inputs = true;
    bool isolate_branches = false;
    double cross_branch_scale = 0.0;

    bool write_timecourse = true;
    bool write_replicates = false;

    // Treatment concentration passed to the inhibition input (the manuscript's
    // Fucoxanthin-like dose; in the follow-up study the A. fukudo concentration).
    double fucoxanthin = 0.0;
    InhibitionConfig inhib;

    // Value at which stimulated receptor nodes are clamped (1 = manuscript).
    double stimulus_level = 1.0;

    // Optional: store the replicate-level state at these step indices (in
    // addition to the ensemble statistics).  Used by the dose-scan driver to
    // obtain paired replicate values at the comparison time T0.
    std::vector<int> replicate_snapshot_steps;

    std::uint64_t seed = 12345;
    std::string scenario = "canonical";
    std::string out_prefix = "results/nfkb";
};

struct StepDiagnostics {
    long long predictor_violations = 0;
    long long predictor_values = 0;
    double max_lower_overshoot = 0.0;
    double max_upper_overshoot = 0.0;
    double total_overshoot = 0.0;

    void observe(double predictor);
    void add(const StepDiagnostics& other);
};

struct ReplicateMetrics {
    int replicate = 0;
    std::uint64_t stream_seed = 0;
    std::vector<double> final_value;
    std::vector<double> auc;
};

struct SimulationResult {
    std::vector<std::string> node_names;
    std::vector<double> time;
    std::vector<std::vector<double>> mean;
    std::vector<std::vector<double>> sd;
    std::vector<std::vector<double>> rep0;
    int save_every = 1;
    int simulated_steps = 0;
    int replicates = 0;
    double dt = 0.0;
    std::vector<double> final_mean;
    std::vector<double> final_sd;
    std::vector<double> final_cv;
    std::vector<double> auc_mean;
    std::vector<double> auc_sd;
    StepDiagnostics diagnostics;
    std::vector<ReplicateMetrics> replicate_metrics;

    // replicate_snapshots[k][rep][node] holds the state at step
    // snapshot_steps[k] (only filled when cfg.replicate_snapshot_steps is set).
    std::vector<int> snapshot_steps;
    std::vector<std::vector<std::vector<double>>> replicate_snapshots;
};

using WeightRealization = std::vector<std::vector<double>>;

class NFkBModel {
public:
    explicit NFkBModel(SimulationConfig cfg);

    SimulationResult run();

    const SimulationConfig& config() const { return cfg_; }
    const std::vector<Node>& nodes() const { return nodes_; }
    const std::vector<Edge>& edges() const { return edges_; }
    const std::vector<CompoundTarget>& compound_targets() const { return compound_targets_; }
    std::size_t node_count() const { return nodes_.size(); }
    int node_index(const std::string& name) const;  // -1 if unknown

    // Public low-level methods are used by the coupled time-step convergence test.
    WeightRealization draw_weight_realization(std::mt19937_64& rng) const;
    void set_weight_realization(const WeightRealization& weights);
    std::vector<double> initial_state() const;
    std::vector<double> step_with_dW(const std::vector<double>& X,
                                     const std::vector<double>& dW,
                                     StepDiagnostics& diagnostics) const;

private:
    SimulationConfig cfg_;
    std::vector<Node> nodes_;
    std::vector<Edge> edges_;
    std::vector<CompoundTarget> compound_targets_;
    std::map<int, double> receptor_stimulus_;

    // Per-realization step cache (2026-10-08). Edge gains scale*wk(weights), the Waller-Kraft
    // value of each node's outgoing active gains and the treatment terms rho*fraction are
    // constant during a replicate; caching them reproduces the original arithmetic bit for bit
    // (same operations, same summation order) while removing per-step allocations and pow()
    // calls. Invalidated whenever the weights change.
    mutable bool cache_valid_ = false;
    mutable std::vector<char> edge_used_;
    mutable std::vector<double> edge_gain_;
    mutable std::vector<char> node_has_out_;
    mutable std::vector<double> node_out_wk_;
    mutable std::vector<double> target_term_;
    mutable std::vector<double> A_buf_, D_buf_;
    void refresh_step_cache() const;

    void build_nodes();
    void build_edges();
    void build_compound_targets();
    void set_scenario(const std::string& scenario);

    double wk(const std::vector<double>& weights) const;
    double bounded_response(double z) const;
    double compound_fraction(double C, double ic50, double hill) const;
    double edge_scale(const Edge& e) const;

    void reset_fixed_weights();
    void compute_inputs(const std::vector<double>& X,
                        std::vector<double>& A,
                        std::vector<double>& D) const;
};

// Creates the parent directory of filename if it does not exist.
void ensure_output_dir(const std::string& filename);

void write_timecourse_csv(const std::string& filename,
                          const std::vector<std::string>& node_names,
                          const std::vector<double>& time,
                          const std::vector<std::vector<double>>& data);

void write_summary_csv(const std::string& filename,
                       const SimulationResult& result);

void write_replicates_csv(const std::string& filename,
                          const SimulationResult& result);

void write_diagnostics_csv(const std::string& filename,
                           const SimulationConfig& cfg,
                           const SimulationResult& result);

void write_network_csv(const std::string& filename,
                       const std::vector<Node>& nodes,
                       const std::vector<Edge>& edges);

} // namespace nfkb

#endif // REVISION_NFKB_MODEL_HPP
