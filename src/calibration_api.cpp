// Thin C ABI around the uploaded C++ model. No alternative drift or topology.
#include "nfkb_model.hpp"
#include <cstring>
#include <cstdlib>
#include <limits>
#include <memory>

#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif

// Keep in sync with python/nfkb_calibration/native.py (NativeConfig).
// ABI version 2: adds the dose-function Hill exponent, a target-specific dose
// scale for the p50/p65 term, the receptor stimulus level and two single-receptor
// scenarios.  Defaults (hill=1, K_p65<=0, stimulus_level=1, scenario 0) reproduce
// the manuscript implementation exactly.
struct RunConfig {
    double dt, rb, fixed_weight, sigma, alpha_scale, beta_scale;
    double qh, K, p65_scale;
    std::uint64_t seed;
    int steps, replicates, save_every, random_weights, scenario;
    int feedback_on, isolate_branches;
    double cross_branch_scale;
    double hill, K_p65, stimulus_level;
};

namespace {
constexpr int N = nfkb::NODE_COUNT;
void finite_range(double x, double lo, double hi, const char* label) {
    if (!std::isfinite(x) || x < lo || x > hi)
        throw std::invalid_argument(std::string("Invalid ") + label);
}
nfkb::SimulationConfig config(const RunConfig& a, double dose) {
    finite_range(a.dt, 1e-9, 10., "dt");
    finite_range(a.rb, .5, 1., "rb");
    finite_range(a.fixed_weight, 0., 1., "fixed_weight");
    finite_range(a.sigma, 0., 10., "sigma");
    finite_range(a.alpha_scale, 1e-8, 1e6, "alpha_scale");
    finite_range(a.beta_scale, 1e-8, 1e6, "beta_scale");
    finite_range(a.qh, 0., 1e300, "qh");   // power-law regime of the Hill input: qh = a K^n can be very large
    finite_range(a.K, 1e-9, 1e9, "K");
    finite_range(a.p65_scale, 0., 1e300, "p65_scale");   // A_p65/(0.8 qh) can be very large when qh is tiny
    finite_range(dose, 0., 1e9, "dose");
    finite_range(a.cross_branch_scale, 0., 1., "cross_branch_scale");
    finite_range(a.hill, 1e-3, 20., "hill");
    finite_range(a.stimulus_level, 0., 1., "stimulus_level");
    if (a.K_p65 > 0.) finite_range(a.K_p65, 1e-9, 1e9, "K_p65");
    if (a.steps < 1 || a.replicates < 1 || a.save_every < 1)
        throw std::invalid_argument("steps, replicates, save_every must be positive");
    if (a.scenario < 0 || a.scenario > 5)
        throw std::invalid_argument("Invalid scenario");
    const char* names[] = {"canonical", "combined", "noncanonical", "none", "il1r_only", "tnfr_only"};
    nfkb::SimulationConfig c;
    c.dt=a.dt; c.steps=a.steps; c.replicates=a.replicates;
    c.save_every=a.save_every; c.rb=a.rb; c.fixed_weight=a.fixed_weight;
    c.sigma=a.sigma; c.alpha_scale=a.alpha_scale; c.beta_scale=a.beta_scale;
    c.random_weights=a.random_weights != 0; c.seed=a.seed;
    c.scenario=names[a.scenario]; c.feedback_on=a.feedback_on != 0;
    c.isolate_branches=a.isolate_branches != 0;
    c.cross_branch_scale=a.cross_branch_scale;
    // Inhibition input h_j(c) = qh * rho_j * c^hill / (K_j^hill + c^hill) at the
    // manuscript's three targets; p65_scale multiplies the p50/p65 term only.
    c.inhib.scale=a.qh; c.inhib.K=a.K; c.inhib.rho_p65=0.80*a.p65_scale;
    c.inhib.hill=a.hill; c.inhib.K_p65=(a.K_p65>0.)?a.K_p65:-1.;
    c.stimulus_level=a.stimulus_level;
    // Replicate-loop threads from NFKB_THREADS (unset or 0 = all cores); results are
    // bit-identical for every thread count.
    if (const char* env=std::getenv("NFKB_THREADS")) { c.threads=std::atoi(env); } else { c.threads=0; }
    c.fucoxanthin=dose; c.write_replicates=true; c.write_timecourse=true;
    // Defaults retain projected EM, saturated inputs and receptor clamping.
    return c;
}
void error_message(char* buffer, int n, const char* text) {
    if (buffer && n>0) { std::strncpy(buffer, text, n-1); buffer[n-1]='\0'; }
}
void put_diag(const nfkb::StepDiagnostics& d, double* out) {
    out[0]=static_cast<double>(d.predictor_violations);
    out[1]=static_cast<double>(d.predictor_values);
    out[2]=d.max_lower_overshoot; out[3]=d.max_upper_overshoot;
    out[4]=d.total_overshoot;
}
}

API int nfkb_abi_version() { return 2; }
API int nfkb_node_count() { return N; }
API int nfkb_config_size() { return static_cast<int>(sizeof(RunConfig)); }

// Buffers are C-contiguous: endpoint and auc (dose, replicate, node),
// mean/sd (dose, saved_time, node), diagnostics (dose, 5).
// Original AUC is a left sum. Export trapezoidal AUC via the exact grid identity
// I_trap = I_left + dt/2 * (X(T)-X(0)); the uploaded source is not silently changed.
API int nfkb_run(const RunConfig* a, const double* doses, int nd, int ns,
                 double* endpoint, double* auc, double* mean, double* sd,
                 double* diagnostics, char* error, int error_size) {
    try {
        if (!a || !doses || nd<1 || !endpoint || !auc || !mean || !sd || !diagnostics)
            throw std::invalid_argument("Invalid nfkb_run buffer");
        for (int d=0; d<nd; ++d) {
            auto c=config(*a,doses[d]);
            nfkb::NFkBModel model(c);
            auto r=model.run();
            if (static_cast<int>(r.time.size()) != ns)
                throw std::invalid_argument("Saved-time buffer size mismatch");
            auto x0=model.initial_state();
            for (int b=0; b<a->replicates; ++b)
                for (int j=0; j<N; ++j) {
                    std::size_t k=(static_cast<std::size_t>(d)*a->replicates+b)*N+j;
                    double x=r.replicate_metrics[b].final_value[j];
                    if (!std::isfinite(x)) throw std::runtime_error("Nonfinite trajectory");
                    endpoint[k]=x;
                    auc[k]=r.replicate_metrics[b].auc[j]+.5*a->dt*(x-x0[j]);
                }
            for (int t=0;t<ns;++t) for (int j=0;j<N;++j) {
                std::size_t k=(static_cast<std::size_t>(d)*ns+t)*N+j;
                mean[k]=r.mean[t][j];
                // This is the uploaded code's population SD, not an experimental CI.
                sd[k]=r.sd[t][j];
            }
            put_diag(r.diagnostics,diagnostics+d*5);
        }
        return 0;
    } catch(const std::exception& e) {error_message(error,error_size,e.what());return 1;}
      catch(...) {error_message(error,error_size,"Unknown C++ error");return 2;}
}

// Genuine Brownian coupling of dt and dt/factor. Each coarse increment is a sum
// of factor fine increments; restarting the same RNG at another grid is NOT used.
// Buffers: (dose, grid[coarse,fine], replicate, node); diagnostics (dose, grid, 5).
API int nfkb_refine(const RunConfig* a, const double* doses, int nd, int factor,
                    double* endpoint, double* auc, double* diagnostics,
                    char* error, int error_size) {
    try {
        if (!a || !doses || nd<1 || factor<2 || factor>16 || !endpoint || !auc || !diagnostics)
            throw std::invalid_argument("Invalid nfkb_refine arguments");
        if (a->steps > std::numeric_limits<int>::max()/factor)
            throw std::invalid_argument("Refined step count overflow");
        for (int d=0;d<nd;++d) {
            auto coarse=config(*a,doses[d]); auto fine=coarse;
            fine.dt/=factor; fine.steps*=factor;
            nfkb::NFkBModel models[2] = {nfkb::NFkBModel(coarse), nfkb::NFkBModel(fine)};
            nfkb::StepDiagnostics diag[2];
            std::mt19937_64 master(a->seed);
            for(int b=0;b<a->replicates;++b) {
                std::mt19937_64 rng(master());
                auto weights=models[0].draw_weight_realization(rng);
                models[0].set_weight_realization(weights); models[1].set_weight_realization(weights);
                std::normal_distribution<double> normal(0.,1.);
                std::vector<double> x[2]={models[0].initial_state(),models[1].initial_state()};
                std::vector<double> integrals[2]={std::vector<double>(N,0.),std::vector<double>(N,0.)};
                std::vector<double> dw(N),sum(N);
                for(int step=0;step<a->steps;++step) {
                    std::fill(sum.begin(),sum.end(),0.);
                    for(int f=0;f<factor;++f) {
                        for(int j=0;j<N;++j) { dw[j]=std::sqrt(fine.dt)*normal(rng); sum[j]+=dw[j]; }
                        auto next=models[1].step_with_dW(x[1],dw,diag[1]);
                        for(int j=0;j<N;++j) integrals[1][j]+=.5*fine.dt*(x[1][j]+next[j]);
                        x[1]=std::move(next);
                    }
                    auto next=models[0].step_with_dW(x[0],sum,diag[0]);
                    for(int j=0;j<N;++j) integrals[0][j]+=.5*coarse.dt*(x[0][j]+next[j]);
                    x[0]=std::move(next);
                }
                for(int g=0;g<2;++g) for(int j=0;j<N;++j) {
                    auto k=((static_cast<std::size_t>(d)*2+g)*a->replicates+b)*N+j;
                    endpoint[k]=x[g][j]; auc[k]=integrals[g][j];
                }
            }
            for(int g=0;g<2;++g) put_diag(diag[g],diagnostics+(d*2+g)*5);
        }
        return 0;
    } catch(const std::exception& e) {error_message(error,error_size,e.what());return 1;}
      catch(...) {error_message(error,error_size,"Unknown C++ error");return 2;}
}
