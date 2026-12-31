// LineageQuant 1.2.0 -- Joint LR+SR equivalence-class EM + deterministic Poisson bootstrap & cluster identifiability
#pragma once
#include "model.hpp"

#include <vector>

namespace lq {

// Read-only view of the flattened EM problem built inside solve_em()
struct EmProblem {
    const Model* M = nullptr;
    const Opts* a = nullptr;
    uint32_t T = 0;
    size_t C = 0;
    const uint64_t* coff = nullptr;
    const uint32_t* I = nullptr;
    const double* F = nullptr;
    const double* cnt = nullptr;
    const double* single = nullptr;
    const double* eff = nullptr;
    const double* prior = nullptr;          // used only when lrev == nullptr (pure SR / legacy prior)
    const double* th0 = nullptr;
    const LREvidence* lrev = nullptr;       // non-null when --lr-ec is active and lr_mode != "prior"
};

// Joint two-modality LR+SR MM/EM solver (monotone SQUAREM-CC)
//   lr_mode == "joint"       : cluster-profiled joint likelihood (immune to cross-gene PacBio/Illumina capture bias,
//                              decouples eff_len^SR vs eff_len^LR = 1, jointly resolves tied LR + tied SR classes)
//   lr_mode == "joint-global": global two-modality multinomial likelihood on shared molar abundance rho
// Outputs are POOLED (same as solve_em before unpooling): caller unpools POOLG afterwards.
void solve_joint_lr_em(const EmProblem& P, int nthreads,
                       std::vector<double>& alpha_out,     // Joint-MLE expected SR counts (sum per cluster == SR cluster total)
                       std::vector<double>& counts_out,    // Joint-MLE allocated SR counts (same as alpha_out for joint)
                       std::vector<double>& molar_out,     // Joint-MLE relative molar abundance (unnormalized or cluster theta)
                       std::vector<double>& lr_counts_out, // Joint-MLE allocated LR molecules per target
                       std::vector<double>& prev_out,      // previous iterate for non-convergence diagnostic
                       std::vector<char>& big_out,
                       int& it_out, double& rel_out, double& loglik_out, bool& has_ll_out);

// Deterministic equivalence-class Poisson bootstrap + flat-ridge randomization + 4-tier cluster identifiability
// Expects UNPOOLED MLE outputs (mle_counts, mle_fin, mle_lr_counts).
// Writes <uncertainty_out> (per-target) and <ident_out> (per-cluster).
void run_bootstrap_and_ident(const EmProblem& P, int nthreads,
                             const std::vector<double>& mle_counts,
                             const std::vector<double>& mle_fin,
                             const std::vector<double>& mle_lr_counts);

}  // namespace lq
