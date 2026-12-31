// LineageQuant 1.2.0 -- Joint LR+SR equivalence-class EM + deterministic Poisson bootstrap & cluster identifiability
#include "v120_joint_boot.hpp"
#include "binio.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace lq {

// ================================================================== deterministic PRNG & exact Poisson sampler
namespace {

struct Rng64 {
    uint64_t s;
    explicit Rng64(uint64_t seed) : s(seed ? seed : 0x9e3779b97f4a7c15ULL) {}
    inline uint64_t next_u64() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    // Strictly open (0, 1)
    inline double next_u01() {
        return ((double)(next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
    }
    inline double next_exp() {
        return -std::log(next_u01());
    }
};

inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline Rng64 make_boot_rng(uint64_t seed, uint64_t key, int rep) {
    uint64_t h = mix64(seed ^ mix64(key + 0x243f6a8885a308d3ULL));
    h = mix64(h ^ ((uint64_t)(rep + 1) * 0xbf58476d1ce4e5b9ULL));
    return Rng64(h);
}

// Exact Poisson(lam) for any real lam > 0: Knuth (< 30) + Hoermann (1993) PTRD (>= 30, O(1) expected time)
inline double poisson_draw(Rng64& rng, double lam) {
    if (!(lam > 0.0)) return 0.0;
    if (lam < 30.0) {
        const double L = std::exp(-lam);
        double p = 1.0;
        int k = 0;
        do {
            ++k;
            p *= rng.next_u01();
        } while (p > L);
        return (double)(k - 1);
    }
    if (lam > 1e12) return lam;
    const double slam = std::sqrt(lam);
    const double loglam = std::log(lam);
    const double b = 0.931 + 2.53 * slam;
    const double a = -0.059 + 0.02483 * b;
    const double invalpha = 1.1239 + 1.1328 / (b - 3.4);
    const double vr = 0.9277 - 3.6224 / (b - 2.0);
    for (;;) {
        const double u = rng.next_u01() - 0.5;
        const double v = rng.next_u01();
        const double us = 0.5 - std::fabs(u);
        const double kf = std::floor((2.0 * a / us + b) * u + lam + 0.43);
        if (kf < 0.0) continue;
        if (us >= 0.07 && v <= vr) return kf;
        if (us < 0.013 && v > us) continue;
        if (std::log(v * invalpha / (a / (us * us) + b)) <= -lam + kf * loglam - std::lgamma(kf + 1.0))
            return kf;
    }
}

struct JointComp {
    std::vector<uint32_t> tlist;
    std::vector<uint32_t> sr_clist;
    std::vector<uint32_t> lr_clist;
    uint64_t nE = 0;
};

// Build connected components covering SR classes, LR classes, and (for cluster-profiled joint LR)
// same-cluster targets whenever the cluster has LR evidence.
std::vector<JointComp> build_components(const EmProblem& P, bool merge_lr_clusters) {
    const Model& M = *P.M;
    const uint32_t T = P.T;
    const size_t C = P.C;
    const LREvidence* L = P.lrev;
    const size_t CLR = L ? L->cnt.size() : 0;

    std::vector<uint32_t> par(T);
    for (uint32_t t = 0; t < T; ++t) par[t] = t;
    auto dsu_find = [&](uint32_t x) {
        uint32_t r = x;
        while (par[r] != r) r = par[r];
        while (par[x] != r) { uint32_t nx = par[x]; par[x] = r; x = nx; }
        return r;
    };
    auto dsu_union = [&](uint32_t a, uint32_t b) {
        uint32_t ra = dsu_find(a), rb = dsu_find(b);
        if (ra != rb) {
            if (rb < ra) std::swap(ra, rb);
            par[rb] = ra;
        }
    };

    std::vector<char> touched(T, 0);
    for (size_t c = 0; c < C; ++c) {
        const uint64_t b = P.coff[c], e2 = P.coff[c + 1];
        if (b >= e2) continue;
        touched[P.I[b]] = 1;
        for (uint64_t e = b + 1; e < e2; ++e) {
            touched[P.I[e]] = 1;
            dsu_union(P.I[b], P.I[e]);
        }
    }
    if (L) {
        for (size_t lc = 0; lc < CLR; ++lc) {
            const uint64_t b = L->coff[lc], e2 = L->coff[lc + 1];
            if (b >= e2) continue;
            touched[L->I[b]] = 1;
            for (uint64_t e = b + 1; e < e2; ++e) {
                touched[L->I[e]] = 1;
                dsu_union(L->I[b], L->I[e]);
            }
        }
        if (merge_lr_clusters && !M.cl_sorted.empty()) {
            // Merge all active targets belonging to the same cluster if that cluster has ANY LR molecule
            // (so unique-only copies in the same cluster still share the cluster-profiled joint likelihood).
            const size_t NC = M.cl_sorted.size();
            std::vector<char> cl_has_lr(NC, 0);
            for (uint32_t t = 0; t < T; ++t) {
                if (L->single[t] > 0.0 && M.has_cl[t] && M.cl_int[t] != NOCL)
                    cl_has_lr[M.cl_int[t]] = 1;
            }
            for (size_t lc = 0; lc < CLR; ++lc) {
                for (uint64_t e = L->coff[lc]; e < L->coff[lc + 1]; ++e) {
                    uint32_t t = L->I[e];
                    if (M.has_cl[t] && M.cl_int[t] != NOCL) cl_has_lr[M.cl_int[t]] = 1;
                }
            }
            // Pool-aware: skip non-rep pooled members (they carry 0 counts until unpooling)
            std::vector<char> is_nonrep(T, 0);
            for (uint32_t r : M.pool_reps)
                for (uint32_t m : M.POOLG[r]) if (m != r) is_nonrep[m] = 1;
            std::vector<uint32_t> cl_first(NC, NOCL);
            for (uint32_t t = 0; t < T; ++t) {
                if (is_nonrep[t] || !M.has_cl[t] || M.cl_int[t] == NOCL) continue;
                uint32_t ci = M.cl_int[t];
                if (!cl_has_lr[ci]) continue;
                touched[t] = 1;
                if (cl_first[ci] == NOCL) cl_first[ci] = t;
                else dsu_union(cl_first[ci], t);
            }
        }
    }

    std::vector<uint32_t> root2cid(T, NOCL);
    uint32_t ncomp = 0;
    for (uint32_t t = 0; t < T; ++t) {
        if (!touched[t]) continue;
        uint32_t r = dsu_find(t);
        if (root2cid[r] == NOCL) root2cid[r] = ncomp++;
    }
    std::vector<JointComp> comps(ncomp);
    for (uint32_t t = 0; t < T; ++t) {
        if (!touched[t]) continue;
        comps[root2cid[dsu_find(t)]].tlist.push_back(t);
    }
    for (size_t c = 0; c < C; ++c) {
        const uint64_t b = P.coff[c], e2 = P.coff[c + 1];
        if (b >= e2) continue;
        auto& cp = comps[root2cid[dsu_find(P.I[b])]];
        cp.sr_clist.push_back((uint32_t)c);
        cp.nE += (e2 - b);
    }
    if (L) {
        for (size_t lc = 0; lc < CLR; ++lc) {
            const uint64_t b = L->coff[lc], e2 = L->coff[lc + 1];
            if (b >= e2) continue;
            auto& cp = comps[root2cid[dsu_find(L->I[b])]];
            cp.lr_clist.push_back((uint32_t)lc);
            cp.nE += (e2 - b);
        }
    }
    std::sort(comps.begin(), comps.end(), [](const JointComp& x, const JointComp& y) {
        if (x.nE != y.nE) return x.nE > y.nE;
        return x.tlist[0] < y.tlist[0];
    });
    return comps;
}

// Local flattened component structure (shared read-only across bootstrap replicates!)
struct LocalComp {
    size_t nT = 0, nC = 0, nCLR = 0, nG = 0;
    std::vector<uint32_t> lcoff, lI;
    std::vector<double> lF, lcnt;
    std::vector<uint32_t> lrcoff, lrI;
    std::vector<double> lrcnt;
    std::vector<double> leff, lsingle, lprior, llr_single;
    // Cluster/orphan group partition inside this component (for cluster-profiled joint LR)
    std::vector<uint32_t> grp_of;     // local target -> local group 0..nG-1
    std::vector<uint32_t> goff, gmem; // CSR of group -> local targets
};

void build_local_comp(const EmProblem& P, const JointComp& cp, const std::vector<uint32_t>& g2l,
                      bool cluster_groups, LocalComp& lc) {
    const Model& M = *P.M;
    const LREvidence* L = P.lrev;
    lc.nT = cp.tlist.size();
    lc.nC = cp.sr_clist.size();
    lc.nCLR = cp.lr_clist.size();

    lc.leff.resize(lc.nT);
    lc.lsingle.resize(lc.nT);
    lc.lprior.resize(lc.nT);
    lc.llr_single.assign(lc.nT, 0.0);
    for (size_t lt = 0; lt < lc.nT; ++lt) {
        const uint32_t gt = cp.tlist[lt];
        lc.leff[lt] = P.eff[gt];
        lc.lsingle[lt] = P.single[gt];
        lc.lprior[lt] = P.prior ? P.prior[gt] : 0.0;
        if (L) lc.llr_single[lt] = L->single[gt];
    }

    // SR CSR
    lc.lcoff.resize(lc.nC + 1);
    lc.lcoff[0] = 0;
    for (size_t c = 0; c < lc.nC; ++c) {
        const uint32_t gc = cp.sr_clist[c];
        lc.lcoff[c + 1] = lc.lcoff[c] + (uint32_t)(P.coff[gc + 1] - P.coff[gc]);
    }
    lc.lI.resize(lc.lcoff[lc.nC]);
    lc.lF.resize(lc.lcoff[lc.nC]);
    lc.lcnt.resize(lc.nC);
    for (size_t c = 0; c < lc.nC; ++c) {
        const uint32_t gc = cp.sr_clist[c];
        lc.lcnt[c] = P.cnt[gc];
        uint32_t dst = lc.lcoff[c];
        for (uint64_t e = P.coff[gc]; e < P.coff[gc + 1]; ++e, ++dst) {
            lc.lI[dst] = g2l[P.I[e]];
            lc.lF[dst] = P.F[e];
        }
    }

    // LR CSR
    lc.lrcoff.resize(lc.nCLR + 1);
    lc.lrcoff[0] = 0;
    if (L && lc.nCLR) {
        for (size_t c = 0; c < lc.nCLR; ++c) {
            const uint32_t gc = cp.lr_clist[c];
            lc.lrcoff[c + 1] = lc.lrcoff[c] + (uint32_t)(L->coff[gc + 1] - L->coff[gc]);
        }
        lc.lrI.resize(lc.lrcoff[lc.nCLR]);
        lc.lrcnt.resize(lc.nCLR);
        for (size_t c = 0; c < lc.nCLR; ++c) {
            const uint32_t gc = cp.lr_clist[c];
            lc.lrcnt[c] = L->cnt[gc];
            uint32_t dst = lc.lrcoff[c];
            for (uint64_t e = L->coff[gc]; e < L->coff[gc + 1]; ++e, ++dst)
                lc.lrI[dst] = g2l[L->I[e]];
        }
    } else {
        lc.lrI.clear();
        lc.lrcnt.clear();
    }

    // Cluster/orphan groups (for cluster-profiled joint LR)
    lc.grp_of.resize(lc.nT);
    if (cluster_groups) {
        std::unordered_map<uint32_t, uint32_t> cl2g;
        uint32_t ng = 0;
        for (size_t lt = 0; lt < lc.nT; ++lt) {
            const uint32_t gt = cp.tlist[lt];
            if (M.has_cl[gt] && M.cl_int[gt] != NOCL) {
                auto it = cl2g.find(M.cl_int[gt]);
                if (it == cl2g.end()) {
                    lc.grp_of[lt] = ng;
                    cl2g.emplace(M.cl_int[gt], ng++);
                } else lc.grp_of[lt] = it->second;
            } else {
                lc.grp_of[lt] = ng++;
            }
        }
        lc.nG = ng;
        lc.goff.assign(lc.nG + 1, 0);
        for (size_t lt = 0; lt < lc.nT; ++lt) lc.goff[lc.grp_of[lt] + 1]++;
        for (size_t g = 0; g < lc.nG; ++g) lc.goff[g + 1] += lc.goff[g];
        lc.gmem.resize(lc.nT);
        std::vector<uint32_t> fill(lc.goff.begin(), lc.goff.end() - 1);
        for (size_t lt = 0; lt < lc.nT; ++lt) lc.gmem[fill[lc.grp_of[lt]]++] = (uint32_t)lt;
    } else {
        lc.nG = 1;
        std::fill(lc.grp_of.begin(), lc.grp_of.end(), 0);
        lc.goff = {0, (uint32_t)lc.nT};
        lc.gmem.resize(lc.nT);
        for (size_t lt = 0; lt < lc.nT; ++lt) lc.gmem[lt] = (uint32_t)lt;
    }
}

// Reusable scratch workspace for fused single-component Pure-SR/Prior SQUAREM EM
struct PureScratch {
    std::vector<double> bsingle, bcnt;
    std::vector<double> alp, ae, p1, p2, pe, pn, c1, c2, cn, cnt_out, prev, fb, fbc, fbprev;
    std::vector<char> b1, b2, bn, fbb, lbig;
};

// Solve one component under standard SR/Prior EM (used by bootstrap on pure-SR / legacy-prior runs).
void solve_comp_pure(const LocalComp& lc, const double* sin_sr, const double* cin_sr,
                     const double* init_alp, int min_iter, int max_iter, double tol,
                     PureScratch& S, double* out_counts, double* out_molar) {
    const size_t nT = lc.nT, nC = lc.nC;
    S.alp.assign(init_alp, init_alp + nT);
    S.ae.resize(nT);
    S.p1.resize(nT); S.p2.resize(nT); S.pe.resize(nT); S.pn.resize(nT);
    S.c1.resize(nT); S.c2.resize(nT); S.cn.resize(nT); S.cnt_out.assign(nT, 0.0);
    S.prev.resize(nT); S.fb.resize(nT); S.fbc.resize(nT); S.fbprev.resize(nT);
    S.b1.resize(nT); S.b2.resize(nT); S.bn.resize(nT); S.fbb.resize(nT); S.lbig.assign(nT, 0);

    double lntot = 0.0;
    for (size_t t = 0; t < nT; ++t) lntot += sin_sr[t] + lc.lprior[t];
    for (size_t c = 0; c < nC; ++c) lntot += cin_sr[c];
    if (!(lntot > 0.0)) {
        for (size_t t = 0; t < nT; ++t) { out_counts[t] = 0.0; out_molar[t] = 0.0; }
        return;
    }

    const uint32_t* pI = lc.lI.data();
    const double* pF = lc.lF.data();
    const double* peff = lc.leff.data();
    const double* ppr = lc.lprior.data();
    auto fstep = [&](const double* ain, double* aout, double* cout, char* bigf, bool want_obj, double& obj) -> double {
        for (size_t t = 0; t < nT; ++t) {
            S.ae[t] = ain[t] / peff[t];
            cout[t] = sin_sr[t];
        }
        double s_cl = 0.0;
        for (size_t c = 0; c < nC; ++c) {
            const double nk = cin_sr[c];
            if (!(nk > 0.0)) continue;
            const uint32_t b = lc.lcoff[c], e2 = lc.lcoff[c + 1];
            double den = 0.0;
            for (uint32_t e = b; e < e2; ++e) den += S.ae[pI[e]] * pF[e];
            const double d = std::max(den, 1e-300);
            const double scale = nk / d;
            for (uint32_t e = b; e < e2; ++e) cout[pI[e]] += S.ae[pI[e]] * pF[e] * scale;
            if (want_obj) s_cl += nk * std::log(d);
        }
        double r = 0.0;
        for (size_t t = 0; t < nT; ++t) {
            const double nw = cout[t] + ppr[t];
            if (nw > 1.0) {
                const double x = std::fabs(nw - ain[t]) / nw;
                if (x > r) r = x;
                bigf[t] = 1;
            } else bigf[t] = 0;
            aout[t] = nw;
        }
        if (want_obj) {
            double s_si = 0.0, z = 0.0;
            for (size_t t = 0; t < nT; ++t) {
                const double n = sin_sr[t] + ppr[t];
                if (n > 0.0) s_si += n * std::log(std::max(S.ae[t], 1e-300));
                z += S.ae[t];
            }
            obj = s_cl + s_si - lntot * std::log(std::max(z, 1e-300));
            if (!std::isfinite(obj)) obj = -INFINITY;
        }
        return r;
    };

    const double comp_inc = std::max(1e-6, 1e-10 * lntot);
    const double stepmax0 = 1.0, mstep = 4.0;
    double lrel = 0.0, fbrel = 0.0, l_ref = -INFINITY, st_t = 1.0, stepmax = stepmax0;
    bool tentative = false;
    int fe = 0;
    while (fe < max_iter) {
        double l0 = 0.0, l1 = 0.0, le = 0.0;
        const double r1 = fstep(S.alp.data(), S.p1.data(), S.c1.data(), S.b1.data(), true, l0); ++fe;
        if (tentative) {
            tentative = false;
            if (!(l0 >= l_ref - comp_inc)) {
                if (st_t == stepmax) stepmax = std::max(stepmax0, stepmax / mstep);
                S.alp.swap(S.fb); S.cnt_out.swap(S.fbc); S.lbig.swap(S.fbb); S.prev.swap(S.fbprev); lrel = fbrel;
                if (fe >= min_iter && lrel < tol) break;
                continue;
            }
            if (st_t == stepmax) stepmax = mstep * stepmax;
        }
        if ((fe >= min_iter && r1 < tol) || fe >= max_iter) {
            S.prev = S.alp; S.alp.swap(S.p1); S.cnt_out.swap(S.c1); S.lbig.swap(S.b1); lrel = r1; break;
        }
        const double r2 = fstep(S.p1.data(), S.p2.data(), S.c2.data(), S.b2.data(), true, l1); ++fe;
        double sr2 = 0.0, sv2 = 0.0;
        for (size_t t = 0; t < nT; ++t) {
            if (S.alp[t] > 0.0 && S.p1[t] > 0.0 && S.p2[t] > 0.0) {
                const double l = S.alp[t], q = S.p1[t] - l, v = S.p2[t] - 2.0 * S.p1[t] + l;
                sr2 += q * q; sv2 += v * v;
            }
        }
        double st = sv2 > 0.0 ? std::sqrt(sr2 / sv2) : 1.0;
        st = std::max(1.0, std::min(stepmax, st));
        bool ext = false;
        if (std::fabs(st - 1.0) > 0.01 && fe < max_iter && !(fe + 1 >= min_iter && r2 < tol)) {
            bool fin = true;
            for (size_t t = 0; t < nT; ++t) {
                if (!(S.alp[t] > 0.0 && S.p1[t] > 0.0 && S.p2[t] > 0.0)) { S.pe[t] = S.p2[t]; continue; }
                const double l = S.alp[t], q = S.p1[t] - l, v = S.p2[t] - 2.0 * S.p1[t] + l;
                S.pe[t] = std::max(l + 2.0 * st * q + st * st * v, 1e-6 * S.p2[t]);
                if (!std::isfinite(S.pe[t])) { fin = false; break; }
            }
            if (fin) {
                const double rn = fstep(S.pe.data(), S.pn.data(), S.cn.data(), S.bn.data(), false, le); ++fe;
                S.fb.swap(S.p2); S.fbc.swap(S.c2); S.fbb.swap(S.b2); S.fbprev = S.p1; fbrel = r2;
                S.prev = S.pe; S.alp.swap(S.pn); S.cnt_out.swap(S.cn); S.lbig.swap(S.bn); lrel = rn;
                l_ref = l0; st_t = st; tentative = true; ext = true;
            } else if (st == stepmax) stepmax = std::max(stepmax0, stepmax / mstep);
        }
        if (!ext) {
            S.prev = S.p1; S.alp.swap(S.p2); S.cnt_out.swap(S.c2); S.lbig.swap(S.b2); lrel = r2;
            if (st == stepmax && std::fabs(st - 1.0) > 0.01) stepmax = mstep * stepmax;
            else if (std::fabs(st - 1.0) <= 0.01) stepmax = std::max(stepmax, mstep * stepmax0);
        }
        if (!tentative && fe >= min_iter && lrel < tol) break;
    }
    for (size_t t = 0; t < nT; ++t) {
        out_counts[t] = S.cnt_out[t];
        out_molar[t] = S.alp[t];   // matches solve_em's Final_Theta = alpha / sum_C(alpha)
    }
}

// Reusable scratch workspace for fused single-component Joint LR+SR MM/EM (SQUAREM-accelerated)
struct JointScratch {
    std::vector<double> bsingle_sr, bcnt_sr, bsingle_lr, bcnt_lr;
    std::vector<double> x, p1, p2, pe, pn, fb, prev, fbprev;
    std::vector<double> rho_sr, rho_lr, cnt_sr, cnt_lr, z_sr;
    std::vector<double> c1_sr, c2_sr, cn_sr, fb_sr, out_sr;
    std::vector<double> c1_lr, c2_lr, cn_lr, fb_lr, out_lr;
    std::vector<char> b1, b2, bn, fbb, lbig;
};

// Solve one component under Joint Two-Modality LR+SR MM/EM:
//   cluster_profiled = true  (--lr-mode joint):
//     State x of size D = nT + 2*nG: [theta[0..nT-1], S_sr[0..nG-1], S_lr[0..nG-1]]
//     Exact monotone MM update for cluster-profiled joint log-likelihood L_SR + w_lr * L_LR.
//     Preserves exact Illumina cluster total S_sr[g] (zero cross-gene PacBio RT bias),
//     decouples eff_len^SR vs eff_len^LR = 1, and jointly resolves tied SR and tied LR classes.
//   cluster_profiled = false (--lr-mode joint-global):
//     State x of size D = nT: [rho[0..nT-1]] (shared global molar abundance).
struct JointRes {
    int fe = 0;
    double rel = 0.0;
    double loglik = 0.0;
    long long cyc = 0, acc = 0;
};

JointRes solve_comp_joint(const LocalComp& lc,
                          const double* sin_sr, const double* cin_sr,
                          const double* sin_lr, const double* cin_lr,
                          const double* init_theta, const double* init_Ssr, const double* init_Slr,
                          bool cluster_profiled, double w_lr,
                          int min_iter, int max_iter, double tol,
                          JointScratch& S,
                          double* out_alpha_sr, double* out_theta, double* out_lr_counts,
                          double* out_prev_sr, char* out_big) {
    const size_t nT = lc.nT, nC = lc.nC, nCLR = lc.nCLR, nG = lc.nG;
    const size_t D = cluster_profiled ? (nT + 2 * nG) : nT;

    double ntot_sr = 0.0, ntot_lr = 0.0;
    for (size_t t = 0; t < nT; ++t) { ntot_sr += sin_sr[t]; ntot_lr += sin_lr[t]; }
    for (size_t c = 0; c < nC; ++c) ntot_sr += cin_sr[c];
    for (size_t c = 0; c < nCLR; ++c) ntot_lr += cin_lr[c];

    JointRes jr;
    if (!(ntot_sr + w_lr * ntot_lr > 0.0)) {
        for (size_t t = 0; t < nT; ++t) {
            out_alpha_sr[t] = 0.0; out_theta[t] = 0.0; out_lr_counts[t] = 0.0;
            if (out_prev_sr) out_prev_sr[t] = 0.0;
            if (out_big) out_big[t] = 0;
        }
        return jr;
    }

    S.x.resize(D); S.p1.resize(D); S.p2.resize(D); S.pe.resize(D); S.pn.resize(D);
    S.fb.resize(D); S.prev.resize(D); S.fbprev.resize(D);
    S.rho_sr.resize(nT); S.rho_lr.resize(nT);
    S.cnt_sr.resize(nT); S.cnt_lr.resize(nT);
    S.z_sr.resize(nG);
    S.c1_sr.resize(nT); S.c2_sr.resize(nT); S.cn_sr.resize(nT); S.fb_sr.resize(nT); S.out_sr.assign(nT, 0.0);
    S.c1_lr.resize(nT); S.c2_lr.resize(nT); S.cn_lr.resize(nT); S.fb_lr.resize(nT); S.out_lr.assign(nT, 0.0);
    S.b1.resize(nT); S.b2.resize(nT); S.bn.resize(nT); S.fbb.resize(nT); S.lbig.assign(nT, 0);

    if (cluster_profiled) {
        for (size_t t = 0; t < nT; ++t) S.x[t] = init_theta[t];
        for (size_t g = 0; g < nG; ++g) { S.x[nT + g] = init_Ssr[g]; S.x[nT + nG + g] = init_Slr[g]; }
    } else {
        for (size_t t = 0; t < nT; ++t) S.x[t] = init_theta[t];
    }

    const uint32_t* pI = lc.lI.data();
    const double* pF = lc.lF.data();
    const uint32_t* pIr = lc.lrI.data();
    const double* peff = lc.leff.data();
    const uint32_t* goff = lc.goff.data();
    const uint32_t* gmem = lc.gmem.data();

    auto project_state = [&](double* xv) {
        if (!cluster_profiled) return;
        for (size_t g = 0; g < nG; ++g) {
            const uint32_t b = goff[g], e = goff[g + 1];
            double s = 0.0;
            for (uint32_t k = b; k < e; ++k) s += xv[gmem[k]];
            if (s > 0.0) {
                const double inv = 1.0 / s;
                for (uint32_t k = b; k < e; ++k) xv[gmem[k]] *= inv;
            }
        }
    };

    auto eval_step = [&](const double* xin, double* xout, double* csr_out, double* clr_out,
                         char* bigf, bool want_obj, double& obj) -> double {
        double sum_Ssr = 0.0, sum_Slr = 0.0;
        if (cluster_profiled) {
            const double* th_in = xin;
            const double* Ssr_in = xin + nT;
            const double* Slr_in = xin + nT + nG;
            for (size_t g = 0; g < nG; ++g) {
                const uint32_t b = goff[g], e = goff[g + 1];
                double zg = 0.0;
                for (uint32_t k = b; k < e; ++k) {
                    const uint32_t t = gmem[k];
                    zg += th_in[t] * peff[t];
                }
                S.z_sr[g] = zg;
                const double ssr = Ssr_in[g], slr = Slr_in[g];
                sum_Ssr += ssr; sum_Slr += slr;
                const double scale_sr = (zg > 0.0) ? (ssr / zg) : 0.0;
                for (uint32_t k = b; k < e; ++k) {
                    const uint32_t t = gmem[k];
                    S.rho_sr[t] = scale_sr * th_in[t];
                    S.rho_lr[t] = slr * th_in[t];
                }
            }
        } else {
            for (size_t t = 0; t < nT; ++t) {
                const double r = xin[t];
                S.rho_sr[t] = r;
                S.rho_lr[t] = r;
                sum_Ssr += r * peff[t];
                sum_Slr += r;
            }
        }

        // Fused E-step (SR + LR)
        for (size_t t = 0; t < nT; ++t) {
            csr_out[t] = sin_sr[t];
            clr_out[t] = sin_lr[t];
        }
        double s_cl_sr = 0.0, s_cl_lr = 0.0;
        for (size_t c = 0; c < nC; ++c) {
            const double nk = cin_sr[c];
            if (!(nk > 0.0)) continue;
            const uint32_t b = lc.lcoff[c], e2 = lc.lcoff[c + 1];
            double den = 0.0;
            for (uint32_t e = b; e < e2; ++e) den += S.rho_sr[pI[e]] * pF[e];
            const double d = std::max(den, 1e-300);
            const double sc = nk / d;
            for (uint32_t e = b; e < e2; ++e) csr_out[pI[e]] += S.rho_sr[pI[e]] * pF[e] * sc;
            if (want_obj) s_cl_sr += nk * std::log(d);
        }
        for (size_t c = 0; c < nCLR; ++c) {
            const double nk = cin_lr[c];
            if (!(nk > 0.0)) continue;
            const uint32_t b = lc.lrcoff[c], e2 = lc.lrcoff[c + 1];
            double den = 0.0;
            for (uint32_t e = b; e < e2; ++e) den += S.rho_lr[pIr[e]];
            const double d = std::max(den, 1e-300);
            const double sc = nk / d;
            for (uint32_t e = b; e < e2; ++e) clr_out[pIr[e]] += S.rho_lr[pIr[e]] * sc;
            if (want_obj) s_cl_lr += nk * std::log(d);
        }

        if (want_obj) {
            double obj_sr = 0.0, obj_lr = 0.0;
            if (ntot_sr > 0.0) {
                double s_si = 0.0;
                for (size_t t = 0; t < nT; ++t)
                    if (sin_sr[t] > 0.0) s_si += sin_sr[t] * std::log(std::max(S.rho_sr[t], 1e-300));
                obj_sr = s_cl_sr + s_si - ntot_sr * std::log(std::max(sum_Ssr, 1e-300));
            }
            if (ntot_lr > 0.0) {
                double s_si = 0.0;
                for (size_t t = 0; t < nT; ++t)
                    if (sin_lr[t] > 0.0) s_si += sin_lr[t] * std::log(std::max(S.rho_lr[t], 1e-300));
                obj_lr = s_cl_lr + s_si - ntot_lr * std::log(std::max(sum_Slr, 1e-300));
            }
            obj = obj_sr + w_lr * obj_lr;
            if (!std::isfinite(obj)) obj = -INFINITY;
        }

        // Exact monotone MM M-step
        double max_rel = 0.0;
        if (cluster_profiled) {
            const double* th_in = xin;
            const double* Ssr_in = xin + nT;
            double* th_out = xout;
            double* Ssr_out = xout + nT;
            double* Slr_out = xout + nT + nG;
            for (size_t g = 0; g < nG; ++g) {
                const uint32_t b = goff[g], e = goff[g + 1];
                double n_sr = 0.0, n_lr = 0.0;
                for (uint32_t k = b; k < e; ++k) {
                    const uint32_t t = gmem[k];
                    n_sr += csr_out[t];
                    n_lr += clr_out[t];
                }
                Ssr_out[g] = n_sr;
                Slr_out[g] = n_lr;
                if (e - b == 1) {
                    const uint32_t t = gmem[b];
                    th_out[t] = (n_sr + w_lr * n_lr > 0.0) ? 1.0 : 0.0;
                    if (n_sr > 1.0) {
                        const double x = std::fabs(n_sr - Ssr_in[g]) / n_sr;
                        if (x > max_rel) max_rel = x;
                        bigf[t] = 1;
                    } else bigf[t] = 0;
                    continue;
                }
                if (!(n_sr + w_lr * n_lr > 0.0)) {
                    for (uint32_t k = b; k < e; ++k) {
                        const uint32_t t = gmem[k];
                        th_out[t] = th_in[t];
                        bigf[t] = 0;
                    }
                    continue;
                }
                // Exact scale-invariant monotone MM update for within-cluster molar shares theta_t:
                //   tilde_th[t] = (n_sr[t] + w_lr * n_lr[t]) / ((n_sr / Z_g_sr) * eff[t] + w_lr * n_lr)
                const double inv_Z = (S.z_sr[g] > 0.0) ? (n_sr / S.z_sr[g]) : 0.0;
                const double lr_term = w_lr * n_lr;
                double sum_th = 0.0;
                for (uint32_t k = b; k < e; ++k) {
                    const uint32_t t = gmem[k];
                    const double den = inv_Z * peff[t] + lr_term;
                    const double th = (den > 0.0) ? ((csr_out[t] + w_lr * clr_out[t]) / den) : 0.0;
                    th_out[t] = th;
                    sum_th += th;
                }
                if (sum_th > 0.0) {
                    const double inv = 1.0 / sum_th;
                    for (uint32_t k = b; k < e; ++k) th_out[gmem[k]] *= inv;
                }
                // Convergence check on implied SR counts AND molar shares
                double z_new = 0.0;
                for (uint32_t k = b; k < e; ++k) {
                    const uint32_t t = gmem[k];
                    z_new += th_out[t] * peff[t];
                }
                const double sc_new = (z_new > 0.0) ? (n_sr / z_new) : 0.0;
                const double sc_old = (S.z_sr[g] > 0.0) ? (Ssr_in[g] / S.z_sr[g]) : 0.0;
                for (uint32_t k = b; k < e; ++k) {
                    const uint32_t t = gmem[k];
                    const double anew_t = sc_new * th_out[t] * peff[t];
                    const double aold_t = sc_old * th_in[t] * peff[t];
                    if (anew_t > 1.0) {
                        const double x = std::fabs(anew_t - aold_t) / anew_t;
                        if (x > max_rel) max_rel = x;
                        bigf[t] = 1;
                    } else if (n_lr > 1.0 && th_out[t] * n_lr > 1.0) {
                        const double x = std::fabs(th_out[t] - th_in[t]) / std::max(th_out[t], 1e-12);
                        if (x > max_rel) max_rel = x;
                        bigf[t] = 1;
                    } else bigf[t] = 0;
                }
            }
        } else {
            // Global joint likelihood M-step
            const double lam_sr = (sum_Ssr > 0.0) ? (ntot_sr / sum_Ssr) : 0.0;
            const double lam_lr = (sum_Slr > 0.0) ? (w_lr * ntot_lr / sum_Slr) : 0.0;
            double z_new = 0.0;
            for (size_t t = 0; t < nT; ++t) {
                const double den = lam_sr * peff[t] + lam_lr;
                const double rnew = (den > 0.0) ? ((csr_out[t] + w_lr * clr_out[t]) / den) : 0.0;
                xout[t] = rnew;
                z_new += rnew * peff[t];
            }
            const double sc_new = (z_new > 0.0) ? (ntot_sr / z_new) : 0.0;
            const double sc_old = (sum_Ssr > 0.0) ? (ntot_sr / sum_Ssr) : 0.0;
            for (size_t t = 0; t < nT; ++t) {
                const double anew_t = sc_new * xout[t] * peff[t];
                const double aold_t = sc_old * xin[t] * peff[t];
                if (anew_t > 1.0) {
                    const double x = std::fabs(anew_t - aold_t) / anew_t;
                    if (x > max_rel) max_rel = x;
                    bigf[t] = 1;
                } else if (ntot_lr > 1.0 && xout[t] * lam_lr > 1.0) {
                    const double x = std::fabs(xout[t] - xin[t]) / std::max(xout[t], 1e-12);
                    if (x > max_rel) max_rel = x;
                    bigf[t] = 1;
                } else bigf[t] = 0;
            }
        }
        return max_rel;
    };

    const double comp_inc = std::max(1e-6, 1e-10 * (ntot_sr + w_lr * ntot_lr));
    const double stepmax0 = 1.0, mstep = 4.0;
    double lrel = 0.0, fbrel = 0.0, l_ref = -INFINITY, st_t = 1.0, stepmax = stepmax0;
    bool tentative = false;
    int fe = 0;
    long long lc_cyc = 0, lc_acc = 0;
    double last_obj = -INFINITY;
    while (fe < max_iter) {
        double l0 = 0.0, l1 = 0.0, le = 0.0;
        const double r1 = eval_step(S.x.data(), S.p1.data(), S.c1_sr.data(), S.c1_lr.data(), S.b1.data(), true, l0); ++fe;
        last_obj = l0;
        if (tentative) {
            tentative = false;
            if (!(l0 >= l_ref - comp_inc)) {
                if (st_t == stepmax) stepmax = std::max(stepmax0, stepmax / mstep);
                S.x.swap(S.fb); S.out_sr.swap(S.fb_sr); S.out_lr.swap(S.fb_lr);
                S.lbig.swap(S.fbb); S.prev.swap(S.fbprev); lrel = fbrel;
                --lc_acc;
                if (fe >= min_iter && lrel < tol) break;
                continue;
            }
            if (st_t == stepmax) stepmax = mstep * stepmax;
        }
        if ((fe >= min_iter && r1 < tol) || fe >= max_iter) {
            S.prev = S.x; S.x.swap(S.p1); S.out_sr.swap(S.c1_sr); S.out_lr.swap(S.c1_lr); S.lbig.swap(S.b1); lrel = r1; break;
        }
        const double r2 = eval_step(S.p1.data(), S.p2.data(), S.c2_sr.data(), S.c2_lr.data(), S.b2.data(), true, l1); ++fe;
        last_obj = l1;
        ++lc_cyc;
        double sr2 = 0.0, sv2 = 0.0;
        for (size_t i = 0; i < D; ++i) {
            if (S.x[i] > 0.0 && S.p1[i] > 0.0 && S.p2[i] > 0.0) {
                const double l = S.x[i], q = S.p1[i] - l, v = S.p2[i] - 2.0 * S.p1[i] + l;
                sr2 += q * q; sv2 += v * v;
            }
        }
        double st = sv2 > 0.0 ? std::sqrt(sr2 / sv2) : 1.0;
        st = std::max(1.0, std::min(stepmax, st));
        bool ext = false;
        if (std::fabs(st - 1.0) > 0.01 && fe < max_iter && !(fe + 1 >= min_iter && r2 < tol)) {
            bool fin = true;
            for (size_t i = 0; i < D; ++i) {
                if (!(S.x[i] > 0.0 && S.p1[i] > 0.0 && S.p2[i] > 0.0)) { S.pe[i] = S.p2[i]; continue; }
                const double l = S.x[i], q = S.p1[i] - l, v = S.p2[i] - 2.0 * S.p1[i] + l;
                S.pe[i] = std::max(l + 2.0 * st * q + st * st * v, 1e-6 * S.p2[i]);
                if (!std::isfinite(S.pe[i])) { fin = false; break; }
            }
            if (fin) {
                project_state(S.pe.data());
                const double rn = eval_step(S.pe.data(), S.pn.data(), S.cn_sr.data(), S.cn_lr.data(), S.bn.data(), false, le); ++fe;
                S.fb.swap(S.p2); S.fb_sr.swap(S.c2_sr); S.fb_lr.swap(S.c2_lr); S.fbb.swap(S.b2); S.fbprev = S.p1; fbrel = r2;
                S.prev = S.pe; S.x.swap(S.pn); S.out_sr.swap(S.cn_sr); S.out_lr.swap(S.cn_lr); S.lbig.swap(S.bn); lrel = rn;
                l_ref = l0; st_t = st; tentative = true; ext = true; ++lc_acc;
            } else if (st == stepmax) stepmax = std::max(stepmax0, stepmax / mstep);
        }
        if (!ext) {
            S.prev = S.p1; S.x.swap(S.p2); S.out_sr.swap(S.c2_sr); S.out_lr.swap(S.c2_lr); S.lbig.swap(S.b2); lrel = r2;
            if (st == stepmax && std::fabs(st - 1.0) > 0.01) stepmax = mstep * stepmax;
            else if (std::fabs(st - 1.0) <= 0.01) stepmax = std::max(stepmax, mstep * stepmax0);
        }
        if (!tentative && fe >= min_iter && lrel < tol) break;
    }

    // Final exact log-likelihood evaluation on converged S.x
    double ll_fin = 0.0;
    eval_step(S.x.data(), S.p1.data(), S.c1_sr.data(), S.c1_lr.data(), S.b1.data(), true, ll_fin);
    if (!std::isfinite(ll_fin)) ll_fin = last_obj;

    // Extract implied Joint-MLE SR counts (conserving exact SR cluster total & matching molar ratios theta_t!)
    if (cluster_profiled) {
        const double* th = S.x.data();
        const double* Ssr = S.x.data() + nT;
        const double* pth = S.prev.data();
        const double* pSsr = S.prev.data() + nT;
        for (size_t g = 0; g < nG; ++g) {
            const uint32_t b = goff[g], e = goff[g + 1];
            double z = 0.0, zp = 0.0;
            for (uint32_t k = b; k < e; ++k) {
                const uint32_t t = gmem[k];
                z += th[t] * peff[t];
                zp += pth[t] * peff[t];
            }
            const double sc = (z > 0.0) ? (Ssr[g] / z) : 0.0;
            const double scp = (zp > 0.0) ? (pSsr[g] / zp) : 0.0;
            for (uint32_t k = b; k < e; ++k) {
                const uint32_t t = gmem[k];
                out_alpha_sr[t] = sc * th[t] * peff[t];
                out_theta[t] = th[t];
                out_lr_counts[t] = S.out_lr[t];
                if (out_prev_sr) out_prev_sr[t] = scp * pth[t] * peff[t];
                if (out_big) out_big[t] = S.lbig[t];
            }
        }
    } else {
        double z = 0.0, zp = 0.0;
        for (size_t t = 0; t < nT; ++t) {
            z += S.x[t] * peff[t];
            zp += S.prev[t] * peff[t];
        }
        const double sc = (z > 0.0) ? (ntot_sr / z) : 0.0;
        const double scp = (zp > 0.0) ? (ntot_sr / zp) : 0.0;
        for (size_t t = 0; t < nT; ++t) {
            out_alpha_sr[t] = sc * S.x[t] * peff[t];
            out_theta[t] = S.x[t];
            out_lr_counts[t] = S.out_lr[t];
            if (out_prev_sr) out_prev_sr[t] = scp * S.prev[t] * peff[t];
            if (out_big) out_big[t] = S.lbig[t];
        }
    }

    jr.fe = fe;
    jr.rel = lrel;
    jr.loglik = ll_fin;
    jr.cyc = lc_cyc;
    jr.acc = lc_acc;
    return jr;
}

// Compute uniform starting values for a Joint LR+SR component (deterministic MLE init or flat-ridge randomized bootstrap init)
void init_joint_state(const LocalComp& lc,
                      const double* sin_sr, const double* cin_sr,
                      const double* sin_lr, const double* cin_lr,
                      bool cluster_profiled, double w_lr,
                      Rng64* rng,
                      std::vector<double>& th0, std::vector<double>& Ssr0, std::vector<double>& Slr0) {
    const size_t nT = lc.nT, nC = lc.nC, nCLR = lc.nCLR, nG = lc.nG;
    std::vector<double> usr(nT), ulr(nT);
    for (size_t t = 0; t < nT; ++t) { usr[t] = sin_sr[t]; ulr[t] = sin_lr[t]; }
    for (size_t c = 0; c < nC; ++c) {
        const uint32_t b = lc.lcoff[c], e = lc.lcoff[c + 1];
        if (b >= e) continue;
        const double w = cin_sr[c] / (double)(e - b);
        for (uint32_t k = b; k < e; ++k) usr[lc.lI[k]] += w;
    }
    for (size_t c = 0; c < nCLR; ++c) {
        const uint32_t b = lc.lrcoff[c], e = lc.lrcoff[c + 1];
        if (b >= e) continue;
        const double w = cin_lr[c] / (double)(e - b);
        for (uint32_t k = b; k < e; ++k) ulr[lc.lrI[k]] += w;
    }

    th0.assign(nT, 0.0);
    Ssr0.assign(nG, 0.0);
    Slr0.assign(nG, 0.0);
    if (cluster_profiled) {
        for (size_t g = 0; g < nG; ++g) {
            const uint32_t b = lc.goff[g], e = lc.goff[g + 1];
            double ssr = 0.0, slr = 0.0, sum_r = 0.0;
            for (uint32_t k = b; k < e; ++k) {
                const uint32_t t = lc.gmem[k];
                ssr += usr[t]; slr += ulr[t];
                double r = usr[t] / lc.leff[t] + w_lr * ulr[t];
                if (rng && r > 0.0) r *= (0.05 + rng->next_exp());
                th0[t] = r;
                sum_r += r;
            }
            Ssr0[g] = ssr;
            Slr0[g] = slr;
            if (sum_r > 0.0) {
                const double inv = 1.0 / sum_r;
                for (uint32_t k = b; k < e; ++k) th0[lc.gmem[k]] *= inv;
            }
        }
    } else {
        for (size_t t = 0; t < nT; ++t) {
            double r = usr[t] / lc.leff[t] + w_lr * ulr[t];
            if (rng && r > 0.0) r *= (0.05 + rng->next_exp());
            th0[t] = r;
        }
    }
}

std::string derive_boot_path(const std::string& explicit_out, const std::string& em_out, const std::string& suffix) {
    if (!explicit_out.empty()) return explicit_out;
    std::string base = em_out;
    for (const char* ext : {".lqres", ".tsv", ".txt"}) {
        if (ends_with(base, ext)) {
            base = base.substr(0, base.size() - std::strlen(ext));
            break;
        }
    }
    return base + suffix;
}

}  // namespace

// ================================================================== load_lr_ec
void load_lr_ec(const std::string& path, const Model& M, LREvidence& lrev) {
    lrev = LREvidence();
    lrev.single.assign(M.T, 0.0);
    if (path.empty()) return;
    if (!file_exists(path)) die("long-read EC file not found: " + path);

    // Map pooled copies to their pool representative
    std::vector<uint32_t> t2rep(M.T);
    for (uint32_t t = 0; t < M.T; ++t) t2rep[t] = t;
    for (uint32_t r : M.pool_reps)
        for (uint32_t m : M.POOLG[r]) t2rep[m] = r;

    // Allele / transcript name -> pooled target index
    std::unordered_map<std::string, uint32_t> a2t;
    a2t.reserve(M.T * 3 + M.refs.size() * 2);
    for (uint32_t t = 0; t < M.T; ++t) a2t[M.names[t]] = t2rep[t];
    for (uint32_t t = 0; t < M.T; ++t) {
        std::string rd(rsplit_dot(M.names[t]));
        a2t.emplace(rd, t2rep[t]);
        size_t d = M.names[t].find('.');
        if (d != std::string::npos) a2t.emplace(M.names[t].substr(0, d), t2rep[t]);
    }
    for (size_t r = 0; r < M.refs.size(); ++r) {
        uint32_t rep = t2rep[M.ref2t[r]];
        a2t.emplace(M.refs[r], rep);
        std::string rd(rsplit_dot(M.refs[r]));
        a2t.emplace(rd, rep);
        size_t d = M.refs[r].find('.');
        if (d != std::string::npos) a2t.emplace(M.refs[r].substr(0, d), rep);
    }

    // Merge multi-target classes cleanly (deterministic insertion order)
    std::unordered_map<std::string, uint32_t> ec_idx;
    std::vector<std::vector<uint32_t>> ec_tids;
    std::vector<double> ec_w;
    ec_idx.reserve(1 << 16);

    LineReader rd(path);
    std::string_view line;
    bool saw_hdr = false;
    std::vector<uint32_t> ts;
    std::string key;
    while (rd.next(line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            if (line.rfind("#LQ_LREC_V1", 0) == 0) saw_hdr = true;
            continue;
        }
        if (line.rfind("weight\t", 0) == 0) { saw_hdr = true; continue; }
        auto p = split_tab(line);
        if (p.size() < 2) continue;
        double w = 0.0;
        if (!py_float(p[0], w) || !(w > 0.0)) continue;
        ts.clear();
        std::string_view al = p[1];
        size_t b = 0;
        while (b <= al.size()) {
            size_t e = al.find(',', b);
            std::string_view tok = al.substr(b, e == std::string_view::npos ? std::string_view::npos : e - b);
            if (!tok.empty()) {
                auto it = a2t.find(std::string(tok));
                if (it != a2t.end()) ts.push_back(it->second);
            }
            if (e == std::string_view::npos) break;
            b = e + 1;
        }
        if (ts.empty()) { lrev.dropped_mol += w; continue; }
        std::sort(ts.begin(), ts.end());
        ts.erase(std::unique(ts.begin(), ts.end()), ts.end());
        lrev.total_mol += w;
        if (ts.size() == 1) {
            lrev.single[ts[0]] += w;
            ++lrev.n_single_classes;
        } else {
            key.resize(ts.size() * 4);
            std::memcpy(&key[0], ts.data(), ts.size() * 4);
            auto it = ec_idx.find(key);
            if (it == ec_idx.end()) {
                ec_idx.emplace(key, (uint32_t)ec_tids.size());
                ec_tids.push_back(ts);
                ec_w.push_back(w);
            } else {
                ec_w[it->second] += w;
            }
        }
    }
    (void)saw_hdr;
    lrev.n_multi_classes = (long long)ec_tids.size();
    lrev.coff.assign(ec_tids.size() + 1, 0);
    for (size_t c = 0; c < ec_tids.size(); ++c) lrev.coff[c + 1] = lrev.coff[c] + ec_tids[c].size();
    lrev.I.resize(lrev.coff.back());
    lrev.cnt = std::move(ec_w);
    for (size_t c = 0; c < ec_tids.size(); ++c) {
        std::memcpy(lrev.I.data() + lrev.coff[c], ec_tids[c].data(), ec_tids[c].size() * 4);
    }
    double s_single = 0.0, s_multi = 0.0;
    for (double x : lrev.single) s_single += x;
    for (double x : lrev.cnt) s_multi += x;
    logm(sfmt("[INFO] [1.2.0] LR equivalence classes (%s): %.1f molecules (%.1f single-copy, %.1f multi-copy across %s classes; %.1f dropped)",
              path.c_str(), lrev.total_mol, s_single, s_multi, commas(lrev.n_multi_classes).c_str(), lrev.dropped_mol));
}

// ================================================================== solve_joint_lr_em
void solve_joint_lr_em(const EmProblem& P, int nthreads,
                       std::vector<double>& alpha_out,
                       std::vector<double>& counts_out,
                       std::vector<double>& molar_out,
                       std::vector<double>& lr_counts_out,
                       std::vector<double>& prev_out,
                       std::vector<char>& big_out,
                       int& it_out, double& rel_out, double& loglik_out, bool& has_ll_out) {
    const Opts& a = *P.a;
    const uint32_t T = P.T;
    const LREvidence& L = *P.lrev;
    const bool cluster_prof = (a.lr_mode == "joint");
    const double w_lr = a.lr_weight;

    alpha_out.assign(T, 0.0);
    counts_out.assign(T, 0.0);
    molar_out.assign(T, 0.0);
    lr_counts_out.assign(T, 0.0);
    prev_out.assign(T, 0.0);
    big_out.assign(T, 0);

    std::vector<JointComp> comps = build_components(P, cluster_prof);
    const size_t NCOMP = comps.size();

    // Mark component-member targets; trivial 0-class targets are exact in 0 iterations
    std::vector<char> in_comp(T, 0);
    std::vector<uint32_t> g2l(T, NOCL);
    for (size_t ci = 0; ci < NCOMP; ++ci) {
        const auto& tl = comps[ci].tlist;
        for (size_t lt = 0; lt < tl.size(); ++lt) {
            in_comp[tl[lt]] = 1;
            g2l[tl[lt]] = (uint32_t)lt;
        }
    }
    for (uint32_t t = 0; t < T; ++t) {
        if (in_comp[t]) continue;
        alpha_out[t] = P.single[t];
        counts_out[t] = P.single[t];
        lr_counts_out[t] = L.single[t];
        molar_out[t] = (P.single[t] > 0.0 || L.single[t] > 0.0) ? (P.single[t] / P.eff[t] + w_lr * L.single[t]) : 0.0;
        prev_out[t] = P.single[t];
        big_out[t] = (P.single[t] > 1.0) ? 1 : 0;
    }

    std::vector<int> comp_fe(NCOMP, 0);
    std::vector<double> comp_rel(NCOMP, 0.0), comp_ll(NCOMP, 0.0);
    std::vector<long long> comp_cyc(NCOMP, 0), comp_acc(NCOMP, 0);
    const double norm_tol = std::min(a.tol, 1e-4);

#ifdef _OPENMP
#pragma omp parallel num_threads(std::max(1, nthreads))
#endif
    {
        LocalComp lc;
        JointScratch js;
        std::vector<double> th0, Ssr0, Slr0;
        std::vector<double> la_sr, lth, llr, lprev;
        std::vector<char> lbig;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
        for (size_t ci = 0; ci < NCOMP; ++ci) {
            const auto& cp = comps[ci];
            build_local_comp(P, cp, g2l, cluster_prof, lc);
            init_joint_state(lc, lc.lsingle.data(), lc.lcnt.data(), lc.llr_single.data(), lc.lrcnt.data(),
                             cluster_prof, w_lr, nullptr, th0, Ssr0, Slr0);
            la_sr.resize(lc.nT); lth.resize(lc.nT); llr.resize(lc.nT); lprev.resize(lc.nT); lbig.resize(lc.nT);
            const double ctol = (lc.nC + lc.nCLR > 50000) ? a.tol : norm_tol;
            JointRes jr = solve_comp_joint(lc, lc.lsingle.data(), lc.lcnt.data(), lc.llr_single.data(), lc.lrcnt.data(),
                                           th0.data(), Ssr0.data(), Slr0.data(),
                                           cluster_prof, w_lr, a.min_iter, a.max_iter, ctol, js,
                                           la_sr.data(), lth.data(), llr.data(), lprev.data(), lbig.data());
            for (size_t lt = 0; lt < lc.nT; ++lt) {
                const uint32_t gt = cp.tlist[lt];
                alpha_out[gt] = la_sr[lt];
                counts_out[gt] = la_sr[lt];
                molar_out[gt] = lth[lt];
                lr_counts_out[gt] = llr[lt];
                prev_out[gt] = lprev[lt];
                big_out[gt] = lbig[lt];
            }
            comp_fe[ci] = jr.fe;
            comp_rel[ci] = jr.rel;
            comp_ll[ci] = std::isfinite(jr.loglik) ? jr.loglik : 0.0;
            comp_cyc[ci] = jr.cyc;
            comp_acc[ci] = jr.acc;
        }
    }

    it_out = 0; rel_out = 0.0;
    long long sum_fe = 0, sum_acc = 0;
    double sum_ll = 0.0;
    for (size_t ci = 0; ci < NCOMP; ++ci) {
        it_out = std::max(it_out, comp_fe[ci]);
        rel_out = std::max(rel_out, comp_rel[ci]);
        sum_fe += comp_fe[ci];
        sum_acc += comp_acc[ci];
        sum_ll += comp_ll[ci];
    }
    loglik_out = sum_ll;
    has_ll_out = std::isfinite(sum_ll);
    const size_t max_c = NCOMP ? (comps[0].sr_clist.size() + comps[0].lr_clist.size()) : 0;
    logm(sfmt("[INFO] [1.2.0] Joint LR+SR EM (%s, w_lr=%s, %s components, max %s classes) | mean %.1f / max %d steps, %lld extrapolations kept",
              a.lr_mode.c_str(), pyfloat(w_lr).c_str(), commas((long long)NCOMP).c_str(), commas((long long)max_c).c_str(),
              NCOMP ? (double)sum_fe / (double)NCOMP : 0.0, it_out, sum_acc));
}

// ================================================================== run_bootstrap_and_ident
void run_bootstrap_and_ident(const EmProblem& P, int nthreads,
                             const std::vector<double>& mle_counts,
                             const std::vector<double>& mle_fin,
                             const std::vector<double>& mle_lr_counts) {
    const Opts& a = *P.a;
    const Model& M = *P.M;
    const uint32_t T = P.T;
    const int B = a.bootstrap;
    if (B <= 0) return;

    const double tb0 = wall();
    const bool use_joint = (P.lrev != nullptr && P.lrev->active() && a.lr_mode != "prior");
    const bool cluster_prof = (a.lr_mode == "joint");
    const double w_lr = a.lr_weight;

    // 1. Compute exact MLE unique-equivalent fragment fraction per target (single + high-certainty r >= 0.99 classes)
    std::vector<double> uniq_sr(T, 0.0), tot_sr(T, 0.0), uniq_lr(T, 0.0), tot_lr(T, 0.0);
    {
        // Re-aggregate pooled mle_counts on representatives for exact responsibility evaluation
        std::vector<double> rep_molar(T, 0.0);
        for (uint32_t t = 0; t < T; ++t) rep_molar[t] = (P.eff[t] > 0.0) ? (mle_counts[t] / P.eff[t]) : 0.0;
        for (uint32_t r : M.pool_reps) {
            double s = 0.0;
            for (uint32_t m : M.POOLG[r]) s += rep_molar[m];
            rep_molar[r] = s;
            for (uint32_t m : M.POOLG[r]) if (m != r) rep_molar[m] = 0.0;
        }
        for (uint32_t t = 0; t < T; ++t) {
            uniq_sr[t] = P.single[t];
            tot_sr[t] = P.single[t];
            if (use_joint) { uniq_lr[t] = P.lrev->single[t]; tot_lr[t] = P.lrev->single[t]; }
        }
        for (size_t c = 0; c < P.C; ++c) {
            const uint64_t b = P.coff[c], e2 = P.coff[c + 1];
            double den = 0.0;
            for (uint64_t e = b; e < e2; ++e) den += rep_molar[P.I[e]] * P.F[e];
            if (!(den > 0.0)) continue;
            const double nk = P.cnt[c];
            for (uint64_t e = b; e < e2; ++e) {
                const double resp = (rep_molar[P.I[e]] * P.F[e]) / den;
                const double alloc = resp * nk;
                tot_sr[P.I[e]] += alloc;
                if (resp >= 0.99) uniq_sr[P.I[e]] += alloc;
            }
        }
        if (use_joint) {
            std::vector<double> rep_lr(T, 0.0);
            for (uint32_t t = 0; t < T; ++t) rep_lr[t] = mle_lr_counts[t];
            for (uint32_t r : M.pool_reps) {
                double s = 0.0;
                for (uint32_t m : M.POOLG[r]) s += rep_lr[m];
                rep_lr[r] = s;
                for (uint32_t m : M.POOLG[r]) if (m != r) rep_lr[m] = 0.0;
            }
            for (size_t c = 0; c < P.lrev->cnt.size(); ++c) {
                const uint64_t b = P.lrev->coff[c], e2 = P.lrev->coff[c + 1];
                double den = 0.0;
                for (uint64_t e = b; e < e2; ++e) den += rep_lr[P.lrev->I[e]];
                if (!(den > 0.0)) continue;
                const double nk = P.lrev->cnt[c];
                for (uint64_t e = b; e < e2; ++e) {
                    const double resp = rep_lr[P.lrev->I[e]] / den;
                    const double alloc = resp * nk;
                    tot_lr[P.lrev->I[e]] += alloc;
                    if (resp >= 0.99) uniq_lr[P.lrev->I[e]] += alloc;
                }
            }
        }
        // Pooled copies (|POOLG| >= 2) are structurally identical -> 0 unique single-copy support
        for (uint32_t r : M.pool_reps) {
            const auto& ms = M.POOLG[r];
            const double ts = tot_sr[r] / (double)ms.size();
            const double tl = tot_lr[r] / (double)ms.size();
            for (uint32_t m : ms) {
                uniq_sr[m] = 0.0; tot_sr[m] = ts;
                uniq_lr[m] = 0.0; tot_lr[m] = tl;
            }
        }
    }

    // 2. Build components and allocate flat (B x T) float bootstrap buffers
    std::vector<JointComp> comps = build_components(P, use_joint && cluster_prof);
    const size_t NCOMP = comps.size();
    std::vector<char> in_comp(T, 0);
    std::vector<uint32_t> g2l(T, NOCL);
    for (size_t ci = 0; ci < NCOMP; ++ci) {
        const auto& tl = comps[ci].tlist;
        for (size_t lt = 0; lt < tl.size(); ++lt) {
            in_comp[tl[lt]] = 1;
            g2l[tl[lt]] = (uint32_t)lt;
        }
    }

    std::vector<float> boot_cnt((size_t)B * T, 0.0f);
    std::vector<float> boot_mol((size_t)B * T, 0.0f);

    // Non-rep pooled targets get filled during Dirichlet unpooling
    std::vector<char> is_nonrep(T, 0);
    std::vector<uint32_t> pool_size(T, 1);
    for (uint32_t r : M.pool_reps) {
        const uint32_t k = (uint32_t)M.POOLG[r].size();
        for (uint32_t m : M.POOLG[r]) {
            pool_size[m] = k;
            if (m != r) is_nonrep[m] = 1;
        }
    }

    const int n_th = std::max(1, nthreads);
    const int boot_min_iter = std::min(a.min_iter, 10);
    const double boot_tol_norm = std::max(a.tol, 2e-3);
    const int boot_max_norm = std::min(a.max_iter, 1500);
    const double boot_tol_giant = std::max(a.tol, 5e-3);
    const int boot_max_giant = std::min(a.max_iter, 400);

    // Trivial targets (0 classes): deterministic per-target Poisson draws
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_th)
#endif
    for (uint32_t t = 0; t < T; ++t) {
        if (in_comp[t] || is_nonrep[t]) continue;
        const double sr = P.single[t];
        const double lr = use_joint ? P.lrev->single[t] : 0.0;
        const double pr = (!use_joint && P.prior) ? P.prior[t] : 0.0;
        if (!(sr > 0.0) && !(lr > 0.0) && !(pr > 0.0)) continue;
        for (int b = 0; b < B; ++b) {
            Rng64 rng = make_boot_rng(a.boot_seed, (uint64_t)t, b);
            const double bsr = poisson_draw(rng, sr);
            const double blr = use_joint ? poisson_draw(rng, lr) : 0.0;
            boot_cnt[(size_t)b * T + t] = (float)bsr;
            if (use_joint) boot_mol[(size_t)b * T + t] = (float)(bsr / P.eff[t] + w_lr * blr);
            else boot_mol[(size_t)b * T + t] = (float)(bsr + pr);
        }
    }

    // Separate giant components (run their B replicates in parallel across threads!) from normal components
    const size_t GIANT_THRESH = 50000;
    size_t n_giant = 0;
    while (n_giant < NCOMP && (comps[n_giant].sr_clist.size() + comps[n_giant].lr_clist.size()) > GIANT_THRESH) ++n_giant;

    // (A) Giant components: build read-only LocalComp once, then parallelize across B replicates (1 thread/rep, zero barriers!)
    for (size_t ci = 0; ci < n_giant; ++ci) {
        const auto& cp = comps[ci];
        LocalComp lc;
        build_local_comp(P, cp, g2l, use_joint && cluster_prof, lc);
        const uint64_t ckey = cp.tlist[0];
#ifdef _OPENMP
#pragma omp parallel num_threads(n_th)
#endif
        {
            PureScratch ps;
            JointScratch js;
            std::vector<double> init_a(lc.nT), out_c(lc.nT), out_m(lc.nT), out_lr(lc.nT);
            std::vector<double> th0, Ssr0, Slr0;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
            for (int b = 0; b < B; ++b) {
                Rng64 rng = make_boot_rng(a.boot_seed, ckey, b);
                if (!use_joint) {
                    ps.bsingle.resize(lc.nT);
                    ps.bcnt.resize(lc.nC);
                    for (size_t t = 0; t < lc.nT; ++t) ps.bsingle[t] = poisson_draw(rng, lc.lsingle[t]);
                    for (size_t c = 0; c < lc.nC; ++c) ps.bcnt[c] = poisson_draw(rng, lc.lcnt[c]);
                    // Flat-ridge randomized positive start
                    for (size_t t = 0; t < lc.nT; ++t) init_a[t] = ps.bsingle[t] + lc.lprior[t];
                    for (size_t c = 0; c < lc.nC; ++c) {
                        const uint32_t b0 = lc.lcoff[c], e0 = lc.lcoff[c + 1];
                        if (b0 >= e0 || !(ps.bcnt[c] > 0.0)) continue;
                        const double w = ps.bcnt[c] / (double)(e0 - b0);
                        for (uint32_t k = b0; k < e0; ++k) init_a[lc.lI[k]] += w;
                    }
                    for (size_t t = 0; t < lc.nT; ++t)
                        if (init_a[t] > 0.0) init_a[t] *= (0.05 + rng.next_exp());
                    solve_comp_pure(lc, ps.bsingle.data(), ps.bcnt.data(), init_a.data(),
                                    boot_min_iter, boot_max_giant, boot_tol_giant, ps, out_c.data(), out_m.data());
                } else {
                    js.bsingle_sr.resize(lc.nT); js.bcnt_sr.resize(lc.nC);
                    js.bsingle_lr.resize(lc.nT); js.bcnt_lr.resize(lc.nCLR);
                    for (size_t t = 0; t < lc.nT; ++t) {
                        js.bsingle_sr[t] = poisson_draw(rng, lc.lsingle[t]);
                        js.bsingle_lr[t] = poisson_draw(rng, lc.llr_single[t]);
                    }
                    for (size_t c = 0; c < lc.nC; ++c) js.bcnt_sr[c] = poisson_draw(rng, lc.lcnt[c]);
                    for (size_t c = 0; c < lc.nCLR; ++c) js.bcnt_lr[c] = poisson_draw(rng, lc.lrcnt[c]);
                    init_joint_state(lc, js.bsingle_sr.data(), js.bcnt_sr.data(), js.bsingle_lr.data(), js.bcnt_lr.data(),
                                     cluster_prof, w_lr, &rng, th0, Ssr0, Slr0);
                    solve_comp_joint(lc, js.bsingle_sr.data(), js.bcnt_sr.data(), js.bsingle_lr.data(), js.bcnt_lr.data(),
                                     th0.data(), Ssr0.data(), Slr0.data(), cluster_prof, w_lr,
                                     boot_min_iter, boot_max_giant, boot_tol_giant, js,
                                     out_c.data(), out_m.data(), out_lr.data(), nullptr, nullptr);
                }
                const size_t base = (size_t)b * T;
                for (size_t lt = 0; lt < lc.nT; ++lt) {
                    const uint32_t gt = cp.tlist[lt];
                    boot_cnt[base + gt] = (float)out_c[lt];
                    boot_mol[base + gt] = (float)out_m[lt];
                }
            }
        }
    }

    // (B) Normal components: run all B replicates per component while hot in L1/L2 cache!
#ifdef _OPENMP
#pragma omp parallel num_threads(n_th)
#endif
    {
        LocalComp lc;
        PureScratch ps;
        JointScratch js;
        std::vector<double> init_a, out_c, out_m, out_lr;
        std::vector<double> th0, Ssr0, Slr0;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (size_t ci = n_giant; ci < NCOMP; ++ci) {
            const auto& cp = comps[ci];
            build_local_comp(P, cp, g2l, use_joint && cluster_prof, lc);
            const uint64_t ckey = cp.tlist[0];
            init_a.resize(lc.nT); out_c.resize(lc.nT); out_m.resize(lc.nT); out_lr.resize(lc.nT);
            for (int b = 0; b < B; ++b) {
                Rng64 rng = make_boot_rng(a.boot_seed, ckey, b);
                if (!use_joint) {
                    ps.bsingle.resize(lc.nT);
                    ps.bcnt.resize(lc.nC);
                    for (size_t t = 0; t < lc.nT; ++t) ps.bsingle[t] = poisson_draw(rng, lc.lsingle[t]);
                    for (size_t c = 0; c < lc.nC; ++c) ps.bcnt[c] = poisson_draw(rng, lc.lcnt[c]);
                    for (size_t t = 0; t < lc.nT; ++t) init_a[t] = ps.bsingle[t] + lc.lprior[t];
                    for (size_t c = 0; c < lc.nC; ++c) {
                        const uint32_t b0 = lc.lcoff[c], e0 = lc.lcoff[c + 1];
                        if (b0 >= e0 || !(ps.bcnt[c] > 0.0)) continue;
                        const double w = ps.bcnt[c] / (double)(e0 - b0);
                        for (uint32_t k = b0; k < e0; ++k) init_a[lc.lI[k]] += w;
                    }
                    for (size_t t = 0; t < lc.nT; ++t)
                        if (init_a[t] > 0.0) init_a[t] *= (0.05 + rng.next_exp());
                    solve_comp_pure(lc, ps.bsingle.data(), ps.bcnt.data(), init_a.data(),
                                    boot_min_iter, boot_max_norm, boot_tol_norm, ps, out_c.data(), out_m.data());
                } else {
                    js.bsingle_sr.resize(lc.nT); js.bcnt_sr.resize(lc.nC);
                    js.bsingle_lr.resize(lc.nT); js.bcnt_lr.resize(lc.nCLR);
                    for (size_t t = 0; t < lc.nT; ++t) {
                        js.bsingle_sr[t] = poisson_draw(rng, lc.lsingle[t]);
                        js.bsingle_lr[t] = poisson_draw(rng, lc.llr_single[t]);
                    }
                    for (size_t c = 0; c < lc.nC; ++c) js.bcnt_sr[c] = poisson_draw(rng, lc.lcnt[c]);
                    for (size_t c = 0; c < lc.nCLR; ++c) js.bcnt_lr[c] = poisson_draw(rng, lc.lrcnt[c]);
                    init_joint_state(lc, js.bsingle_sr.data(), js.bcnt_sr.data(), js.bsingle_lr.data(), js.bcnt_lr.data(),
                                     cluster_prof, w_lr, &rng, th0, Ssr0, Slr0);
                    solve_comp_joint(lc, js.bsingle_sr.data(), js.bcnt_sr.data(), js.bsingle_lr.data(), js.bcnt_lr.data(),
                                     th0.data(), Ssr0.data(), Slr0.data(), cluster_prof, w_lr,
                                     boot_min_iter, boot_max_norm, boot_tol_norm, js,
                                     out_c.data(), out_m.data(), out_lr.data(), nullptr, nullptr);
                }
                const size_t base = (size_t)b * T;
                for (size_t lt = 0; lt < lc.nT; ++lt) {
                    const uint32_t gt = cp.tlist[lt];
                    boot_cnt[base + gt] = (float)out_c[lt];
                    boot_mol[base + gt] = (float)out_m[lt];
                }
            }
        }
    }

    // 3. Symmetric Dirichlet(1,...,1) unpooling of byte-identical sequence groups in each bootstrap replicate:
    //    Any split among identical copies achieves the exact same maximum likelihood; sampling on their flat
    //    simplex honestly exposes copy-level non-identifiability while preserving same-lineage sums (Lineage_Only tier!).
    for (int b = 0; b < B; ++b) {
        const size_t base = (size_t)b * T;
        for (uint32_t r : M.pool_reps) {
            const auto& ms = M.POOLG[r];
            const size_t k = ms.size();
            if (k < 2) continue;
            const double vc = boot_cnt[base + r], vm = boot_mol[base + r];
            Rng64 prng = make_boot_rng(a.boot_seed ^ 0x517cc1b727220a95ULL, (uint64_t)r, b);
            double s = 0.0;
            std::vector<double> gs(k);
            for (size_t j = 0; j < k; ++j) { gs[j] = prng.next_exp(); s += gs[j]; }
            const double inv = (s > 0.0) ? (1.0 / s) : (1.0 / (double)k);
            for (size_t j = 0; j < k; ++j) {
                boot_cnt[base + ms[j]] = (float)(vc * gs[j] * inv);
                boot_mol[base + ms[j]] = (float)(vm * gs[j] * inv);
            }
        }
    }

    // 4. Per-cluster & per-target bootstrap statistics
    const size_t NC = M.cl_sorted.size();
    std::vector<std::vector<uint32_t>> cl_members(NC);
    auto in_cl = [&](uint32_t t) { return M.is_al[t] || (M.has_cl[t] && M.cl_int[t] != NOCL); };
    for (uint32_t t = 0; t < T; ++t) {
        if (in_cl(t) && M.cl_int[t] != NOCL) cl_members[M.cl_int[t]].push_back(t);
    }

    // Resolve ancestry string for every target (for Lineage_Boot_TVD)
    std::vector<std::string> t_anc(T);
    for (uint32_t i = 0; i < T; ++i) {
        const std::string& n = M.names[i];
        auto ai = M.anc.find(n);
        if (ai != M.anc.end()) t_anc[i] = ai->second;
        else {
            auto aj = M.anc.find(std::string(rsplit_dot(n)));
            t_anc[i] = aj != M.anc.end() ? aj->second : (M.has_cl[i] ? "UNKNOWN" : "ORPHAN");
        }
    }

    // Compute per-target within-cluster bootstrap theta matrix (in-place into boot_mol for cluster targets)
    std::vector<double> boot_dom_prob(T, 1.0);
    struct ClusterIdent {
        size_t n_copies = 0, n_lineages = 0;
        double tot_reads = 0.0, tot_lr = 0.0, uniq_frac = 0.0, ident_copy_frac = 0.0;
        double copy_boot_tvd = 0.0, lin_boot_tvd = 0.0;
        std::string dom_copy = "-";
        double dom_share = 0.0, dom_stab = 0.0, ident_score = 0.0;
        const char* tier = "NoData";
    };
    std::vector<ClusterIdent> cident(NC);
    long long tier_cnt[5] = {0, 0, 0, 0, 0}; // High, Moderate, Lineage_Only, Low, NoData

    for (size_t ci = 0; ci < NC; ++ci) {
        const auto& mem = cl_members[ci];
        ClusterIdent& C = cident[ci];
        C.n_copies = mem.size();
        if (mem.empty()) { ++tier_cnt[4]; continue; }

        // Distinct lineages inside cluster
        std::map<std::string, int> lmap;
        std::vector<int> mem_lin(mem.size(), 0);
        size_t n_ident = 0;
        double u_num = 0.0, u_den = 0.0;
        uint32_t dom_t = mem[0];
        double dom_v = -1.0;
        for (size_t i = 0; i < mem.size(); ++i) {
            const uint32_t t = mem[i];
            auto it = lmap.find(t_anc[t]);
            if (it == lmap.end()) { int id = (int)lmap.size(); lmap.emplace(t_anc[t], id); mem_lin[i] = id; }
            else mem_lin[i] = it->second;
            if (pool_size[t] >= 2) ++n_ident;
            C.tot_reads += mle_counts[t];
            C.tot_lr += use_joint ? mle_lr_counts[t] : 0.0;
            u_num += uniq_sr[t] + (use_joint ? w_lr * uniq_lr[t] : 0.0);
            u_den += tot_sr[t] + (use_joint ? w_lr * tot_lr[t] : 0.0);
            if (mle_fin[t] > dom_v) { dom_v = mle_fin[t]; dom_t = t; }
        }
        C.n_lineages = lmap.size();
        C.ident_copy_frac = (double)n_ident / (double)mem.size();
        C.uniq_frac = (u_den > 0.0) ? (u_num / u_den) : 0.0;
        C.dom_copy = M.names[dom_t];
        C.dom_share = std::max(0.0, dom_v);

        // Normalize bootstrap shares within cluster & compute Copy_Boot_TVD, Lineage_Boot_TVD, Boot_Dom_Prob
        const size_t NL = lmap.size();
        std::vector<double> mle_lin(NL, 0.0), b_lin(NL, 0.0);
        for (size_t i = 0; i < mem.size(); ++i) mle_lin[mem_lin[i]] += mle_fin[mem[i]];
        std::vector<int> dom_wins(mem.size(), 0);
        double sum_copy_tvd = 0.0, sum_lin_tvd = 0.0;
        int valid_b = 0;
        for (int b = 0; b < B; ++b) {
            const size_t base = (size_t)b * T;
            double s = 0.0;
            for (uint32_t t : mem) s += (double)boot_mol[base + t];
            if (!(s > 0.0)) {
                for (uint32_t t : mem) boot_mol[base + t] = (float)mle_fin[t];
                continue;
            }
            ++valid_b;
            const double inv = 1.0 / s;
            std::fill(b_lin.begin(), b_lin.end(), 0.0);
            double ctvd = 0.0;
            size_t best_i = 0;
            double best_th = -1.0;
            for (size_t i = 0; i < mem.size(); ++i) {
                const uint32_t t = mem[i];
                const double th = (double)boot_mol[base + t] * inv;
                boot_mol[base + t] = (float)th;
                ctvd += std::fabs(th - mle_fin[t]);
                b_lin[mem_lin[i]] += th;
                if (th > best_th) { best_th = th; best_i = i; }
            }
            dom_wins[best_i]++;
            sum_copy_tvd += 0.5 * ctvd;
            double ltvd = 0.0;
            for (size_t l = 0; l < NL; ++l) ltvd += std::fabs(b_lin[l] - mle_lin[l]);
            sum_lin_tvd += 0.5 * ltvd;
        }
        for (size_t i = 0; i < mem.size(); ++i)
            boot_dom_prob[mem[i]] = (valid_b > 0) ? ((double)dom_wins[i] / (double)valid_b) : 0.0;

        if (C.tot_reads < 1.0 && C.tot_lr < 1.0) {
            C.copy_boot_tvd = 0.0; C.lin_boot_tvd = 0.0;
            C.dom_stab = 0.0; C.ident_score = 0.0;
            C.tier = "NoData";
            ++tier_cnt[4];
        } else {
            C.copy_boot_tvd = (valid_b > 0) ? (sum_copy_tvd / (double)valid_b) : 1.0;
            C.lin_boot_tvd = (valid_b > 0) ? (sum_lin_tvd / (double)valid_b) : 1.0;
            C.dom_stab = boot_dom_prob[dom_t];
            C.ident_score = std::max(0.0, 1.0 - C.copy_boot_tvd);
            if (C.copy_boot_tvd <= 0.08) { C.tier = "High"; ++tier_cnt[0]; }
            else if (C.copy_boot_tvd <= 0.20) { C.tier = "Moderate"; ++tier_cnt[1]; }
            else if (C.n_lineages >= 2 && C.lin_boot_tvd <= 0.08) { C.tier = "Lineage_Only"; ++tier_cnt[2]; }
            else { C.tier = "Low"; ++tier_cnt[3]; }
        }
    }

    // Orphans get boot_mol = 1.0
    for (uint32_t t = 0; t < T; ++t) {
        if (in_cl(t) && M.cl_int[t] != NOCL) continue;
        for (int b = 0; b < B; ++b) boot_mol[(size_t)b * T + t] = 1.0f;
    }

    // 5. Write per-target uncertainty TSV
    const std::string unc_path = derive_boot_path(a.uncertainty_out, a.out, ".uncertainty.tsv");
    const std::string id_path = derive_boot_path(a.ident_out, a.out, ".identifiability.tsv");

    auto summarize = [&](std::vector<double>& vals, double& mean, double& sd, double& q05, double& q95) {
        const size_t n = vals.size();
        if (!n) { mean = sd = q05 = q95 = 0.0; return; }
        double s = 0.0;
        for (double x : vals) s += x;
        mean = s / (double)n;
        double v = 0.0;
        for (double x : vals) { double d = x - mean; v += d * d; }
        sd = (n > 1) ? std::sqrt(v / (double)(n - 1)) : 0.0;
        std::sort(vals.begin(), vals.end());
        auto quant = [&](double p) {
            double idx = p * (double)(n - 1);
            size_t lo = (size_t)std::floor(idx), hi = std::min(n - 1, lo + 1);
            double f = idx - (double)lo;
            return vals[lo] * (1.0 - f) + vals[hi] * f;
        };
        q05 = quant(0.05);
        q95 = quant(0.95);
    };

    write_text_file(unc_path, [&](FILE* f) {
        std::fputs("ClusterID\tAlleleID\tAncestry\tEM_Allocated_Reads\tFinal_Theta\t"
                   "Boot_Reads_Mean\tBoot_Reads_SD\tBoot_Reads_CI05\tBoot_Reads_CI95\t"
                   "Boot_Theta_Mean\tBoot_Theta_SD\tBoot_Theta_CI05\tBoot_Theta_CI95\t"
                   "Boot_Dom_Prob\tUnique_Frag_Frac\tPooled_Size\n", f);
        std::vector<double> vc(B), vt(B);
        for (uint32_t t = 0; t < T; ++t) {
            for (int b = 0; b < B; ++b) {
                vc[b] = (double)boot_cnt[(size_t)b * T + t];
                vt[b] = (double)boot_mol[(size_t)b * T + t];
            }
            double cm, cs, c05, c95, tm, ts, t05, t95;
            summarize(vc, cm, cs, c05, c95);
            summarize(vt, tm, ts, t05, t95);
            const double u_num = uniq_sr[t] + (use_joint ? w_lr * uniq_lr[t] : 0.0);
            const double u_den = tot_sr[t] + (use_joint ? w_lr * tot_lr[t] : 0.0);
            const double ufrac = (u_den > 0.0) ? (u_num / u_den) : 0.0;
            const std::string cl = M.has_cl[t] ? M.tcl[t] : std::string("ORPHAN");
            std::fprintf(f, "%s\t%s\t%s\t%.2f\t%.6f\t%.2f\t%.2f\t%.2f\t%.2f\t%.6f\t%.6f\t%.6f\t%.6f\t%.4f\t%.4f\t%u\n",
                         cl.c_str(), M.names[t].c_str(), t_anc[t].c_str(),
                         mle_counts[t], mle_fin[t],
                         cm, cs, c05, c95, tm, ts, t05, t95,
                         boot_dom_prob[t], ufrac, pool_size[t]);
        }
    });

    write_text_file(id_path, [&](FILE* f) {
        std::fputs("ClusterID\tN_Copies\tN_Lineages\tTotal_Reads\tTotal_LR_Molecules\t"
                   "Unique_Read_Frac\tIdentical_Copy_Frac\tCopy_Boot_TVD\tLineage_Boot_TVD\t"
                   "Dom_Copy\tDom_Share\tDom_Stability\tIdentifiability_Score\tConfidence_Tier\n", f);
        for (size_t ci = 0; ci < NC; ++ci) {
            const auto& C = cident[ci];
            std::fprintf(f, "%s\t%zu\t%zu\t%.2f\t%.2f\t%.4f\t%.4f\t%.6f\t%.6f\t%s\t%.6f\t%.4f\t%.6f\t%s\n",
                         M.cl_sorted[ci].c_str(), C.n_copies, C.n_lineages,
                         C.tot_reads, C.tot_lr, C.uniq_frac, C.ident_copy_frac,
                         C.copy_boot_tvd, C.lin_boot_tvd,
                         C.dom_copy.c_str(), C.dom_share, C.dom_stab, C.ident_score, C.tier);
        }
    });

    const long long n_expr = tier_cnt[0] + tier_cnt[1] + tier_cnt[2] + tier_cnt[3];
    auto pct = [&](long long x) { return n_expr > 0 ? 100.0 * (double)x / (double)n_expr : 0.0; };
    logm(sfmt("[INFO] [1.2.0] Bootstrap (%d replicates, seed=%llu, %.1fs) -> %s, %s",
              B, (unsigned long long)a.boot_seed, wall() - tb0, unc_path.c_str(), id_path.c_str()));
    logm(sfmt("[INFO] [1.2.0] Cluster identifiability (%s expressed clusters): High %lld (%.1f%%) | Moderate %lld (%.1f%%) | "
              "Lineage_Only %lld (%.1f%%) | Low %lld (%.1f%%) | NoData %lld",
              commas(n_expr).c_str(),
              tier_cnt[0], pct(tier_cnt[0]), tier_cnt[1], pct(tier_cnt[1]),
              tier_cnt[2], pct(tier_cnt[2]), tier_cnt[3], pct(tier_cnt[3]), tier_cnt[4]));
}

}  // namespace lq
