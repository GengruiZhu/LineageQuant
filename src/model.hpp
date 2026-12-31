// lqcore -- model (targets, clusters, pooling), evidence (equivalence classes) and the EM solver
#pragma once
#include "common.hpp"

#include <map>
#include <memory>
#include <unordered_map>
#include <vector>

namespace lq {

static const uint32_t NOCL = 0xFFFFFFFFu;
static const int NM_INF = 1 << 30;

// ------------------------------------------------------------------ options (shared by all subcommands)
struct Opts {
    // EM (same names and defaults as core/em_global.py)
    std::string theta, pvals, ancestry, out = "EM_Final_Expression.tsv", bam, sam, fasta;
    bool no_pool = false, keep_collate = false, fld_weight = false;
    int threads = 16, workers = 0;
    std::string eff_len = "eff";             // off | len | eff (length - mean fragment + 1) | fld (truncated empirical FLD, 1.1.0)
    double frag_len = 0.0, min_eff_len = 25.0;
    bool gc_bias = false;                    // 1.1.0: fragment GC-bias correction of the effective lengths (needs --fasta)
    bool gc_hist = false;                    // run: collect the fragment GC histogram into the evidence (for a later em --gc-bias)
    int gc_fl_samples = 21;                  // fragment lengths (FLD quantiles) used for the expected GC distribution
    std::string eff_out;                     // 1.1.0: per-target effective lengths actually used by the EM (TSV)
    int max_iter = 20000, min_iter = 50;    // 1.1.1: 20000 (1.0.0 / 1.1.0: 5000)
    double tol = 1e-3;
    std::string init = "theta";
    double pw_spec = 1.0, pw_conf = 0.0, pw_none = 0.0, p_alpha = 0.0, p_floor = 1e-3;
    double tp_lr = 1.0, tp_kmer = 0.0, tp_cap = 0.0;
    std::string nm_weight = "auto";
    std::string em_accel = "squarem";        // 1.1.1 default: squarem (SQUAREM, monotone) | none (= em_global.py, 1.0.0 / 1.1.0)
    bool compat100 = false;                  // 1.1.1: LQ_COMPAT_100=1 in the environment -> the EM of 1.0.0 (plain EM,
                                             //        --max-iter 5000, Final_Theta and EM_LogLik as 1.0.0); tests/run_all.sh
    bool lineage_legacy = false;             // 1.1.1 "1a": LQ_COMPAT_LINEAGE=1 in the environment (or LQ_COMPAT_100=1
                                             //        without an explicit LQ_COMPAT_LINEAGE) -> the single global
                                             //        lineage factor of 1.0.0 / 1.1.0 (no per-cluster grouping); see scan.cpp
    // 1.1.1 "1b": calibrate the lineage factor from a confusion matrix estimated on uniquely-aligned
    // fragments of THIS dataset (never cached, never shared across datasets -- see scan.hpp ConfMat/CalibAcc
    // and article/lq_rethink section 3). off (default): the raw per-target P(lineage|r) of "1a" / 1.0.0-1.1.0.
    // auto: calibrate, but die() if there are too few uniquely-aligned fragments to fill even one bucket of
    // --calib-min-bucket (no silent fallback to --p-floor/--p-weight-* -- the user must decide, not the tool).
    // force: calibrate regardless of how few fragments were gathered (the user's own call, not a recommendation
    // -- the error message under auto suggests force); die() only if there are truly ZERO usable fragments
    // (calibration is then not merely thin, it is impossible).
    std::string calibrate_lineage = "off";   // off | auto | force
    long long calib_min_bucket = 200;        // --calib-min-bucket: minimum uniquely-aligned fragments per hit-count
                                             // bucket of the confusion matrix (adjacent hit counts merge until met;
                                             // the last, open-ended bucket keeps whatever remains even under this)
    // 1.1.1 "1c": inject each cluster's missing-lineage copies as extra, unpenalized candidates directly into
    // the scan-time equivalence class (scan.cpp), weighted by the fragment's own continuous marker posterior
    // -- no Specific threshold, no all-or-nothing move of a whole class (contrast --lineage-rescue, which this
    // option is mutually exclusive with: the two are structurally different passes over the same idea and are
    // meant to be compared, not combined). Shares the real candidates' cluster id, so "1a" grouping and "1b"
    // calibration apply to it exactly like a real member; no separate prior parameter -- EM's own evidence-driven
    // alpha and the existing <1-fragment Final_Theta floor already handle a thinly-supported virtual target the
    // same way they handle any other low-evidence cluster member. See article/lq_rethink section 3, "1c".
    bool unassembled_copies = false;
    int unassembled_nm_credit = 2;           // 1.2.0: mismatch credit for --unassembled-copies when best_nm >= 1 and pv[l] >= spec_thresh (0 = 1.1.1)
    // 1.2.0: Joint LR+SR equivalence-class likelihood in EM (--lr-ec from `lq lrcount --ec-out`)
    std::string lr_ec;                       // path to #LQ_LREC_V1 file
    std::string lr_mode = "joint";           // joint (cluster-profiled two-modality MM/EM) | joint-global | prior (legacy Theta prior)
    double lr_weight = 1.0;                  // relative likelihood weight per LR molecule (default 1.0 = exact 1:1 observation likelihood)
    // 1.2.0: Equivalence-class Poisson bootstrap uncertainty & cluster identifiability
    int bootstrap = 0;                       // number of bootstrap replicates (0 = off; 30-50 recommended)
    uint64_t boot_seed = 42;                 // deterministic seed (-t 1 == -t N)
    std::string uncertainty_out, ident_out;  // optional explicit paths (auto-derived from -o when --bootstrap > 0)
    bool no_pin = false;                     // EM: do not pin OpenMP threads to CPUs
    std::vector<std::string> parts;          // em --parts: merge evidence of read chunks
    std::string idxstats_out, write_pvals;   // per-reference counts (samtools idxstats format); fused P table
    // run: alignment (lqmapper: default built-in exact-seed + AVX2/SSE4.2 ungapped | lqmapall: permissive | bowtie2 | sa)
    std::string aligner = "lqmapper";
    std::string r1, r2, index, bowtie2 = "bowtie2", bt2_opts, bt2_log, part_out, tmpdir;
    int map_k = 21, map_stride = 8, map_max_extra = 3, map_max_occ = 4000, map_max_cand = 1000, map_max_frag = 1000;
    double map_mm_frac = 0.1;                // per mate: mismatches (N not counted) <= frac * read length (= --score-min L,0,-0.1)
    bool map_no_rescue = false;
    std::string map_cache;                   // lqmap index cache file
    std::string salmon = "salmon", salmon_index, salmon_opts;
    int max_aln = 200, bt2_threads = 0;
    int chunk_i = 1, chunk_n = 1;
    long long block_pairs = 100000;
    // run: lineage
    std::string target_ids, marker_cache, snp_db, snp_pick = "best";
    std::vector<std::string> markers;        // NAME:PATH
    int kmer_len = 31, min_hits = 3;
    double kmer_alpha = 1.0, spec_thresh = 0.90, error_rate = 0.01, poe_min_weight = 0.05, poe_eps = 1e-6;
    bool no_chimeric = false, no_kmer = false;
    bool marker_clean = false;               // 1.1.0: drop marker k-mers found in reference copies labelled with another lineage
    bool snp_clean = false;                  // 1.1.2: drop population SNPs contradicting the reference copy's lineage (ILS/introgression)
    double snp_clean_diff = 0.2;             // 1.1.2: min directional AF_other - AF_own under --snp-clean
    bool snp_tie_guard = true;               // 1.1.2: neutral SNP channel on cross-lineage min-NM ties (off under LQ_COMPAT_100=1)
    bool lineage_rescue = false;             // 1.1.1: fragments with a Specific lineage absent from their best candidates go to a
                                             //        copy of that lineage, or to an unassembled-copy target of the cluster
    std::string debug_kmer, debug_snp, debug_frag;
    std::vector<std::string> unknown;
};
Opts parse_opts(int argc, char** argv, void (*usage)());

// ------------------------------------------------------------------ insertion-ordered key -> count map
struct KeyMap {
    std::unordered_map<std::string, uint32_t> idx;
    std::vector<const std::string*> keys;
    std::vector<uint64_t> cnt;
    KeyMap() { idx.reserve(1 << 16); }
    void add(const std::string& k, uint64_t c) {
        auto it = idx.find(k);
        if (it == idx.end()) {
            auto r = idx.emplace(k, (uint32_t)keys.size());
            keys.push_back(&r.first->first);
            cnt.push_back(c);
        } else cnt[it->second] += c;
    }
    size_t size() const { return keys.size(); }
};

// ------------------------------------------------------------------ lineage bookkeeping (logs only)
struct LineageStats {
    long long valid = 0, both = 0, kmer_only = 0, snp_only = 0, pv_used = 0;
    long long kmer_st[4] = {0, 0, 0, 0};      // Specific, Conflict_Weighted, Weak_Evidence, Ambiguous_None
    long long hits[11] = {0};                  // N_Hits 0..9, >=10
    long long snp_st[4] = {0, 0, 0, 0};       // Specific_Soft, Multi_Lineage, No_SNP_Covered, Chimeric_Drop
    long long fused_st[6] = {0, 0, 0, 0, 0, 0};  // Specific_Soft, Multi_Lineage, Specific_Kmer, Multi_Kmer, Specific_SNP, Multi_SNP
    long long snp_rows = 0;                    // (fragment, transcript) SNP evaluations
    void add(const LineageStats& o);
};

// ------------------------------------------------------------------ evidence collected from the reads
struct Evidence {
    std::vector<double> single;            // per target
    KeyMap eq, eqx;                         // multi-target classes (unweighted / weighted), first-appearance order
    long long n_rec = 0, n_frag = 0, n_unal = 0, nm_sum = 0, len_sum = 0;
    std::vector<int32_t> fl_vals;           // first 1,000,000 proper-pair template lengths (0 < tl < 2000)
    std::vector<uint64_t> idx_mapped, idx_unmapped;   // per reference (samtools idxstats semantics)
    uint64_t idx_unmapped_star = 0;
    LineageStats ls;
    long long n_pv_reads = 0;               // reads with lineage P and a non-zero weight (logs)
    std::vector<double> gc_fg;              // 1.1.0: fragments per GC percent (0..100) of the primary alignment; empty = not collected
    void init(size_t T, size_t R) {
        single.assign(T, 0.0);
        idx_mapped.assign(R, 0);
        idx_unmapped.assign(R, 0);
        fl_vals.reserve(1000000);
    }
};

// ------------------------------------------------------------------ GC of the reference sequences (1 bit per base: G/C)
struct RefGC {
    std::vector<uint64_t> bits;             // all references concatenated
    std::vector<uint64_t> off;              // bit offset of reference r (UINT64_MAX = sequence not in the FASTA)
    std::vector<long long> len;
    bool ok(uint32_t r) const { return r < off.size() && off[r] != ~0ULL; }
    // number of G/C in [s, s + n) of reference r
    uint32_t count(uint32_t r, uint64_t s, uint64_t n) const {
        uint64_t a = off[r] + s, b = a + n, c = 0;
        while (a < b) {
            const uint64_t w = a >> 6, sh = a & 63, take = std::min<uint64_t>(64 - sh, b - a);
            uint64_t x = bits[w] >> sh;
            if (take < 64) x &= (1ULL << take) - 1;
            c += (uint64_t)__builtin_popcountll(x);
            a += take;
        }
        return (uint32_t)c;
    }
    bool bit(uint32_t r, uint64_t i) const { uint64_t a = off[r] + i; return (bits[a >> 6] >> (a & 63)) & 1; }
};
// reads FASTA sequences of the given references (by name); references missing from the FASTA get off = UINT64_MAX
void load_ref_gc(RefGC& g, const std::string& fasta, const std::vector<std::string>& refs,
                 const std::unordered_map<std::string, uint32_t>& r2i);

// ------------------------------------------------------------------ model
struct Model {
    std::vector<std::string> refs;
    std::vector<long long> lens;
    std::unordered_map<std::string, uint32_t> r2i;
    // Theta / ancestry
    std::unordered_map<std::string, std::string> g2c;
    std::vector<std::string> g2c_order;
    std::unordered_map<std::string, double> theta0, lr_count;
    std::unordered_map<std::string, std::string> prior_status;
    std::unordered_map<std::string, std::string> anc;
    // targets
    uint32_t T = 0;
    std::vector<std::string> names, tcl;
    std::vector<double> tlen;
    std::vector<char> has_cl, is_al;
    std::vector<uint32_t> ref2t, cl_int;
    std::vector<std::string> cl_sorted;
    long long n_al = 0;
    // [G3] pooling
    std::vector<std::vector<uint32_t>> POOLG;
    std::vector<uint32_t> pool_reps;
    size_t n_pooled = 0;
    bool pool_on = false;
    // lineage axis for the EM factors
    std::vector<std::string> lineages;
    std::vector<int> tlin;

    // 1.1.1 "1c": --unassembled-copies. cl_unassembled[ci * lineages.size() + l] = the target id of cluster
    // ci's missing-lineage-l virtual copy, or NOCL if lineage l already has a real member in cluster ci (nothing
    // to create). Built once by create_unassembled_targets(), deterministically from cl_sorted/lineages/tlin,
    // so independent processes (a quant chunk and the final em merge) that load the same Theta/ancestry/cluster/
    // lineage inputs always create the same virtual targets in the same order -- Model::fingerprint() mixes in
    // T/names/tlin, so any mismatch (e.g. one side had the flag on, the other off) is caught by merge_part's
    // existing "part was made with a different model" check, not silently misaligned.
    std::vector<uint32_t> cl_unassembled;

    void load_theta_ancestry(const Opts& o);       // logs "Theta: ..."
    void set_refs(std::vector<std::string> r, std::vector<long long> l);
    void build_targets(const Opts& o);              // logs "N reference sequences -> T genes", pooling
    void set_lineages(const std::vector<std::string>& lins);
    void create_unassembled_targets();              // 1.1.1 "1c"; call after set_lineages, before Evidence::init
    uint64_t fingerprint() const;
};

// ------------------------------------------------------------------ parts (evidence of one read chunk)
void write_part(const std::string& path, const Model& M, const Evidence& ev, const std::vector<std::string>& lineages);
// reads refs (for building the model) without the evidence
void read_part_refs(const std::string& path, std::vector<std::string>& refs, std::vector<long long>& lens,
                    std::vector<std::string>& lineages);
void merge_part(const std::string& path, const Model& M, Evidence& ev);

// ------------------------------------------------------------------ 1.2.0 long-read equivalence classes
struct LREvidence {
    std::vector<double> single;              // per target (unique LR molecule weights)
    std::vector<uint64_t> coff;              // CSR offsets into I (size C_lr + 1)
    std::vector<uint32_t> I;                 // target indices of multi-target LR classes
    std::vector<double> cnt;                 // molecule weight per multi-target LR class
    double total_mol = 0.0;                  // total matched LR molecules (single + multi)
    double dropped_mol = 0.0;                // molecules with no allele present in model
    long long n_single_classes = 0, n_multi_classes = 0;
    bool active() const { return total_mol > 0.0; }
};
void load_lr_ec(const std::string& path, const Model& M, LREvidence& lrev);

// ------------------------------------------------------------------ EM + output (identical to em_global.py)
void solve_em(const Model& M, Evidence& ev, const Opts& o, double T0);
// 1.1.1 --lineage-rescue: rewrites the classes that carry a Specific lineage (scan with --lineage-rescue) before the EM.
// A class whose best candidates (fewest mismatches) contain no copy of its Specific lineage is restricted to the candidates
// of that lineage; with none, it is counted for the target <cluster>|unassembled_<LINEAGE> (added to the model on demand).
void apply_lineage_rescue(Model& M, Evidence& ev, const Opts& o);
void write_idxstats(const std::string& path, const Model& M, const Evidence& ev);
void log_records(const Evidence& ev, const std::string& note);
void log_lineage_stats(const LineageStats& st, const std::vector<std::string>& lins, long long n_pv);

}  // namespace lq
