// lqcore -- multithreaded scan of a name-grouped SAM stream into EM evidence
//   reader thread  -> batches of whole fragments
//   worker threads -> per fragment: candidates, mismatch counts, lineage P, equivalence-class key
//   calling thread -> merges batch results strictly in input order (class numbering = first appearance)
// The result does not depend on the number of workers.
#pragma once
#include "lineage.hpp"
#include "model.hpp"

#include <algorithm>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <vector>

namespace lq {

// em -p: lineage probabilities read from a P_values table (em_global.py semantics)
struct PTable {
    std::vector<std::string> lineages;
    std::unordered_map<std::string, uint32_t> idx;
    std::vector<double> val;
    size_t L = 0;
    void load(const std::string& path, const Opts& o);
};

// 1.1.1 "1b": calibrated lineage factor. A fragment's raw per-target posterior P(lineage|r) (the "1a" input) is
// replaced by the empirical likelihood P(observed call | true lineage), estimated from uniquely-aligned
// fragments (their true lineage is their own single candidate's ancestry) and binned by hit count, so a noisy
// or miscalibrated marker set loses its bite on its own rather than needing a bug report to be found (see
// article/lq_rethink/LQ_algorithm_rethink_v1.1.1.md section 3, "1b"). One ConfMat per dataset (--calibrate-lineage),
// never cached across runs, never shared across datasets.
struct ConfMat {
    size_t L = 0;
    std::vector<long long> edges;               // sorted bucket upper edges (hit count), last = LLONG_MAX
    std::vector<std::vector<double>> C;          // edges.size() matrices, each L*L row-major: C[b][true*L+call]
    std::vector<long long> n;                    // fragments used per bucket (diagnostics only)
    int bucket_of(long long hits) const {
        for (size_t i = 0; i < edges.size(); ++i) if (hits <= edges[i]) return (int)i;
        return edges.empty() ? -1 : (int)edges.size() - 1;
    }
    // P(call_l | true_l) in bucket b, floored (a true/call pair never observed in that bucket must not be a
    // hard 0 -- floor_ is the same --p-floor already used for the uncalibrated factor).
    double get(int b, size_t true_l, size_t call_l, double floor_) const {
        if (b < 0 || b >= (int)C.size() || true_l >= L || call_l >= L) return 1.0 / (double)std::max<size_t>(L, 1);
        return std::max(C[(size_t)b][true_l * L + call_l], floor_);
    }
};

// 1.1.1 "1b" pass 1: raw (hits, true_lineage, call_lineage) counts. One per scan worker (scan.cpp indexes by
// worker id, no locking); the caller (run.cpp) merges all workers' accumulators, then calls finalize() once.
struct CalibAcc {
    size_t L = 0;
    std::map<long long, std::vector<long long>> raw;    // hits -> L*L counts [true*L+call]
    void add(long long hits, size_t true_l, size_t call_l) {
        auto& v = raw[hits];
        if (v.empty()) v.assign(L * L, 0);
        v[true_l * L + call_l]++;
    }
    void merge(const CalibAcc& o) {
        for (auto& kv : o.raw) {
            auto& v = raw[kv.first];
            if (v.empty()) v.assign(L * L, 0);
            for (size_t i = 0; i < v.size() && i < kv.second.size(); ++i) v[i] += kv.second[i];
        }
    }
    // Merges adjacent hit-count values into buckets of >= min_bucket total fragments each (the last, open-ended
    // bucket keeps whatever remains even under min_bucket, so no data is silently dropped); row-normalises each
    // bucket's matrix (a true lineage with no observations in a bucket gets the identity row, i.e. no opinion).
    // total (out) = the sum over every bucket, i.e. every uniquely-aligned fragment actually used.
    ConfMat finalize(long long min_bucket, long long& total) const {
        ConfMat cm; cm.L = L; total = 0;
        std::vector<long long> hs; hs.reserve(raw.size());
        for (auto& kv : raw) hs.push_back(kv.first);
        std::sort(hs.begin(), hs.end());
        std::vector<double> acc(L * L, 0.0);
        long long accn = 0;
        for (size_t i = 0; i < hs.size(); ++i) {
            const auto& v = raw.at(hs[i]);
            long long cnt = 0;
            for (size_t j = 0; j < v.size(); ++j) { acc[j] += (double)v[j]; cnt += v[j]; }
            accn += cnt;
            const bool last = (i + 1 == hs.size());
            if (accn >= min_bucket || last) {
                cm.edges.push_back(hs[i]);
                std::vector<double> mat(L * L, 0.0);
                for (size_t t = 0; t < L; ++t) {
                    double rs = 0;
                    for (size_t c = 0; c < L; ++c) rs += acc[t * L + c];
                    for (size_t c = 0; c < L; ++c) mat[t * L + c] = rs > 0 ? acc[t * L + c] / rs : (t == c ? 1.0 : 0.0);
                }
                cm.C.push_back(std::move(mat));
                cm.n.push_back(accn);
                total += accn;
                acc.assign(L * L, 0.0);
                accn = 0;
            }
        }
        if (!cm.edges.empty()) cm.edges.back() = (std::numeric_limits<long long>::max)();
        return cm;
    }
};

struct ScanCfg {
    const Model* M = nullptr;
    const Opts* O = nullptr;
    const LineageEngine* LE = nullptr;     // run: lineage evidence computed from the reads
    const PTable* PT = nullptr;            // em -p: lineage evidence from a table
    int workers = 1;
    int chunk_i = 1, chunk_n = 1;          // keep only fragments of blocks b with b % N == i-1 (SAM-level chunking)
    long long block = 100000;
    FILE* dbg_kmer = nullptr;
    FILE* dbg_snp = nullptr;
    FILE* pvals_out = nullptr;
    FILE* dbg_frag = nullptr;              // per fragment: candidates with extra mismatches + lineage P
    const RefGC* gc = nullptr;             // 1.1.0: if set, fragment GC histogram of the primary proper-pair alignment
    // 1.1.1 "1b": set exactly one of these two, never both.
    CalibAcc* calib_accs = nullptr;        // pass 1 (--calibrate-lineage): array of `workers` CalibAcc, indexed by
                                            // worker id; every other per-fragment output is skipped (see scan.cpp)
    const ConfMat* calib = nullptr;        // pass 2: use this matrix in place of the raw per-target P(lineage|r)
};

// Direct binary record produced by built-in aligners (lqmap / lqmapper / lqmapall) to avoid
// SAM text formatting + re-parsing + reference-name hash lookup on every alignment record.
// All string offsets stay valid across buffer reallocations and are resolved to string_view in scan_batches.
struct DirectRec {
    uint32_t qn_off = 0, qn_len = 0;      // into ScanBatch::raw
    uint32_t seq_off = 0, seq_len = 0;    // into ScanBatch::raw (seq_in_raw=1) or ScanBatch::seqbuf (seq_in_raw=0)
    uint32_t cig_off = 0, cig_len = 0;    // into ScanBatch::cigbuf (0 = synthetic "<seq_len>M" handled via cigbuf)
    uint32_t rid = NOCL;                  // direct reference index (NOCL = unmapped '*')
    int32_t flag = 0, nm = 0;
    int32_t pos = 0, pnext = 0, tl = 0;   // 1-based POS/PNEXT, |TLEN|
    uint8_t seq_in_raw = 0;
};

// A batch of whole fragments as SAM text: data = lines ('\n'-terminated), ls = line starts (+ end), fs = first line of
// each fragment (+ sentinel). Producers that start from reads fill `raw` instead and a worker-side `prepare` turns it
// into either SAM lines (`lq map` / `sa`) or direct binary `drecs` (`lq quant --aligner lqmap|lqmapper|lqmapall`).
struct ScanBatch {
    size_t id = 0;
    std::string data;
    std::vector<uint32_t> ls, fs;
    std::string raw;                      // producer-defined payload (e.g. read pairs: name\0r1\0r2\0)
    std::vector<uint32_t> roff;
    // 1.1.2 direct binary fast-path (when !rfs.empty(), scan_batches reads drecs directly instead of parse_sam)
    std::vector<DirectRec> drecs;
    std::vector<uint32_t> rfs;            // fragment starts into drecs (+ sentinel)
    std::string seqbuf;                   // backing buffer for reverse-complement sequences
    std::string cigbuf;                   // backing buffer for CIGAR strings
};
using ScanEmit = std::function<void(std::unique_ptr<ScanBatch>)>;
using ScanProducer = std::function<void(const ScanEmit&)>;        // runs on the reader thread, emits batches in order
using ScanPrepare = std::function<void(ScanBatch&, int worker)>;   // runs on a worker before the batch is scanned

// generic ordered scan: the result does not depend on the number of workers
void scan_batches(const ScanProducer& produce, const ScanPrepare& prepare, const ScanCfg& cfg, Evidence& ev);

// reads SAM body lines (header already consumed; `first` is the first body line, may be empty)
void scan_sam(LineReader& rd, const std::string& first, const ScanCfg& cfg, Evidence& ev, const ScanPrepare& prepare = nullptr);

// reads the @SQ header; returns false if the stream has no body line (first is set to the first body line)
bool read_sam_header(LineReader& rd, std::vector<std::string>& refs, std::vector<long long>& lens, std::string& first);

}  // namespace lq
