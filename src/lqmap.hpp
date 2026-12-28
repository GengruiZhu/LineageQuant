// lqcore -- lqmap / lqmapper / lqmapall: built-in LineageQuant aligners (zero external aligner dependency)
//
// Two modes sharing the exact same k-mer index cache (lqmap.k21.bin):
//   - lqmapper (alias: lqmap) [strict, default built-in]:
//       ungapped, end-to-end alignments matching LineageQuant's bowtie2/RSEM settings:
//       per mate <= floor(0.1 * L) mismatches (N not penalised), FR concordant pairs (1..1000 bp),
//       candidates within best + 3 mismatches. 100% equivalent to exhaustive ungapped alignment.
//   - lqmapall [permissive, 1.1.2]:
//       designed for draft/CDS-only/UTR-incomplete or divergent-cultivar transcriptomes:
//       (1) terminal overhang soft-clipping at transcript 5'/3' ends (overlap >= min(L, max(35, L/3)));
//       (2) banded small-indel verification (+/- 3 bp) when ungapped check fails on an exact seed;
//       (3) missing-UTR boundary mate rescue when no full concordant pair exists and one mate
//           aligns cleanly near a transcript boundary whose expected FR mate projects off-end.
#pragma once
#include "scan.hpp"

#include <array>
#include <atomic>
#include <memory>

namespace lq {

inline bool is_builtin_lqmap(const std::string& aln) {
    return aln == "lqmap" || aln == "lqmapper" || aln == "lqmapall";
}
inline bool is_lqmap_all(const std::string& aln) {
    return aln == "lqmapall";
}

struct MapIndex {
    int k = 21, lowbits = 0, b = 0;
    std::vector<std::string> names;
    std::vector<long long> lens;
    std::vector<uint64_t> tstart;          // offset of each transcript in seq (+ end sentinel)
    std::vector<uint8_t> seq;              // 0-3 ACGT, 4 anything else (upper-cased)
    std::vector<uint32_t> off;             // bucket -> [off[b], off[b+1]) in low / pos
    std::vector<uint32_t> low, pos;        // per k-mer occurrence: low bits of the code (sorted within bucket), position
    std::vector<uint32_t> tid_lut;         // 1.1.3: transient O(1) 1024-bp bucket table -> tstart (not stored on disk)
    void build_tid_lut() {
        const size_t n = seq.size();
        const size_t nb = (n >> 10) + 2;
        tid_lut.resize(nb);
        uint32_t cur = 0;
        const uint32_t R = (uint32_t)names.size();
        for (size_t bk = 0; bk < nb; ++bk) {
            const uint64_t g = (uint64_t)bk << 10;
            while (cur + 1 < R && tstart[cur + 1] <= g) ++cur;
            tid_lut[bk] = cur;
        }
    }
    void build(const std::string& fasta, int k, int threads);
    bool load(const std::string& path, const std::string& sig);
    void save(const std::string& path, const std::string& sig) const;
    // exact occurrences of one k-mer code: [lo, hi) into pos
    inline void find(uint64_t code, uint32_t& lo, uint32_t& hi) const {
        const uint64_t bk = code >> lowbits;
        const uint32_t lv = (uint32_t)(code & ((1ULL << lowbits) - 1));
        const uint32_t* L = low.data();
        uint32_t a = off[bk], z = off[bk + 1];
        const uint32_t* p = std::lower_bound(L + a, L + z, lv);
        const uint32_t* q = std::upper_bound(p, L + z, lv);
        lo = (uint32_t)(p - L);
        hi = (uint32_t)(q - L);
    }
    // 1.1.2: single-bucket scan for all k-mers matching the high `b` bits exactly and differing
    // in AT MOST 1 base (1 aligned 2-bit pair) inside the low `lowbits` bits.
    // Replaces ~30 random binary searches with 1 contiguous L1 cache-line scan!
    template <class F>
    inline void find_mm1_low(uint64_t code, uint32_t cap, F&& emit_pos) const {
        const uint64_t bk = code >> lowbits;
        const uint32_t lv = (uint32_t)(code & ((1ULL << lowbits) - 1));
        const uint32_t a = off[bk], z = off[bk + 1];
        if (a == z || z - a > cap * 8u) return;
        const uint32_t* L = low.data();
        const uint32_t* P = pos.data();
        // Low bits store 2-bit bases in bit-pairs; handle odd lowbits gracefully (top bit of lowbits
        // is half of the split base, which is rare; mask only complete 2-bit pairs + top bit).
        const uint32_t low_full_bits = (uint32_t)(lowbits & ~1);
        const uint32_t pair_mask = low_full_bits >= 32 ? 0x55555555u : (0x55555555u & ((1u << low_full_bits) - 1u));
        const bool odd_bit = (lowbits & 1) != 0;
        const uint32_t odd_mask = odd_bit ? (1u << (lowbits - 1)) : 0u;
        uint32_t emitted = 0;
        for (uint32_t i = a; i < z; ++i) {
            const uint32_t diff = L[i] ^ lv;
            uint32_t d2 = (diff | (diff >> 1)) & pair_mask;
            if (odd_bit && (diff & odd_mask)) {
                // mismatch in the split base: allow only if 0 mismatches in all lower full bases
                if (d2 != 0u) continue;
            } else {
                // <= 1 mismatch among all lower full 2-bit bases
                if ((d2 & (d2 - 1u)) != 0u) continue;
            }
            if (++emitted > cap) return;
            emit_pos(P[i]);
        }
    }
    inline uint32_t tid_of(uint64_t g) const {
        if (!tid_lut.empty()) {
            uint32_t t = tid_lut[g >> 10];
            const uint64_t* ts = tstart.data();
            while (ts[t + 1] <= g) ++t;
            return t;
        }
        return (uint32_t)(std::upper_bound(tstart.begin(), tstart.end(), g) - tstart.begin() - 1);
    }
};

struct MapOpts {
    int stride = 8, max_extra = 3, max_occ = 4000, max_cand = 1000, max_frag = 1000, min_frag = 1;
    double mm_frac = 0.1, n_ceil_frac = 0.5;
    bool rescue = true;
    bool permissive = false;                // 1.1.2: true for --aligner lqmapall (overhang clip + small indels + boundary rescue)
    int max_indel = 3;                      // lqmapall banded edit-distance half-bandwidth
};

struct MapStats {
    std::atomic<long long> pairs{0}, conc0{0}, conc1{0}, concm{0}, rescued{0}, cands{0}, reseeded{0};
    std::atomic<long long> softclip{0}, indel{0}, boundary{0};
};

// one per worker thread (scratch buffers; zero per-read heap allocations in hot loop)
class Mapper {
public:
    Mapper(const MapIndex& X, const MapOpts& o, MapStats& st) : X_(X), o_(o), st_(st) {}
    // SAM-text emission (used by `lq map` and `sa`)
    void map_pair(std::string_view name, std::string_view r1, std::string_view r2, std::string& out, std::vector<uint32_t>& ls);
    // 1.1.2 direct binary emission into ScanBatch::drecs (used by `lq quant --aligner lqmap|lqmapper|lqmapall`)
    void map_pair_direct(uint32_t qn_off, uint32_t qn_len,
                         uint32_t r1_off, std::string_view r1,
                         uint32_t r2_off, std::string_view r2,
                         ScanBatch& b);
    // Salmon selective-alignment candidate verification -> SAM text
    void map_hits(std::string_view name, std::string_view r1, std::string_view r2,
                  const std::vector<std::array<int64_t, 3>>* given, std::string& out, std::vector<uint32_t>& ls);

private:
    struct Hit {
        uint32_t t;
        int32_t st;          // 0-based reference start of aligned region
        uint8_t rev;
        int16_t mm, nm;
        int16_t q_lo = 0;    // soft-clip on left of read (0 for strict ungapped)
        int16_t q_len = 0;   // aligned query length (L for strict ungapped)
        int16_t r_len = 0;   // aligned reference span (L for strict ungapped)
        uint8_t kind = 0;    // 0 = strict ungapped, 1 = overhang soft-clipped, 2 = banded indel
        int32_t cig_off = -1; // offset into cig_pool_ (only for kind==2), length in cig_len
        uint16_t cig_len = 0;
    };
    struct PC { uint32_t t, i0, i1; int nm, frag; uint8_t single_m; }; // single_m: 0=pair, 1=mate0 boundary, 2=mate1 boundary
    struct An { int nm, m; size_t i; };

    std::vector<PC> pc_;
    std::vector<An> an_;
    std::vector<Hit> add_[2];
    std::string cig_pool_;
    const MapIndex& X_;
    const MapOpts& o_;
    MapStats& st_;
    std::vector<uint8_t> q_[2][2];          // [mate][strand 0 = read, 1 = reverse complement] codes
    std::vector<uint64_t> diag_;
    std::vector<Hit> h_[2];

    void encode(std::string_view s, int m);
    void seeds(int m, int L, int maxmm, bool mm1 = false);
    bool verify(const uint8_t* q, int L, uint64_t g, int maxmm, int& mm, int& nm) const;
    bool verify_banded(const uint8_t* q, int L, uint64_t g, int ravail, int maxmm, int& nm, int& r_span, std::string& cig_out) const;
    void rescue(int have, const Hit& a, int Lm, int maxmm, std::vector<Hit>& add);
    void solve_pair(const int* L, const int* maxmm, bool resc);
    void emit_sam(std::string_view name, const int* L, std::string& out, std::vector<uint32_t>& ls);
    void emit_direct(uint32_t qn_off, uint32_t qn_len, uint32_t r1_off, uint32_t r2_off, const int* L, ScanBatch& b);
    void format_cigar(const Hit& h, int L, std::string& dst) const;
};

// reads R1/R2 (two decompression threads) and emits batches of read pairs (raw = name\0r1\0r2\0)
long long produce_pairs(const std::string& r1, const std::string& r2, int chunk_i, int chunk_n, long long block,
                        size_t per_batch, const ScanEmit& emit);
// SAM-text batch mapper (used by `lq map`)
void map_batch(Mapper& mp, ScanBatch& b);
// 1.1.2 direct binary batch mapper (used by `lq quant --aligner lqmap|lqmapper|lqmapall`)
void map_batch_direct(Mapper& mp, ScanBatch& b);
void log_map_stats(const MapStats& s, const char* who);
MapOpts map_opts_from(const Opts& a);
// builds, or loads from --map-cache, the index (k = 0: sequences only)
void load_map_index(MapIndex& X, const Opts& a, int k, int threads);
// sa: rewrites a batch of Salmon --writeMappings records (one fragment per group) into verified, paired SAM lines
struct SaStats { std::atomic<long long> frags{0}, recs{0}, no_seq{0}, unknown_ref{0}; };
void sa_batch(Mapper& mp, const std::unordered_map<std::string, uint32_t>& name2t, ScanBatch& b, SaStats& st);

}  // namespace lq
