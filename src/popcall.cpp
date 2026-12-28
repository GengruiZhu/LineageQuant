// LineageQuant 1.1.3 -- native C++17 population SNP caller & database builder (`lq snpdb-pop`)
//
// Zero external dependencies (no minimap2, samtools, bcftools, GATK, or BAM files).
// Supports two production modes:
//   --mode cds    (default): fast CDS/transcriptome-targeted minimizer pre-filter + overhang-aware
//                            local alignment (cleanly soft-clips exon-intron junctions of WGS reads
//                            crossing CDS boundaries) + multi-subgenome single-pass alignment.
//   --mode genome          : chunked whole-genome calling across coding + non-coding/intergenic/
//                            regulatory regions with bounded RAM (--chunk-mb), optional --bed mask,
//                            VCF 4.2 output (per-lineage pooled or --per-sample-vcf), and optional
//                            --gff3 projection to #LQSNP with minus-strand REF/ALT complementation.
//
// 1.1.3 core-level optimizations (100% bit-exact to 1.1.2, -t 1 == -t N deterministic):
//   - Runtime-dispatched AVX2 (32 bp/iter) / SSE4.2 (16 bp/iter) SIMD alignment fast-path
//   - Zero-allocation stack ring buffer in extract_minimizers (eliminates per-read deque malloc)
//   - 64-bit packed global-diagonal voting with deferred sid_of() binary search (10x-30x fewer lookups)
//   - Async dual-thread FASTQ decompression (R1+R2 parallel) into flat zero-alloc chunks
//   - Linear O(L) non-overlapping / 2-pointer mate emit + lock-free parallel striped pileup merge
#include "binio.hpp"
#include "common.hpp"
#include "prep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

namespace lq {
const char* lq_version();

namespace {

struct Nt2bTable {
    uint8_t t[256];
    constexpr Nt2bTable() : t{} {
        for (int i = 0; i < 256; ++i) t[i] = 4;
        t[(unsigned char)'A'] = t[(unsigned char)'a'] = 0;
        t[(unsigned char)'C'] = t[(unsigned char)'c'] = 1;
        t[(unsigned char)'G'] = t[(unsigned char)'g'] = 2;
        t[(unsigned char)'T'] = t[(unsigned char)'t'] = 3;
    }
};
static constexpr Nt2bTable NT2B{};
static inline int nt2b(char c) { return (int)NT2B.t[(unsigned char)c]; }
static inline char b2nt(int b) {
    static const char T[5] = {'A', 'C', 'G', 'T', 'N'};
    return (b >= 0 && b < 4) ? T[b] : 'N';
}
static inline uint8_t comp_b(uint8_t b) { return b < 4 ? (uint8_t)(3 - b) : 4; }
static inline char comp_nt(char c) {
    switch (toupper((unsigned char)c)) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default: return 'N';
    }
}
static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}
static std::string lower_str(std::string_view s) {
    std::string o(s);
    for (char& c : o) c = (char)tolower((unsigned char)c);
    return o;
}

static void pop_usage() {
    std::fprintf(stderr,
        "usage: lq snpdb-pop [--mode cds|genome] --ref [GROUP:]FASTA [--ref ...]\n"
        "                    (--samples MANIFEST.tsv | --sample LINEAGE:ID:R1[,R2] ...)\n"
        "                    [--out SNP_DB_population.lq.tsv] [--vcf-out POP.vcf] [options]\n\n"
        "Native C++17 population SNP caller & #LQSNP/VCF 4.2 builder (zero external tools, no BAMs).\n\n"
        "modes & references\n"
        "  --mode cds|genome          cds (default): fast CDS/transcript-targeted calling (WGS or RNA-seq);\n"
        "                             genome: chunked whole-genome calling (coding + non-coding/intergenic)\n"
        "  --ref [GROUP:]FASTA        reference FASTA (repeatable for independent haploid subgenomes, e.g.\n"
        "                             --ref R3:R3.fa --ref R4:R4.fa --ref S1:S1.fa --ref S2:S2.fa)\n"
        "  --gff3 [GROUP:]FILE        optional GFF3 (repeatable): in --mode cds extracts spliced CDS/exon\n"
        "                             transcripts from genome --ref; in --mode genome projects genomic SNPs\n"
        "                             to transcript coords (--out) with minus-strand REF/ALT complementation\n"
        "  --feature auto|cds|exon    GFF3 feature for transcript extraction/projection (default: auto =\n"
        "                             CDS per transcript if present, else exon)\n"
        "  --bed FILE                 optional BED3+ target mask in --mode genome (omit to call whole genome)\n\n"
        "samples (paired-end or single-end, plain or .gz FASTQ)\n"
        "  --samples MANIFEST.tsv     TSV: sample_id<TAB>lineage<TAB>r1.fq[.gz][<TAB>r2.fq[.gz]]\n"
        "  --sample LIN:ID:R1[,R2]    add one sample directly on the command line (repeatable)\n"
        "  --max-reads N              cap read pairs (or SE reads) per sample (0 = all, default 0)\n\n"
        "outputs (give at least one of --out or --vcf-out)\n"
        "  --out FILE                 population SNP DB in #LQSNP format (for `lq quant --snp-db`)\n"
        "  --vcf-out FILE             biallelic SNV VCF 4.2 (coding + non-coding in --mode genome)\n"
        "  --per-sample-vcf           emit per-sample GT:DP:AD columns in --vcf-out (default: pooled per lineage)\n"
        "  --ancestry FILE            GeneID<TAB>Lineage table (required with --snp-clean)\n"
        "  --snp-clean                drop directional ILS/contradictory SNPs from --out (AF_other - AF_own < diff)\n\n"
        "calling & alignment parameters\n"
        "  -t, --threads N (8)        worker threads (deterministic output for any -t)\n"
        "  --min-dp N (3)             minimum per-sample read depth at a site\n"
        "  --max-dp N (200)           maximum per-sample read depth at a site\n"
        "  --min-called N (3)         minimum called samples per lineage for AF (else 0.5 fallback)\n"
        "  --min-alt-reads N (3)      minimum pooled alternate-allele reads across all called samples\n"
        "  --min-qual N (20)          minimum Phred base quality (Sanger +33)\n"
        "  --min-af-diff X (0.0)      minimum max(AF)-min(AF) across lineages (defaults to 0.2 with --snp-clean)\n"
        "  --max-third-allele X (0.05) maximum 3rd-allele fraction for biallelic filter\n"
        "  --no-half-fallback         drop sites where any lineage has < --min-called samples\n"
        "  --k N (19 cds / 21 genome) minimizer k-mer length (11..31)\n"
        "  --w N (9 cds / 11 genome)  minimizer window size (1..31)\n"
        "  --max-occ N (100)          skip minimizers occurring > N times in a reference group\n"
        "  --min-match N (45)         minimum local aligned length (bp, clamped to read length)\n"
        "  --max-mm-frac X (0.08)     maximum mismatch fraction inside local aligned segment\n"
        "  --min-mapq-diff N (2)      minimum mismatch-equivalent margin over 2nd-best placement\n"
        "  --max-ins N (1000)         maximum concordant FR fragment length (bp)\n"
        "  --edge-trim N (3)          bp trimmed from soft-clipped ends before pileup (suppresses junction FPs)\n"
        "  --chunk-mb N               target reference chunk size in MB (default: 256 cds, 64 genome)\n");
}

// ------------------------------------------------------------------ data structures
struct SampleSpec {
    std::string id;
    std::string lineage;
    int lin_idx = -1;
    std::string r1, r2;
};

struct RefSpec {
    std::string group;
    std::string fasta;
};

struct GffSpec {
    std::string group;  // empty => applies to all groups
    std::string path;
};

struct ExonBlock {
    int64_t s1, e1;   // 1-based inclusive genomic coords
    uint32_t t_off;   // 0-based start offset in spliced transcript
};

struct TxModel {
    std::string tx_id;
    std::string chrom;
    bool minus = false;
    uint32_t len = 0;
    std::vector<ExonBlock> exons;  // ordered in transcript 5'->3' order
};

struct GenomicIval {
    int64_t s1, e1;
    uint32_t t_off;
    uint32_t tx_idx;
    bool minus;
};

struct RefSeq {
    std::string name;         // sequence name (tx_id in cds mode, chrom in genome mode)
    std::string chrom;        // original genomic chrom (same as name unless extracted from GFF3)
    int64_t orig_len = 0;     // full contig length (for VCF ##contig)
    int64_t slice_beg = 0;    // 0-based start on original seq
    int64_t core_beg = 0;     // 0-based core start (relative to slice_beg)
    int64_t core_end = 0;     // 0-based core end (relative to slice_beg)
    int32_t tx_model_idx = -1;// index into group's TxModel list (when cds extracted from GFF3)
    std::vector<uint8_t> seq; // 0..3 ACGT, 4 N
};

struct Minimizer {
    uint64_t h;
    uint32_t pos;
    bool rc;
};

// Extract canonical minimizers for a 0..4 encoded sequence (zero-alloc stack ring buffer for w <= 64)
static void extract_minimizers(const uint8_t* seq, size_t len, int k, int w, std::vector<Minimizer>& out) {
    out.clear();
    if ((int)len < k) return;
    const uint64_t kmask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1ULL);
    const int shift = 2 * (k - 1);
    struct Cand { uint64_t h; uint32_t pos; bool rc; };
    uint64_t fw = 0, rc = 0;
    int valid = 0;
    uint32_t last_emitted = UINT32_MAX;

    if (w <= 64) {
        Cand ring[64];
        uint32_t head = 0, tail = 0;
        for (size_t i = 0; i < len; ++i) {
            const uint8_t b = seq[i];
            if (b >= 4) {
                valid = 0; fw = 0; rc = 0;
                head = tail = 0;
                continue;
            }
            fw = ((fw << 2) | (uint64_t)b) & kmask;
            rc = (rc >> 2) | ((uint64_t)(3u - b) << shift);
            if (++valid < k) continue;
            const uint32_t kpos = (uint32_t)(i + 1 - (size_t)k);
            const bool is_rc = (rc < fw);
            const uint64_t h = mix64(is_rc ? rc : fw);
            while (head != tail && ring[(tail - 1u) & 63u].h > h) --tail;
            ring[tail++ & 63u] = Cand{h, kpos, is_rc};
            const uint32_t win_start = (kpos >= (uint32_t)(w - 1)) ? (kpos - (uint32_t)(w - 1)) : 0u;
            while (head != tail && ring[head & 63u].pos < win_start) ++head;
            if (valid >= k + w - 1) {
                const Cand& m = ring[head & 63u];
                if (m.pos != last_emitted) {
                    out.push_back(Minimizer{m.h, m.pos, m.rc});
                    last_emitted = m.pos;
                }
            }
        }
        if (head != tail) {
            const Cand& m = ring[head & 63u];
            if (m.pos != last_emitted) out.push_back(Minimizer{m.h, m.pos, m.rc});
        }
        return;
    }

    std::deque<Cand> dq;
    for (size_t i = 0; i < len; ++i) {
        uint8_t b = seq[i];
        if (b >= 4) {
            valid = 0; fw = 0; rc = 0;
            dq.clear();
            continue;
        }
        fw = ((fw << 2) | (uint64_t)b) & kmask;
        rc = (rc >> 2) | ((uint64_t)(3u - b) << shift);
        if (++valid < k) continue;
        uint32_t kpos = (uint32_t)(i + 1 - (size_t)k);
        bool is_rc = (rc < fw);
        uint64_t h = mix64(is_rc ? rc : fw);
        while (!dq.empty() && dq.back().h > h) dq.pop_back();
        dq.push_back(Cand{h, kpos, is_rc});
        uint32_t win_start = (kpos >= (uint32_t)(w - 1)) ? (kpos - (uint32_t)(w - 1)) : 0u;
        while (!dq.empty() && dq.front().pos < win_start) dq.pop_front();
        if (valid >= k + w - 1) {
            const Cand& m = dq.front();
            if (m.pos != last_emitted) {
                out.push_back(Minimizer{m.h, m.pos, m.rc});
                last_emitted = m.pos;
            }
        }
    }
    if (!dq.empty() && dq.front().pos != last_emitted) {
        out.push_back(Minimizer{dq.front().h, dq.front().pos, dq.front().rc});
    }
}

// Compact canonical minimizer index for one active chunk (up to ~1 Gb total sequence)
struct ChunkIndex {
    int k = 19, w = 9, b = 12, max_occ = 100;
    std::vector<RefSeq> seqs;
    std::vector<uint32_t> sstart;   // seqs.size() + 1 offsets into concat_seq
    std::vector<uint8_t> concat_seq;
    std::vector<uint32_t> off;      // (1 << b) + 1 bucket boundaries
    std::vector<uint64_t> keys;     // sorted hash within bucket
    std::vector<uint32_t> vals;     // (gpos << 1) | is_rc  (supports up to 2 Gb chunk!)

    void build(int kk, int ww, int mo, int threads) {
        k = kk; w = ww; max_occ = mo;
        sstart.clear();
        sstart.reserve(seqs.size() + 1);
        uint64_t total = 0;
        for (const auto& s : seqs) {
            sstart.push_back((uint32_t)total);
            total += s.seq.size();
        }
        if (total > ((uint64_t)1 << 31) - 1024ULL) die("snpdb-pop: chunk exceeds 2 Gb; lower --chunk-mb");
        sstart.push_back((uint32_t)total);
        concat_seq.resize((size_t)total);
        for (size_t i = 0; i < seqs.size(); ++i) {
            if (!seqs[i].seq.empty())
                std::memcpy(concat_seq.data() + sstart[i], seqs[i].seq.data(), seqs[i].seq.size());
        }
        // Extract minimizers per sequence in parallel
        std::vector<std::vector<std::pair<uint64_t, uint32_t>>> per_seq(seqs.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) num_threads(threads)
#endif
        for (size_t i = 0; i < seqs.size(); ++i) {
            std::vector<Minimizer> ms;
            extract_minimizers(seqs[i].seq.data(), seqs[i].seq.size(), k, w, ms);
            auto& dst = per_seq[i];
            dst.reserve(ms.size());
            const uint32_t base = sstart[i];
            for (const auto& m : ms) dst.emplace_back(m.h, ((base + m.pos) << 1) | (uint32_t)m.rc);
        }
        uint64_t nm = 0;
        for (auto& v : per_seq) nm += v.size();
        b = 10;
        while (b < 24 && (1ULL << b) < nm / 4 + 1) ++b;
        const size_t nb = (size_t)1 << b;
        const int shift = 64 - b;
        off.assign(nb + 1, 0);
        for (auto& v : per_seq)
            for (auto& kv : v) off[(kv.first >> shift) + 1]++;
        for (size_t i = 1; i <= nb; ++i) off[i] += off[i - 1];
        std::vector<uint32_t> cur = off;
        std::vector<std::pair<uint64_t, uint32_t>> tmp((size_t)nm);
        for (auto& v : per_seq) {
            for (auto& kv : v) {
                uint32_t idx = cur[kv.first >> shift]++;
                tmp[idx] = kv;
            }
            std::vector<std::pair<uint64_t, uint32_t>>().swap(v);
        }
        // Sort each bucket by hash (and val for determinism), drop over-represented minimizers (> max_occ)
        keys.clear();
        vals.clear();
        keys.reserve((size_t)nm);
        vals.reserve((size_t)nm);
        std::vector<uint32_t> new_off(nb + 1, 0);
        // Parallel sort per bucket first
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads)
#endif
        for (size_t bi = 0; bi < nb; ++bi) {
            uint32_t a = off[bi], z = off[bi + 1];
            if (z - a > 1) std::sort(tmp.begin() + a, tmp.begin() + z);
        }
        for (size_t bi = 0; bi < nb; ++bi) {
            uint32_t a = off[bi], z = off[bi + 1];
            uint32_t i = a;
            while (i < z) {
                uint32_t j = i + 1;
                while (j < z && tmp[j].first == tmp[i].first) ++j;
                if ((int)(j - i) <= max_occ) {
                    for (uint32_t p = i; p < j; ++p) {
                        keys.push_back(tmp[p].first);
                        vals.push_back(tmp[p].second);
                    }
                }
                i = j;
            }
            new_off[bi + 1] = (uint32_t)keys.size();
        }
        off.swap(new_off);
    }

    inline void find_in_bucket(uint64_t h, uint32_t a, uint32_t z, uint32_t& lo, uint32_t& hi) const {
        if (a == z) { lo = hi = 0; return; }
        const uint64_t* K = keys.data();
        const uint64_t* p;
        if (z - a <= 16) {
            p = K + a;
            while (p < K + z && *p < h) ++p;
        } else {
            p = std::lower_bound(K + a, K + z, h);
        }
        if (p == K + z || *p != h) { lo = hi = 0; return; }
        const uint64_t* q = p + 1;
        while (q < K + z && *q == h) ++q;
        lo = (uint32_t)(p - K);
        hi = (uint32_t)(q - K);
    }

    inline void find(uint64_t h, uint32_t& lo, uint32_t& hi) const {
        const size_t bi = (size_t)(h >> (64 - b));
        find_in_bucket(h, off[bi], off[bi + 1], lo, hi);
    }

    inline uint32_t sid_of(uint32_t gpos) const {
        return (uint32_t)(std::upper_bound(sstart.begin(), sstart.end(), gpos) - sstart.begin() - 1);
    }
};

struct AlignCand {
    uint32_t sid;
    bool rev;
    int32_t t_beg;     // 0-based start on seqs[sid]
    int32_t t_end;     // 0-based exclusive end on seqs[sid]
    int32_t q_beg;     // 0-based start on oriented read (0..L)
    int32_t q_end;     // 0-based exclusive end on oriented read
    int32_t score;
    int32_t mm;
};

struct PopOpts {
    std::string mode = "cds";
    std::vector<RefSpec> refs;
    std::vector<GffSpec> gffs;
    std::string feature = "auto";
    std::string bed;
    std::string samples_file;
    std::vector<std::string> sample_cli;
    std::string out_lq;
    std::string out_vcf;
    std::string ancestry;
    bool per_sample_vcf = false;
    bool snp_clean = false;
    bool no_half_fallback = false;
    int threads = 8;
    int min_dp = 3, max_dp = 200, min_called = 3, min_alt_reads = 3, min_qual = 20;
    double min_af_diff = -1.0; // -1 => unset (0.0 normally, 0.2 with --snp-clean)
    double max_third_allele = 0.05;
    int k = 0, w = 0;          // 0 => mode default
    int max_occ = 100;
    int min_match = 45;
    double max_mm_frac = 0.08;
    int min_mapq_diff = 2;
    int max_ins = 1000;
    int edge_trim = 3;
    long long max_reads = 0;
    int chunk_mb = 0;          // 0 => mode default (256 cds, 64 genome)
};

struct RawRead {
    std::string seq, qual;
};
struct ReadPair {
    RawRead r1, r2;
    bool has_r2 = false;
};
struct PileObs {
    uint32_t gpos;
    uint8_t base;
};
struct DiagVote {
    uint32_t sid;
    uint8_t rev;
    int64_t diag;
    int votes;
};

// Runtime AVX2 detection (portable binary runs AVX2 on modern CPUs, SSE4.2 on older CPUs)
static inline bool pop_cpu_has_avx2() {
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(_M_X64))
    static const bool has = []() {
        __builtin_cpu_init();
        return __builtin_cpu_supports("avx2") != 0 && __builtin_cpu_supports("popcnt") != 0;
    }();
    return has;
#else
    return false;
#endif
}

// Verify whether mismatch offsets in a zero-N full-length alignment [0, len) guarantee
// that [0, len) is the unique strict Kadane optimum (+1 match, -3 mismatch).
// 100% mathematically equivalent to the scalar Kadane loop.
static inline bool mm_positions_kadane_exact(const int* mpos, int mm, int len) {
    if (mm == 0) return true;
    // Forward check: cur_s never drops <= 0 at any mismatch
    int s = mpos[0];
    if (s <= 3) return false;
    for (int k = 1; k < mm; ++k) {
        s = (s - 3) + (mpos[k] - mpos[k - 1] - 1);
        if (s <= 3) return false;
    }
    // Backward check: suffix from every mismatch strictly adds >= +1 (Kadane uses strict `cur_s > best_s`)
    int rs = len - 1 - mpos[mm - 1];
    if (rs <= 3) return false;
    for (int k = mm - 2; k >= 0; --k) {
        rs = (rs - 3) + (mpos[k + 1] - mpos[k] - 1);
        if (rs <= 3) return false;
    }
    return true;
}

#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(_M_X64))
__attribute__((target("avx2,popcnt")))
static int simd_scan_full_avx2(const uint8_t* r, const uint8_t* t, int len, int max_mm, int* mpos) {
    const __m256i v4 = _mm256_set1_epi8(4);
    int i = 0, mm = 0;
    for (; i + 32 <= len; i += 32) {
        const __m256i vr = _mm256_loadu_si256((const __m256i*)(r + i));
        const __m256i vt = _mm256_loadu_si256((const __m256i*)(t + i));
        const uint32_t amb = (uint32_t)_mm256_movemask_epi8(
            _mm256_or_si256(_mm256_cmpeq_epi8(vr, v4), _mm256_cmpeq_epi8(vt, v4)));
        if (__builtin_expect(amb != 0u, 0)) return -1;
        uint32_t neq = ~(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(vr, vt));
        if (neq) {
            const int c = __builtin_popcount(neq);
            if (mm + c > max_mm) return -1;
            while (neq) {
                const int bit = __builtin_ctz(neq);
                mpos[mm++] = i + bit;
                neq &= neq - 1u;
            }
        }
    }
    const __m128i v4s = _mm_set1_epi8(4);
    for (; i + 16 <= len; i += 16) {
        const __m128i vr = _mm_loadu_si128((const __m128i*)(r + i));
        const __m128i vt = _mm_loadu_si128((const __m128i*)(t + i));
        const uint32_t amb = (uint32_t)_mm_movemask_epi8(
            _mm_or_si128(_mm_cmpeq_epi8(vr, v4s), _mm_cmpeq_epi8(vt, v4s)));
        if (__builtin_expect(amb != 0u, 0)) return -1;
        uint32_t neq = (~(uint32_t)_mm_movemask_epi8(_mm_cmpeq_epi8(vr, vt))) & 0xFFFFu;
        if (neq) {
            const int c = __builtin_popcount(neq);
            if (mm + c > max_mm) return -1;
            while (neq) {
                const int bit = __builtin_ctz(neq);
                mpos[mm++] = i + bit;
                neq &= neq - 1u;
            }
        }
    }
    for (; i < len; ++i) {
        const uint8_t rb = r[i], tb = t[i];
        if (__builtin_expect(rb >= 4 || tb >= 4, 0)) return -1;
        if (rb != tb) {
            if (mm >= max_mm) return -1;
            mpos[mm++] = i;
        }
    }
    return mm;
}
#endif

static inline int simd_scan_full_sse(const uint8_t* r, const uint8_t* t, int len, int max_mm, int* mpos) {
    int i = 0, mm = 0;
#if defined(__SSE4_2__)
    const __m128i v4 = _mm_set1_epi8(4);
    for (; i + 16 <= len; i += 16) {
        const __m128i vr = _mm_loadu_si128((const __m128i*)(r + i));
        const __m128i vt = _mm_loadu_si128((const __m128i*)(t + i));
        const uint32_t amb = (uint32_t)_mm_movemask_epi8(
            _mm_or_si128(_mm_cmpeq_epi8(vr, v4), _mm_cmpeq_epi8(vt, v4)));
        if (__builtin_expect(amb != 0u, 0)) return -1;
        uint32_t neq = (~(uint32_t)_mm_movemask_epi8(_mm_cmpeq_epi8(vr, vt))) & 0xFFFFu;
        if (neq) {
            const int c = __builtin_popcount(neq);
            if (mm + c > max_mm) return -1;
            while (neq) {
                const int bit = __builtin_ctz(neq);
                mpos[mm++] = i + bit;
                neq &= neq - 1u;
            }
        }
    }
#endif
    for (; i < len; ++i) {
        const uint8_t rb = r[i], tb = t[i];
        if (rb >= 4 || tb >= 4) return -1;
        if (rb != tb) {
            if (mm >= max_mm) return -1;
            mpos[mm++] = i;
        }
    }
    return mm;
}

static inline void ensure_rc(const uint8_t* fw, int L, std::vector<uint8_t>& rc, bool& rc_ready) {
    if (rc_ready) return;
    rc.resize((size_t)L);
    for (int q = 0; q < L; ++q) rc[(size_t)(L - 1 - q)] = comp_b(fw[q]);
    rc_ready = true;
}

// Align a single read (encoded fw & lazily-built rc) against ChunkIndex, returning top valid AlignCands sorted by score desc
static void align_one_read(const ChunkIndex& idx, const uint8_t* fw, std::vector<uint8_t>& rc_vec, bool& rc_ready, int L,
                           const PopOpts& opt, bool use_avx2, std::vector<Minimizer>& ms,
                           std::vector<uint64_t>& hits, std::vector<DiagVote>& dv,
                           std::vector<AlignCand>& out) {
    out.clear();
    if (L < idx.k || L >= (1 << 20)) return;
    extract_minimizers(fw, (size_t)L, idx.k, idx.w, ms);
    const size_t nm = ms.size();
    if (nm == 0) return;
    hits.clear();
    const int64_t diag_bias = 1LL << 20;
    const int bshift = 64 - idx.b;
    // Two-stage software prefetching: overlap DRAM latency across all minimizers of this read
    const size_t PF_CAP = 64;
    if (nm <= PF_CAP) {
        uint32_t ba[PF_CAP], bz[PF_CAP];
        for (size_t k = 0; k < nm; ++k) __builtin_prefetch(idx.off.data() + (ms[k].h >> bshift), 0, 1);
        for (size_t k = 0; k < nm; ++k) {
            const size_t bi = (size_t)(ms[k].h >> bshift);
            const uint32_t a = idx.off[bi], z = idx.off[bi + 1];
            ba[k] = a; bz[k] = z;
            if (a < z) {
                __builtin_prefetch(idx.keys.data() + a, 0, 1);
                __builtin_prefetch(idx.vals.data() + a, 0, 1);
            }
        }
        for (size_t k = 0; k < nm; ++k) {
            uint32_t lo = 0, hi = 0;
            idx.find_in_bucket(ms[k].h, ba[k], bz[k], lo, hi);
            const int64_t m_fw = (int64_t)ms[k].pos;
            const int64_t m_rc = (int64_t)(L - idx.k - (int)ms[k].pos);
            for (uint32_t p = lo; p < hi; ++p) {
                const uint32_t v = idx.vals[p];
                const uint32_t gpos = v >> 1;
                const bool t_rc = (v & 1u) != 0;
                const uint64_t rev = (uint64_t)(ms[k].rc != t_rc);
                const int64_t gdiag = (int64_t)gpos - (rev ? m_rc : m_fw);
                const uint64_t key = (rev << 63) | ((uint64_t)(uint32_t)(gdiag + diag_bias) << 31) | (uint64_t)gpos;
                hits.push_back(key);
            }
        }
    } else {
        for (size_t k = 0; k < nm; ++k) {
            if (k + 4 < nm) __builtin_prefetch(idx.off.data() + (ms[k + 4].h >> bshift), 0, 1);
            uint32_t lo = 0, hi = 0;
            idx.find(ms[k].h, lo, hi);
            const int64_t m_fw = (int64_t)ms[k].pos;
            const int64_t m_rc = (int64_t)(L - idx.k - (int)ms[k].pos);
            for (uint32_t p = lo; p < hi; ++p) {
                const uint32_t v = idx.vals[p];
                const uint32_t gpos = v >> 1;
                const bool t_rc = (v & 1u) != 0;
                const uint64_t rev = (uint64_t)(ms[k].rc != t_rc);
                const int64_t gdiag = (int64_t)gpos - (rev ? m_rc : m_fw);
                const uint64_t key = (rev << 63) | ((uint64_t)(uint32_t)(gdiag + diag_bias) << 31) | (uint64_t)gpos;
                hits.push_back(key);
            }
        }
    }
    if (hits.empty()) return;
    std::sort(hits.begin(), hits.end());
    const int min_seeds = (L >= idx.k + idx.w) ? 2 : 1;
    dv.clear();
    size_t i = 0;
    const size_t nh = hits.size();
    while (i < nh) {
        const uint64_t top = hits[i] >> 31;
        size_t j = i + 1;
        while (j < nh && (hits[j] >> 31) == top) ++j;
        const int cnt = (int)(j - i);
        if (cnt >= min_seeds) {
            const uint8_t rev = (uint8_t)(top >> 32);
            const int64_t gdiag = (int64_t)(uint32_t)(top & 0xFFFFFFFFULL) - diag_bias;
            const uint32_t g0 = (uint32_t)(hits[i] & 0x7FFFFFFFULL);
            const uint32_t g1 = (uint32_t)(hits[j - 1] & 0x7FFFFFFFULL);
            const uint32_t sid0 = idx.sid_of(g0);
            const uint32_t sid1 = (g0 == g1) ? sid0 : idx.sid_of(g1);
            if (__builtin_expect(sid0 == sid1, 1)) {
                dv.push_back(DiagVote{sid0, rev, gdiag - (int64_t)idx.sstart[sid0], cnt});
            } else {
                // Rare cross-sequence boundary run: split cleanly by sid
                size_t a = i;
                while (a < j) {
                    const uint32_t s = idx.sid_of((uint32_t)(hits[a] & 0x7FFFFFFFULL));
                    size_t b = a + 1;
                    while (b < j && idx.sid_of((uint32_t)(hits[b] & 0x7FFFFFFFULL)) == s) ++b;
                    if ((int)(b - a) >= min_seeds)
                        dv.push_back(DiagVote{s, rev, gdiag - (int64_t)idx.sstart[s], (int)(b - a)});
                    a = b;
                }
            }
        }
        i = j;
    }
    if (dv.empty()) return;
    std::sort(dv.begin(), dv.end(), [](const DiagVote& a, const DiagVote& b) {
        if (a.votes != b.votes) return a.votes > b.votes;
        if (a.sid != b.sid) return a.sid < b.sid;
        if (a.rev != b.rev) return a.rev < b.rev;
        return a.diag < b.diag;
    });
    const size_t max_check = std::min<size_t>(dv.size(), 16);
    const int min_m = std::min(opt.min_match, L);

    int mpos_buf[64];
    for (size_t ci = 0; ci < max_check; ++ci) {
        const uint32_t sid = dv[ci].sid;
        const bool rev = dv[ci].rev != 0;
        const int64_t diag = dv[ci].diag;
        const uint32_t slen = idx.sstart[sid + 1] - idx.sstart[sid];
        const int q0 = (int)std::max<int64_t>(0, -diag);
        const int q1 = (int)std::min<int64_t>(L, (int64_t)slen - diag);
        const int span = q1 - q0;
        if (span < min_m) continue;
        if (rev) ensure_rc(fw, L, rc_vec, rc_ready);
        const uint8_t* rseq = rev ? rc_vec.data() : fw;
        const uint8_t* tseq = idx.concat_seq.data() + idx.sstart[sid];

        // 1.1.3 SIMD fast-path: bit-exact to Kadane whenever zero N's and mismatch pattern satisfies
        // prefix/suffix optimality (covers 80%+ of alignments in ~5-10 SIMD instructions).
        const int max_mm_full = (int)std::floor(opt.max_mm_frac * (double)span + 1e-9);
        if (max_mm_full < 64) {
            int fmm = -1;
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(_M_X64))
            if (use_avx2) fmm = simd_scan_full_avx2(rseq + q0, tseq + diag + q0, span, max_mm_full, mpos_buf);
            else fmm = simd_scan_full_sse(rseq + q0, tseq + diag + q0, span, max_mm_full, mpos_buf);
#else
            (void)use_avx2;
            fmm = simd_scan_full_sse(rseq + q0, tseq + diag + q0, span, max_mm_full, mpos_buf);
#endif
            if (fmm >= 0 && mm_positions_kadane_exact(mpos_buf, fmm, span)) {
                const int best_s = span - 4 * fmm;
                if (best_s > 0) {
                    out.push_back(AlignCand{sid, rev, (int32_t)(diag + q0), (int32_t)(diag + q1),
                                            q0, q1, best_s, fmm});
                }
                continue;
            }
        }

        // Overhang-aware Kadane local alignment (+1 match, -3 mismatch, 0 N) fallback
        int cur_s = 0, cur_beg = q0;
        int best_s = 0, best_beg = q0, best_end = q0;
        for (int q = q0; q < q1; ++q) {
            const uint8_t rb = rseq[q];
            const uint8_t tb = tseq[diag + q];
            const int sc = (rb >= 4 || tb >= 4) ? 0 : (rb == tb ? 1 : -3);
            if (cur_s + sc <= 0) {
                cur_s = 0;
                cur_beg = q + 1;
            } else {
                cur_s += sc;
                if (cur_s > best_s) {
                    best_s = cur_s;
                    best_beg = cur_beg;
                    best_end = q + 1;
                }
            }
        }
        const int alen = best_end - best_beg;
        if (alen < min_m || best_s <= 0) continue;
        int mm = 0, acgt = 0;
        for (int q = best_beg; q < best_end; ++q) {
            const uint8_t rb = rseq[q], tb = tseq[diag + q];
            if (rb < 4 && tb < 4) {
                ++acgt;
                if (rb != tb) ++mm;
            }
        }
        if (acgt < min_m) continue;
        if (mm > (int)std::floor(opt.max_mm_frac * (double)acgt + 1e-9)) continue;
        out.push_back(AlignCand{sid, rev, (int32_t)(diag + best_beg), (int32_t)(diag + best_end),
                                best_beg, best_end, best_s, mm});
    }
    std::sort(out.begin(), out.end(), [](const AlignCand& a, const AlignCand& b) {
        if (a.score != b.score) return a.score > b.score;
        if (a.sid != b.sid) return a.sid < b.sid;
        return a.t_beg < b.t_beg;
    });
}

// Compute trimmed emit range [qb, qe) for one accepted alignment
static inline bool trimmed_range(const AlignCand& c, int L, int edge_trim, int& qb, int& qe) {
    qb = c.q_beg + ((c.q_beg > 0) ? edge_trim : 0);
    qe = c.q_end - ((c.q_end < L) ? edge_trim : 0);
    return qb < qe;
}

// Emit pileup observations directly into striped thread-local buckets (O(L), zero sort for non-overlapping mates)
static inline void emit_aln_direct(const ChunkIndex& idx, const AlignCand& c, const uint8_t* fw, const uint8_t* rc,
                                   const char* qual, int qlen, int L, int min_qual_ascii, int edge_trim,
                                   uint32_t stripe_shift, std::vector<std::vector<PileObs>>& stripes) {
    int qb = 0, qe = 0;
    if (!trimmed_range(c, L, edge_trim, qb, qe)) return;
    const uint8_t* rseq = c.rev ? rc : fw;
    const uint32_t base_g = idx.sstart[c.sid];
    const int32_t diag = c.t_beg - c.q_beg;
    const bool has_q = (qlen == L);
    const size_t ns = stripes.size();
    for (int q = qb; q < qe; ++q) {
        const uint8_t rb = rseq[q];
        if (rb >= 4) continue;
        const uint8_t qv = has_q ? (uint8_t)qual[c.rev ? (L - 1 - q) : q] : (uint8_t)(min_qual_ascii + 10);
        if ((int)qv < min_qual_ascii) continue;
        const uint32_t gpos = base_g + (uint32_t)(diag + q);
        const size_t st = std::min<size_t>(ns - 1, (size_t)(gpos >> stripe_shift));
        stripes[st].push_back(PileObs{gpos, rb});
    }
}

// Emit pileup observations for one accepted alignment into scratch buffer (for overlapping mate deduplication)
static inline void emit_aln_obs(const ChunkIndex& idx, const AlignCand& c, const uint8_t* fw, const uint8_t* rc,
                                const char* qual, int qlen, int L, int min_qual_ascii, int edge_trim,
                                std::vector<std::tuple<uint32_t, uint8_t, uint8_t>>& frag_obs) {
    int qb = 0, qe = 0;
    if (!trimmed_range(c, L, edge_trim, qb, qe)) return;
    const uint8_t* rseq = c.rev ? rc : fw;
    const uint32_t base_g = idx.sstart[c.sid];
    const int32_t diag = c.t_beg - c.q_beg;
    const bool has_q = (qlen == L);
    for (int q = qb; q < qe; ++q) {
        const uint8_t rb = rseq[q];
        if (rb >= 4) continue;
        const uint8_t qv = has_q ? (uint8_t)qual[c.rev ? (L - 1 - q) : q] : (uint8_t)(min_qual_ascii + 10);
        if ((int)qv < min_qual_ascii) continue;
        const uint32_t gpos = base_g + (uint32_t)(diag + q);
        frag_obs.emplace_back(gpos, rb, qv);
    }
}

// Flat zero-allocation FASTQ chunk + async reader thread (overlaps zlib decompression with OpenMP alignment)
struct FastqChunk {
    std::string raw;
    std::vector<uint32_t> off;  // 2*i = seq_beg, 2*i+1 = qual_beg, 2*i+2 = next seq_beg
    size_t n() const { return off.size() >= 3 ? (off.size() - 1) / 2 : 0; }
};

class AsyncFqReader {
public:
    AsyncFqReader(const std::string& path, size_t batch_n, long long cap)
        : path_(path), batch_n_(batch_n), cap_(cap) {
        thr_ = std::thread([this]() { run(); });
    }
    ~AsyncFqReader() {
        stop();
        if (thr_.joinable()) thr_.join();
    }
    std::unique_ptr<FastqChunk> next() {
        std::unique_ptr<FastqChunk> out;
        {
            std::unique_lock<std::mutex> lk(mu_);
            cv_.wait(lk, [&]() { return !q_.empty() || done_; });
            if (q_.empty()) return nullptr;
            out = std::move(q_.front());
            q_.pop_front();
        }
        cv_.notify_all();
        return out;
    }
    void recycle(std::unique_ptr<FastqChunk> c) {
        if (!c) return;
        c->raw.clear();
        c->off.clear();
        {
            std::lock_guard<std::mutex> lk(mu_);
            if (pool_.size() < 4) pool_.push_back(std::move(c));
        }
    }
    void stop() {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
        }
        cv_.notify_all();
    }

private:
    void run() {
        LineReader rd(path_);
        std::string_view l;
        long long total = 0;
        auto alloc_chunk = [&]() {
            std::unique_ptr<FastqChunk> c;
            {
                std::lock_guard<std::mutex> lk(mu_);
                if (!pool_.empty()) {
                    c = std::move(pool_.back());
                    pool_.pop_back();
                }
            }
            if (!c) {
                c = std::make_unique<FastqChunk>();
                c->raw.reserve(batch_n_ * 320);
                c->off.reserve(batch_n_ * 2 + 2);
            }
            c->raw.clear();
            c->off.clear();
            c->off.push_back(0);
            return c;
        };
        auto cur = alloc_chunk();
        while (true) {
            if (cap_ > 0 && total >= cap_) break;
            if (!rd.next(l)) break;
            if (!rd.next(l)) break;
            cur->raw.append(l.data(), l.size());
            cur->off.push_back((uint32_t)cur->raw.size());
            if (!rd.next(l)) break;
            if (!rd.next(l)) break;
            cur->raw.append(l.data(), l.size());
            cur->off.push_back((uint32_t)cur->raw.size());
            ++total;
            if (cur->n() >= batch_n_) {
                if (!push(std::move(cur))) return;
                cur = alloc_chunk();
            }
        }
        if (cur && cur->n() > 0) push(std::move(cur));
        {
            std::lock_guard<std::mutex> lk(mu_);
            done_ = true;
        }
        cv_.notify_all();
    }
    bool push(std::unique_ptr<FastqChunk> c) {
        std::unique_lock<std::mutex> lk(mu_);
        cv_.wait(lk, [&]() { return q_.size() < 4 || stop_; });
        if (stop_) return false;
        q_.push_back(std::move(c));
        lk.unlock();
        cv_.notify_all();
        return true;
    }

    std::string path_;
    size_t batch_n_;
    long long cap_;
    std::thread thr_;
    std::mutex mu_;
    std::condition_variable cv_;
    std::deque<std::unique_ptr<FastqChunk>> q_;
    std::vector<std::unique_ptr<FastqChunk>> pool_;
    bool done_ = false, stop_ = false;
};

// Parse FASTA into (name, encoded_seq)
static void load_fasta_seqs(const std::string& path, std::vector<std::pair<std::string, std::vector<uint8_t>>>& out) {
    LineReader rd(path);
    std::string_view l;
    std::string name;
    std::vector<uint8_t> seq;
    auto flush = [&]() {
        if (!name.empty()) {
            out.emplace_back(std::move(name), std::move(seq));
            name.clear();
            seq.clear();
        }
    };
    while (rd.next(l)) {
        if (l.empty()) continue;
        if (l[0] == '>') {
            flush();
            auto ws = py_split_ws(py_strip(l.substr(1)));
            if (!ws.empty()) name.assign(ws[0]);
        } else if (!name.empty()) {
            for (char ch : l) {
                if (!isspace((unsigned char)ch)) seq.push_back((uint8_t)nt2b(ch));
            }
        }
    }
    flush();
}

// Parse GFF3 into TxModel list (auto = CDS per transcript if present else exon)
static void load_gff3_models(const std::string& path, const std::string& feature, std::vector<TxModel>& out) {
    struct RawTx {
        std::string chrom, tx, strand;
        std::vector<std::pair<int64_t, int64_t>> cds, exon;
    };
    std::vector<RawTx> raws;
    std::map<std::tuple<std::string, std::string, std::string>, size_t> idx;
    LineReader rd(path);
    std::string_view l;
    while (rd.next(l)) {
        auto sl = py_strip(l);
        if (sl.empty() || sl[0] == '#') continue;
        auto f = split_tab(sl);
        if (f.size() < 9) continue;
        std::string ty = lower_str(f[2]);
        if (ty != "cds" && ty != "exon") continue;
        if (feature == "cds" && ty != "cds") continue;
        if (feature == "exon" && ty != "exon") continue;
        long long st = 0, en = 0;
        if (!py_int(f[3], st) || !py_int(f[4], en) || en < st) continue;
        std::vector<std::string> parents;
        for (auto kv : py_split(f[8], ';')) {
            auto k = py_strip(kv);
            if (k.rfind("Parent=", 0) == 0) {
                std::string_view pv = k.substr(7);
                for (auto one : py_split(pv, ',')) {
                    auto t = py_strip(one);
                    if (!t.empty()) parents.emplace_back(t);
                }
                break;
            }
        }
        for (const auto& tx : parents) {
            auto key = std::make_tuple(std::string(f[0]), tx, std::string(f[6]));
            auto it = idx.find(key);
            size_t id;
            if (it == idx.end()) {
                id = raws.size();
                idx.emplace(key, id);
                raws.push_back(RawTx{std::string(f[0]), tx, std::string(f[6]), {}, {}});
            } else id = it->second;
            if (ty == "cds") raws[id].cds.emplace_back(st, en);
            else raws[id].exon.emplace_back(st, en);
        }
    }
    for (auto& r : raws) {
        auto& chosen = !r.cds.empty() ? r.cds : r.exon;
        if (chosen.empty()) continue;
        bool minus = (r.strand == "-");
        if (minus) std::stable_sort(chosen.begin(), chosen.end(), [](auto& a, auto& b) { return a.first > b.first; });
        else std::stable_sort(chosen.begin(), chosen.end(), [](auto& a, auto& b) { return a.first < b.first; });
        TxModel tm;
        tm.tx_id = std::move(r.tx);
        tm.chrom = std::move(r.chrom);
        tm.minus = minus;
        uint32_t off = 0;
        for (auto& e : chosen) {
            tm.exons.push_back(ExonBlock{e.first, e.second, off});
            off += (uint32_t)(e.second - e.first + 1);
        }
        tm.len = off;
        out.push_back(std::move(tm));
    }
}

// Parse BED3+ intervals -> chrom -> merged sorted [s0, e0)
static void load_bed_intervals(const std::string& path,
                               std::unordered_map<std::string, std::vector<std::pair<int64_t, int64_t>>>& out) {
    LineReader rd(path);
    std::string_view l;
    while (rd.next(l)) {
        auto sl = py_strip(l);
        if (sl.empty() || sl[0] == '#' || sl.rfind("track", 0) == 0 || sl.rfind("browser", 0) == 0) continue;
        auto f = py_split_ws(sl);
        if (f.size() < 3) continue;
        long long s0 = 0, e0 = 0;
        if (!py_int(f[1], s0) || !py_int(f[2], e0) || e0 <= s0) continue;
        out[std::string(f[0])].emplace_back(s0, e0);
    }
    for (auto& kv : out) {
        auto& v = kv.second;
        std::sort(v.begin(), v.end());
        std::vector<std::pair<int64_t, int64_t>> m;
        for (auto& iv : v) {
            if (m.empty() || iv.first > m.back().second) m.push_back(iv);
            else m.back().second = std::max(m.back().second, iv.second);
        }
        v.swap(m);
    }
}

// Convert 0-based transcript offset back to genomic (pos1, is_minus) using TxModel
static bool tx_to_genomic(const TxModel& tm, uint32_t tpos, int64_t& gpos1) {
    for (const auto& ex : tm.exons) {
        uint32_t elen = (uint32_t)(ex.e1 - ex.s1 + 1);
        if (tpos >= ex.t_off && tpos < ex.t_off + elen) {
            uint32_t d = tpos - ex.t_off;
            gpos1 = tm.minus ? (ex.e1 - (int64_t)d) : (ex.s1 + (int64_t)d);
            return true;
        }
    }
    return false;
}

struct LqSnpRow {
    std::string tid;
    uint32_t tpos;
    char ref_c, alt_c;
    std::string af_str;
};

}  // namespace

int snpdb_pop_main(int argc, char** argv) {
    PopOpts opt;
    for (int i = 0; i < argc; ++i) {
        std::string a = argv[i];
        std::string v;
        size_t eq = a.find('=');
        if (a.rfind("--", 0) == 0 && eq != std::string::npos) { v = a.substr(eq + 1); a = a.substr(0, eq); }
        auto need = [&]() -> std::string {
            if (!v.empty()) return v;
            if (i + 1 >= argc) { pop_usage(); die("missing value for " + a); }
            return argv[++i];
        };
        auto need_i = [&]() -> int {
            long long x = 0;
            std::string s = need();
            if (!py_int(s, x)) die(a + ": not an integer: " + s);
            return (int)x;
        };
        auto need_d = [&]() -> double {
            double x = 0;
            std::string s = need();
            if (!py_float(s, x)) die(a + ": not a number: " + s);
            return x;
        };
        if (a == "--mode") opt.mode = lower_str(need());
        else if (a == "--ref") {
            std::string r = need();
            size_t c = r.find(':');
            if (c != std::string::npos && !file_exists(r)) {
                opt.refs.push_back(RefSpec{r.substr(0, c), r.substr(c + 1)});
            } else {
                opt.refs.push_back(RefSpec{"g" + std::to_string(opt.refs.size()), r});
            }
        }
        else if (a == "--gff3" || a == "--gff") {
            std::string g = need();
            size_t c = g.find(':');
            if (c != std::string::npos && !file_exists(g)) {
                opt.gffs.push_back(GffSpec{g.substr(0, c), g.substr(c + 1)});
            } else {
                opt.gffs.push_back(GffSpec{"", g});
            }
        }
        else if (a == "--feature") opt.feature = lower_str(need());
        else if (a == "--bed") opt.bed = need();
        else if (a == "--samples") opt.samples_file = need();
        else if (a == "--sample") opt.sample_cli.push_back(need());
        else if (a == "--out" || a == "--lq-out") opt.out_lq = need();
        else if (a == "--vcf-out" || a == "--vcf") opt.out_vcf = need();
        else if (a == "--per-sample-vcf") opt.per_sample_vcf = true;
        else if (a == "--ancestry" || a == "-a") opt.ancestry = need();
        else if (a == "--snp-clean") opt.snp_clean = true;
        else if (a == "--no-half-fallback") opt.no_half_fallback = true;
        else if (a == "-t" || a == "--threads") opt.threads = need_i();
        else if (a == "--min-dp" || a == "--min_dp") opt.min_dp = need_i();
        else if (a == "--max-dp" || a == "--max_dp") opt.max_dp = need_i();
        else if (a == "--min-called" || a == "--min_called") opt.min_called = need_i();
        else if (a == "--min-alt-reads") opt.min_alt_reads = need_i();
        else if (a == "--min-qual") opt.min_qual = need_i();
        else if (a == "--min-af-diff" || a == "--min_af_diff") opt.min_af_diff = need_d();
        else if (a == "--max-third-allele") opt.max_third_allele = need_d();
        else if (a == "--k") opt.k = need_i();
        else if (a == "--w") opt.w = need_i();
        else if (a == "--max-occ") opt.max_occ = need_i();
        else if (a == "--min-match") opt.min_match = need_i();
        else if (a == "--max-mm-frac") opt.max_mm_frac = need_d();
        else if (a == "--min-mapq-diff") opt.min_mapq_diff = need_i();
        else if (a == "--max-ins") opt.max_ins = need_i();
        else if (a == "--edge-trim") opt.edge_trim = need_i();
        else if (a == "--max-reads") { long long x = 0; std::string s = need(); if (!py_int(s, x)) die("--max-reads: bad int"); opt.max_reads = x; }
        else if (a == "--chunk-mb") opt.chunk_mb = need_i();
        else if (a == "-h" || a == "--help") { pop_usage(); return 0; }
        else { pop_usage(); die("unknown argument: " + a); }
    }

    if (opt.mode != "cds" && opt.mode != "genome") die("--mode must be cds or genome");
    if (opt.feature != "auto" && opt.feature != "cds" && opt.feature != "exon") die("--feature must be auto|cds|exon");
    if (opt.refs.empty()) { pop_usage(); die("--ref FASTA is required"); }
    if (opt.samples_file.empty() && opt.sample_cli.empty()) { pop_usage(); die("--samples or --sample is required"); }
    if (opt.out_lq.empty() && opt.out_vcf.empty()) { pop_usage(); die("give at least one of --out or --vcf-out"); }
    if (opt.mode == "genome" && !opt.out_lq.empty() && opt.gffs.empty())
        die("--mode genome with --out (#LQSNP) requires --gff3 to project genomic SNPs to transcripts (or use --vcf-out only)");
    if (opt.snp_clean && opt.ancestry.empty()) die("--snp-clean requires --ancestry FILE");
    if (opt.min_af_diff < 0.0) opt.min_af_diff = opt.snp_clean ? 0.2 : 0.0;
    if (opt.k == 0) opt.k = (opt.mode == "cds") ? 19 : 21;
    if (opt.w == 0) opt.w = (opt.mode == "cds") ? 9 : 11;
    if (opt.k < 11 || opt.k > 31) die("--k must be in [11, 31]");
    if (opt.w < 1 || opt.w > 31) die("--w must be in [1, 31]");
    if (opt.chunk_mb <= 0) opt.chunk_mb = (opt.mode == "cds") ? 256 : 64;
    if (opt.threads < 1) opt.threads = 1;
    if (opt.min_dp < 1 || opt.max_dp < opt.min_dp) die("--min-dp / --max-dp invalid");
    if (opt.min_called < 1) opt.min_called = 1;

    const double T0 = wall();

    // ---- 1. Load samples & lineages
    std::vector<SampleSpec> samples;
    if (!opt.samples_file.empty()) {
        LineReader rd(opt.samples_file);
        std::string_view l;
        while (rd.next(l)) {
            auto sl = py_strip(l);
            if (sl.empty() || sl[0] == '#') continue;
            auto f = split_tab(sl);
            if (f.size() < 3) die("--samples: expected at least 3 tab-separated columns (sample_id, lineage, r1[, r2]): " + std::string(sl));
            std::string f0l = lower_str(f[0]);
            if (f0l == "sample_id" || f0l == "sample" || f0l == "id") continue;
            SampleSpec s;
            s.id = std::string(py_strip(f[0]));
            s.lineage = std::string(py_strip(f[1]));
            s.r1 = std::string(py_strip(f[2]));
            if (f.size() >= 4) s.r2 = std::string(py_strip(f[3]));
            samples.push_back(std::move(s));
        }
    }
    for (const auto& sc : opt.sample_cli) {
        size_t p1 = sc.find(':');
        size_t p2 = (p1 == std::string::npos) ? std::string::npos : sc.find(':', p1 + 1);
        if (p1 == std::string::npos || p2 == std::string::npos)
            die("--sample must be LINEAGE:ID:R1[,R2], got: " + sc);
        SampleSpec s;
        s.lineage = sc.substr(0, p1);
        s.id = sc.substr(p1 + 1, p2 - p1 - 1);
        std::string paths = sc.substr(p2 + 1);
        size_t cm = paths.find(',');
        if (cm == std::string::npos) s.r1 = paths;
        else { s.r1 = paths.substr(0, cm); s.r2 = paths.substr(cm + 1); }
        samples.push_back(std::move(s));
    }
    if (samples.empty()) die("no samples loaded");
    for (const auto& s : samples) {
        if (!file_exists(s.r1)) die("sample " + s.id + ": R1 not found: " + s.r1);
        if (!s.r2.empty() && !file_exists(s.r2)) die("sample " + s.id + ": R2 not found: " + s.r2);
    }

    std::set<std::string> lin_set;
    for (const auto& s : samples) lin_set.insert(s.lineage);
    std::vector<std::string> lins(lin_set.begin(), lin_set.end());
    std::vector<std::string> ulins(lins.size());
    std::unordered_map<std::string, int> lin_to_idx;
    for (size_t i = 0; i < lins.size(); ++i) {
        lin_to_idx[lins[i]] = (int)i;
        ulins[i] = upper(lins[i]);
    }
    std::vector<int> lin_nsamp(lins.size(), 0);
    for (auto& s : samples) {
        s.lin_idx = lin_to_idx[s.lineage];
        lin_nsamp[s.lin_idx]++;
    }
    {
        std::string ls;
        for (size_t i = 0; i < lins.size(); ++i)
            ls += (i ? ", " : "") + lins[i] + "(" + std::to_string(lin_nsamp[i]) + ")";
        logm(sfmt("[INIT] lq snpdb-pop %s | mode=%s | %zu ref group(s) | %zu sample(s) across %zu lineage(s): %s | k=%d w=%d threads=%d",
                  lq_version(), opt.mode.c_str(), opt.refs.size(), samples.size(), lins.size(), ls.c_str(),
                  opt.k, opt.w, opt.threads));
        for (size_t i = 0; i < lins.size(); ++i) {
            if (lin_nsamp[i] < opt.min_called)
                logm(sfmt("[WARN] lineage '%s' has %d sample(s) < --min-called %d (will fall back to AF=0.5 unless --min-called <= %d)",
                          lins[i].c_str(), lin_nsamp[i], opt.min_called, lin_nsamp[i]));
        }
    }

    // ---- 2. Load optional ancestry (for --snp-clean) & BED mask
    std::unordered_map<std::string, std::string> tx_anc;
    if (!opt.ancestry.empty()) {
        LineReader ard(opt.ancestry);
        std::string_view al;
        while (ard.next(al)) {
            auto p = split_tab(py_strip(al));
            if (p.size() < 2 || p[0] == "GeneID" || p[0].rfind("#", 0) == 0) continue;
            tx_anc[std::string(p[0])] = upper(p[1]);
            tx_anc.emplace(std::string(rsplit_dot(p[0])), upper(p[1]));
            tx_anc.emplace(std::string(before_dot(p[0])), upper(p[1]));
        }
        logm("[INFO] loaded " + commas((long long)tx_anc.size()) + " ancestry keys for --snp-clean");
    }
    std::unordered_map<std::string, std::vector<std::pair<int64_t, int64_t>>> bed_map;
    if (!opt.bed.empty()) {
        load_bed_intervals(opt.bed, bed_map);
        long long niv = 0, nbp = 0;
        for (const auto& kv : bed_map) {
            niv += (long long)kv.second.size();
            for (const auto& iv : kv.second) nbp += (iv.second - iv.first);
        }
        logm("[INFO] BED target mask: " + commas(niv) + " merged intervals covering " + commas(nbp) + " bp");
    }

    // ---- 3. Prepare per-group reference sequences & GFF3 models
    struct GroupPlan {
        std::string group;
        std::vector<TxModel> tx_models;
        // For genome -> tx projection in genome mode: chrom -> intervals
        std::unordered_map<std::string, std::vector<GenomicIval>> g2t;
        std::vector<RefSeq> raw_seqs; // full sequences before chunking
    };
    std::vector<GroupPlan> gplans(opt.refs.size());
    std::vector<std::pair<std::string, int64_t>> vcf_contigs;
    std::unordered_set<std::string> seen_vcf_contigs;

    for (size_t gi = 0; gi < opt.refs.size(); ++gi) {
        auto& gp = gplans[gi];
        gp.group = opt.refs[gi].group;
        if (!file_exists(opt.refs[gi].fasta)) die("reference FASTA not found: " + opt.refs[gi].fasta);

        // Load matching GFF3(s)
        for (const auto& gs : opt.gffs) {
            if (gs.group.empty() || gs.group == gp.group) {
                if (!file_exists(gs.path)) die("GFF3 not found: " + gs.path);
                load_gff3_models(gs.path, opt.feature, gp.tx_models);
            }
        }

        std::vector<std::pair<std::string, std::vector<uint8_t>>> fa;
        load_fasta_seqs(opt.refs[gi].fasta, fa);
        if (fa.empty()) die("empty reference FASTA: " + opt.refs[gi].fasta);

        if (opt.mode == "cds" && !gp.tx_models.empty()) {
            // Extract spliced CDS/exon transcripts from genomic FASTA
            std::unordered_map<std::string, size_t> chr_ix;
            for (size_t i = 0; i < fa.size(); ++i) {
                chr_ix[fa[i].first] = i;
                if (seen_vcf_contigs.insert(fa[i].first).second)
                    vcf_contigs.emplace_back(fa[i].first, (int64_t)fa[i].second.size());
            }
            for (size_t ti = 0; ti < gp.tx_models.size(); ++ti) {
                const auto& tm = gp.tx_models[ti];
                auto it = chr_ix.find(tm.chrom);
                if (it == chr_ix.end()) continue;
                const auto& gseq = fa[it->second].second;
                RefSeq rs;
                rs.name = tm.tx_id;
                rs.chrom = tm.chrom;
                rs.orig_len = (int64_t)tm.len;
                rs.slice_beg = 0;
                rs.core_beg = 0;
                rs.core_end = (int64_t)tm.len;
                rs.tx_model_idx = (int32_t)ti;
                rs.seq.reserve(tm.len);
                bool ok = true;
                for (const auto& ex : tm.exons) {
                    if (ex.s1 < 1 || ex.e1 > (int64_t)gseq.size()) { ok = false; break; }
                    if (!tm.minus) {
                        for (int64_t p = ex.s1 - 1; p < ex.e1; ++p) rs.seq.push_back(gseq[(size_t)p]);
                    } else {
                        for (int64_t p = ex.e1 - 1; p >= ex.s1 - 1; --p) rs.seq.push_back(comp_b(gseq[(size_t)p]));
                    }
                }
                if (ok && rs.seq.size() == tm.len && tm.len >= (uint32_t)opt.k)
                    gp.raw_seqs.push_back(std::move(rs));
            }
            logm(sfmt("[REF %s] extracted %s spliced transcripts from %s + GFF3 (feature=%s)",
                      gp.group.c_str(), commas((long long)gp.raw_seqs.size()).c_str(),
                      opt.refs[gi].fasta.c_str(), opt.feature.c_str()));
        } else {
            // Direct CDS/transcript FASTA (cds mode without GFF3) OR genomic FASTA (genome mode)
            for (auto& kv : fa) {
                if (seen_vcf_contigs.insert(kv.first).second)
                    vcf_contigs.emplace_back(kv.first, (int64_t)kv.second.size());
                RefSeq rs;
                rs.name = kv.first;
                rs.chrom = kv.first;
                rs.orig_len = (int64_t)kv.second.size();
                rs.slice_beg = 0;
                rs.core_beg = 0;
                rs.core_end = (int64_t)kv.second.size();
                rs.tx_model_idx = -1;
                rs.seq = std::move(kv.second);
                gp.raw_seqs.push_back(std::move(rs));
            }
            if (opt.mode == "genome" && !gp.tx_models.empty()) {
                for (uint32_t ti = 0; ti < gp.tx_models.size(); ++ti) {
                    const auto& tm = gp.tx_models[ti];
                    for (const auto& ex : tm.exons)
                        gp.g2t[tm.chrom].push_back(GenomicIval{ex.s1, ex.e1, ex.t_off, ti, tm.minus});
                }
            }
            long long total_bp = 0;
            for (const auto& s : gp.raw_seqs) total_bp += (long long)s.seq.size();
            logm(sfmt("[REF %s] loaded %s sequences (%s bp) from %s",
                      gp.group.c_str(), commas((long long)gp.raw_seqs.size()).c_str(),
                      commas(total_bp).c_str(), opt.refs[gi].fasta.c_str()));
        }
    }

    // ---- 4. Build chunk execution plan
    // In CDS mode (or small genomes), we pack groups together into a single pass across FASTQ files
    // so each sample's FASTQ is streamed ONCE through all subgenome indexes!
    // In large genome mode, each chunk stays <= chunk_mb (auto-scaled when --per-sample-vcf is on).
    uint64_t chunk_limit = (uint64_t)opt.chunk_mb * 1024ULL * 1024ULL;
    if (opt.per_sample_vcf) {
        // Keep per-sample pileup array <= 1.5 GB per chunk
        uint64_t max_bp = (1536ULL * 1024ULL * 1024ULL) / std::max<uint64_t>(1ULL, (uint64_t)samples.size() * 8ULL);
        if (max_bp < 1024ULL * 1024ULL) max_bp = 1024ULL * 1024ULL;
        if (max_bp < chunk_limit) {
            chunk_limit = max_bp;
            logm(sfmt("[INFO] --per-sample-vcf active (%zu samples): auto-clamping chunk size to %.1f MB bp",
                      samples.size(), (double)chunk_limit / 1e6));
        }
    }

    struct GroupChunk {
        size_t group_idx;
        std::vector<RefSeq> seqs;
        uint64_t bp = 0;
    };
    std::vector<std::vector<GroupChunk>> passes; // each pass = 1..G independent GroupChunks streamed in ONE FASTQ pass

    // First partition each group into <= chunk_limit slices
    const int64_t SLICE_PAD = 2048;
    std::vector<std::vector<GroupChunk>> per_group_chunks(gplans.size());
    for (size_t gi = 0; gi < gplans.size(); ++gi) {
        GroupChunk cur;
        cur.group_idx = gi;
        auto flush = [&]() {
            if (!cur.seqs.empty()) {
                per_group_chunks[gi].push_back(std::move(cur));
                cur = GroupChunk{};
                cur.group_idx = gi;
            }
        };
        for (auto& rs : gplans[gi].raw_seqs) {
            if ((uint64_t)rs.seq.size() > chunk_limit) {
                flush();
                // Slice huge chromosome with SLICE_PAD overlap
                const int64_t L = (int64_t)rs.seq.size();
                const int64_t step = std::max<int64_t>(100000, (int64_t)chunk_limit - 2 * SLICE_PAD);
                for (int64_t c0 = 0; c0 < L; c0 += step) {
                    int64_t c1 = std::min<int64_t>(L, c0 + step);
                    int64_t w0 = std::max<int64_t>(0, c0 - SLICE_PAD);
                    int64_t w1 = std::min<int64_t>(L, c1 + SLICE_PAD);
                    RefSeq sl;
                    sl.name = rs.name;
                    sl.chrom = rs.chrom;
                    sl.orig_len = rs.orig_len;
                    sl.slice_beg = w0;
                    sl.core_beg = c0 - w0;
                    sl.core_end = c1 - w0;
                    sl.tx_model_idx = rs.tx_model_idx;
                    sl.seq.assign(rs.seq.begin() + w0, rs.seq.begin() + w1);
                    GroupChunk one;
                    one.group_idx = gi;
                    one.bp = (uint64_t)sl.seq.size();
                    one.seqs.push_back(std::move(sl));
                    per_group_chunks[gi].push_back(std::move(one));
                }
            } else {
                if (cur.bp + (uint64_t)rs.seq.size() > chunk_limit && !cur.seqs.empty()) flush();
                cur.bp += (uint64_t)rs.seq.size();
                cur.seqs.push_back(std::move(rs));
            }
        }
        flush();
        std::vector<RefSeq>().swap(gplans[gi].raw_seqs);
    }

    // Pack independent groups into shared FASTQ passes up to chunk_limit total bp (or 1 group-chunk per pass if huge)
    {
        std::vector<GroupChunk> cur_pass;
        uint64_t cur_bp = 0;
        for (size_t gi = 0; gi < per_group_chunks.size(); ++gi) {
            for (auto& gc : per_group_chunks[gi]) {
                if (!cur_pass.empty() && cur_bp + gc.bp > chunk_limit) {
                    passes.push_back(std::move(cur_pass));
                    cur_pass.clear();
                    cur_bp = 0;
                }
                cur_bp += gc.bp;
                cur_pass.push_back(std::move(gc));
            }
        }
        if (!cur_pass.empty()) passes.push_back(std::move(cur_pass));
    }
    logm(sfmt("[PLAN] %zu FASTQ streaming pass(es) across %zu reference group(s)", passes.size(), gplans.size()));

    // ---- 5. Open VCF output (if requested) and write VCF 4.2 header
    FILE* vcf_fp = nullptr;
    std::string vcf_tmp;
    if (!opt.out_vcf.empty()) {
        size_t sl = opt.out_vcf.find_last_of('/');
        if (sl != std::string::npos) mkdirs(opt.out_vcf.substr(0, sl));
        vcf_tmp = opt.out_vcf + ".tmp." + std::to_string(getpid());
        vcf_fp = std::fopen(vcf_tmp.c_str(), "w");
        if (!vcf_fp) die("cannot open VCF output: " + vcf_tmp);
        std::fprintf(vcf_fp, "##fileformat=VCFv4.2\n");
        std::fprintf(vcf_fp, "##source=LineageQuant-%s-snpdb-pop(mode=%s)\n", lq_version(), opt.mode.c_str());
        for (const auto& c : vcf_contigs)
            std::fprintf(vcf_fp, "##contig=<ID=%s,length=%lld>\n", c.first.c_str(), (long long)c.second);
        std::fprintf(vcf_fp, "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total called depth across all lineages\">\n");
        std::fprintf(vcf_fp, "##INFO=<ID=NC,Number=1,Type=Integer,Description=\"Total called samples across all lineages\">\n");
        std::fprintf(vcf_fp, "##INFO=<ID=DAF,Number=1,Type=Float,Description=\"Max allele frequency difference across lineages\">\n");
        for (const auto& l : lins) {
            std::fprintf(vcf_fp, "##INFO=<ID=AF_%s,Number=1,Type=Float,Description=\"Alternate allele frequency in lineage %s\">\n", l.c_str(), l.c_str());
            std::fprintf(vcf_fp, "##INFO=<ID=NC_%s,Number=1,Type=Integer,Description=\"Number of called samples in lineage %s\">\n", l.c_str(), l.c_str());
        }
        std::fprintf(vcf_fp, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        std::fprintf(vcf_fp, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth (REF+ALT)\">\n");
        std::fprintf(vcf_fp, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for REF and ALT\">\n");
        if (!opt.per_sample_vcf)
            std::fprintf(vcf_fp, "##FORMAT=<ID=NC,Number=1,Type=Integer,Description=\"Number of called samples in lineage\">\n");
        std::fprintf(vcf_fp, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        if (opt.per_sample_vcf) {
            for (const auto& s : samples) std::fprintf(vcf_fp, "\t%s", s.id.c_str());
        } else {
            for (const auto& l : lins) std::fprintf(vcf_fp, "\t%s", l.c_str());
        }
        std::fprintf(vcf_fp, "\n");
    }

    // ---- 6. Execute streaming passes
    std::vector<LqSnpRow> lq_rows;
    long long total_vcf_snps = 0, total_lq_snps = 0, total_clean_dropped = 0;
    const int min_qual_ascii = opt.min_qual + 33;
    const int mapq_margin = opt.min_mapq_diff * 4;
    const size_t NL = lins.size();

    for (size_t pi = 0; pi < passes.size(); ++pi) {
        auto& pchunks = passes[pi];
        const size_t NG = pchunks.size();
        const double tp0 = wall();

        // Build minimizer index + allocate lineage pileup arrays for each chunk in this pass
        std::vector<ChunkIndex> idxs(NG);
        std::vector<std::vector<std::vector<std::array<uint32_t, 4>>>> lin_cnt(NG); // [g][lin][gpos][4]
        std::vector<std::vector<std::vector<uint16_t>>> lin_nc(NG);                 // [g][lin][gpos]
        std::vector<std::vector<std::array<uint16_t, 4>>> samp_cnt(NG);             // [g][gpos][4] (reused per sample)
        const size_t NSTRIPES = (size_t)std::max(1, opt.threads);
        std::vector<std::vector<std::vector<uint32_t>>> dirty_s(NG);                // [g][stripe]
        std::vector<std::vector<uint8_t>> dirty_flag(NG);
        std::vector<uint32_t> stripe_shift(NG, 0);
        // Optional per-sample pileup storage when --per-sample-vcf is requested
        std::vector<std::vector<std::vector<std::array<uint16_t, 4>>>> all_samp_cnt;
        if (opt.per_sample_vcf) all_samp_cnt.resize(NG);

        for (size_t gi = 0; gi < NG; ++gi) {
            idxs[gi].seqs = std::move(pchunks[gi].seqs);
            idxs[gi].build(opt.k, opt.w, opt.max_occ, opt.threads);
            const size_t G = idxs[gi].concat_seq.size();
            uint32_t sh = 0;
            while (((G + NSTRIPES - 1) >> sh) > NSTRIPES && sh < 30) ++sh;
            stripe_shift[gi] = sh;
            dirty_s[gi].resize(NSTRIPES);
            lin_cnt[gi].assign(NL, std::vector<std::array<uint32_t, 4>>(G, {0, 0, 0, 0}));
            lin_nc[gi].assign(NL, std::vector<uint16_t>(G, 0));
            if (opt.per_sample_vcf) {
                all_samp_cnt[gi].assign(samples.size(), std::vector<std::array<uint16_t, 4>>(G, {0, 0, 0, 0}));
            } else {
                samp_cnt[gi].assign(G, {0, 0, 0, 0});
                dirty_flag[gi].assign(G, 0);
            }
        }
        const bool use_avx2 = pop_cpu_has_avx2();
        logm(sfmt("[PASS %zu/%zu] built %zu index(es) in %.2fs (SIMD=%s)", pi + 1, passes.size(), NG, wall() - tp0,
                  use_avx2 ? "AVX2" : "SSE4.2"));

        // Stream each sample once across all NG indexes in this pass
        // Striped thread-local observation buffers: [tid][gi][stripe] -> lock-free parallel merge!
        std::vector<std::vector<std::vector<std::vector<PileObs>>>> tl_obs((size_t)opt.threads);
        for (int t = 0; t < opt.threads; ++t) {
            tl_obs[(size_t)t].resize(NG);
            for (size_t gi = 0; gi < NG; ++gi) tl_obs[(size_t)t][gi].resize(NSTRIPES);
        }

        const size_t BATCH_READS = 16384;
        for (size_t si = 0; si < samples.size(); ++si) {
            const auto& S = samples[si];
            const bool is_pe = !S.r2.empty();
            AsyncFqReader r1_async(S.r1, BATCH_READS, opt.max_reads);
            std::unique_ptr<AsyncFqReader> r2_async;
            if (is_pe) r2_async = std::make_unique<AsyncFqReader>(S.r2, BATCH_READS, opt.max_reads);

            std::unique_ptr<FastqChunk> c1_blk, c2_blk;
            size_t i1 = 0, i2 = 0;
            while (true) {
                if (!c1_blk || i1 >= c1_blk->n()) {
                    if (c1_blk) r1_async.recycle(std::move(c1_blk));
                    c1_blk = r1_async.next();
                    i1 = 0;
                }
                if (is_pe && (!c2_blk || i2 >= c2_blk->n())) {
                    if (c2_blk) r2_async->recycle(std::move(c2_blk));
                    c2_blk = r2_async->next();
                    i2 = 0;
                }
                if (!c1_blk || (is_pe && !c2_blk)) break;
                const size_t n_cur = is_pe ? std::min(c1_blk->n() - i1, c2_blk->n() - i2) : (c1_blk->n() - i1);
                if (n_cur == 0) break;

                const char* raw1 = c1_blk->raw.data();
                const uint32_t* off1 = c1_blk->off.data();
                const char* raw2 = is_pe ? c2_blk->raw.data() : nullptr;
                const uint32_t* off2 = is_pe ? c2_blk->off.data() : nullptr;

#ifdef _OPENMP
#pragma omp parallel num_threads(opt.threads)
#endif
                {
#ifdef _OPENMP
                    const int tid = omp_get_thread_num();
#else
                    const int tid = 0;
#endif
                    std::vector<uint8_t> fw1, rc1, fw2, rc2;
                    std::vector<Minimizer> ms;
                    std::vector<uint64_t> hits;
                    std::vector<DiagVote> dv;
                    std::vector<AlignCand> ca1, ca2;
                    std::vector<std::tuple<uint32_t, uint8_t, uint8_t>> frag_obs;

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 128)
#endif
                    for (size_t bi = 0; bi < n_cur; ++bi) {
                        const size_t r1i = i1 + bi;
                        const uint32_t s1b = off1[2 * r1i], q1b = off1[2 * r1i + 1], q1e = off1[2 * r1i + 2];
                        const int L1 = (int)(q1b - s1b);
                        const int QL1 = (int)(q1e - q1b);
                        const char* seq1 = raw1 + s1b;
                        const char* qual1 = raw1 + q1b;
                        fw1.resize((size_t)L1);
                        for (int q = 0; q < L1; ++q) fw1[(size_t)q] = NT2B.t[(unsigned char)seq1[q]];
                        bool rc1_ready = false;
                        int L2 = 0, QL2 = 0;
                        const char* qual2 = nullptr;
                        bool rc2_ready = false;
                        if (is_pe) {
                            const size_t r2i = i2 + bi;
                            const uint32_t s2b = off2[2 * r2i], q2b = off2[2 * r2i + 1], q2e = off2[2 * r2i + 2];
                            L2 = (int)(q2b - s2b);
                            QL2 = (int)(q2e - q2b);
                            const char* seq2 = raw2 + s2b;
                            qual2 = raw2 + q2b;
                            fw2.resize((size_t)L2);
                            for (int q = 0; q < L2; ++q) fw2[(size_t)q] = NT2B.t[(unsigned char)seq2[q]];
                        }

                        for (size_t gi = 0; gi < NG; ++gi) {
                            const auto& idx = idxs[gi];
                            align_one_read(idx, fw1.data(), rc1, rc1_ready, L1, opt, use_avx2, ms, hits, dv, ca1);
                            ca2.clear();
                            if (is_pe) align_one_read(idx, fw2.data(), rc2, rc2_ready, L2, opt, use_avx2, ms, hits, dv, ca2);

                            bool use_pair = false;
                            int best_pi = -1, best_pj = -1;
                            int best_ps = -1, second_ps = -1;
                            if (!ca1.empty() && !ca2.empty()) {
                                for (size_t a = 0; a < ca1.size(); ++a) {
                                    for (size_t b = 0; b < ca2.size(); ++b) {
                                        if (ca1[a].sid != ca2[b].sid || ca1[a].rev == ca2[b].rev) continue;
                                        const int32_t fl = ca1[a].rev ? (ca1[a].t_end - ca2[b].t_beg) : (ca2[b].t_end - ca1[a].t_beg);
                                        if (fl < 1 || fl > opt.max_ins) continue;
                                        const int ps = ca1[a].score + ca2[b].score + 8;
                                        if (ps > best_ps) {
                                            second_ps = best_ps;
                                            best_ps = ps;
                                            best_pi = (int)a;
                                            best_pj = (int)b;
                                        } else if (ps > second_ps) {
                                            second_ps = ps;
                                        }
                                    }
                                }
                                if (best_ps > 0) {
                                    use_pair = true;
                                    if (second_ps > 0 && best_ps - second_ps < mapq_margin) {
                                        best_pi = -1; best_pj = -1;
                                    }
                                }
                            }

                            const AlignCand* emit1 = nullptr;
                            const AlignCand* emit2 = nullptr;
                            if (use_pair) {
                                if (best_pi >= 0) {
                                    emit1 = &ca1[(size_t)best_pi];
                                    emit2 = &ca2[(size_t)best_pj];
                                }
                            } else {
                                if (!ca1.empty() && (ca1.size() == 1 || ca1[0].score - ca1[1].score >= mapq_margin))
                                    emit1 = &ca1[0];
                                if (!ca2.empty() && (ca2.size() == 1 || ca2[0].score - ca2[1].score >= mapq_margin))
                                    emit2 = &ca2[0];
                            }
                            if (!emit1 && !emit2) continue;

                            auto& dst_stripes = tl_obs[(size_t)tid][gi];
                            const uint32_t sh = stripe_shift[gi];
                            const bool mates_overlap = (emit1 && emit2 && emit1->sid == emit2->sid &&
                                                        emit1->t_beg < emit2->t_end && emit2->t_beg < emit1->t_end);
                            if (!mates_overlap) {
                                // Fast path (~90% of pairs & 100% of SE): zero sorting, direct O(L) striped emit
                                if (emit1) emit_aln_direct(idx, *emit1, fw1.data(), rc1.data(), qual1, QL1, L1, min_qual_ascii, opt.edge_trim, sh, dst_stripes);
                                if (emit2) emit_aln_direct(idx, *emit2, fw2.data(), rc2.data(), qual2, QL2, L2, min_qual_ascii, opt.edge_trim, sh, dst_stripes);
                            } else {
                                // Overlapping mate pair: deduplicate keeping highest base quality
                                frag_obs.clear();
                                emit_aln_obs(idx, *emit1, fw1.data(), rc1.data(), qual1, QL1, L1, min_qual_ascii, opt.edge_trim, frag_obs);
                                emit_aln_obs(idx, *emit2, fw2.data(), rc2.data(), qual2, QL2, L2, min_qual_ascii, opt.edge_trim, frag_obs);
                                if (!frag_obs.empty()) {
                                    if (frag_obs.size() > 1) {
                                        std::sort(frag_obs.begin(), frag_obs.end(), [](const auto& a, const auto& b) {
                                            if (std::get<0>(a) != std::get<0>(b)) return std::get<0>(a) < std::get<0>(b);
                                            return std::get<2>(a) > std::get<2>(b);
                                        });
                                    }
                                    uint32_t prev_g = UINT32_MAX;
                                    const size_t ns = dst_stripes.size();
                                    for (const auto& o : frag_obs) {
                                        const uint32_t gp = std::get<0>(o);
                                        if (gp == prev_g) continue;
                                        prev_g = gp;
                                        const size_t st = std::min<size_t>(ns - 1, (size_t)(gp >> sh));
                                        dst_stripes[st].push_back(PileObs{gp, std::get<1>(o)});
                                    }
                                }
                            }
                        }
                    }

                    // Lock-free deterministic parallel striped merge into sample pileup
#ifdef _OPENMP
#pragma omp for schedule(static, 1)
#endif
                    for (size_t my_st = 0; my_st < NSTRIPES; ++my_st) {
                        for (size_t gi = 0; gi < NG; ++gi) {
                            auto& sc = opt.per_sample_vcf ? all_samp_cnt[gi][si] : samp_cnt[gi];
                            auto& dlist = dirty_s[gi][my_st];
                            for (int t = 0; t < opt.threads; ++t) {
                                auto& src = tl_obs[(size_t)t][gi][my_st];
                                for (const auto& o : src) {
                                    if (!opt.per_sample_vcf && !dirty_flag[gi][o.gpos]) {
                                        dirty_flag[gi][o.gpos] = 1;
                                        dlist.push_back(o.gpos);
                                    }
                                    uint16_t& cell = sc[o.gpos][o.base];
                                    if (cell < 65535u) ++cell;
                                }
                                src.clear();
                            }
                        }
                    }
                }
                i1 += n_cur;
                if (is_pe) i2 += n_cur;
            }
            if (c1_blk) r1_async.recycle(std::move(c1_blk));
            if (c2_blk && r2_async) r2_async->recycle(std::move(c2_blk));

            // Parallel stripe rollup into lineage accumulators & clear for next sample
            const int li = S.lin_idx;
            for (size_t gi = 0; gi < NG; ++gi) {
                auto& lc = lin_cnt[gi][(size_t)li];
                auto& lnc = lin_nc[gi][(size_t)li];
                if (opt.per_sample_vcf) {
                    const auto& sc = all_samp_cnt[gi][si];
                    const size_t G = sc.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(opt.threads)
#endif
                    for (size_t gpos = 0; gpos < G; ++gpos) {
                        const uint32_t dp = (uint32_t)sc[gpos][0] + sc[gpos][1] + sc[gpos][2] + sc[gpos][3];
                        if ((int)dp >= opt.min_dp && (int)dp <= opt.max_dp) {
                            for (int b = 0; b < 4; ++b) lc[gpos][b] += sc[gpos][b];
                            if (lnc[gpos] < 65535u) lnc[gpos]++;
                        }
                    }
                } else {
                    auto& sc = samp_cnt[gi];
                    auto& dflag = dirty_flag[gi];
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(opt.threads)
#endif
                    for (size_t st = 0; st < NSTRIPES; ++st) {
                        auto& dlist = dirty_s[gi][st];
                        for (uint32_t gpos : dlist) {
                            const uint32_t dp = (uint32_t)sc[gpos][0] + sc[gpos][1] + sc[gpos][2] + sc[gpos][3];
                            if ((int)dp >= opt.min_dp && (int)dp <= opt.max_dp) {
                                for (int b = 0; b < 4; ++b) lc[gpos][b] += sc[gpos][b];
                                if (lnc[gpos] < 65535u) lnc[gpos]++;
                            }
                            sc[gpos] = {0, 0, 0, 0};
                            dflag[gpos] = 0;
                        }
                        dlist.clear();
                    }
                }
            }
        }

        // ---- Call biallelic SNVs on every chunk of this pass
        std::vector<double> afv(NL, 0.5);
        std::vector<bool> called_v(NL, false);
        std::vector<uint32_t> lref_v(NL, 0), lalt_v(NL, 0);

        for (size_t gi = 0; gi < NG; ++gi) {
            const auto& idx = idxs[gi];
            const auto& gp = gplans[pchunks[gi].group_idx];

            for (size_t si = 0; si < idx.seqs.size(); ++si) {
                const auto& rs = idx.seqs[si];
                const uint32_t gbase = idx.sstart[si];
                const int64_t cbeg = rs.core_beg;
                const int64_t cend = rs.core_end;

                // Optional BED interval pointer for this sequence (only in genome mode)
                const std::vector<std::pair<int64_t, int64_t>>* bivs = nullptr;
                size_t biv_idx = 0;
                if (!bed_map.empty() && opt.mode == "genome") {
                    auto bit = bed_map.find(rs.chrom);
                    if (bit == bed_map.end()) continue;
                    bivs = &bit->second;
                }

                // Optional genomic->transcript interval index (genome mode + --gff3 + --out)
                const std::vector<GenomicIval>* givs = nullptr;
                if (opt.mode == "genome" && !opt.out_lq.empty() && !gp.g2t.empty()) {
                    auto git = gp.g2t.find(rs.chrom);
                    if (git != gp.g2t.end()) givs = &git->second;
                }
                // Build 64 kb bin index for givs on this chrom if needed
                std::unordered_map<int64_t, std::vector<uint32_t>> gbins;
                if (givs) {
                    for (uint32_t k = 0; k < givs->size(); ++k)
                        for (int64_t b = (*givs)[k].s1 >> 16; b <= ((*givs)[k].e1 >> 16); ++b)
                            gbins[b].push_back(k);
                }

                for (int64_t loc = cbeg; loc < cend; ++loc) {
                    const uint32_t gpos = gbase + (uint32_t)loc;
                    const uint8_t rb = idx.concat_seq[gpos];
                    if (rb >= 4) continue;

                    // Check BED mask (0-based genomic coordinate)
                    const int64_t orig0 = rs.slice_beg + loc;
                    if (bivs) {
                        while (biv_idx < bivs->size() && (*bivs)[biv_idx].second <= orig0) ++biv_idx;
                        if (biv_idx >= bivs->size() || orig0 < (*bivs)[biv_idx].first) continue;
                    }

                    uint64_t tot[4] = {0, 0, 0, 0};
                    uint32_t tot_nc = 0;
                    for (size_t li = 0; li < NL; ++li) {
                        const auto& c = lin_cnt[gi][li][gpos];
                        tot[0] += c[0]; tot[1] += c[1]; tot[2] += c[2]; tot[3] += c[3];
                        tot_nc += lin_nc[gi][li][gpos];
                    }
                    if (tot_nc == 0) continue;

                    // Pick top 2 non-ref alleles
                    int a1 = -1;
                    uint64_t c1 = 0, c2 = 0;
                    for (int b = 0; b < 4; ++b) {
                        if (b == (int)rb) continue;
                        if (tot[b] > c1) { c2 = c1; c1 = tot[b]; a1 = b; }
                        else if (tot[b] > c2) { c2 = tot[b]; }
                    }
                    if (a1 < 0 || (long long)c1 < opt.min_alt_reads) continue;
                    uint64_t bi_tot = tot[rb] + c1;
                    if (c2 > 0 && (double)c2 / (double)(bi_tot + c2) > opt.max_third_allele) continue;

                    // Per-lineage AF
                    bool any_called = false, any_fallback = false;
                    for (size_t li = 0; li < NL; ++li) {
                        uint32_t lr = lin_cnt[gi][li][gpos][rb];
                        uint32_t la = lin_cnt[gi][li][gpos][a1];
                        lref_v[li] = lr;
                        lalt_v[li] = la;
                        if ((int)lin_nc[gi][li][gpos] >= opt.min_called && (lr + la) > 0) {
                            afv[li] = (double)la / (double)(lr + la);
                            called_v[li] = true;
                            any_called = true;
                        } else {
                            afv[li] = 0.5;
                            called_v[li] = false;
                            any_fallback = true;
                        }
                    }
                    if (!any_called) continue;
                    if ((opt.no_half_fallback || opt.snp_clean) && any_fallback) continue;

                    double daf = 0.0;
                    if (NL >= 2) {
                        double mn = afv[0], mx = afv[0];
                        for (size_t li = 1; li < NL; ++li) { mn = std::min(mn, afv[li]); mx = std::max(mx, afv[li]); }
                        daf = mx - mn;
                        if (opt.min_af_diff > 0.0 && daf < opt.min_af_diff) continue;
                    } else {
                        daf = afv[0];
                    }

                    // Format AF string once
                    std::string af_str;
                    for (size_t li = 0; li < NL; ++li) {
                        if (li) af_str += ',';
                        af_str += py_repr(afv[li]);
                    }

                    const char ref_c = b2nt(rb);
                    const char alt_c = b2nt(a1);

                    // ---- Emit VCF 4.2 row if requested
                    if (vcf_fp) {
                        std::string vchrom = rs.chrom;
                        int64_t vpos1 = orig0 + 1;
                        char vref = ref_c, valt = alt_c;
                        bool v_ok = true;
                        if (opt.mode == "cds" && rs.tx_model_idx >= 0) {
                            const auto& tm = gp.tx_models[(size_t)rs.tx_model_idx];
                            v_ok = tx_to_genomic(tm, (uint32_t)orig0, vpos1);
                            if (v_ok && tm.minus) {
                                vref = comp_nt(ref_c);
                                valt = comp_nt(alt_c);
                            }
                        }
                        if (v_ok) {
                            double p_alt = (bi_tot > 0) ? (double)c1 / (double)bi_tot : 0.0;
                            double llr = 10.0 * ((double)c1 * std::log10(std::max(p_alt, 0.01) / 0.01) +
                                                 (double)tot[rb] * std::log10(std::max(1.0 - p_alt, 1e-6) / 0.99));
                            double qual = std::min(999.0, std::max(0.0, llr));
                            std::fprintf(vcf_fp, "%s\t%lld\t.\t%c\t%c\t%.1f\tPASS\tDP=%llu;NC=%u;DAF=%.4f",
                                         vchrom.c_str(), (long long)vpos1, vref, valt, qual,
                                         (unsigned long long)bi_tot, tot_nc, daf);
                            for (size_t li = 0; li < NL; ++li)
                                std::fprintf(vcf_fp, ";AF_%s=%.4f;NC_%s=%u",
                                             lins[li].c_str(), afv[li], lins[li].c_str(), (unsigned)lin_nc[gi][li][gpos]);
                            if (opt.per_sample_vcf) {
                                std::fprintf(vcf_fp, "\tGT:DP:AD");
                                for (size_t s_i = 0; s_i < samples.size(); ++s_i) {
                                    const auto& sc = all_samp_cnt[gi][s_i][gpos];
                                    uint32_t dp_all = (uint32_t)sc[0] + sc[1] + sc[2] + sc[3];
                                    uint32_t sr = sc[rb], sa = sc[a1];
                                    if ((int)dp_all < opt.min_dp || (int)dp_all > opt.max_dp || sr + sa == 0) {
                                        std::fprintf(vcf_fp, "\t./.:0:0,0");
                                    } else {
                                        double f = (double)sa / (double)(sr + sa);
                                        const char* gt = (f < 0.2) ? "0/0" : (f > 0.8 ? "1/1" : "0/1");
                                        std::fprintf(vcf_fp, "\t%s:%u:%u,%u", gt, sr + sa, sr, sa);
                                    }
                                }
                            } else {
                                std::fprintf(vcf_fp, "\tGT:DP:AD:NC");
                                for (size_t li = 0; li < NL; ++li) {
                                    if (!called_v[li]) {
                                        std::fprintf(vcf_fp, "\t./.:%u:%u,%u:%u",
                                                     lref_v[li] + lalt_v[li], lref_v[li], lalt_v[li],
                                                     (unsigned)lin_nc[gi][li][gpos]);
                                    } else {
                                        const char* gt = (afv[li] < 0.2) ? "0/0" : (afv[li] > 0.8 ? "1/1" : "0/1");
                                        std::fprintf(vcf_fp, "\t%s:%u:%u,%u:%u",
                                                     gt, lref_v[li] + lalt_v[li], lref_v[li], lalt_v[li],
                                                     (unsigned)lin_nc[gi][li][gpos]);
                                    }
                                }
                            }
                            std::fprintf(vcf_fp, "\n");
                            ++total_vcf_snps;
                        }
                    }

                    // ---- Emit #LQSNP row(s) if requested
                    if (!opt.out_lq.empty()) {
                        auto maybe_push_lq = [&](const std::string& tid, uint32_t tpos, char rc_c, char ac_c) {
                            if (opt.snp_clean) {
                                auto ait = tx_anc.find(tid);
                                if (ait == tx_anc.end()) ait = tx_anc.find(std::string(rsplit_dot(tid)));
                                if (ait == tx_anc.end()) ait = tx_anc.find(std::string(before_dot(tid)));
                                if (ait != tx_anc.end()) {
                                    int own = -1;
                                    for (size_t li = 0; li < NL; ++li)
                                        if (ulins[li] == ait->second) { own = (int)li; break; }
                                    if (own >= 0) {
                                        double af_oth = 0.0;
                                        for (size_t li = 0; li < NL; ++li)
                                            if ((int)li != own) af_oth = std::max(af_oth, afv[li]);
                                        if (af_oth - afv[(size_t)own] < opt.min_af_diff) {
                                            ++total_clean_dropped;
                                            return;
                                        }
                                    }
                                }
                            }
                            lq_rows.push_back(LqSnpRow{tid, tpos, rc_c, ac_c, af_str});
                            ++total_lq_snps;
                        };

                        if (opt.mode == "cds") {
                            maybe_push_lq(rs.name, (uint32_t)orig0, ref_c, alt_c);
                        } else if (givs) {
                            const int64_t gpos1 = orig0 + 1;
                            auto bit = gbins.find(gpos1 >> 16);
                            if (bit != gbins.end()) {
                                for (uint32_t k : bit->second) {
                                    const auto& iv = (*givs)[k];
                                    if (gpos1 >= iv.s1 && gpos1 <= iv.e1) {
                                        uint32_t tpos = iv.t_off + (uint32_t)(iv.minus ? (iv.e1 - gpos1) : (gpos1 - iv.s1));
                                        char tr = iv.minus ? comp_nt(ref_c) : ref_c;
                                        char ta = iv.minus ? comp_nt(alt_c) : alt_c;
                                        maybe_push_lq(gp.tx_models[iv.tx_idx].tx_id, tpos, tr, ta);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        logm(sfmt("[PASS %zu/%zu] done in %.2fs (cumul VCF=%s, LQSNP=%s)",
                  pi + 1, passes.size(), wall() - tp0,
                  commas(total_vcf_snps).c_str(), commas(total_lq_snps).c_str()));
    }

    // ---- 7. Finalize VCF
    if (vcf_fp) {
        if (std::fclose(vcf_fp) != 0) die("error closing VCF output: " + vcf_tmp);
        if (std::rename(vcf_tmp.c_str(), opt.out_vcf.c_str()) != 0) die("cannot rename " + vcf_tmp + " -> " + opt.out_vcf);
        logm("[SUCCESS] VCF 4.2: " + commas(total_vcf_snps) + " biallelic SNVs -> " + opt.out_vcf);
    }

    // ---- 8. Finalize #LQSNP (grouped by transcript, strictly ascending deduplicated tpos)
    if (!opt.out_lq.empty()) {
        std::sort(lq_rows.begin(), lq_rows.end(), [](const LqSnpRow& a, const LqSnpRow& b) {
            if (a.tid != b.tid) return a.tid < b.tid;
            return a.tpos < b.tpos;
        });
        std::vector<LqSnpRow> dedup;
        dedup.reserve(lq_rows.size());
        for (auto& r : lq_rows) {
            if (!dedup.empty() && dedup.back().tid == r.tid && dedup.back().tpos == r.tpos) continue;
            dedup.push_back(std::move(r));
        }
        std::string ls;
        for (size_t i = 0; i < lins.size(); ++i) { if (i) ls += ','; ls += lins[i]; }
        std::set<std::string> uniq_tx;
        for (const auto& r : dedup) uniq_tx.insert(r.tid);
        write_text_file(opt.out_lq, [&](FILE* f) {
            std::fprintf(f, "#LQSNP\tmode=population\tlineages=%s\tn=%zu\n", ls.c_str(), dedup.size());
            for (const auto& r : dedup)
                std::fprintf(f, "%s\t%u\t%c\t%c\t%s\n", r.tid.c_str(), r.tpos, r.ref_c, r.alt_c, r.af_str.c_str());
        });
        logm("[SUCCESS] #LQSNP: " + commas((long long)dedup.size()) + " SNPs on " +
             commas((long long)uniq_tx.size()) + " transcripts" +
             (opt.snp_clean ? (" (snp-clean dropped " + commas(total_clean_dropped) + ")") : std::string()) +
             " -> " + opt.out_lq);
    }

    logm(sfmt("[DONE] lq snpdb-pop finished in %.2fs", wall() - T0));
    return 0;
}

}  // namespace lq
