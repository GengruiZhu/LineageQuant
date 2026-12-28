// lqcore -- lqmap / lqmapper / lqmapall (see lqmap.hpp)
#include "lqmap.hpp"

#include "sam.hpp"
#include "scan.hpp"

#include <condition_variable>
#include <deque>
#include <mutex>
#include <sys/stat.h>
#include <thread>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#elif defined(__SSE4_2__)
#include <nmmintrin.h>
#endif

namespace lq {

namespace {
struct CodeT {
    uint8_t t[256];
    CodeT() {
        for (int i = 0; i < 256; ++i) t[i] = 4;
        t['A'] = t['a'] = 0; t['C'] = t['c'] = 1; t['G'] = t['g'] = 2; t['T'] = t['t'] = 3;
    }
};
const CodeT CT;
const char DEC[5] = {'A', 'C', 'G', 'T', 'N'};

inline void put_uint(std::string& o, unsigned long long v) {
    char b[24];
    int n = 0;
    do { b[n++] = (char)('0' + v % 10); v /= 10; } while (v);
    while (n) o.push_back(b[--n]);
}
inline void put_int(std::string& o, long long v) {
    if (v < 0) { o.push_back('-'); v = -v; }
    put_uint(o, (unsigned long long)v);
}
}  // namespace

// ================================================================== index
void MapIndex::build(const std::string& fasta, int kk, int threads) {
    const double t0 = wall();
    k = kk;
    names.clear(); lens.clear(); tstart.assign(1, 0); seq.clear();
    {
        LineReader rd(fasta);
        std::string_view l;
        bool in = false;
        while (rd.next(l)) {
            if (!l.empty() && l[0] == '>') {
                if (in) { lens.push_back((long long)(seq.size() - tstart.back())); tstart.push_back(seq.size()); }
                auto w = split_ws(l.substr(1));
                names.emplace_back(w.empty() ? std::string() : std::string(w[0]));
                in = true;
                continue;
            }
            if (!in) continue;
            for (char c : l)
                if (!isspace((unsigned char)c)) seq.push_back(CT.t[(uint8_t)c]);
        }
        if (in) { lens.push_back((long long)(seq.size() - tstart.back())); tstart.push_back(seq.size()); }
    }
    if (names.empty()) die("no sequences in " + fasta);
    if (seq.size() >= 0xFFFFFFF0ull) die("transcriptome too large for lqmap (32-bit positions)");
    const size_t R = names.size();
    if (k == 0) {   // sequences only (sa)
        build_tid_lut();
        logm(sfmt("[INFO] transcripts: %s (%s bp), %.0fs", commas((long long)R).c_str(), commas((long long)seq.size()).c_str(), wall() - t0));
        return;
    }
    if (k < 12 || k > 29) die("--map-k must be 12..29");
    const uint64_t kmask = (1ULL << (2 * k)) - 1;
    b = 10;
    while (b < 28 && b < 2 * k && (1ULL << b) < seq.size() / 8) ++b;
    lowbits = 2 * k - b;
    if (lowbits > 32) { lowbits = 32; b = 2 * k - 32; }
    const size_t NB = (size_t)1 << b;
    std::vector<std::atomic<uint32_t>> cnt(NB);
    for (auto& x : cnt) x.store(0, std::memory_order_relaxed);
    auto windows = [&](size_t r, auto&& f) {
        uint64_t code = 0;
        int run = 0;
        for (uint64_t i = tstart[r]; i < tstart[r + 1]; ++i) {
            uint8_t c = seq[i];
            if (c < 4) { code = ((code << 2) | c) & kmask; ++run; }
            else run = 0;
            if (run >= k) f(code, (uint32_t)(i + 1 - k));
        }
    };
#pragma omp parallel for schedule(dynamic, 256) num_threads(threads)
    for (int64_t r = 0; r < (int64_t)R; ++r)
        windows((size_t)r, [&](uint64_t code, uint32_t) { cnt[code >> lowbits].fetch_add(1, std::memory_order_relaxed); });
    off.assign(NB + 1, 0);
    uint64_t tot = 0;
    for (size_t i = 0; i < NB; ++i) { off[i] = (uint32_t)tot; tot += cnt[i].load(std::memory_order_relaxed); }
    if (tot >= 0xFFFFFFF0ull) die("too many k-mer positions for lqmap");
    off[NB] = (uint32_t)tot;
    for (size_t i = 0; i < NB; ++i) cnt[i].store(off[i], std::memory_order_relaxed);
    low.resize(tot);
    pos.resize(tot);
    const uint64_t lmask = lowbits == 32 ? 0xFFFFFFFFull : ((1ULL << lowbits) - 1);
#pragma omp parallel for schedule(dynamic, 256) num_threads(threads)
    for (int64_t r = 0; r < (int64_t)R; ++r)
        windows((size_t)r, [&](uint64_t code, uint32_t p) {
            uint32_t s = cnt[code >> lowbits].fetch_add(1, std::memory_order_relaxed);
            low[s] = (uint32_t)(code & lmask);
            pos[s] = p;
        });
    std::vector<std::atomic<uint32_t>>().swap(cnt);
    // sort each bucket by (low, pos): deterministic whatever the fill order
#pragma omp parallel num_threads(threads)
    {
        std::vector<uint64_t> tmp;
#pragma omp for schedule(dynamic, 4096)
        for (int64_t bk = 0; bk < (int64_t)NB; ++bk) {
            const uint32_t a = off[bk], z = off[bk + 1];
            if (z - a < 2) continue;
            tmp.clear();
            for (uint32_t i = a; i < z; ++i) tmp.push_back(((uint64_t)low[i] << 32) | pos[i]);
            std::sort(tmp.begin(), tmp.end());
            for (uint32_t i = a; i < z; ++i) { low[i] = (uint32_t)(tmp[i - a] >> 32); pos[i] = (uint32_t)tmp[i - a]; }
        }
    }
    build_tid_lut();
    logm(sfmt("[INFO] lqmap index: %s transcripts, %s bp, %s %d-mer positions, %s buckets (%.1f GB), %.0fs",
              commas((long long)R).c_str(), commas((long long)seq.size()).c_str(), commas((long long)tot).c_str(), k,
              commas((long long)NB).c_str(), (seq.size() + 8.0 * tot + 4.0 * NB) / 1e9, wall() - t0));
}

namespace {
const char MX_MAGIC[8] = {'L', 'Q', 'M', 'A', 'P', 'I', 'X', '1'};
}

void MapIndex::save(const std::string& path, const std::string& sig) const {
    std::string tmp = path + sfmt(".tmp%d", (int)getpid());
    FILE* f = fopen(tmp.c_str(), "wb");
    if (!f) { logm("[WARN] cannot write the lqmap index cache " + path); return; }
    std::vector<char> buf(1 << 24);
    setvbuf(f, buf.data(), _IOFBF, buf.size());
    auto wr = [&](const void* p, size_t n) { return n == 0 || fwrite(p, 1, n, f) == n; };
    auto wv = [&](const auto& v) { uint64_t n = v.size(); return wr(&n, 8) && wr(v.data(), n * sizeof(v[0])); };
    uint64_t sl = sig.size(), nn = names.size();
    int32_t hd[3] = {k, lowbits, b};
    bool ok = wr(MX_MAGIC, 8) && wr(&sl, 8) && wr(sig.data(), sl) && wr(hd, sizeof hd) && wr(&nn, 8);
    for (auto& n : names) { uint64_t l = n.size(); ok = ok && wr(&l, 8) && wr(n.data(), l); }
    ok = ok && wv(lens) && wv(tstart) && wv(seq) && wv(off) && wv(low) && wv(pos);
    ok = (fclose(f) == 0) && ok;
    if (ok && rename(tmp.c_str(), path.c_str()) == 0) logm("[INFO] lqmap index cached: " + path);
    else { unlink(tmp.c_str()); logm("[WARN] cannot write the lqmap index cache " + path); }
}

bool MapIndex::load(const std::string& path, const std::string& sig) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    std::vector<char> buf(1 << 24);
    setvbuf(f, buf.data(), _IOFBF, buf.size());
    auto rd = [&](void* p, size_t n) { return n == 0 || fread(p, 1, n, f) == n; };
    auto rv = [&](auto& v) {
        uint64_t n = 0;
        if (!rd(&n, 8)) return false;
        v.resize(n);
        return rd(v.data(), n * sizeof(v[0]));
    };
    char mg[8];
    uint64_t sl = 0, nn = 0;
    if (!rd(mg, 8) || memcmp(mg, MX_MAGIC, 8) != 0 || !rd(&sl, 8) || sl > (1u << 20)) { fclose(f); return false; }
    std::string fsig(sl, '\0');
    int32_t hd[3] = {0, 0, 0};
    if (!rd(fsig.data(), sl) || fsig != sig || !rd(hd, sizeof hd) || !rd(&nn, 8) || nn == 0) { fclose(f); return false; }
    k = hd[0]; lowbits = hd[1]; b = hd[2];
    names.resize(nn);
    bool ok = true;
    for (uint64_t i = 0; i < nn && ok; ++i) {
        uint64_t l = 0;
        ok = rd(&l, 8) && l < (1u << 20);
        if (ok) { names[i].resize(l); ok = rd(names[i].data(), l); }
    }
    ok = ok && rv(lens) && rv(tstart) && rv(seq) && rv(off) && rv(low) && rv(pos);
    fclose(f);
    if (!ok) { names.clear(); lens.clear(); tstart.clear(); seq.clear(); off.clear(); low.clear(); pos.clear(); tid_lut.clear(); }
    else build_tid_lut();
    return ok;
}

// ================================================================== mapper
void Mapper::encode(std::string_view s, int m) {
    const size_t L = s.size();
    auto& f = q_[m][0];
    auto& r = q_[m][1];
    f.resize(L);
    r.resize(L);
    for (size_t i = 0; i < L; ++i) {
        uint8_t c = CT.t[(uint8_t)s[i]];
        f[i] = c;
        r[L - 1 - i] = c < 4 ? (uint8_t)(3 - c) : (uint8_t)4;
    }
}

#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(_M_X64))
static inline bool lqmap_has_avx2() {
    static const bool has = []() {
        __builtin_cpu_init();
        return __builtin_cpu_supports("avx2") != 0 && __builtin_cpu_supports("popcnt") != 0;
    }();
    return has;
}

__attribute__((target("avx2,popcnt")))
static bool verify_avx2_impl(const uint8_t* q, const uint8_t* r, int L, int maxmm, int nceil, int& mm, int& nm) {
    int a = 0, n = 0, amb = 0, i = 0;
    const __m256i v4 = _mm256_set1_epi8(4);
    for (; i + 32 <= L; i += 32) {
        const __m256i vx = _mm256_loadu_si256((const __m256i*)(q + i));
        const __m256i vy = _mm256_loadu_si256((const __m256i*)(r + i));
        const uint32_t ambm = (uint32_t)_mm256_movemask_epi8(_mm256_or_si256(_mm256_cmpeq_epi8(vx, v4), _mm256_cmpeq_epi8(vy, v4)));
        const uint32_t neqm = ~(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(vx, vy));
        amb += __builtin_popcount(ambm);
        n += __builtin_popcount(neqm | ambm);
        a += __builtin_popcount(neqm & ~ambm);
        if (a > maxmm || amb > nceil) return false;
    }
    const __m128i v4s = _mm_set1_epi8(4);
    for (; i + 16 <= L; i += 16) {
        const __m128i vx = _mm_loadu_si128((const __m128i*)(q + i));
        const __m128i vy = _mm_loadu_si128((const __m128i*)(r + i));
        const uint32_t ambm = (uint32_t)_mm_movemask_epi8(_mm_or_si128(_mm_cmpeq_epi8(vx, v4s), _mm_cmpeq_epi8(vy, v4s)));
        const uint32_t neqm = ((uint32_t)~_mm_movemask_epi8(_mm_cmpeq_epi8(vx, vy))) & 0xFFFFu;
        amb += __builtin_popcount(ambm);
        n += __builtin_popcount(neqm | ambm);
        a += __builtin_popcount(neqm & ~ambm);
        if (a > maxmm || amb > nceil) return false;
    }
    for (; i < L; ++i) {
        const uint8_t x = q[i], y = r[i];
        const int ab = (x == 4) | (y == 4);
        amb += ab;
        n += (x != y) | ab;
        a += (x != y) & !ab;
    }
    if (a > maxmm || amb > nceil) return false;
    mm = a;
    nm = n;
    return true;
}
#endif

// mismatches: mm = both ACGT and different (scored), nm = any difference or ambiguous base (the NM tag)
// 1.1.3: Runtime-dispatched AVX2 (32 bp/iter) + SSE4.2 (16 bp/iter) SIMD -- 100% bit-identical to scalar.
bool Mapper::verify(const uint8_t* q, int L, uint64_t g, int maxmm, int& mm, int& nm) const {
    const uint8_t* r = X_.seq.data() + g;
    const int nceil = (int)(o_.n_ceil_frac * L);
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(_M_X64))
    if (lqmap_has_avx2()) return verify_avx2_impl(q, r, L, maxmm, nceil, mm, nm);
#endif
    int a = 0, n = 0, amb = 0;
    int i = 0;
#if defined(__SSE4_2__)
    const __m128i v4 = _mm_set1_epi8(4);
    for (; i + 16 <= L; i += 16) {
        const __m128i vx = _mm_loadu_si128((const __m128i*)(q + i));
        const __m128i vy = _mm_loadu_si128((const __m128i*)(r + i));
        const uint32_t ambm = (uint32_t)_mm_movemask_epi8(_mm_or_si128(_mm_cmpeq_epi8(vx, v4), _mm_cmpeq_epi8(vy, v4)));
        const uint32_t neqm = ((uint32_t)~_mm_movemask_epi8(_mm_cmpeq_epi8(vx, vy))) & 0xFFFFu;
        amb += __builtin_popcount(ambm);
        n += __builtin_popcount(neqm | ambm);
        a += __builtin_popcount(neqm & ~ambm);
        if (a > maxmm || amb > nceil) return false;
    }
#else
    for (; i + 16 <= L; i += 16) {
        for (int j = 0; j < 16; ++j) {
            const uint8_t x = q[i + j], y = r[i + j];
            const int ab = (x == 4) | (y == 4);
            amb += ab;
            n += (x != y) | ab;
            a += (x != y) & !ab;
        }
        if (a > maxmm || amb > nceil) return false;
    }
#endif
    for (; i < L; ++i) {
        const uint8_t x = q[i], y = r[i];
        const int ab = (x == 4) | (y == 4);
        amb += ab;
        n += (x != y) | ab;
        a += (x != y) & !ab;
    }
    if (a > maxmm || amb > nceil) return false;
    mm = a;
    nm = n;
    return true;
}

// 1.1.2 (lqmapall): compact banded Levenshtein alignment (half-bandwidth = o_.max_indel <= 4)
// Aligns q[0..L) against r[0..ravail) allowing up to W insertions/deletions and free start offset within [0..min(W, ravail)).
// Produces exact SAM CIGAR (M/I/D) and NM (substitutions + indels; N treated as 0-cost for mm budget, counted in NM).
bool Mapper::verify_banded(const uint8_t* q, int L, uint64_t g, int ravail, int maxmm, int& nm_out, int& r_span, std::string& cig_out) const {
    const int W = std::min(o_.max_indel, 4);
    const int BW = 2 * W + 1;
    if (L <= 0 || ravail < std::max(1, L - W)) return false;
    const uint8_t* r = X_.seq.data() + g;
    const int INF = 1000000;
    // Small stack-allocated DP tables for reads up to 512 bp (heap fallback for longer)
    const int rows = L + 1;
    int stack_dp[2][9];
    uint8_t stack_bt[513 * 9];
    std::vector<uint8_t> heap_bt;
    uint8_t* bt = rows <= 513 ? stack_bt : (heap_bt.resize((size_t)rows * (size_t)BW), heap_bt.data());

    int* prev = stack_dp[0];
    int* cur = stack_dp[1];
    for (int d = 0; d < BW; ++d) prev[d] = INF;
    // Start at r_idx = 0 (offset d = W -> shift 0)
    prev[W] = 0;
    for (int d = W + 1; d < BW && (d - W) <= ravail; ++d) {
        prev[d] = d - W;  // deletion at start
        bt[d] = 2;
    }

    int n_amb_q = 0;
    for (int i = 0; i < L; ++i) if (q[i] == 4) ++n_amb_q;
    if (n_amb_q > (int)(o_.n_ceil_frac * L)) return false;

    for (int i = 1; i <= L; ++i) {
        int row_min = INF;
        uint8_t* btr = bt + (size_t)i * (size_t)BW;
        const uint8_t qb = q[i - 1];
        for (int b = 0; b < BW; ++b) {
            const int j = i + (b - W);  // 1-based ref index
            if (j < 0 || j > ravail) { cur[b] = INF; btr[b] = 0; continue; }
            int best = INF;
            uint8_t op = 0;
            // match/mismatch: (i-1, j-1) -> same band index b
            if (j >= 1 && prev[b] < INF) {
                const uint8_t rb = r[j - 1];
                const int cost = (qb == 4 || rb == 4) ? 0 : (qb != rb ? 1 : 0);
                best = prev[b] + cost;
                op = 0;  // M
            }
            // insertion in read: (i-1, j) -> band index b+1
            if (b + 1 < BW && prev[b + 1] + 1 < best) {
                best = prev[b + 1] + 1;
                op = 1;  // I
            }
            // deletion from ref: (i, j-1) -> band index b-1
            if (b > 0 && cur[b - 1] + 1 < best) {
                best = cur[b - 1] + 1;
                op = 2;  // D
            }
            cur[b] = best;
            btr[b] = op;
            if (best < row_min) row_min = best;
        }
        if (row_min > maxmm) return false;
        std::swap(prev, cur);
    }

    // Best end cell on row L
    int best_b = -1, best_ed = maxmm + 1;
    for (int b = 0; b < BW; ++b) {
        const int j = L + (b - W);
        if (j < 1 || j > ravail) continue;
        if (prev[b] < best_ed || (prev[b] == best_ed && std::abs(b - W) < std::abs(best_b - W))) {
            best_ed = prev[b];
            best_b = b;
        }
    }
    if (best_b < 0 || best_ed > maxmm) return false;

    r_span = L + (best_b - W);
    // Backtrack CIGAR & count true NM (including N)
    char ops[520];
    std::vector<char> heap_ops;
    int nops = 0;
    int ci = L, cb = best_b;
    int true_nm = 0;
    while (ci > 0 || cb != W) {
        const int cj = ci + (cb - W);
        const uint8_t op = bt[(size_t)ci * (size_t)BW + (size_t)cb];
        char ch = 'M';
        if (op == 0 && ci > 0 && cj > 0) {
            const uint8_t qb = q[ci - 1], rb = r[cj - 1];
            if (qb != rb || qb == 4 || rb == 4) ++true_nm;
            --ci;
            ch = 'M';
        } else if (op == 1 && ci > 0) {
            ++true_nm;
            --ci; ++cb;
            ch = 'I';
        } else if (op == 2 && cj > 0) {
            ++true_nm;
            --cb;
            ch = 'D';
        } else {
            return false;
        }
        if (nops < 520) ops[nops++] = ch;
        else {
            if (heap_ops.empty()) heap_ops.assign(ops, ops + nops);
            heap_ops.push_back(ch);
            ++nops;
        }
    }
    cig_out.clear();
    const char* opptr = heap_ops.empty() ? ops : heap_ops.data();
    for (int k = nops - 1; k >= 0;) {
        char c = opptr[k];
        int run = 0;
        while (k >= 0 && opptr[k] == c) { ++run; --k; }
        put_uint(cig_out, (unsigned)run);
        cig_out.push_back(c);
    }
    nm_out = true_nm;
    return true;
}

void Mapper::seeds(int m, int L, int maxmm, bool mm1) {
    auto& H = h_[m];
    if (!mm1) H.clear();
    const size_t had = H.size();
    const int K = X_.k;
    if (L < K) return;
    const uint64_t kmask = (1ULL << (2 * K)) - 1;
    const int low_bases = X_.lowbits / 2;
    const int high_bases = K - low_bases;
    // In mm1 mode: stride_mm1 <= low_bases/2 ensures any single-mismatch 21-mer starting at p >= high_bases
    // lands in the lowbits suffix of at least one seed and is found in ONE contiguous bucket scan (L1 cache line)!
    const int step = mm1 ? std::max(1, std::min(o_.stride, std::max(1, low_bases / 2))) : o_.stride;
    const bool perm = o_.permissive;
    const int min_ov = std::min(L, std::max(35, L / 3));

    struct SeedQ { uint64_t code; int o; };
    constexpr size_t SQ_CAP = 64;
    SeedQ sq[SQ_CAP];
    uint32_t s_ba[SQ_CAP], s_bz[SQ_CAP];
    const uint32_t* x_off = X_.off.data();
    const uint32_t* x_low = X_.low.data();
    const uint32_t* x_pos = X_.pos.data();
    const int x_lb = X_.lowbits;
    const uint64_t x_lmask = x_lb == 32 ? 0xFFFFFFFFull : ((1ULL << x_lb) - 1);

    for (int pass = 0; pass < 2; ++pass) {
        const uint32_t cap = pass == 0 ? (uint32_t)o_.max_occ : (uint32_t)o_.max_occ * 25u;
        diag_.clear();
        int skipped = 0;
        for (int sd = 0; sd < 2; ++sd) {
            const uint8_t* q = q_[m][sd].data();
            // Rolling 2-bit k-mer computation across q[0..L)
            uint64_t code = 0;
            int run = 0;
            int next_o = 0;
            const int last_o = L - K;
            if (!mm1) {
                // 1.1.3: batch seed lookups with two-stage software prefetching (overlaps DRAM misses on 1-2GB index)
                size_t sqn = 0;
                auto flush_sq = [&]() {
                    for (size_t j = 0; j < sqn; ++j) __builtin_prefetch(x_off + (sq[j].code >> x_lb), 0, 1);
                    for (size_t j = 0; j < sqn; ++j) {
                        const uint64_t bk = sq[j].code >> x_lb;
                        const uint32_t a = x_off[bk], z = x_off[bk + 1];
                        s_ba[j] = a; s_bz[j] = z;
                        if (a < z) {
                            __builtin_prefetch(x_low + a, 0, 1);
                            __builtin_prefetch(x_pos + a, 0, 1);
                        }
                    }
                    for (size_t j = 0; j < sqn; ++j) {
                        const uint32_t a = s_ba[j], z = s_bz[j];
                        if (a == z) continue;
                        const uint32_t lv = (uint32_t)(sq[j].code & x_lmask);
                        const uint32_t* p = (z - a <= 16) ? x_low + a : std::lower_bound(x_low + a, x_low + z, lv);
                        if (z - a <= 16) while (p < x_low + z && *p < lv) ++p;
                        if (p == x_low + z || *p != lv) continue;
                        const uint32_t lo = (uint32_t)(p - x_low);
                        uint32_t hi = lo + 1;
                        while (hi < z && x_low[hi] == lv) ++hi;
                        if (hi - lo > cap) { ++skipped; continue; }
                        const int o = sq[j].o;
                        if (!perm) {
                            for (uint32_t idx = lo; idx < hi; ++idx) {
                                const uint32_t g = x_pos[idx];
                                if (g >= (uint32_t)o) diag_.push_back(((uint64_t)(g - o) << 1) | (uint64_t)sd);
                            }
                        } else {
                            for (uint32_t idx = lo; idx < hi; ++idx) {
                                const uint32_t g = x_pos[idx];
                                const uint32_t t = X_.tid_of(g);
                                const int64_t st = (int64_t)g - (int64_t)X_.tstart[t] - (int64_t)o;
                                const uint64_t st_b = (uint64_t)(uint32_t)(st + (1 << 26)) & 0x0FFFFFFFull;
                                diag_.push_back(((uint64_t)t << 29) | (st_b << 1) | (uint64_t)sd);
                            }
                        }
                    }
                    sqn = 0;
                };
                for (int i = 0; i < L; ++i) {
                    const uint8_t c = q[i];
                    if (c < 4) { code = ((code << 2) | c) & kmask; ++run; }
                    else run = 0;
                    const int o = i + 1 - K;
                    if (o < 0) continue;
                    const bool want = (o == next_o) || (o == last_o);
                    if (o == next_o) next_o += step;
                    if (!want || run < K) continue;
                    sq[sqn++] = SeedQ{code, o};
                    if (sqn == SQ_CAP) flush_sq();
                }
                if (sqn) flush_sq();
            } else {
                // 1.1.3: batched two-stage prefetching for mm1=true (both in-bucket low scans and o==0 high mutations)
                size_t sqn = 0;
                uint64_t hm_codes[96];
                size_t hmn = 0;
                auto flush_mm1 = [&]() {
                    // Prefetch low-scan buckets
                    for (size_t j = 0; j < sqn; ++j) __builtin_prefetch(x_off + (sq[j].code >> x_lb), 0, 1);
                    for (size_t j = 0; j < sqn; ++j) {
                        const uint64_t bk = sq[j].code >> x_lb;
                        const uint32_t a = x_off[bk], z = x_off[bk + 1];
                        s_ba[j] = a; s_bz[j] = z;
                        if (a < z && z - a <= cap * 8u) {
                            __builtin_prefetch(x_low + a, 0, 1);
                            __builtin_prefetch(x_pos + a, 0, 1);
                        }
                    }
                    for (size_t j = 0; j < sqn; ++j) {
                        const int o = sq[j].o;
                        auto push_pos = [&](uint32_t g) {
                            if (!perm) {
                                if (g >= (uint32_t)o) diag_.push_back(((uint64_t)(g - o) << 1) | (uint64_t)sd);
                            } else {
                                const uint32_t t = X_.tid_of(g);
                                const int64_t st = (int64_t)g - (int64_t)X_.tstart[t] - (int64_t)o;
                                const uint64_t st_b = (uint64_t)(uint32_t)(st + (1 << 26)) & 0x0FFFFFFFull;
                                diag_.push_back(((uint64_t)t << 29) | (st_b << 1) | (uint64_t)sd);
                            }
                        };
                        X_.find_mm1_low(sq[j].code, cap, push_pos);
                    }
                    sqn = 0;
                    if (hmn) {
                        uint32_t ha[96], hz[96];
                        for (size_t j = 0; j < hmn; ++j) __builtin_prefetch(x_off + (hm_codes[j] >> x_lb), 0, 1);
                        for (size_t j = 0; j < hmn; ++j) {
                            const uint64_t bk = hm_codes[j] >> x_lb;
                            const uint32_t a = x_off[bk], z = x_off[bk + 1];
                            ha[j] = a; hz[j] = z;
                            if (a < z) {
                                __builtin_prefetch(x_low + a, 0, 1);
                                __builtin_prefetch(x_pos + a, 0, 1);
                            }
                        }
                        for (size_t j = 0; j < hmn; ++j) {
                            const uint32_t a = ha[j], z = hz[j];
                            if (a == z) continue;
                            const uint32_t lv = (uint32_t)(hm_codes[j] & x_lmask);
                            const uint32_t* p = (z - a <= 16) ? x_low + a : std::lower_bound(x_low + a, x_low + z, lv);
                            if (z - a <= 16) while (p < x_low + z && *p < lv) ++p;
                            if (p == x_low + z || *p != lv) continue;
                            const uint32_t lo = (uint32_t)(p - x_low);
                            uint32_t hi = lo + 1;
                            while (hi < z && x_low[hi] == lv) ++hi;
                            if (hi - lo > cap) { ++skipped; continue; }
                            if (!perm) {
                                for (uint32_t idx = lo; idx < hi; ++idx) {
                                    const uint32_t g = x_pos[idx];
                                    diag_.push_back(((uint64_t)g << 1) | (uint64_t)sd);
                                }
                            } else {
                                for (uint32_t idx = lo; idx < hi; ++idx) {
                                    const uint32_t g = x_pos[idx];
                                    const uint32_t t = X_.tid_of(g);
                                    const int64_t st = (int64_t)g - (int64_t)X_.tstart[t];
                                    const uint64_t st_b = (uint64_t)(uint32_t)(st + (1 << 26)) & 0x0FFFFFFFull;
                                    diag_.push_back(((uint64_t)t << 29) | (st_b << 1) | (uint64_t)sd);
                                }
                            }
                        }
                        hmn = 0;
                    }
                };
                for (int i = 0; i < L; ++i) {
                    const uint8_t c = q[i];
                    if (c < 4) { code = ((code << 2) | c) & kmask; ++run; }
                    else run = 0;
                    const int o = i + 1 - K;
                    if (o < 0) continue;
                    const bool want = (o == next_o) || (o == last_o);
                    if (o == next_o) next_o += step;
                    if (!want || run < K) continue;
                    sq[sqn++] = SeedQ{code, o};
                    if (o == 0) {
                        for (int j = 0; j < high_bases; ++j) {
                            const int sh = 2 * (K - 1 - j);
                            const uint64_t cur = (code >> sh) & 3;
                            for (uint64_t v = 0; v < 4; ++v) {
                                if (v == cur) continue;
                                if (hmn < 96) hm_codes[hmn++] = (code & ~(3ULL << sh)) | (v << sh);
                            }
                        }
                    }
                    if (sqn == SQ_CAP) flush_mm1();
                }
                if (sqn || hmn) flush_mm1();
            }
        }
        if (!diag_.empty() || skipped == 0) break;
    }
    std::sort(diag_.begin(), diag_.end());
    diag_.erase(std::unique(diag_.begin(), diag_.end()), diag_.end());

    if (!perm) {
        for (uint64_t d : diag_) {
            const int sd = (int)(d & 1);
            const uint64_t g0 = d >> 1;
            const uint32_t t = X_.tid_of(g0);
            if (g0 + (uint64_t)L > X_.tstart[t + 1]) continue;       // runs off the transcript end
            int mm, nm;
            if (!verify(q_[m][sd].data(), L, g0, maxmm, mm, nm)) continue;
            H.push_back({t, (int32_t)(g0 - X_.tstart[t]), (uint8_t)sd, (int16_t)mm, (int16_t)nm, 0, (int16_t)L, (int16_t)L, 0, -1, 0});
        }
    } else {
        std::string tmp_cig;
        for (uint64_t d : diag_) {
            const int sd = (int)(d & 1);
            const int64_t st = (int64_t)((d >> 1) & 0x0FFFFFFFull) - (int64_t)(1 << 26);
            const uint32_t t = (uint32_t)(d >> 29);
            const int64_t tl = X_.lens[t];
            const int q_lo = st < 0 ? (int)(-st) : 0;
            const int q_hi = (int)std::min<int64_t>(L, tl - st);
            const int ov = q_hi - q_lo;
            if (ov < min_ov) continue;
            const int r_st = (int)(st + q_lo);
            const int maxmm_ov = (int)(o_.mm_frac * ov + 1e-9);
            int mm = 0, nm = 0;
            if (verify(q_[m][sd].data() + q_lo, ov, X_.tstart[t] + (uint64_t)r_st, maxmm_ov, mm, nm)) {
                H.push_back({t, (int32_t)r_st, (uint8_t)sd, (int16_t)mm, (int16_t)nm,
                             (int16_t)q_lo, (int16_t)ov, (int16_t)ov, (uint8_t)(ov < L ? 1 : 0), -1, 0});
            } else if (!mm1 && o_.max_indel > 0) {
                // Exact seed hit failed ungapped verify -> test small indel (+/- max_indel) on overlap
                const int ravail = (int)std::min<int64_t>(tl - r_st, (int64_t)ov + o_.max_indel);
                int b_nm = 0, r_span = 0;
                // Try start shift 0 first; if indel occurred before the seed, shift r_st within [-W, +W]
                bool ok = verify_banded(q_[m][sd].data() + q_lo, ov, X_.tstart[t] + (uint64_t)r_st, ravail, maxmm_ov, b_nm, r_span, tmp_cig);
                int use_rst = r_st;
                if (!ok) {
                    const int W = std::min(o_.max_indel, 4);
                    for (int sh = 1; sh <= W && !ok; ++sh) {
                        for (int sgn : {-1, 1}) {
                            const int rs2 = r_st + sgn * sh;
                            if (rs2 < 0 || rs2 + std::max(1, ov - W) > tl) continue;
                            const int rav2 = (int)std::min<int64_t>(tl - rs2, (int64_t)ov + W);
                            if (verify_banded(q_[m][sd].data() + q_lo, ov, X_.tstart[t] + (uint64_t)rs2, rav2, maxmm_ov, b_nm, r_span, tmp_cig)) {
                                ok = true;
                                use_rst = rs2;
                                break;
                            }
                        }
                    }
                }
                if (ok) {
                    const int32_t coff = (int32_t)cig_pool_.size();
                    cig_pool_.append(tmp_cig);
                    H.push_back({t, (int32_t)use_rst, (uint8_t)sd, (int16_t)b_nm, (int16_t)b_nm,
                                 (int16_t)q_lo, (int16_t)ov, (int16_t)r_span, 2, coff, (uint16_t)tmp_cig.size()});
                }
            }
        }
    }

    if (mm1 && H.size() > had) {
        std::sort(H.begin(), H.end(), [](const Hit& a, const Hit& b) {
            return a.t != b.t ? a.t < b.t : a.st != b.st ? a.st < b.st : a.rev != b.rev ? a.rev < b.rev : a.nm < b.nm;
        });
        H.erase(std::unique(H.begin(), H.end(), [](const Hit& a, const Hit& b) { return a.t == b.t && a.st == b.st && a.rev == b.rev; }),
                H.end());
    }
}

// scan the fragment window for the other mate (ungapped), next to anchor a
void Mapper::rescue(int have, const Hit& a, int Lm, int maxmm, std::vector<Hit>& add) {
    const int other = 1 - have;
    const int La = (int)q_[have][0].size();
    const long long tl = X_.lens[a.t];
    const int sd = a.rev ? 0 : 1;           // the other mate lies on the opposite strand
    long long s0, s1;
    if (!a.rev) { s0 = a.st; s1 = (long long)a.st + o_.max_frag - Lm; }
    else { s0 = (long long)a.st + La - o_.max_frag; s1 = a.st; }
    s0 = std::max(0LL, s0);
    s1 = std::min(s1, tl - Lm);
    if (s1 < s0) return;
    const uint8_t* q = q_[other][sd].data();
    const uint64_t tbase = X_.tstart[a.t];
    int best = 1 << 30;
    size_t first = add.size();
    for (long long s = s0; s <= s1; ++s) {
        const int cur_lim = best == (1 << 30) ? maxmm : std::min(maxmm, best + o_.max_extra);
        int mm, nm;
        if (!verify(q, Lm, tbase + (uint64_t)s, cur_lim, mm, nm)) continue;
        if (nm > best + o_.max_extra) continue;
        best = std::min(best, nm);
        add.push_back({a.t, (int32_t)s, (uint8_t)sd, (int16_t)mm, (int16_t)nm, 0, (int16_t)Lm, (int16_t)Lm, 0, -1, 0});
    }
    // keep only those within best + max_extra
    size_t w = first;
    for (size_t i = first; i < add.size(); ++i) if (add[i].nm <= best + o_.max_extra) add[w++] = add[i];
    add.resize(w);
}

void Mapper::format_cigar(const Hit& h, int L, std::string& dst) const {
    if (h.kind == 0) {
        put_uint(dst, (unsigned)L);
        dst.push_back('M');
        return;
    }
    const int s_left = h.q_lo;
    const int s_right = L - (h.q_lo + h.q_len);
    if (s_left > 0) { put_uint(dst, (unsigned)s_left); dst.push_back('S'); }
    if (h.kind == 2 && h.cig_off >= 0) {
        dst.append(cig_pool_.data() + h.cig_off, h.cig_len);
    } else {
        put_uint(dst, (unsigned)h.q_len);
        dst.push_back('M');
    }
    if (s_right > 0) { put_uint(dst, (unsigned)s_right); dst.push_back('S'); }
}

void Mapper::solve_pair(const int* L, const int* maxmm, bool resc) {
    st_.pairs++;
    auto bytid = [](const Hit& a, const Hit& b) { return a.t != b.t ? a.t < b.t : a.st < b.st; };
    std::sort(h_[0].begin(), h_[0].end(), bytid);
    std::sort(h_[1].begin(), h_[1].end(), bytid);
    std::vector<PC>& pc = pc_;
    const bool perm = o_.permissive;
    auto pairup = [&]() {
        pc.clear();
        const auto &A = h_[0], &B = h_[1];
        size_t j0 = 0;
        for (size_t i = 0; i < A.size();) {
            const uint32_t t = A[i].t;
            size_t i2 = i;
            while (i2 < A.size() && A[i2].t == t) ++i2;
            while (j0 < B.size() && B[j0].t < t) ++j0;
            size_t j2 = j0;
            while (j2 < B.size() && B[j2].t == t) ++j2;
            PC best{t, 0, 0, 1 << 30, 0, 0};
            for (size_t x = i; x < i2; ++x)
                for (size_t y = j0; y < j2; ++y) {
                    const Hit &a = A[x], &bb = B[y];
                    if (a.rev == bb.rev) continue;
                    const Hit& f = a.rev ? bb : a;
                    const Hit& r = a.rev ? a : bb;
                    if (!perm) {
                        const int Lf = a.rev ? L[1] : L[0], Lr = a.rev ? L[0] : L[1];
                        if (f.st > r.st) continue;                                   // dovetail
                        const int fr = std::max(f.st + Lf, r.st + Lr) - f.st;
                        if (fr < o_.min_frag || fr > o_.max_frag) continue;
                        const int nm = a.nm + bb.nm;
                        if (nm < best.nm || (nm == best.nm && (fr < best.frag))) best = {t, (uint32_t)x, (uint32_t)y, nm, fr, 0};
                    } else {
                        const int f_start = f.st - f.q_lo;
                        const int r_start = r.st - r.q_lo;
                        if (f_start > r_start) continue;
                        const int f_end = f.st + f.r_len;
                        const int r_end = r.st + r.r_len;
                        const int fr = std::max(f_end, r_end) - std::min(f.st, r.st);
                        if (fr < o_.min_frag || fr > o_.max_frag) continue;
                        const int nm = a.nm + bb.nm;
                        if (nm < best.nm || (nm == best.nm && (fr < best.frag))) best = {t, (uint32_t)x, (uint32_t)y, nm, fr, 0};
                    }
                }
            if (best.nm < (1 << 30)) pc.push_back(best);
            i = i2;
        }
    };
    pairup();
    int best = 1 << 30;
    for (auto& p : pc) best = std::min(best, p.nm);
    // divergent fragment (no pair, or best pair at least half the mismatch budget): fast in-bucket 1-mm seeds
    if (resc && (pc.empty() || 2 * best >= maxmm[0] + maxmm[1])) {
        st_.reseeded++;
        for (int m = 0; m < 2; ++m) seeds(m, L[m], maxmm[m], true);
        std::sort(h_[0].begin(), h_[0].end(), bytid);
        std::sort(h_[1].begin(), h_[1].end(), bytid);
        pairup();
        best = 1 << 30;
        for (auto& p : pc) best = std::min(best, p.nm);
    }
    if (resc) {
        // mate rescue: a transcript where one mate aligns but no concordant pair was found can still hold a candidate
        // if that mate alone is within best pair + max_extra; scan its fragment window for the other mate
        const int lim = pc.empty() ? (1 << 30) : best + o_.max_extra;
        an_.clear();
        for (int m = 0; m < 2; ++m)
            for (size_t i = 0; i < h_[m].size(); ++i) {
                const Hit& h = h_[m][i];
                if (h.nm > lim) continue;
                bool paired = false;
                for (auto& p : pc) if (p.t == h.t) { paired = true; break; }
                if (!paired) an_.push_back({h.nm, m, i});
            }
        if (!an_.empty()) {
            std::sort(an_.begin(), an_.end(), [](const An& x, const An& y) { return x.nm != y.nm ? x.nm < y.nm : x.m != y.m ? x.m < y.m : x.i < y.i; });
            if (an_.size() > 64) an_.resize(64);
            add_[0].clear();
            add_[1].clear();
            for (auto& x : an_) {
                const Hit& h = h_[x.m][x.i];
                const int other = 1 - x.m;
                // 1.1.2: enforce exact pair NM budget `lim - h.nm` (previously ignored!) for zero-loss early abort
                const int room = lim == (1 << 30) ? maxmm[other] : std::min(maxmm[other], lim - h.nm);
                if (room < 0) continue;
                rescue(x.m, h, L[other], room, add_[other]);
            }
            bool any_add = !add_[0].empty() || !add_[1].empty();
            if (any_add) {
                for (int m = 0; m < 2; ++m) {
                    if (add_[m].empty()) continue;
                    h_[m].insert(h_[m].end(), add_[m].begin(), add_[m].end());
                    std::sort(h_[m].begin(), h_[m].end(), [](const Hit& a, const Hit& b) {
                        return a.t != b.t ? a.t < b.t : a.st != b.st ? a.st < b.st : a.rev != b.rev ? a.rev < b.rev : a.nm < b.nm;
                    });
                    h_[m].erase(std::unique(h_[m].begin(), h_[m].end(), [](const Hit& a, const Hit& b) {
                        return a.t == b.t && a.st == b.st && a.rev == b.rev; }), h_[m].end());
                }
                size_t before = pc.size();
                pairup();
                if (pc.size() > before) st_.rescued++;
                best = 1 << 30;
                for (auto& p : pc) best = std::min(best, p.nm);
            }
        }
    }

    // 1.1.2 (lqmapall): Missing-UTR boundary mate rescue.
    // Fires ONLY when no full concordant pair was found on ANY transcript, and a cleanly-aligned mate sits near a
    // transcript end where its FR partner naturally projects off the 5' or 3' end of the CDS/truncated transcript.
    if (perm && pc.empty()) {
        int bbest = 1 << 30;
        for (int m = 0; m < 2; ++m) {
            for (size_t i = 0; i < h_[m].size(); ++i) {
                const Hit& h = h_[m][i];
                const long long tl = X_.lens[h.t];
                const bool near_end = (!h.rev && (long long)h.st + o_.max_frag > tl) ||
                                      (h.rev && (long long)h.st + h.r_len < o_.max_frag);
                if (!near_end) continue;
                if (h.nm < bbest) bbest = h.nm;
                // One best boundary hit per transcript
                bool found = false;
                for (auto& p : pc) {
                    if (p.t == h.t) {
                        found = true;
                        if (h.nm < p.nm) {
                            p.nm = h.nm;
                            p.i0 = m == 0 ? (uint32_t)i : 0u;
                            p.i1 = m == 1 ? (uint32_t)i : 0u;
                            p.single_m = (uint8_t)(m + 1);
                        }
                        break;
                    }
                }
                if (!found) {
                    pc.push_back({h.t, m == 0 ? (uint32_t)i : 0u, m == 1 ? (uint32_t)i : 0u, h.nm, 0, (uint8_t)(m + 1)});
                }
            }
        }
        if (!pc.empty()) {
            best = bbest;
            st_.boundary++;
        }
    }

    // keep candidates within best + max_extra, best first (then transcript order)
    size_t w = 0;
    for (auto& p : pc) if (p.nm <= best + o_.max_extra) pc[w++] = p;
    pc.resize(w);
    std::sort(pc.begin(), pc.end(), [](const PC& a, const PC& b) { return a.nm != b.nm ? a.nm < b.nm : a.t < b.t; });
    if ((int)pc.size() > o_.max_cand) pc.resize(o_.max_cand);

    if (pc.empty()) {
        st_.conc0++;
    } else {
        (pc.size() == 1 ? st_.conc1 : st_.concm)++;
        st_.cands += (long long)pc.size();
        if (perm) {
            bool has_sc = false, has_in = false;
            for (const auto& p : pc) {
                if (p.single_m != 2) {
                    if (h_[0][p.i0].kind == 1) has_sc = true;
                    else if (h_[0][p.i0].kind == 2) has_in = true;
                }
                if (p.single_m != 1) {
                    if (h_[1][p.i1].kind == 1) has_sc = true;
                    else if (h_[1][p.i1].kind == 2) has_in = true;
                }
            }
            if (has_sc) st_.softclip++;
            if (has_in) st_.indel++;
        }
    }
}

void Mapper::emit_sam(std::string_view name, const int* L, std::string& out, std::vector<uint32_t>& ls) {
    auto seqstr = [&](int m, int sd) {
        const auto& q = q_[m][sd];
        for (uint8_t c : q) out.push_back(DEC[c]);
    };
    if (pc_.empty()) {
        for (int m = 0; m < 2; ++m) {
            ls.push_back((uint32_t)out.size());
            out.append(name);
            out.append(m == 0 ? "\t77\t*\t0\t0\t*\t*\t0\t0\t" : "\t141\t*\t0\t0\t*\t*\t0\t0\t");
            seqstr(m, 0);
            out.append("\t*\tYT:Z:UP\n");
        }
        return;
    }
    for (size_t j = 0; j < pc_.size(); ++j) {
        const PC& p = pc_[j];
        if (p.single_m != 0) {
            const int mapped_m = p.single_m - 1;
            const Hit& h = h_[mapped_m][mapped_m == 0 ? p.i0 : p.i1];
            const int flag_m = 1 | 8 | (h.rev ? 16 : 0) | (mapped_m == 0 ? 64 : 128) | (j ? 256 : 0);
            ls.push_back((uint32_t)out.size());
            out.append(name);
            out.push_back('\t'); put_uint(out, (unsigned)flag_m);
            out.push_back('\t'); out.append(X_.names[h.t]);
            out.push_back('\t'); put_uint(out, (unsigned long long)h.st + 1);
            out.append("\t255\t"); format_cigar(h, L[mapped_m], out);
            out.append("\t=\t"); put_uint(out, (unsigned long long)h.st + 1);
            out.append("\t0\t"); seqstr(mapped_m, h.rev);
            out.append("\t*\tNM:i:"); put_uint(out, (unsigned)h.nm);
            out.push_back('\n');
            if (j == 0) {
                const int unm = 1 - mapped_m;
                const int flag_u = 1 | 4 | (h.rev ? 32 : 0) | (unm == 0 ? 64 : 128);
                ls.push_back((uint32_t)out.size());
                out.append(name);
                out.push_back('\t'); put_uint(out, (unsigned)flag_u);
                out.append("\t*\t0\t0\t*\t*\t0\t0\t");
                seqstr(unm, 0);
                out.append("\t*\tYT:Z:UP\n");
            }
            continue;
        }
        const Hit* hh[2] = {&h_[0][p.i0], &h_[1][p.i1]};
        const int left = std::min(hh[0]->st, hh[1]->st);
        for (int m = 0; m < 2; ++m) {
            const Hit& h = *hh[m];
            const Hit& o = *hh[1 - m];
            int flag = 1 | 2 | (h.rev ? 16 : 0) | (o.rev ? 32 : 0) | (m == 0 ? 64 : 128) | (j ? 256 : 0);
            long long tlen = p.frag;
            if (!(h.st == left && (o.st != left || m == 0))) tlen = -tlen;
            ls.push_back((uint32_t)out.size());
            out.append(name);
            out.push_back('\t'); put_uint(out, (unsigned)flag);
            out.push_back('\t'); out.append(X_.names[h.t]);
            out.push_back('\t'); put_uint(out, (unsigned long long)h.st + 1);
            out.append("\t255\t"); format_cigar(h, L[m], out);
            out.append("\t=\t"); put_uint(out, (unsigned long long)o.st + 1);
            out.push_back('\t'); put_int(out, tlen);
            out.push_back('\t'); seqstr(m, h.rev);
            out.append("\t*\tNM:i:"); put_uint(out, (unsigned)h.nm);
            out.push_back('\n');
        }
    }
}

void Mapper::emit_direct(uint32_t qn_off, uint32_t qn_len, uint32_t r1_off, uint32_t r2_off, const int* L, ScanBatch& b) {
    const uint32_t roff_m[2] = {r1_off, r2_off};
    auto append_seq = [&](int m, int rev, uint32_t& soff, uint8_t& in_raw) {
        if (!rev) {
            // Forward strand: normalize uppercase in seqbuf ONLY if needed? Actually q_[m][0] is already ACGTN-decoded;
            // wait: raw FASTQ may contain lowercase bases, whereas SAM emit_sam upper-cased via DEC[q].
            // Write upper-cased DEC[q] into seqbuf only if lowercase/RC, or always emit from q_[m][rev] (fast memcpy/loop).
            soff = (uint32_t)b.seqbuf.size();
            const auto& q = q_[m][0];
            b.seqbuf.resize(soff + q.size());
            char* dst = b.seqbuf.data() + soff;
            for (size_t i = 0; i < q.size(); ++i) dst[i] = DEC[q[i]];
            in_raw = 0;
            (void)roff_m;
        } else {
            soff = (uint32_t)b.seqbuf.size();
            const auto& q = q_[m][1];
            b.seqbuf.resize(soff + q.size());
            char* dst = b.seqbuf.data() + soff;
            for (size_t i = 0; i < q.size(); ++i) dst[i] = DEC[q[i]];
            in_raw = 0;
        }
    };
    if (pc_.empty()) {
        for (int m = 0; m < 2; ++m) {
            DirectRec dr;
            dr.qn_off = qn_off; dr.qn_len = qn_len;
            dr.rid = NOCL;
            dr.flag = (m == 0) ? 77 : 141;
            dr.seq_off = roff_m[m]; dr.seq_len = (uint32_t)L[m]; dr.seq_in_raw = 1;
            b.drecs.push_back(dr);
        }
        return;
    }
    // Cache the forward/RC sequence offsets for this read pair (at most 4 strings total, reused across all candidates!)
    uint32_t cached_soff[2][2] = {{UINT32_MAX, UINT32_MAX}, {UINT32_MAX, UINT32_MAX}};
    uint8_t cached_inraw[2][2] = {{0, 0}, {0, 0}};
    auto get_seq = [&](int m, int rev, uint32_t& soff, uint8_t& in_raw) {
        if (cached_soff[m][rev] == UINT32_MAX) append_seq(m, rev, cached_soff[m][rev], cached_inraw[m][rev]);
        soff = cached_soff[m][rev];
        in_raw = cached_inraw[m][rev];
    };
    auto push_cig = [&](const Hit& h, int Lm, uint32_t& coff, uint32_t& clen) {
        coff = (uint32_t)b.cigbuf.size();
        format_cigar(h, Lm, b.cigbuf);
        clen = (uint32_t)b.cigbuf.size() - coff;
    };

    for (size_t j = 0; j < pc_.size(); ++j) {
        const PC& p = pc_[j];
        if (p.single_m != 0) {
            const int mapped_m = p.single_m - 1;
            const Hit& h = h_[mapped_m][mapped_m == 0 ? p.i0 : p.i1];
            DirectRec dr;
            dr.qn_off = qn_off; dr.qn_len = qn_len;
            dr.rid = h.t;
            dr.flag = 1 | 8 | (h.rev ? 16 : 0) | (mapped_m == 0 ? 64 : 128) | (j ? 256 : 0);
            dr.pos = h.st + 1;
            dr.pnext = h.st + 1;
            dr.tl = 0;
            dr.nm = h.nm;
            dr.seq_len = (uint32_t)L[mapped_m];
            get_seq(mapped_m, h.rev, dr.seq_off, dr.seq_in_raw);
            push_cig(h, L[mapped_m], dr.cig_off, dr.cig_len);
            b.drecs.push_back(dr);
            if (j == 0) {
                const int unm = 1 - mapped_m;
                DirectRec du;
                du.qn_off = qn_off; du.qn_len = qn_len;
                du.rid = NOCL;
                du.flag = 1 | 4 | (h.rev ? 32 : 0) | (unm == 0 ? 64 : 128);
                du.seq_len = (uint32_t)L[unm];
                get_seq(unm, 0, du.seq_off, du.seq_in_raw);
                b.drecs.push_back(du);
            }
            continue;
        }
        const Hit* hh[2] = {&h_[0][p.i0], &h_[1][p.i1]};
        for (int m = 0; m < 2; ++m) {
            const Hit& h = *hh[m];
            const Hit& o = *hh[1 - m];
            DirectRec dr;
            dr.qn_off = qn_off; dr.qn_len = qn_len;
            dr.rid = h.t;
            dr.flag = 1 | 2 | (h.rev ? 16 : 0) | (o.rev ? 32 : 0) | (m == 0 ? 64 : 128) | (j ? 256 : 0);
            dr.pos = h.st + 1;
            dr.pnext = o.st + 1;
            dr.tl = p.frag;
            dr.nm = h.nm;
            dr.seq_len = (uint32_t)L[m];
            get_seq(m, h.rev, dr.seq_off, dr.seq_in_raw);
            push_cig(h, L[m], dr.cig_off, dr.cig_len);
            b.drecs.push_back(dr);
        }
    }
}

void Mapper::map_pair(std::string_view name, std::string_view r1, std::string_view r2, std::string& out, std::vector<uint32_t>& ls) {
    cig_pool_.clear();
    encode(r1, 0);
    encode(r2, 1);
    const int L[2] = {(int)r1.size(), (int)r2.size()};
    const int maxmm[2] = {(int)(o_.mm_frac * L[0] + 1e-9), (int)(o_.mm_frac * L[1] + 1e-9)};
    for (int m = 0; m < 2; ++m) seeds(m, L[m], maxmm[m]);
    solve_pair(L, maxmm, o_.rescue);
    emit_sam(name, L, out, ls);
}

void Mapper::map_pair_direct(uint32_t qn_off, uint32_t qn_len,
                             uint32_t r1_off, std::string_view r1,
                             uint32_t r2_off, std::string_view r2,
                             ScanBatch& b) {
    cig_pool_.clear();
    encode(r1, 0);
    encode(r2, 1);
    const int L[2] = {(int)r1.size(), (int)r2.size()};
    const int maxmm[2] = {(int)(o_.mm_frac * L[0] + 1e-9), (int)(o_.mm_frac * L[1] + 1e-9)};
    for (int m = 0; m < 2; ++m) seeds(m, L[m], maxmm[m]);
    solve_pair(L, maxmm, o_.rescue);
    emit_direct(qn_off, qn_len, r1_off, r2_off, L, b);
}

void Mapper::map_hits(std::string_view name, std::string_view r1, std::string_view r2,
                      const std::vector<std::array<int64_t, 3>>* given, std::string& out, std::vector<uint32_t>& ls) {
    cig_pool_.clear();
    encode(r1, 0);
    encode(r2, 1);
    const int L[2] = {(int)r1.size(), (int)r2.size()};
    const int maxmm[2] = {(int)(o_.mm_frac * L[0] + 1e-9), (int)(o_.mm_frac * L[1] + 1e-9)};
    for (int m = 0; m < 2; ++m) {
        auto& H = h_[m];
        H.clear();
        for (auto& x : given[m]) {          // (transcript, 0-based start, reverse)
            const uint32_t t = (uint32_t)x[0];
            const int64_t s = x[1];
            if (s < 0 || s + L[m] > X_.lens[t]) continue;
            int mm, nm;
            if (!verify(q_[m][x[2] ? 1 : 0].data(), L[m], X_.tstart[t] + (uint64_t)s, maxmm[m], mm, nm)) continue;
            H.push_back({t, (int32_t)s, (uint8_t)(x[2] ? 1 : 0), (int16_t)mm, (int16_t)nm, 0, (int16_t)L[m], (int16_t)L[m], 0, -1, 0});
        }
        std::sort(H.begin(), H.end(), [](const Hit& a, const Hit& b) {
            return a.t != b.t ? a.t < b.t : a.st != b.st ? a.st < b.st : a.rev < b.rev;
        });
        H.erase(std::unique(H.begin(), H.end(), [](const Hit& a, const Hit& b) { return a.t == b.t && a.st == b.st && a.rev == b.rev; }),
                H.end());
    }
    solve_pair(L, maxmm, false);
    emit_sam(name, L, out, ls);
}

// ================================================================== FASTQ pairs -> batches
namespace {
struct RecBlock {
    std::string data;                 // name\0seq\0 per record
    std::vector<uint32_t> off;        // name start, seq start per record (+ end)
    size_t n() const { return off.size() / 2; }
};

class FqStream {
public:
    FqStream(const std::string& path, size_t per) : path_(path), per_(per) {}
    void run() {
        LineReader rd(path_);
        std::string_view l;
        auto b = std::make_unique<RecBlock>();
        long long li = 0;
        while (rd.next(l)) {
            int m = (int)(li++ % 4);
            if (m == 0) {
                // 1.1.3: zero-allocation first-token extraction (eliminates 40M+ vector allocs per sample)
                const size_t nlen = l.size();
                size_t p0 = nlen ? 1 : 0;
                while (p0 < nlen && isspace((unsigned char)l[p0])) ++p0;
                size_t p1 = p0;
                while (p1 < nlen && !isspace((unsigned char)l[p1])) ++p1;
                std::string_view nm = l.substr(p0, p1 - p0);
                if (nm.size() > 2 && nm[nm.size() - 2] == '/' && (nm.back() == '1' || nm.back() == '2')) nm.remove_suffix(2);
                b->off.push_back((uint32_t)b->data.size());
                b->data.append(nm);
                b->data.push_back('\0');
            } else if (m == 1) {
                b->off.push_back((uint32_t)b->data.size());
                size_t s = 0, e = l.size();
                while (s < e && isspace((unsigned char)l[s])) ++s;
                while (e > s && isspace((unsigned char)l[e - 1])) --e;
                b->data.append(l.substr(s, e - s));
                b->data.push_back('\0');
            } else if (m == 3 && b->n() >= per_) {
                if (!put(std::move(b))) break;
                b = std::make_unique<RecBlock>();
            }
        }
        if (b) {
            if (li % 4 == 1) b->off.pop_back();                                   // drop a truncated last record
            else if (li % 4 == 2 || li % 4 == 3) { b->off.pop_back(); b->off.pop_back(); }
            if (b->n()) put(std::move(b));
        }
        std::lock_guard<std::mutex> g(mu_);
        done_ = true;
        cv_.notify_all();
    }
    std::unique_ptr<RecBlock> take() {
        std::unique_lock<std::mutex> g(mu_);
        cv_.wait(g, [&] { return !q_.empty() || done_; });
        if (q_.empty()) return nullptr;
        auto b = std::move(q_.front());
        q_.pop_front();
        cv_.notify_all();
        return b;
    }
    void stop() { std::lock_guard<std::mutex> g(mu_); stop_ = true; cv_.notify_all(); }

private:
    std::string path_;
    size_t per_;
    std::deque<std::unique_ptr<RecBlock>> q_;
    std::mutex mu_;
    std::condition_variable cv_;
    bool done_ = false, stop_ = false;
    bool put(std::unique_ptr<RecBlock> b) {
        std::unique_lock<std::mutex> g(mu_);
        cv_.wait(g, [&] { return q_.size() < 6 || stop_; });
        if (stop_) return false;
        q_.push_back(std::move(b));
        cv_.notify_all();
        return true;
    }
};
}  // namespace

// reads R1/R2 (two decompression threads) and emits batches of read pairs (raw = name\0r1\0r2\0)
long long produce_pairs(const std::string& r1, const std::string& r2, int chunk_i, int chunk_n, long long block,
                        size_t per_batch, const ScanEmit& emit) {
    const size_t PER = 65536;
    FqStream A(r1, PER), B(r2, PER);
    std::thread ta([&] { A.run(); }), tb([&] { B.run(); });
    std::unique_ptr<RecBlock> a, b;
    size_t ia = 0, ib = 0;
    long long pidx = 0, kept = 0;
    bool mismatch = false;
    auto batch = std::make_unique<ScanBatch>();
    for (;;) {
        if (!a || ia >= a->n()) { a = A.take(); ia = 0; }
        if (!b || ib >= b->n()) { b = B.take(); ib = 0; }
        if (!a || !b) { mismatch = (bool)a != (bool)b; break; }
        const size_t n = std::min(a->n() - ia, b->n() - ib);
        for (size_t i = 0; i < n; ++i, ++ia, ++ib, ++pidx) {
            if (chunk_n > 1 && (pidx / block) % chunk_n != chunk_i - 1) continue;
            const char* na = a->data.data() + a->off[2 * ia];
            const char* sa = a->data.data() + a->off[2 * ia + 1];
            const char* sb = b->data.data() + b->off[2 * ib + 1];
            batch->roff.push_back((uint32_t)batch->raw.size());
            batch->raw.append(na); batch->raw.push_back('\0');
            batch->raw.append(sa); batch->raw.push_back('\0');
            batch->raw.append(sb); batch->raw.push_back('\0');
            ++kept;
            if (batch->roff.size() >= per_batch) {
                batch->roff.push_back((uint32_t)batch->raw.size());
                emit(std::move(batch));
                batch = std::make_unique<ScanBatch>();
            }
        }
    }
    if (!batch->roff.empty()) { batch->roff.push_back((uint32_t)batch->raw.size()); emit(std::move(batch)); }
    A.stop(); B.stop();
    while (A.take()) {}
    while (B.take()) {}
    ta.join(); tb.join();
    if (mismatch) die("R1 and R2 contain different numbers of reads");
    return kept;
}

void map_batch(Mapper& mp, ScanBatch& b) {
    b.data.clear(); b.ls.clear(); b.fs.clear();
    const size_t n = b.roff.empty() ? 0 : b.roff.size() - 1;
    b.data.reserve(n * 1500);
    for (size_t i = 0; i < n; ++i) {
        const char* p = b.raw.data() + b.roff[i];
        std::string_view nm(p);
        std::string_view s1(p + nm.size() + 1);
        std::string_view s2(p + nm.size() + 1 + s1.size() + 1);
        b.fs.push_back((uint32_t)b.ls.size());
        mp.map_pair(nm, s1, s2, b.data, b.ls);
    }
    b.ls.push_back((uint32_t)b.data.size());
    b.fs.push_back((uint32_t)(b.ls.size() - 1));
    std::string().swap(b.raw);
}

void map_batch_direct(Mapper& mp, ScanBatch& b) {
    b.drecs.clear(); b.rfs.clear(); b.seqbuf.clear(); b.cigbuf.clear();
    const size_t n = b.roff.empty() ? 0 : b.roff.size() - 1;
    b.drecs.reserve(n * 4);
    b.rfs.reserve(n + 1);
    b.seqbuf.reserve(n * 320);
    b.cigbuf.reserve(n * 24);
    for (size_t i = 0; i < n; ++i) {
        const uint32_t base = b.roff[i];
        const char* p = b.raw.data() + base;
        std::string_view nm(p);
        const uint32_t r1_off = base + (uint32_t)nm.size() + 1u;
        std::string_view s1(b.raw.data() + r1_off);
        const uint32_t r2_off = r1_off + (uint32_t)s1.size() + 1u;
        std::string_view s2(b.raw.data() + r2_off);
        b.rfs.push_back((uint32_t)b.drecs.size());
        mp.map_pair_direct(base, (uint32_t)nm.size(), r1_off, s1, r2_off, s2, b);
    }
    b.rfs.push_back((uint32_t)b.drecs.size());
    // Note: keep b.raw alive until scan_batches finishes this batch (qname & unmapped seq reference b.raw)
}

void log_map_stats(const MapStats& s, const char* who) {
    const long long n = s.pairs.load(), c0 = s.conc0.load(), c1 = s.conc1.load(), cm = s.concm.load();
    auto pc = [&](long long x) { return n ? 100.0 * (double)x / (double)n : 0.0; };
    std::string extra;
    const long long sc = s.softclip.load(), ind = s.indel.load(), bnd = s.boundary.load();
    if (sc || ind || bnd) {
        extra = sfmt(" | lqmapall extras: overhang-clipped %s, indel %s, boundary-rescued %s",
                     commas(sc).c_str(), commas(ind).c_str(), commas(bnd).c_str());
    }
    logm(sfmt("[INFO] %s: %s pairs; concordant 0 times %s (%.2f%%), exactly 1 time %s (%.2f%%), >1 times %s (%.2f%%); "
              "overall %.2f%%; %.2f candidates per aligned pair; re-seeded %s, rescued %s%s", who, commas(n).c_str(), commas(c0).c_str(), pc(c0),
              commas(c1).c_str(), pc(c1), commas(cm).c_str(), pc(cm), pc(c1 + cm),
              (c1 + cm) ? (double)s.cands.load() / (double)(c1 + cm) : 0.0, commas(s.reseeded.load()).c_str(), commas(s.rescued.load()).c_str(),
              extra.c_str()));
}

MapOpts map_opts_from(const Opts& a) {
    MapOpts m;
    m.stride = std::max(1, a.map_stride);
    m.max_extra = a.map_max_extra;
    m.max_occ = a.map_max_occ;
    m.max_cand = a.map_max_cand;
    m.max_frag = a.map_max_frag;
    m.mm_frac = a.map_mm_frac;
    m.rescue = !a.map_no_rescue;
    m.permissive = is_lqmap_all(a.aligner);
    return m;
}

void load_map_index(MapIndex& X, const Opts& a, int k, int threads) {
    if (a.fasta.empty()) die("--aligner " + a.aligner + " needs --fasta (the transcriptome)");
    struct stat st;
    if (stat(a.fasta.c_str(), &st) != 0) die("cannot stat " + a.fasta);
    const std::string sig = "k=" + std::to_string(k) + "|" + a.fasta + "|" + std::to_string((long long)st.st_size) + "|" +
                            std::to_string((long long)st.st_mtime);
    X.k = k;
    const double t0 = wall();
    if (k > 0 && !a.map_cache.empty() && X.load(a.map_cache, sig)) {
        logm(sfmt("[INFO] lqmap index loaded from %s: %s transcripts, %s positions (%.0fs)", a.map_cache.c_str(),
                  commas((long long)X.names.size()).c_str(), commas((long long)X.pos.size()).c_str(), wall() - t0));
        return;
    }
    X.build(a.fasta, k, threads);
    if (k > 0 && !a.map_cache.empty()) X.save(a.map_cache, sig);
}

// ================================================================== sa: Salmon selective-alignment records -> LQ candidates
void sa_batch(Mapper& mp, const std::unordered_map<std::string, uint32_t>& name2t, ScanBatch& b, SaStats& st) {
    std::string out;
    std::vector<uint32_t> ls, fs;
    out.reserve(b.data.size());
    std::vector<std::array<int64_t, 3>> given[2];
    std::string seq[2], tmp;
    auto rcs = [](std::string_view s, std::string& o) {
        o.resize(s.size());
        for (size_t i = 0; i < s.size(); ++i) {
            char c = s[s.size() - 1 - i];
            switch (c) {
                case 'A': case 'a': c = 'T'; break;
                case 'C': case 'c': c = 'G'; break;
                case 'G': case 'g': c = 'C'; break;
                case 'T': case 't': c = 'A'; break;
                default: c = 'N';
            }
            o[i] = c;
        }
    };
    const size_t nf = b.fs.empty() ? 0 : b.fs.size() - 1;
    for (size_t f = 0; f < nf; ++f) {
        given[0].clear(); given[1].clear();
        seq[0].clear(); seq[1].clear();
        std::string_view qn;
        for (uint32_t li = b.fs[f]; li < b.fs[f + 1]; ++li) {
            std::string_view l(b.data.data() + b.ls[li], b.ls[li + 1] - b.ls[li] - 1);
            Rec r;
            if (!parse_sam(l, r)) die("malformed SAM line from salmon: " + std::string(l.substr(0, 200)));
            st.recs++;
            qn = r.qname;
            const int m = (r.flag & 0x80) ? 1 : 0;
            const bool rev = (r.flag & 16) != 0;
            if (r.seq != "*" && seq[m].empty()) {
                if (rev) { rcs(r.seq, tmp); seq[m] = tmp; }
                else seq[m].assign(r.seq);
            }
            if (r.flag & 4) continue;
            auto it = name2t.find(std::string(r.rname));
            if (it == name2t.end()) { st.unknown_ref++; continue; }
            given[m].push_back({(int64_t)it->second, (int64_t)r.pos - 1, rev ? 1 : 0});
        }
        if (qn.size() > 2 && qn[qn.size() - 2] == '/' && (qn.back() == '1' || qn.back() == '2')) qn.remove_suffix(2);
        st.frags++;
        if (seq[0].empty() || seq[1].empty()) { st.no_seq++; continue; }
        fs.push_back((uint32_t)ls.size());
        mp.map_hits(qn, seq[0], seq[1], given, out, ls);
    }
    ls.push_back((uint32_t)out.size());
    fs.push_back((uint32_t)(ls.size() - 1));
    b.data.swap(out);
    b.ls.swap(ls);
    b.fs.swap(fs);
}

// ================================================================== lqcore map: SAM to stdout (inspection, tests)
int map_main(int argc, char** argv) {
    Opts a = parse_opts(argc, argv, [] {
        std::fprintf(stderr, "usage: lq map --fasta TX.fa --r1 R1 --r2 R2 [--aligner lqmapper|lqmap|lqmapall] [--threads N]\n"
                             "        [--map-k 21] [--map-stride 8] [--map-max-extra 3] [--map-max-occ 4000]\n"
                             "        [--map-max-frag 1000] [--map-mm-frac 0.1] [--map-no-rescue] [--map-cache FILE] > out.sam\n");
    });
    if (!is_builtin_lqmap(a.aligner)) a.aligner = "lqmapper";
    if (a.r1.empty() || a.r2.empty()) die("--r1 and --r2 are required");
    // SAM goes to the original stdout, log lines (logm prints to stdout) to stderr
    int samfd = dup(1);
    if (samfd < 0 || dup2(2, 1) < 0) die("cannot set up output");
    FILE* so = fdopen(samfd, "w");
    if (!so) die("cannot open SAM output");
    const int T = std::max(1, a.threads);
#ifdef _OPENMP
    omp_set_num_threads(T);
#endif
    MapIndex X;
    load_map_index(X, a, a.map_k, T);
    MapOpts mo = map_opts_from(a);
    MapStats st;
    std::vector<std::unique_ptr<Mapper>> mps;
    for (int i = 0; i < T; ++i) mps.emplace_back(new Mapper(X, mo, st));
    std::vector<char> obuf(1 << 24);
    setvbuf(so, obuf.data(), _IOFBF, obuf.size());
    std::fprintf(so, "@HD\tVN:1.0\tSO:unsorted\n");
    for (size_t i = 0; i < X.names.size(); ++i) std::fprintf(so, "@SQ\tSN:%s\tLN:%lld\n", X.names[i].c_str(), X.lens[i]);
    std::fprintf(so, "@PG\tID:%s\tPN:lq map\n", a.aligner.c_str());
    std::vector<std::unique_ptr<ScanBatch>> pend;
    auto flush = [&]() {
        const int n = (int)pend.size();
#pragma omp parallel for schedule(dynamic, 1) num_threads(T)
        for (int i = 0; i < n; ++i) {
#ifdef _OPENMP
            map_batch(*mps[omp_get_thread_num()], *pend[i]);
#else
            map_batch(*mps[0], *pend[i]);
#endif
        }
        for (auto& b : pend)
            if (fwrite(b->data.data(), 1, b->data.size(), so) != b->data.size()) die("error writing SAM");
        pend.clear();
    };
    produce_pairs(a.r1, a.r2, a.chunk_i, a.chunk_n, a.block_pairs, 4096, [&](std::unique_ptr<ScanBatch> b) {
        pend.push_back(std::move(b));
        if ((int)pend.size() >= 2 * T) flush();
    });
    flush();
    if (fclose(so) != 0) die("error writing SAM");
    log_map_stats(st, a.aligner.c_str());
    return 0;
}

}  // namespace lq
