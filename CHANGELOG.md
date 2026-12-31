# Changelog

All notable changes to LineageQuant are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [1.2.0] — 2026-12-31

### Changed
- **Zero-external-dependency default aligner (`--aligner lqmapper`)**:
  - Switched the default aligner of `lq run` and `lq quant` from external `bowtie2` to the built-in strict ungapped aligner `lqmapper` (`lqmap` alias), making pure short-read quantification and native population SNP calling (`lq snpdb-pop`) require **zero external bioinformatics tools**.
  - Backwards compatibility preserved: passing `-x BT2_INDEX` to `lq quant` without `--aligner` auto-selects `bowtie2`; passing `--salmon-index` auto-selects `sa`; setting `LQ_COMPAT_100=1` restores `bowtie2`, `--em-accel none`, `--max-iter 5000`, full `theta` k-mer scan, and legacy `--lr-mode prior` for byte-for-byte 1.0.0 parity.
- **Automatic `theta --skip-scan` when `--theta-prior-kmer == 0.0`**:
  - Added `--skip-scan` to `lq theta` (emits exact uniform `1/k` initial Theta while still incorporating `--longread_prior` if provided) and automatic empty-cluster skipping when no cluster targets exist.
  - `lq run` enables `--skip-scan` automatically when `--theta-prior-kmer` is `0.0` (the default), avoiding redundant 21-mer FASTQ scans whose output is unused by EM; pass `--kmer-theta` (or `LQ_COMPAT_100=1`) to force the full k-mer scan.

### Added
- **Joint two-modality LR+SR equivalence-class EM (`src/v120_joint_boot.cpp`, `src/v120_joint_boot.hpp`)**:
  - `lq lrcount --ec-out LongRead_ECs.tsv` exports molecule-deduplicated long-read equivalence classes in `#LQ_LREC_V1` format (invoked automatically by `lq run --longread`).
  - `lq run`, `lq quant`, and `lq em` accept `--lr-ec FILE`, `--lr-mode joint|joint-global|prior` (default `joint`), and `--lr-weight X` (default `1.0`).
  - `joint` (cluster-profiled joint likelihood) decouples short-read effective-length bias from long-read length invariance, stays immune to cross-gene PacBio/Illumina capture bias, and resolves tied multi-copy classes bidirectionally using a monotone MM/SQUAREM-CC solver.
- **Deterministic equivalence-class Poisson bootstrap & 4-tier cluster identifiability (`--bootstrap N`)**:
  - Available in `lq run`, `lq quant`, and `lq em` via `--bootstrap N` (default `0`), `--boot-seed S` (default `42`), `--uncertainty-out FILE`, and `--ident-out FILE`.
  - Resamples SR (and LR when in joint mode) equivalence-class counts via Poisson draws with randomized initializations to expose non-identifiable flat likelihood ridges and symmetric Dirichlet(1,…,1) unpooling of identical-sequence copies.
  - Emits `<sample>.uncertainty.tsv` (per-target bootstrap mean, SD, 5%/95% CI, dominant probability, unique fragment fraction, identical pool size) and `<sample>.identifiability.tsv` (per-cluster copy/lineage bootstrap TVD, dominant stability, identifiability score, and tier: `High`, `Moderate`, `Lineage_Only`, `Low`, `NoData`). Bit-exact across thread counts (`-t 1 == -t N`).
- **Mismatch-aware missing-copy injection (`--unassembled-nm-credit N`, default `2`)**:
  - Enhances `--unassembled-copies` (`1c`): when a cluster is missing a lineage and a fragment carries strong lineage support (`>= --specific-thresh`) with reference mismatches (`best_nm >= 1`), the injected `<cluster>|unassembled_<LINEAGE>` candidate receives up to `N` mismatch credits (`0` restores 1.1.1 behavior), recovering reads from absent divergent lineages without increasing intact-reference false positives.
- **New automated test suite**: `tests/v120_bootstrap_and_jointlr_selftest.sh` covering `#LQ_LREC_V1`, thread determinism, 4-tier identifiability, length-asymmetry & capture-bias immunity of Joint LR+SR EM, and mismatch-aware `1c`.

### Fixed
- **Hardened `SQUAREM-CC` convergence (`src/model.cpp`)**:
  - Aligned connected-component stopping tolerance (`norm_tol`) with `--tol`, relaxed the monotone acceptance slack (`comp_inc`) so SQUAREM extrapolation steps are not needlessly rejected on noisy log-likelihood plateaus, tracked low-count zero-isoform decay (`0.01 < nw <= 1.0` for `fe < 2000`) so truly unexpressed isoforms decay cleanly below `0.01` reads, and added a post-loop verified fallback guard when exiting on a tentative extrapolation step.

## [1.1.3] — 2026-12-25

### Performance (Core-Level Optimizations — 100% Bit-Exact to 1.1.2)
- **Runtime-dispatched AVX2 (32 bp/iter) + SSE4.2 (16 bp/iter) SIMD** in both `lqmap` (`Mapper::verify`) and `lq snpdb-pop` (`align_one_read`):
  - Single portable binary (default `-msse4.2 -mpopcnt`, including `--static` builds) automatically detects CPU `avx2 + popcnt` support at runtime via `__builtin_cpu_supports("avx2")` and dispatches 256-bit AVX2 vector loops on modern servers (AMD EPYC / Intel Xeon) while seamlessly falling back to 128-bit SSE4.2 on older nodes.
- **Native population SNP caller (`lq snpdb-pop`, `src/popcall.cpp`) core overhaul**:
  - Exact SIMD full-length verification fast-path (provably bit-identical to Kadane local alignment via forward/backward mismatch-gap optimality check), falling back to scalar Kadane only for overhangs, ambiguous bases, or clustered mismatches.
  - Zero-allocation fixed stack ring buffer in `extract_minimizers` (eliminates tens of millions of per-read `std::deque` heap allocations).
  - 64-bit packed `(rev, gdiag, gpos)` diagonal voting with deferred `sid_of()` resolution (skips binary search on singleton hits, cutting transcript/contig lookups 10×–30×) and thread-local reusable candidate buffers.
  - Lazy reverse-complement encoding (skips reverse-complement construction for unmapped/intronic WGS reads in `--mode cds`).
  - Two-stage software prefetching (`__builtin_prefetch`) across `ChunkIndex::off` and `keys`/`vals` with linear small-bucket scans.
  - Asynchronous dual-thread FASTQ decompression (`R1` and `R2` decompressed concurrently into flat zero-allocation chunks) overlapping I/O with OpenMP alignment, linear $O(L)$ direct emit for non-overlapping mate pairs, and lock-free deterministic parallel striped pileup merge & sample rollup.
- **Core lineage scoring (`src/lineage.cpp`, `src/lineage.hpp`) zero-allocation + MLP prefetch overhaul**:
  - Eliminated all per-fragment heap allocations in `LineageEngine::eval`, `snp_eval`, and `entropy_np` (reusable flat `LinScratch` candidate pool, stack `double[8]` buffers, 256-byte `BCODE` lookup table, and direct integer status-class dispatch when `--pvals-out` is not requested).
  - Batched two-stage software prefetching (`off` -> `h`/`mask`) in `LineageEngine::kmer_eval` to hide DRAM latency on large polyploid `MarkerIndex` tables.
- **Connected-component independent SQUAREM EM (`SQUAREM-CC`, `src/model.cpp`)**:
  - Decomposes the target–equivalence-class bipartite graph into mathematically independent connected components via Union-Find: normal components (`<= 50,000` classes) run a fused single-pass E+M SQUAREM loop entirely inside CPU L1/L2 cache with zero synchronization barriers and per-component early stopping (preventing a few slow components from forcing tens of thousands of converged clusters to run thousands of extra passes); any giant component (`> 50,000` classes) runs parallelized across all threads. Deterministic across thread counts (`-t 1 == -t N`), reaching the exact same global multinomial maximum likelihood (`LQ_COMPAT_100=1` and `LQ_GLOBAL_EM=1` retain the legacy global loop).
- **Built-in aligner (`src/lqmap.cpp`, `src/lqmap.hpp`)**:
  - Runtime-dispatched AVX2 `Mapper::verify`, O(1) 1,024-bp bucket lookup table for `MapIndex::tid_of` (replacing 19-step binary searches on large polyploid transcriptomes; transient in memory, keeping `.bin` index cache format 100% compatible), two-stage software prefetching in both `!mm1` and `mm1` `Mapper::seeds`, and zero-allocation FASTQ header parsing in `FqStream::run()`.

### Documentation
- Clarified recommended usage boundary for `--aligner lqmapall`: keep default strict `--aligner lqmapper` on high-ploidy multi-copy transcriptomes; reserve `lqmapall` for draft/CDS-only/UTR-incomplete references where overhang/indel rescue is specifically needed.

## [1.1.2] — 2026-12-07

### Added
- **Native C++17 population SNP caller & database builder (`lq snpdb-pop`, `src/popcall.cpp`)**:
  - Pure C++17 + OpenMP + `zlib` — zero external tool dependencies (`minimap2`/`samtools`/`bcftools`/`GATK` not required) and zero intermediate BAM files; bit-for-bit deterministic across thread counts (`-t 1` vs `-t N`).
  - **Default `--mode cds`**: fast CDS/transcriptome-targeted canonical minimizer pre-filter + overhang-aware Kadane local alignment (soft-clips exon-intron junctions of WGS reads crossing CDS boundaries and trims `--edge-trim 3` bp on soft-clipped ends) + multi-subgenome single-pass alignment (`--ref R3:R3.fa --ref R4:R4.fa ...`, or `--ref genome.fa --gff3 ref.gff3`). Emits `#LQSNP` (`--out`) and/or VCF 4.2 (`--vcf-out`), with optional `--snp-clean --ancestry FILE` and `--max-reads N` depth balancing.
  - **Full `--mode genome`**: chunked whole-genome calling (`--chunk-mb 64` default, bounded memory on large polyploid genomes), calling across coding and non-coding / intronic / intergenic / regulatory regions, with optional `--bed` target mask, standard VCF 4.2 output (pooled per-lineage `GT:DP:AD:NC` or individual `--per-sample-vcf` `GT:DP:AD`), and optional `--gff3` projection to `#LQSNP` (with minus-strand `REF/ALT` complementation).
  - Integrated into `lq run` via `--pop-samples MANIFEST.tsv` (alongside `--snp-clean`, `--snp-clean-diff`, `--no-snp-tie-guard`).
- **Directional population SNP cleaning (`--snp-clean`, `--snp-clean-diff 0.2`)** in `lq quant`, `lq run`, `lq snpdb-vcf`, and `lq snpdb-pop`:
  - Population-SNP counterpart to `--marker-clean`: drops `0.5`-fallback rows and directional ILS/contradictory sites where `AF_other - AF_own < diff` against `-a ancestry.tsv`.
- **Built-in cross-lineage `min_nm` tie immunity (`snp_tie_guard = true`, disable with `--no-snp-tie-guard` or `LQ_COMPAT_100=1`)** in `src/lineage.cpp`:
  - Suppresses population-SNP scoring when a fragment ties at `min_nm` across multiple lineages (preventing asymmetric SNP bias in conserved homoeologous regions), while preserving full SNP rescue when a lineage copy is missing or has strictly worse alignment.
- **Dual built-in aligner modes sharing the same `lqmap.k21.bin` index cache (`--aligner lqmapper|lqmap|lqmapall`)**:
  - **`lqmapper`** (with **`lqmap`** retained as a 100% backwards-compatible alias): strict end-to-end ungapped mode matching LineageQuant's RSEM/bowtie2 semantics and exhaustive ungapped search (`tests/compare_map.sh`).
  - **`lqmapall`**: permissive mode for draft / CDS-only / UTR-incomplete annotations and divergent/heterozygous cultivars:
    1. Terminal overhang soft-clipping at transcript 5'/3' ends (`overlap >= min(L, max(35, L/3))`, emitting exact `S` CIGARs);
    2. Banded small-indel verification (`±3 bp`, edit distance `<= floor(mm_frac * ov)`, emitting exact `I`/`D` CIGARs and counting indels into `NM`);
    3. Missing-UTR boundary mate rescue (fires only when no full concordant pair exists and a cleanly aligned mate projects its FR partner past a transcript end; leaves FLD and GC histograms untouched).
  - Both modes work across `lq run`, `lq quant`, `lq map`, `--lineage-rescue`, `--calibrate-lineage`, and `--unassembled-copies`.
- **New automated test suites**: `tests/lqmap_v112_selftest_and_bench.sh` and `tests/popsnp_v112_selftest.sh`.

### Fixed
- **`lq snpdb-vcf` minus-strand `REF/ALT` base complementation** (`src/prep.cpp`):
  - Fixed a bug in 1.0.0–1.1.1 where VCF bases on the genomic `+` strand were copied verbatim onto `-`-strand transcripts. Now complements `REF`/`ALT` by default (`--no-strand-flip` or `LQ_COMPAT_100=1` restores legacy behavior).
  - Added `--feature auto|cds|exon|both` (default `auto`: `CDS` per transcript when present, else `exon`; `both` under `LQ_COMPAT_100=1`) and `--no-half-fallback`.

### Performance
- **SSE4.2 SIMD `Mapper::verify()`**: 16 bp/iteration vectorized comparison with early-abort (bit-for-bit identical to scalar).
- **In-bucket L1-cache-line 1-mismatch reseed (`MapIndex::find_mm1_low`) + rolling 2-bit k-mer extraction**: replaces per-base random binary searches in the 1-mismatch reseed path with a single contiguous bucket scan.
- **Tightened `Mapper::rescue()`**: enforces exact remaining pair NM budget and dynamic best-NM tightening with reusable scratch buffers (zero per-read heap allocations).
- **Direct binary `ScanBatch::drecs` fast-path (`map_batch_direct`)**: bypasses SAM text serialization, re-parsing, and transcript-name hash lookups inside `lq quant` (while `lq map` continues emitting standard SAM text).

## [1.1.1] — 2026-11-11

### Fixed (2026-12-03, cont'd 2)

- **`--unassembled-copies`'s own "no signal" guard compared against the wrong baseline.** The injection
  condition read `pv[l] <= o.p_floor`, but `pv[]` is already clamped to `>= o.p_floor` by `LineageEngine::eval`
  (that floor keeps the EM's multiplicative chain away from a literal zero, it does not mark "no evidence"), so
  the comparison only excluded a lineage whose posterior landed EXACTLY on the floor -- which Beta-smoothed
  k-mer/SNP posteriors essentially never do, even for a lineage with zero real support (smoothing leaves a
  small positive residual, observed as high as 0.0076 on synthetic all-clean-signal data where the true value
  should be negligible). Caught by `tests/unassembled_copies_selftest.sh`'s own Set A check (a fragment with
  clean single-lineage marker signal was injecting a virtual candidate for the OTHER, entirely unsupported
  lineage) -- the grouping/rescaling math itself ("1a") was unaffected and passed throughout; a downstream
  symptom (check 4's factor-math cross-check appearing to show swapped values) was traced to the test picking
  up the wrong fragment's debug line once Set A started injecting too, not a second bug. Fixed by comparing
  against the uniform prior `1/L` instead of `o.p_floor`: "more likely than a uniform guess across the L
  lineages", not "exactly at the numerical floor".

### Added (2026-12-03, cont'd)

- **`--unassembled-copies`** -- "1c" of the algorithm review (`article/lq_rethink/LQ_algorithm_rethink_v1.1.1.md`
  section 3). For a fragment whose real candidates all fall in the same cluster, if that cluster is missing a
  lineage entirely (no real member carries it) and the fragment's own continuous marker posterior supports that
  lineage (above `--p-floor`, no Specific threshold), the missing lineage's copy is injected as an extra
  candidate directly into the scan-time equivalence class -- tied with the best real candidate (no mismatch
  penalty, no bonus), weighted by that raw posterior. It shares the real candidates' cluster id, so "1a"'s
  cluster-mean rescaling and "1b"'s calibrated lookup already apply to it with no extra code; EM's own
  evidence-driven `alpha` and the existing <1-fragment `Final_Theta` floor handle a thinly-supported virtual
  target exactly like any other low-evidence cluster member -- no separate sparse-prior parameter was added.
  Mutually exclusive with `--lineage-rescue` (`die()`s if both given): the two are structurally different passes
  over the same idea -- missing reference copies -- meant to be compared on Rosa, not combined. Needs a live
  `LineageEngine` (`--markers`/`--ancestor` via `lq quant`/`lq run`); `lq em --bam/--sam` with a `-p` pvals table
  has no such engine (the posterior arrives too late in the scan for injection) and `die()`s if given the flag;
  `lq em --parts` still needs it (to recreate the same virtual targets for the merge, deterministically from the
  same cluster/ancestry/lineage inputs quant used -- a mismatch changes `Model::fingerprint()` and is caught by
  `merge_part`'s existing "different model" check, not silently misaligned).
  `tests/unassembled_copies_selftest.sh`: one cluster missing a lineage entirely (injection must fire, tied at 0
  extra mismatches) next to one cluster that already has it (must not fire), checked via `--debug-frag`'s
  existing per-fragment candidate table (not by running the EM to convergence -- a single-class odds ratio
  amplifies into a winner-take-all corner solution over enough iterations, the exact pitfall "1a"'s own
  self-test hit twice this session); the injected candidate's exact factor math (does it match its own
  `--debug-kmer`-derived posterior, does it share the real candidate's "1a" group, are the within-cluster odds
  preserved) is cross-checked the same way "1a"'s rewritten self-test was. Off by default, zero behavior change.

### Added (2026-12-03)

- **`--calibrate-lineage off|auto|force` (off), `--calib-min-bucket N` (200)** -- "1b" of the algorithm review
  (`article/lq_rethink/LQ_algorithm_rethink_v1.1.1.md` section 3). Replaces the raw per-target `P(lineage|r)`
  that "1a" groups (`--p-floor`/`--p-weight-*` otherwise still apply) with the empirical `P(marker's call |
  true lineage)`, estimated from THIS run's own uniquely-aligned fragments (their true lineage is their own
  single candidate's ancestry -- no EM involved, no circularity) and binned by hit count (adjacent hit counts
  merge until a bucket reaches `--calib-min-bucket`; the last, open-ended bucket keeps whatever remains even
  under that). A noisy or miscalibrated marker set should then lose its own bite automatically, rather than
  needing a bug report (the orphan-factor and marker-clean fixes of 1.1.0/1.1.1) to be found.
  - Implementation: `lq quant`/`lq run` scan the input TWICE -- pass 1 builds the confusion matrix (discarding
    everything else that pass would produce), pass 2 is the normal scan, now looking the factor up in it
    (`scan.cpp`'s `factor_of`, gated on `cfg.calib`). `--aligner lqmap` re-aligns the same FASTQs a second
    time; `--sam-in FILE` (not `-`) re-reads the same file. `--aligner bowtie2`/`sa` are not supported yet
    (re-running an external aligner subprocess through a second set of FIFOs is unimplemented) and die with
    that explanation if `--calibrate-lineage` is given; `lq em` does not support it either (no raw reads to
    re-scan from `--parts`). The matrix itself is never cached and never shared across datasets.
  - `auto`: dies if there are too few uniquely-aligned fragments to fill even one bucket -- no silent
    fallback to the uncalibrated factor; the error names `--calib-min-bucket` and `force`. `force`: calibrates
    regardless of how few fragments were gathered (the user's own call, not a recommendation); dies only if
    there are truly zero usable fragments (then calibration is not merely thin, it is impossible).
  - `tests/calibrate_lineage_selftest.sh`: two independent synthetic datasets (one below, one above the
    default `--calib-min-bucket`) with "good" and "bad" orphan genes engineered so the marker's call is
    deterministic and the true confusion ratio is known exactly (3:1); checks the `auto`/`force`/die behavior
    at both scales, the finalised matrix against that exact ratio (via a new env-gated stderr diagnostic,
    `LQ_DEBUG_CALIB`, same spirit as `LQ_DEBUG_1A` -- not a `--help`-listed flag), that `off` is a byte-exact
    no-op, and that `--aligner bowtie2` dies with the documented reason.
  - Not yet done: 1c (feed k-mer hits that match none of a fragment's candidates to the EM as evidence for a
    missing copy) and the Rosa/POJ large-scale validation matrix of section 4.

### Fixed (2026-12-01, cont'd 2)

- **`LQ_DEBUG_1A`'s own print had an indexing bug** (not a grouping-logic bug): `gk` is sorted in place by
  `(group, target-index)` just before the print, so reading `gk[i].first` by loop index `i` showed the group of
  the i-th SORTED entry, not of target `i` -- on the 3-candidate case this silently swapped which candidate TR's
  negative (own-group) key appeared to be printed against. Caught by the rewritten `tests/cluster_norm_selftest.sh`
  itself: its two group-identity assertions failed (`grpR=-3` reported instead of `grpS`) while every `raw`/`gfac`
  assertion (the actual rescaling math) passed -- confirming the grouping and rescaling were correct all along and
  only the diagnostic's own print was wrong. Fixed by building a target-indexed `grp_of` lookup from `gk` before
  printing, instead of indexing the sorted array directly.

### Changed (2026-12-01, cont'd)

- **Rewrote `tests/cluster_norm_selftest.sh` and added an internal `LQ_DEBUG_1A` diagnostic to `scan.cpp`.** The first
  version of this test (added with 1a itself) wrote each marker as one 220 bp FASTA record; `MarkerIndex::build`
  indexes only the first k bases of a line, so every synthetic fragment got 0 marker hits and the resulting flat
  1/3 TR/TS/TO EM split reflected "no lineage evidence at all", not 1a. Fixing the markers (196 sliced 25-mers, as
  `orphan_factor_selftest.sh` already does) exposed a second, unrelated issue with the test's *design*: TR, TS and
  TO are three byte-identical sequences that always land in the SAME single equivalence class with nothing else to
  compete against it, so the EM's multiplicative update amplifies even a legitimate ~2:1 odds ratio into a
  winner-take-all corner solution over 50 iterations -- expected EM behaviour on a degenerate single-class input,
  not a test of 1a's grouping arithmetic. The rewrite no longer runs `lq em` or asserts an EM share ratio at all;
  instead it reads the exact per-target raw and group-rescaled factor 1a computes, via a new env-gated diagnostic
  line in `scan.cpp` (`LQ_DEBUG_1A=1`, one `[1a-debug] ...` line per fragment on stderr; zero cost when unset, not
  a documented/`--help`-listed flag, in the same spirit as `LQ_COMPAT_100`/`LQ_COMPAT_LINEAGE`), and checks the
  grouping math directly: TR and TS land in the same group (cluster C1) and keep their exact within-cluster odds
  after rescaling; TO lands in its own group (not a cluster member) and gets the neutral factor 1.0 exactly,
  regardless of its raw value. Verified by hand against the installed build before writing the assertions (TR
  raw 0.02, TS/TO raw 0.98, rescaled to TR 0.04 / TS 1.96 / TO 1.0).

### Changed (2026-12-01)

- **Lineage-factor compat split off `LQ_COMPAT_100` into its own switch, `LQ_COMPAT_LINEAGE`.** The EM defaults
  (SQUAREM / `--max-iter 20000`, 2026-11-26) and "1a" (the cluster-grouped lineage factor, 2026-11-30) had both ended
  up gated on the same `LQ_COMPAT_100` flag, so there was no way to combine "new EM, old lineage factor" or
  vice versa for testing. `LQ_COMPAT_100=1` still reverts both (and implies `LQ_COMPAT_LINEAGE=1`, for full 1.0.0 /
  1.1.0 reproduction, unmodified for `tests/run_all.sh`); `LQ_COMPAT_LINEAGE`, set explicitly to 0 or 1, now always
  wins over that implication in either direction. `scan.cpp`'s grouping block is gated on `o.lineage_legacy`, not
  `o.compat100`, directly.
- **Fixed a stale assumption in `tests/em_defaults_selftest.sh`.** Its check 1 ("legacy" explicit `--em-accel none
  --max-iter 5000` must equal `LQ_COMPAT_100=1`) broke after 1a: with the lineage-factor switch now independent, the
  "legacy" arm (which sets `LQ_COMPAT_100=0`) was exercising the NEW cluster-grouped factor while the "compat" arm
  (`LQ_COMPAT_100=1`) used the old flat one -- the two were no longer the same EM run under two different factors,
  they were different factors too. Root cause isolated with `tests/run_all.sh` (still byte-identical to 1.0.0's
  Python, confirming the divergence was specific to this one in-package comparison, not a broad regression) and a
  side-by-side old-vs-new binary diff of the test's own log (first divergence: `EM_Allocated_Reads` differs on
  157/235 rows; `Initial_Theta` and iteration counts are untouched, so the test's own stated invariants about those
  two still hold). Fix: the "legacy" arm now also sets `LQ_COMPAT_LINEAGE=1` explicitly, so both arms of check 1 use
  the same lineage factor and the check is EM-only again, as intended.

### Changed (2026-11-30)

- **Lineage factor normalised within its own cluster ("1a")** (`lq quant`, `lq em`, `lq run --ploidy allo`). The
  factor `F(r,t) = P(lineage_t | r)` used to enter the EM as a single global probability, shared by every candidate
  with that lineage label regardless of whether they were paralogs of the same cluster or unrelated genes. A fragment
  is now scored by the raw `P(lineage|r)` as before, but inside each ambiguous equivalence class the candidates are
  grouped by cluster first: a group of one (an orphan, or a cluster whose other copies are not even candidates for
  this fragment) gets the neutral factor 1.0 -- lineage evidence has nothing to decide there -- and a group of two or
  more is rescaled by its own mean, which keeps the within-cluster odds exactly as before (`f_a / f_b` unchanged).
  For a class entirely inside one cluster this is a no-op (the rescaling is a constant that cancels out of the E-step
  softmax); it only stops a decisive within-cluster call from also outweighing an orphan or a different cluster that
  happens to share the same ambiguous alignment. `tests/cluster_norm_selftest.sh` checks both sides of this directly.
- **`LQ_COMPAT_100=1`** also reverts this: the lineage factor goes back to the single raw `P(lineage|r)` of 1.1.0 /
  1.0.0, so `tests/run_all.sh` (which sets it) stays byte-for-byte identical to the Python of 1.0.0.
- Not yet done (see `article/lq_rethink/LQ_algorithm_rethink_v1.1.1.md`): 1b (calibrate the factor itself from a
  confusion matrix estimated on uniquely-aligned fragments, replacing `--p-floor`/`--p-weight-*`) and 1c (feed the
  k-mer hits that match none of a fragment's candidates to the EM as evidence for a missing copy, rather than only
  rescuing single Specific fragments via `--lineage-rescue`).

### Changed (2026-11-26)

- **EM defaults: SQUAREM, `--max-iter 20000`** (`lq run`, `lq quant`, `lq em`). The plain EM of 1.0.0 / 1.1.0
  (`--max-iter 5000`, stop when the largest per-target relative change is below `--tol 1e-3`) did not converge on
  real data: POJ2878 mature leaf stopped at 5,000 iterations (last change 1.34e-3). On the same evidence the plain EM
  converges at 6,852 iterations (1,043 s) and SQUAREM at 2,444 EM steps (350 s), and the two converged solutions agree
  (copy reads r(log) 0.9999999989, no copy changes 2-fold, within-cluster share TVD <= 0.0003). Against them the
  5,000-iteration result differs > 2-fold on 408 of 390,984 copies (low-count copies; cluster share TVD <= 0.01).
  `--em-accel none` gives the plain EM. `lq run` now passes `--em-max-iter`, `--em-min-iter` and `--em-tol` to the
  EM (they were accepted and ignored).
- **`EM_LogLik`** holds the EM log-likelihood of the estimate (multinomial, up to a constant; the theta0 prior counted
  as fragments), one value per sample; it was always 0. `.lqres` files carry it in an optional trailer; files of 1.1.0
  read as before.
- **`Final_Theta` of a cluster with less than one assigned fragment** = `Initial_Theta` normalised in the cluster. Such
  shares have no evidence: the EM left the vanishing remainder of shared classes wherever its path ended (plain EM and
  SQUAREM put it on different copies: theta TVD 1.0 between them on 10 POJ2878 clusters with 0 reads).
  `EM_Allocated_Reads` is unchanged.
- **`LQ_COMPAT_100=1`** (environment) restores all three to 1.0.0 (plain EM, 5,000 iterations, `Final_Theta` as before,
  `EM_LogLik` 0); explicit options still win. `tests/run_all.sh` sets it, so the byte-for-byte comparison with the
  Python of 1.0.0 stays as it was; `tests/em_defaults_selftest.sh` checks the new defaults.

### Added

- **`--lineage-rescue`** (`lq run --ploidy allo`, `lq quant`, `lq em`; off by default). For a fragment with a
  *Specific* lineage call (k-mer markers and/or SNPs) whose best candidates — the candidate copies with the fewest
  mismatches — contain no copy of that lineage:
  - if another candidate copy belongs to that lineage, the fragment is allocated among those copies only;
  - otherwise it is counted for the target `<cluster>|unassembled_<LINEAGE>` of the cluster of its best candidates
    (a copy missing from the reference assembly). Such targets are added on demand, carry the cluster and lineage in
    the output and enter the cluster's `Final_Theta` shares; their `Initial_Theta` is 0.
  Fragments whose best candidates span several clusters are left unchanged. The log reports how many fragments were
  kept, restricted, rescued and left. `lq quant --lineage-rescue` stores the Specific lineage of each class in the
  evidence (`--part-out` files included), so `lq em --parts` can be run with and without `--lineage-rescue` on the
  same evidence.

### Fixed

- **`--marker-clean` kept k-mers shared with another lineage.** A marker of lineage L was dropped only when L itself did
  not carry the k-mer in the reference (`m & allowed`), so a k-mer present in both an R copy and an S copy stayed in the
  R marker set — and an S read containing it produced an R hit. Markers built from the progenitor genomes are full of
  these (the polyploid copies are not the progenitors), which is why the Rosa run with them had 22% Conflict calls and
  declared 2.7% of fragments to come from a copy that is not missing. The rule is now the documented one: drop the
  k-mer from lineage L if any reference copy of another lineage carries it. Markers absent from the whole reference are
  kept — only a copy missing from the assembly can match them, which is what `--lineage-rescue` looks for.
  `tests/marker_clean_selftest.sh` covers the shared-k-mer case (the old `compare_new.sh` case only had k-mers that L
  itself did not carry).
- **Lineage factor of single-copy (orphan) targets in the EM.** `Model::set_lineages` skipped every target outside an
  allele cluster, so an orphan labelled `S1` in the ancestry table was left without a lineage and entered a shared
  equivalence class with the neutral factor `1/L` while the allele copies next to it got `P(S1)`. In a class with
  `P(S1) = 0.98` and four lineages the orphan was weighted `0.25` against `0.98` — roughly a fourfold loss of reads to
  the cluster copy, and a systematic shift of abundance away from single-copy genes that multi-map with allele copies
  (13% of aligned fragments on POJ2878). Every target that has a lineage in the ancestry table is now labelled;
  targets without one keep `1/L` (an unknown lineage, uniformly drawn). Log: `lineage labels: N targets (M outside
  clusters) / K without a lineage`.

### Unchanged

- With `LQ_COMPAT_100=1` and without `--lineage-rescue`, every output is byte-identical to 1.1.0 (unless markers/SNPs are used and the ancestry
  table labels targets outside clusters — those runs change by the fix above).

## [1.1.0] — 2026-10-26

### Highlights

- **One C++ executable, no Python.** `lq` (long name `lineagequant`, the same program; C++17, OpenMP, zlib;
  `bash build.sh`) runs the whole pipeline
  and every step of it. `pip`, `setup.py`, numpy, pandas, Biopython, pysam and cyvcf2 are gone; the external tools
  (bowtie2 / salmon, KMC, gffread, MAFFT, samtools for long reads) are called as before. `bin/lqcore` is the same
  program under the engine name of earlier scripts (`lqcore run` = one sample).
- **Same results as 1.0.0 with the default options.** `tests/run_all.sh` compares every step with the Python of
  1.0.0, byte for byte: EM (36 configurations), the lineage chain and read chunks, Theta (36 configurations), long-read
  counts (80), the reference-preparation steps (normalize-clusters, extract-transcripts, build-markers in three modes,
  snpdb-msa, snpdb-vcf), the expression matrix, and the whole pipeline on four routes. Two deliberate differences:
  the SNP row of a multi-mapping fragment (below) and the lineage list of the MSA SNP database (Fixed).
- **Binary per-sample outputs; the matrix is outside the run.** The quantification of each sample writes
  `Global_Theta_Matrix.lqb` and `<sample>.lqres` (EM + effective lengths + per-reference counts) instead of four text
  tables; the 1.0.0 text files are then written from them byte for byte, outside the timed quantification
  (`--no-text` to skip; `lq export` at any time). The genome-wide matrix (Step 04 of
  1.0.0) is `lq matrix`, run afterwards (same file as `core/aggregator.py`); like kallisto and Salmon,
  the run ends with the per-sample estimates.
- Speed (POJ2878 root, ~38 M read pairs, 32 threads): 6 h 05 m (1.0.0 Python engine) -> 1 h 04 m (bowtie2);
  with `--aligner lqmap --em-accel squarem` a POJ tissue takes 15–30 min.

### Commands

- `lq run` (pipeline), `quant` (one sample; = `lqcore run`), `theta`, `markers`, `em`, `map`, `lrpick`,
  `lrcount`.
- Reference preparation, ported from the Python modules with the same outputs: `normalize-clusters`
  (`cluster/normalize_clusters.py`), `extract-transcripts` (`utils/genome_pair.py`; writes the FASTA index
  itself, so samtools is no longer needed for it), `build-markers` (`lineage_kmer/build_markers.py` +
  `filter_low_complexity.py` + `txt2fasta.py`), `snpdb-msa` (`lineage_snp/build_snp_msa.py` + `export_snp_db.py`,
  MAFFT in parallel), `snpdb-vcf` (`build_snp_vcf.py` + `export_snp_db.py`; plain or bgzip VCF). The SNP
  databases are written directly in the text form the engine reads (no pickle).
- `matrix` (`core/aggregator.py`, plus `--mode idxstats` and `--tpm-length eff`), `export`.

### Removed

- The Python package (`lineagequant/`, `setup.py`, `lineagequant build-core`): the 1.0.0 Python engine and router
  live on in LineageQuant 1.0.0, unchanged.
- From `lq run`: Step 04 (now `lq matrix`), `--tpm-length` (a `matrix` option; accepted with a
  notice), `--engine python`, `--em-engine legacy`, `--aligner hisat2`, `--auto-idxstats`. `--engine cpp`, `--lqcore`,
  `--theta-threads`, `--em-epsilon / -max-iter / -min-iter / -tol / -ll-tol`, `--cross-cluster` and the calibration
  options still parse and do nothing. `--orphan` is accepted (the matrix uses it); `--gff` is needed only by the VCF
  route; `--target-ids` only for allo.
- Step 1b (long-read calibration of the MSA SNP frequencies): it never changed a result (see below).

### Added (the new options are off by default)

- `--eff-len fld`: effective length = length − mean of the observed fragment-length distribution truncated at the
  length + 1 (kallisto / Salmon), instead of length − overall mean + 1. Matters for transcripts shorter than a few
  fragment lengths.
- `--gc-bias`: fragment GC-bias correction, Salmon's foreground / background model with one GC model:
  - foreground = GC percent of the observed fragments (primary proper pair, collected during the scan);
  - background = GC percent of every possible fragment of every expressed target at FLD quantile lengths, weighted by
    the target's expected fragments after a first EM pass;
  - weight = foreground / background (Laplace-smoothed, clamped to [0.01, 100], mean 1 over the background); each
    target's effective length is multiplied by the mean weight of its possible fragments and the EM continues to
    convergence.
  - Synthetic test (`tests/compare_new.sh`): TPM MARD 0.2055 -> 0.1100 under strong GC bias, 0.0986 -> 0.0756 under
    weak bias, unchanged without bias; identical through `quant --gc-hist` + `em --parts`; independent of the thread
    count.
- `--marker-clean`: marker k-mers that occur in a reference copy labelled with another lineage are dropped (k-mers
  absent from the reference are kept). Markers built from progenitor genomes contain such k-mers wherever a progenitor
  diverged at a site the subgenomes share, and they give false lineage calls (rosa4 hold-out with ancestor markers from
  a 0.5–2 % diverged source: wrong-lineage marker calls on 1–2 % of the reads whose source copy is in the reference).
- `matrix --tpm-length eff`: TPM from reads per effective length used by the EM (includes the GC factor) instead of
  reads per kb of the longest transcript.
- `run --theta-sum compensated|plain`: the float sums of Theta as Python >= 3.12 (default) or <= 3.11 computed them
  in 1.0.0 (the router of 1.0.0 followed the running interpreter; last-digit differences).
- `run` writes the 1.0.0 text files after each sample by default, from the binaries and outside the timed
  quantification (the log reports quantification time and text time separately); `--no-text` keeps the binaries
  only. `run --legacy-lineages`.
- `quant / em --eff-out FILE`, `quant --gc-hist`, `markers --marker-clean --fasta FA -a ANCESTRY`, `theta --binary`,
  `quant / em -o S.lqres`; `quant -t` / `em -t` read the binary or the text Theta.
- Part files (`quant --part-out`) are format 02 (+ fragment GC histogram); format 01 parts are still read.
- `bash build.sh --static`: fully static binary for releases (x86-64 Linux, kernel ≥ 3.2, SSE4.2/POPCNT).
- `build.sh`: versioned binaries `bin/lineagequant.<time>`, `bin/lqcore.<time>` with atomic links, older builds kept;
  `make install PREFIX=...`.

### Fixed

- **MSA SNP database: every lineage.** `export_snp_db.py` of 1.0.0 took the lineage list from the first SNP of the
  database, and `build_snp_msa.py` looked the copies up by their id without its last "." field while it selected
  them by the id up to the first ".". A lineage absent from the first aligned cluster, or copies with ids holding
  several dots, lost all SNP evidence without a warning (seen on POJ: a database with SOF and SSP only).
  `snpdb-msa` lists every lineage of the ancestry file and uses one id rule; `--legacy-lineages` (and
  `run --legacy-lineages`) reproduces 1.0.0 exactly. With the first cluster holding every lineage and ids with one
  dot, the two databases are identical. `lq run` warns when it finds a database built the 1.0.0 way.
- `snpdb-msa` merges the MAFFT results in cluster order: the database no longer depends on which worker finished
  first (1.0.0 merged in completion order).
- numpy-compatible sums over more than 8192 values (logs, matrix) follow numpy's blocked summation.

### Added (development builds 0.2–0.5, then `--engine cpp`; now the only engine)

- `--engine cpp`: the C++ engine **lqcore** (separate source tree `lq_cpp/`) runs bowtie2
  and computes, in one pass over its output, the candidates and mismatch counts of every
  fragment, the k-mer and SNP lineage probabilities, their fusion, and the global EM.
  No BAM is sorted or written, and no per-read probability table is written between the
  steps. Same model and arithmetic as the Python steps, tested on synthetic data:
  - The EM is byte-identical to `core/em_global.py`.
  - The k-mer rows are byte-identical to `snipe_kmer.py`; the SNP rows to `snipe_snp.py`.
  - The fused table and the EM output are byte-identical to the
    `merge_poe.py` + `em_global.py` chain.
  - Results do not depend on the number of threads.
- Reads can be split over several jobs. `lqcore run --chunk i/N --part-out` writes the
  evidence of one chunk, and `lqcore em --parts` sums the chunks and runs one EM, because
  equivalence-class counts are additive.
- `lineage_snp/export_snp_db.py`: writes the SNP DB pickle as text for lqcore.
- With `--engine cpp`, Step 01 (Theta) runs as `lqcore theta` instead of `theta/global_theta.py`:
  - output byte-identical (tested on synthetic data with isoforms, IUPAC letters, N, lowercase,
    unequal R1/R2, long-read anchoring, adaptive shrinkage, single-end mode);
  - uses all threads; its own k-mer index cache (`lqcore_theta.k<k>.bin` in the data directory);
  - `--py-sum` reproduces the running interpreter's built-in `sum()` (compensated from Python 3.12 on).
- lqcore 0.4.0, EM memory layout: arrays are first written by the thread that later computes on them (NUMA
  first-touch), work is split into fixed balanced blocks, and EM threads are pinned. Results are unchanged
  (byte-identical to `em_global.py`, independent of the thread count).
- `--em-accel squarem` (`--engine cpp`, default `none`): SQUAREM-accelerated EM. Extrapolations are kept only when
  the likelihood does not fall (monotone), and the result does not depend on the thread count. It converges to the
  same maximum as the plain EM in several-fold fewer iterations; results differ at the level of the tolerance.
- `--aligner lqmap` (`--engine cpp`, experimental): lqcore's built-in aligner with the bowtie2 rules used by
  LineageQuant (ungapped, end-to-end, at most 0.1 x read length mismatches, concordant pairs, fragments up to 1,000 bp).
  - Candidate search: exact 21-mer seeds every 8 bases on both strands; each candidate is verified by its mismatch
    count, then mate rescue, then 1-substitution seeds for divergent fragments.
  - Candidates more than 3 mismatches worse than the best are dropped.
  - Equal to exhaustive search on synthetic polyploid data. Needs the 12-species benchmark before it can become a
    default.
- `--aligner sa` (`--engine cpp`, experimental): Salmon selective alignment proposes candidates; lqcore re-verifies
  them with the same ungapped rules.
- The aggregator reads `<sample>.idxstats.tsv` (written by lqcore) when a sample has no BAM.

### Changed (lqcore)

- **SNP row choice**: a fragment aligned to several transcripts gets the SNP row of one
  transcript, chosen deterministically: fewest mismatches, then most SNPs covered, then
  first in reference order (`--snp-pick`). The Python steps write one row per
  (fragment, transcript), and `merge_poe.py` keeps whichever row came last, an order set by
  `multiprocessing`.

### Fixed (long-read prior)

- `longread/extract_prior.py` counted `samtools idxstats`, i.e. every mapped record:
  secondary and supplementary alignments, and every subread pass of a PacBio ZMW. It then
  collapsed isoforms to allele copies with `=`, so the last isoform overwrote the others.
  Both inflated the Dirichlet weight tau (= `--theta-prior-lr` x cluster long-read count),
  and the secondary records flattened the copy proportions. It now counts molecules:
  - Records are grouped per read; primary and supplementary alignments are the read's
    segments (MAS/Kinnex arrays give several), and secondary alignments join the segment
    they overlap.
  - Within a segment only the best-AS alignments (`--as-tol`) are candidates. Segments
    tied across copies are shared by an EM over equivalence classes; sequence-identical
    copies split evenly.
  - Isoforms of a copy are summed.
  - Subreads of one ZMW count as one molecule (`--zmw-dedup`).
  - Segments with a short or low-identity best alignment are dropped
    (`--min-aln-len`, `--min-identity`).
  - `--legacy-out` writes the old numbers for comparison. The output format is unchanged
    (counts may be fractional).
- `lineage_snp/calibrate_snp.py` reads the BAM sequentially (any sort order, no index needed)
  and skips secondary, QC-fail and duplicate records explicitly. Results are unchanged for
  minimap2 BAMs, whose secondary records carry no sequence.
- **Step 1b (long-read calibration of MSA SNP AFs) is no longer run.**
  - The MSA route scores reads only against each lineage's expected base (`entry["bases"]`),
    and calibration never changes that. `snipe_snp.py --calibrated` was accepted but never
    used. So calibration had no effect on any result and only cost a pass over the long reads.
  - `--no-calibrate-snp`, `--calib-min-depth` and `--calib-det-weight` are still accepted
    for old command lines; they now do nothing.
- The long-read BAM is no longer indexed by the router (nothing needs the index).

### Added (lqcore 0.5.0)

- `lqcore lrcount`: a C++ port of the new `extract_prior.py` with byte-identical output.
  Tested in 200 comparisons on random SAMs covering ties, MAS segments, hard/soft clips, missing AS/NM,
  QC-fail/duplicate records, ZMW names and collation. With `--engine cpp` the router uses it
  for Step 00b.
- `lqcore lrcount` no longer uses `popen`/`pclose` for samtools.
  - It reads the BAM header with `samtools view -H` to its end.
  - It runs samtools in its own process group with SIGPIPE at the default action, and ends that group with
    SIGTERM when it stops reading early.
  - The first version stopped `samtools view` early with `pclose()`; in a PBS job samtools never exited and
    lrcount waited at 0 % CPU (POJ Iso-Seq, 36 h).
  - It now reports progress every ~33.5 M records and every 500 EM iterations.
- `lqcore lrpick`: keeps one read per molecule from PacBio subreads (FASTQ in, FASTQ out).
  - When read names carry `movie/zmw/start_end`, it groups by ZMW.
  - SRA strips those names. In that case consecutive reads count as one molecule when the
    sampled k-mers of one read and of the reverse complement of the other share one
    diagonal, the shorter read lies inside the implied overlap, and the shared k-mers span
    most of it.
  - Pairs 101 reads apart measure the chance level; grouping turns on only when consecutive
    matches clearly exceed it.
  - On simulated MAS-like subreads (8–15 % error): read-level inflation 2.7x → 1.3–1.4x;
    base-level inflation 2.1x → 1.05x; 0.5–0.7 % of molecules merged by mistake.
  - HiFi input is left as it is, and the stats file names the minimap2 preset.
  - `--decide-only` reads only the warm-up reads and writes the decision, so HiFi files can go to
    minimap2 unchanged.
- `lqcore run --debug-frag FILE`: writes one row per fragment.
  - Columns: the candidate copies, how many extra mismatches each has over the best, and the lineage factors
    that enter the EM (NA when the fragment is not Specific).
  - Diagnostic only; results are unchanged.
- `lqcore theta --hits-cache FILE`: stores the per-copy k-mer hits of a read set. Further Θ
  runs on the same reads, with another or no long-read prior, skip the FASTQ scan; output is
  identical.
- `build_snp_msa.py --lq-out`: writes the lqcore text copy of the MSA SNP DB in the same
  pass. With `--engine cpp` the router no longer loads the pickle a second time to export it.

## [1.0.0] — 2026-10-12

First stable release. It supersedes the 0.1.0 release on GitHub and all
intermediate development builds. (The 0.1.0 package metadata carried the
internal string "2.0.0"; from this release on, the package version, the
`--version` output and the Git tag are the same.)

Every change below was driven by a benchmark with read-level ground truth: twelve
species spanning three ploidy classes, reads simulated from each species'
transcriptome, scored against Kallisto, Salmon and featureCounts, plus a second
simulation with sequencing models learned from real RNA-seq of eleven of the
species.

### Highlights

- **bowtie2 is the default short-read aligner** (RSEM settings, `-k 200`,
  ambiguous reference bases not penalised). HISAT2 does not report all equally
  good alignments: for 0.01–0.6% of fragments it reported a single, wrong copy,
  and these reads accumulated on lowly expressed copies next to highly expressed
  homoeologues or paralogues. This was the entire remaining gap to Salmon in the
  benchmark.
- **Global EM engine** (`core/em_global.py`, default): one EM over read
  equivalence classes of all genes, with effective-length correction,
  mismatch-count weighting and identical-sequence pooling.
- Gene-level accuracy (fraction of genes within ±10% of truth) is now the best or
  tied among the four tools in 9 of 12 species; homoeolog-expression-bias calls
  have the lowest error in all six allopolyploids.

### Added

- `--theta-threads` (default 8): worker processes for the Theta FASTQ scan.
- `core/em_global.py --init {theta,uniform}` (default `theta`): starting values of the
  EM. `uniform` splits every multi-mapping fragment equally among its candidates; it
  exists to check that copy-level results do not depend on the starting point.
- `--aligner {bowtie2,hisat2}` (default `bowtie2`) and `--max-alignments N`
  (default 200 for bowtie2, 15 for hisat2).
  bowtie2 options: `--sensitive --dpad 0 --gbar 99999999 --mp 1,1 --np 0
  --n-ceil L,0,0.5 --score-min L,0,-0.1 -I 1 -X 1000 --no-mixed
  --no-discordant -k 200`. The bowtie2 index (`transcript_index_bt2.*`) is built
  once in `--data-dir` and shared by all samples.
- `--em-engine {global,legacy}` (default `global`; `v6`/`v5` accepted as
  aliases). The global engine:
  - runs one EM over all genes, so every fragment carries total weight 1;
  - corrects for effective length (`--eff-len`, default `eff`);
  - weights candidate alignments by mismatch count (`--nm-weight`, default
    `auto`: each extra mismatch multiplies the likelihood by λ = (p/3)/(1−p),
    with p estimated from the best alignments; `off` or a fixed λ are accepted);
  - pools genes whose transcripts are identical in sequence and splits them
    evenly after convergence (`--no-pool-identical` to disable);
  - keeps the Theta start values, the long-read Dirichlet prior and the
    lineage-probability weighting of the legacy engine.
- `--eff-len {off,len,eff}` and `--cross-cluster {keep,drop,split}` (legacy engine).
- `--p-weight-specific`, `--p-weight-conflict`, `--p-weight-none`, `--p-alpha`,
  `--p-floor`: weighting of per-read lineage probabilities by their evidence
  status.
- `--theta-prior-lr`, `--theta-prior-kmer`, `--theta-prior-cap`: Theta as a
  Dirichlet prior in the M-step (long-read anchored clusters).
- `--auto-idxstats`: ablation that reproduces featureCounts-style counting
  (requires `--aligner hisat2`).
- Each sample directory records its aligner in `aligner.txt`; re-running an
  output directory with a different aligner stops with a clear message instead
  of silently mixing BAMs.
- Expert environment overrides for Step 00: `LQ_BT2_OPTS`, `LQ_HISAT_OPTS`,
  `LQ_BT2_K`, `LQ_HISAT_K`.
- `CHANGELOG.md`; Chinese usage guide `docs/USAGE_zh.md`.

### Changed

- `--ploidy auto` now runs Theta and EM. Before, the auto route was mapping →
  idxstats → TPM, numerically identical to featureCounts `-M -O`; that path is
  kept only as the `--auto-idxstats` ablation.
- The EM always builds its compatibility matrix from the BAM; the lineage step
  supplies probabilities only (`W = M · P^w · θ`). In 0.1.0 lineage
  probabilities replaced the alignment evidence altogether.
- The Theta k-mer index is written to `--data-dir` and shared by all samples
  (`global_theta.py --index_dir`).
- `snipe_kmer.py` (Step 02, k-mer lineage): Beta-smoothed probabilities with the
  status decided by the amount of evidence (`Specific`, `Conflict_Weighted`,
  `Weak_Evidence`, `Ambiguous_None`); mates de-duplicated; canonical marker sets
  detected automatically; new `N_Hits` and `Best_AS` columns. `--legacy`
  reproduces the 0.1.0 behaviour.
- `build_markers.py`: optional `--polyploid NAME:FASTA` and `--mode
  {ancestor,ancestor_x_poly,poly}`, so that markers must also be specific among
  the polyploid's own subgenome transcripts.
- Aggregator (Step 04): EM counts are summed per gene across transcripts; with
  the global engine single-copy genes are labelled `Orphan(EM)`.
- Command-line help is in English; configuration errors are reported without a
  traceback; unknown options to `lineagequant run` are rejected instead of being
  ignored.

### Fixed

- Reads compatible with copies in several clusters were counted once per cluster
  (legacy `--cross-cluster keep`), and multi-mapping reads of single-copy genes
  were counted once per target (idxstats). The global EM counts every fragment
  exactly once.
- Genes listed in neither `clusters.tsv` nor `orphans.tsv` were missing from the
  output matrix; they are now quantified (and any gene not covered by the EM
  falls back to idxstats).
- Gene IDs containing dots were truncated at the first dot in the aggregator
  (`split(".")[0]`); only the last `.N` suffix is removed now.
- Allopolyploid runs without any lineage signal produced an empty
  `P_values_auto.tsv`, which zeroed every EM allocation; the EM now runs without
  lineage probabilities in that case.
- Copies with identical sequence were split 0/1 by the unconstrained EM when a
  few reads happened to be reported for only one of them; they are pooled now.
- Fragments overlapping runs of N in the reference transcriptome were discarded
  by the aligner; N is no longer penalised.
- The Theta step (`global_theta.py`) queued the whole FASTQ in memory before its
  workers caught up and started one worker per `--threads`, each holding the
  copy-unique k-mer index; large samples (e.g. 45 million read pairs against a
  333,000-transcript reference) were killed by the out-of-memory killer. At most
  2 × workers read chunks are now in flight, and the number of workers is set by
  the new `--theta-threads` (default 8). Results are unchanged.
- The SNP lineage step (`snipe_snp.py`) rebuilt a full Python copy of the SNP
  database in every worker process, so its memory grew with `--threads`; on hybrid
  sugarcane at 32 threads it reached about 800 GB and stalled in swap. The database
  is now converted once into a compact per-transcript index (sorted positions and
  small numeric arrays) that all workers share, and only the SNP observations of
  each fragment are kept instead of the read sequence and full position list.
  Output is byte-identical to the previous version (tested on both `--mode msa`
  and `--mode population`, with clipped and gapped alignments).
- The k-mer + SNP fusion (`merge_poe.py`) read the per-fragment status from the last
  column of each input, which since the per-read evidence columns were added
  (`N_Hits`, `Best_AS`, `N_SNPs`) is no longer the status. Every fragment therefore
  got the lowest reliability tier and the experts were weighted by entropy alone.
  The status column is now located by name.
- The global EM reported "EM converged" also when it stopped at `--max-iter` before
  meeting `--tol`. It now says which of the two happened and, in the second case, how
  many targets were still changing and what share of the fragments they hold.
- `--markers` accepted an empty lineage name (`--markers :file.fa`) and silently
  kept only the last file given for a repeated name; both are now rejected.

### Compatibility

- Output directories created by earlier versions were aligned with HISAT2. Use a
  new `--out-dir` with 1.0.0, or pass `--aligner hisat2` to resume them.
- Behaviour of the development versions before 1.0.0:
  `--aligner hisat2 --em-engine legacy --eff-len off`.
- bowtie2 alignment is slower than HISAT2 (3–10× in the benchmark) and the BAMs
  are larger (1.5–3×).
- New dependency: bowtie2 ≥ 2.4 (in `environment.yml`); hisat2 is optional.

## [0.1.0] — 2026-06-25

Initial public release.

- Auto-routing pipeline that integrates short-read allopolyploid quantification,
  long-read/hybrid quantification and lineage-specific k-mer marker
  construction (KMC N-way subtraction).
- Ploidy fork (`--ploidy auto|allo`), three lineage routes (ancestor k-mer,
  population VCF SNP, MSA SNP) with Product-of-Experts fusion, long-read Theta
  anchoring and MSA SNP calibration.
- HISAT2 alignment (`-k 15 --no-mixed --no-discordant`), per-cluster EM,
  TPM aggregation; `normalize-clusters` and `build-markers` helper commands.

[1.0.0]: https://github.com/GengruiZhu/LineageQuant/releases/tag/v1.0.0
[0.1.0]: https://github.com/GengruiZhu/LineageQuant/releases/tag/v0.1.0
