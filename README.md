# LineageQuant

**Haplotype-resolved expression quantification for polyploid genomes**

[![Version 1.2.0](https://img.shields.io/badge/version-1.2.0-orange)](CHANGELOG.md)
[![License: Non-Commercial Research](https://img.shields.io/badge/License-Non--Commercial-blue.svg)](LICENSE)
[![C++17](https://img.shields.io/badge/C%2B%2B17-zero%20external%20deps-blue)](docs/ENGINE.md)

LineageQuant quantifies **subgenome / allele-copy expression** in polyploids. It is
an expression *quantifier*, not a read classifier: every homoeologous or allelic
copy is a separate target, reads that are compatible with several copies are
apportioned by expectation–maximisation (EM), and the output is a read-count and
TPM matrix at copy level that can be summed to subgenome or gene level.

It integrates short-read allopolyploid quantification, long-read/hybrid
quantification and lineage-specific k-mer marker construction into a single
**auto-routing** program: you declare the ploidy type and supply whatever inputs
you have, and the pipeline runs the matching steps.

> **LineageQuant 1.2.0 is a single self-contained C++17 executable** (`lq`, long name `lineagequant`; no Python, no pip, **zero external tool dependencies for default short-read quantification and native population SNP calling**).
> With `LQ_COMPAT_100=1`, every step reproduces LineageQuant 1.0.0 byte for byte (`tests/run_all.sh`).
> Quantification writes compact binary per-sample results (`.lqres`, `.lqb`); the 1.0.0 text files are
> exported automatically after each sample outside the timed quantification (`--no-text`: binary only), and
> the cohort expression matrix is assembled by `lq matrix`.
> Highlights through 1.2.0: `--eff-len fld`, `--gc-bias`, `--marker-clean`, `matrix --tpm-length eff` (1.1.0);
> SQUAREM default EM, `--lineage-rescue`, `--unassembled-copies`, `--calibrate-lineage` (1.1.1);
> dual built-in aligners (`lqmapper` strict / `lqmapall` permissive), native C++ population SNP
> caller & database builder (`lq snpdb-pop`, `--mode cds` + whole-genome `--mode genome`),
> `snpdb-vcf` minus-strand complementation, directional `--snp-clean`, cross-lineage tie immunity (1.1.2);
> runtime-dispatched AVX2/SSE4.2 SIMD, two-stage prefetching, zero-allocation hot paths, connected-component `SQUAREM-CC` EM (1.1.3);
> **zero-dependency default `--aligner lqmapper`**, **joint two-modality LR+SR equivalence-class EM** (`--lr-mode joint|joint-global|prior`),
> **deterministic equivalence-class Poisson bootstrap uncertainty & 4-tier cluster identifiability** (`--bootstrap`),
> **mismatch-aware missing-copy injection** (`--unassembled-nm-credit 2`), **automatic `theta --skip-scan`**, and hardened `SQUAREM-CC` convergence (1.2.0).
> See [CHANGELOG.md](CHANGELOG.md).

---

## Contents

- [Core concepts](#core-concepts)
- [Pipeline overview](#pipeline-overview)
- [How reads are assigned](#how-reads-are-assigned)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Routing table](#routing-table)
- [Input file formats](#input-file-formats)
- [Output](#output)
- [Commands](#commands)
- [Key parameters](#key-parameters)
- [Run time and resources](#run-time-and-resources)
- [Equivalence with 1.0.0](#equivalence-with-100)
- [Benchmark summary](#benchmark-summary)
- [Limitations](#limitations)
- [Troubleshooting](#troubleshooting)

---

## Core concepts

### Autopolyploid vs allopolyploid (the first-level fork)

- **Autopolyploid (`--ploidy auto`)** — subgenomes are not differentiated, so
  there is no "lineage" concept. The pipeline performs **copy-level
  quantification only**: a Theta engine estimates per-copy priors, then the EM
  allocates reads among copies. The lineage-assignment stage is skipped.
- **Allopolyploid (`--ploidy allo`)** — subgenomes carry distinct ancestral
  lineages. The pipeline adds **lineage assignment** (which lineage did a read
  come from?) and passes per-read lineage probabilities into the same EM.

### Two distinct k-mer systems (don't conflate them)

| | Theta k-mer (system 1) | Lineage k-mer (system 2) |
|---|---|---|
| Extraction | cluster-internal unique k-mers | KMC N-way subtraction of ancestor genomes |
| Serves | Step 01 (per-copy Theta prior) | Step 02 (lineage probability) |
| Used by | both ploidies | allopolyploid only |
| Replaceable by | long-read counts (01_hybrid) | MSA SNP or population VCF SNP |

### Lineage-assignment routes (allopolyploid only)

1. **Ancestor k-mer** (`--ancestor NAME:fa,gff ...`, or pre-built `--markers NAME:fasta`)
   — KMC complex subtraction of ancestral genomes yields lineage-specific marker
   k-mers; reads are scanned against them (`--marker-clean` removes markers that occur
   in another lineage's reference copy).
2. **Population SNP** — per-lineage allele frequencies from progenitor populations,
   scored via genotype likelihood per read (`--snp-clean` removes directional
   contradictory/ILS sites against `--ancestry`). Two ways to build the database:
   - **Native C++ caller (`lq snpdb-pop` / `lq run --pop-samples MANIFEST.tsv`)** —
     zero external aligner/variant-caller dependencies and zero BAM files; defaults to
     fast CDS-targeted calling (`--mode cds`) and also supports chunked whole-genome
     coding + non-coding calling (`--mode genome`).
   - **External VCF (`lq snpdb-vcf` / `lq run --vcf ... --gff ... --sample-lists ...`)** —
     projects biallelic SNVs from an existing population VCF onto transcript coordinates.
3. **MSA SNP** (`--msa-snp`, or `--phased-fasta` for a separate CDS file) — MAFFT
   alignment of the allele copies yields fixed differences; reads are base-matched
   against them.

Population SNP (`--pop-samples` / `--vcf`) and MSA SNP are mutually exclusive (both
provide SNP signal). Any SNP route can stack with the ancestor k-mer route, triggering
Product-of-Experts (PoE) fusion.

Lineage markers add information only where the alignment cannot separate the copies (copies missing from
the reference, collapsed assemblies). On diploids, autopolyploids and allopolyploids with a complete
reference they do not improve the result, so no marker route is switched on by default.

### Long reads are an enhancement, not a route

A long-read BAM (`--longread`) contributes molecule-deduplicated long-read
equivalence classes (`LongRead_ECs.tsv`, `#LQ_LREC_V1`) directly into the
**joint two-modality LR+SR equivalence-class EM** (`--lr-mode joint`, default in
1.2.0) in addition to per-copy molecule counts (`LongRead_Counts.tsv`). Cluster-profiled
joint likelihood decouples short-read effective-length bias from long-read length
invariance, remains immune to cross-gene PacBio/Illumina capture bias, and resolves
tied multi-copy classes bidirectionally. Pass `--lr-mode prior` (or `LQ_COMPAT_100=1`)
to use the legacy 1.1.x Dirichlet prior only. Without long reads, pure short-read
quantification runs directly.

---

## Pipeline overview

```
reference preparation (once, shared by all samples; skipped when done)
   ├── lqmap.k21.bin (default, built in) | optional bowtie2 / Salmon index
   ├── [allo] SNP database        snpdb-pop (native C++, zero deps) | snpdb-vcf (VCF) | snpdb-msa (MAFFT)
   ├── [allo] lineage markers     extract-transcripts (gffread) + build-markers (KMC) | --markers
   └── [long reads] Step 00b      lrcount: per-copy counts + molecule-deduplicated LongRead_ECs.tsv

per sample
   ├── Step 01     theta    per-copy prior (auto --skip-scan when --theta-prior-kmer=0; -> Global_Theta_Matrix.lqb)
   └── Step 00-03  quant    one pass, no BAM:                                          -> <sample>.lqres
         lqmapper / lqmap (default, built in, strict, zero external deps)
         | lqmapall (built in, permissive) | bowtie2 -k 200 (optional) | sa (Salmon, optional)
           → candidates + mismatch counts per fragment
           → [allo] ancestor k-mer + SNP (population / MSA) lineage probabilities → PoE
           → global EM over all genes: SQUAREM-CC (default), effective length, mismatch-count
             weighting, identical-sequence pooling, optional joint LR+SR EC EM (--lr-mode joint),
             optional Poisson bootstrap & 4-tier cluster identifiability (--bootstrap N)
             (opt-in: --eff-len fld, --gc-bias, --lineage-rescue / --unassembled-copies,
             --calibrate-lineage)

afterwards (not part of the run)
   └── matrix       genome-wide RawReads + TPM matrix                   -> LineageQuant_Final_Merged_TPM.tsv
```

All steps are checkpointed (`.done` markers); re-running the same command resumes from the last
completed step.

---

## How reads are assigned

**Alignment (Step 00).** By default (since 1.2.0), reads are aligned in-process
with the built-in **`--aligner lqmapper`** (alias `lqmap`, zero external
dependencies). `lqmapper` implements the exact RSEM/bowtie2 end-to-end ungapped
alignment semantics — concordant FR pairs (`1–1000 bp`), per-mate mismatch limit
`floor(0.1 * L)`, ambiguous `N` bases unpenalised, exhaustive candidate reporting
within `best + 3` mismatches — and streams candidates directly in binary form
into the equivalence-class scanner with no intermediate SAM/BAM or external
process overhead (`tests/compare_map.sh` verifies 100% candidate identity against
an independent exhaustive ungapped aligner). Alternative aligners are available
on demand:

- **`--aligner lqmapall`** (built in, zero external dependencies, shares the same
  `lqmap.k21.bin` index): permissive mode for draft, CDS-only, or UTR-incomplete
  transcriptomes, adding 5′/3′ overhang soft-clipping, ±3 bp banded indels, and
  missing-UTR boundary mate rescue.
- **`--aligner bowtie2`** (optional external tool; restored as default under
  `LQ_COMPAT_100=1`): RSEM settings (`--mp 1,1 --score-min L,0,-0.1 -I 1 -X 1000
  --no-mixed --no-discordant -k 200 --np 0 --n-ceil L,0,0.5`), streamed directly
  with no sorting or BAM.
- **`--aligner sa`** (optional external Salmon): Salmon selective alignment
  proposes candidates which LineageQuant re-verifies ungapped.

**EM (Step 03, global engine).**

- One EM over read equivalence classes of **all** genes — allele copies and
  single-copy genes alike — decomposed into mathematically independent connected
  components (`SQUAREM-CC`, deterministic across thread counts). Each fragment
  carries total weight 1, so reads shared between clusters or between a cluster
  and a single-copy gene are never counted twice.
- **Mismatch-count weighting** (`--nm-weight auto`): when the candidates of a
  fragment differ in mismatch count, each extra mismatch multiplies the
  likelihood by λ = (p/3)/(1−p), with the error rate p estimated from the best
  alignments.
- **Effective length** (`--eff-len eff`): E-step weight = θ / (L − mean fragment
  length + 1). `--eff-len fld` uses the mean of the observed fragment-length
  distribution truncated at L (kallisto / Salmon). `--gc-bias` rescales each
  effective length by the expected sampling weight of the target's fragments under a
  fragment-GC model learned from the sample (Salmon's foreground / background model).
- **Identical-sequence pooling**: genes whose transcripts are identical in
  sequence cannot be distinguished by any read; they are estimated as one target
  and split evenly.
- **Joint LR+SR equivalence-class EM** (`--longread` / `--lr-ec`, `--lr-mode joint`):
  jointly maximizes the two-modality log-likelihood over SR and molecule-deduplicated
  LR equivalence classes using a monotone MM/SQUAREM solver, decoupling SR effective
  lengths from LR length invariance and remaining immune to cross-gene capture bias.
- **Bootstrap uncertainty & cluster identifiability** (`--bootstrap N`):
  deterministic equivalence-class Poisson bootstrap with randomized restarts and
  Dirichlet(1,…,1) unpooling of identical copies, reporting per-target credible
  intervals (`.uncertainty.tsv`) and per-cluster 4-tier identifiability
  (`High`, `Moderate`, `Lineage_Only`, `Low`, `NoData` in `.identifiability.tsv`).
- In allopolyploids, per-read lineage probabilities multiply the likelihood
  (`--p-weight-*`), with optional `--lineage-rescue` (within-ancestor partial copy
  loss), `--unassembled-copies` with mismatch credit (`--unassembled-nm-credit 2`,
  whole-lineage absence), and online `--calibrate-lineage`.

---

## Installation

```bash
git clone https://github.com/GengruiZhu/LineageQuant.git
cd LineageQuant
bash build.sh                            # seconds; only GCC >= 7 (or clang >= 6) and zlib needed
export PATH=$PWD/bin:$PATH

lq version                     # lq 1.2.0
lq run --help
```

No conda environment or external bioinformatics tools are required for default
short-read quantification (`--aligner lqmapper` / `lqmapall`), pre-built marker
or population VCF inputs, or native population SNP calling (`lq snpdb-pop`).
For optional routes that invoke external tools (`--ancestor`, `--msa-snp`,
`--longread`, `--aligner bowtie2|sa`), install them via `conda env create -f environment.yml`
or your package manager.

`build.sh` installs `bin/lq.<time>`, `bin/lineagequant.<time>` and `bin/lqcore.<time>` (three copies of one program)
and switches the links `bin/lq` / `bin/lineagequant` / `bin/lqcore` to them atomically; older builds are kept (overwriting a binary that runs on
another node of a network file system crashes it there). `make && make install PREFIX=$HOME/.local` also works.
On a cluster, build on the target cluster architecture (matching the compute nodes' glibc), or use the static release binary.

**Prebuilt binary** (nothing to compile): the [GitHub release](https://github.com/GengruiZhu/LineageQuant/releases/latest)
has a fully static build (`bash build.sh --static`: no glibc, libstdc++ or zlib needed at run time; any x86-64 Linux
with kernel ≥ 3.2 and a CPU with SSE4.2/POPCNT, i.e. any x86-64 server CPU since about 2009, with runtime AVX2
dispatch on newer CPUs).

```bash
tar xzf lq-1.2.0-linux-x86_64-static.tar.gz       # lq, lineagequant, lqcore (hard links of one file), LICENSE, CHANGELOG.md
export PATH=$PWD/lq-1.2.0-linux-x86_64-static:$PATH
lq version                                         # lq 1.2.0
```

`lq` is the command; `lineagequant` is the same with the long name. `lqcore` is the same program under the engine
name of 0.x / 1.0.0 scripts: `lqcore run` runs one sample (= `lq quant`), `lq run` runs the pipeline. Everything
else is the same under all three names.

Optional external tools (only checked when the corresponding opt-in route is requested):

| Tool | Needed only for (opt-in) |
|---|---|
| bowtie2 ≥ 2.4 | `--aligner bowtie2` (or `LQ_COMPAT_100=1`) |
| salmon | `--aligner sa` |
| kmc + kmc_tools, gffread | `--ancestor` (de novo marker build) |
| mafft | `--msa-snp` / `--phased-fasta` |
| samtools | `--longread` (reading the BAM) |
| minimap2 | creating the long-read BAM |

Default `--aligner lqmapper` / `lqmap` / `lqmapall`, `lq snpdb-pop` (`--pop-samples`), `lq snpdb-vcf`, `--markers`, and `--bootstrap` require **zero external tools**.

---

## Quick start

### Step 1 — standardize your allele clusters

LineageQuant does not build clusters. Produce them with your tool of choice
(GraphAllele, AlleleFinder, jcvi synteny, custom) and standardize the output:

```bash
lq normalize-clusters \
  --input  jcvi_pairs.tsv \
  --format pairs \
  --clusters-out clusters.tsv \
  --ancestry-out ancestry.tsv \
  --subgenome-tag A:_A --subgenome-tag D:_D \
  --orphan-out orphans.tsv --all-genes all_gene_ids.txt
```

Supported `--format`: `standard`, `jcvi`, `tsv`, `pairs`. Pair-based inputs are
merged into connected components, so clusters spanning more than two subgenomes
are handled correctly.

### Step 2 — run the pipeline

Allopolyploid with ancestor k-mer markers:

```bash
lq run \
  --fasta      transcriptome.fasta \
  --clusters   clusters.tsv \
  --ancestry   ancestry.tsv \
  --target-ids target_gene_ids.txt \
  --ploidy     allo \
  --ancestor   A:ancestorA.fa,ancestorA.gff \
  --ancestor   D:ancestorD.fa,ancestorD.gff \
  --data-dir   data \
  --out-dir    results \
  --threads    32
```

Autopolyploid (copy-level only):

```bash
lq run \
  --fasta transcriptome.fasta --clusters clusters.tsv --ancestry ancestry.tsv \
  --ploidy auto --data-dir data --out-dir results --threads 32
```

`--data-dir` holds the paired FASTQ files (one pair per sample) and receives the
shared indices. Add `--dry-run` to print the resolved route without executing.

### Step 3 — expression matrix

```bash
lq matrix -r results -o orphans.tsv            # -> results/LineageQuant_Final_Merged_TPM.tsv
```

More examples are in [`examples/`](examples/); a Chinese usage guide is in
[`docs/USAGE_zh.md`](docs/USAGE_zh.md).

---

## Routing table

The pipeline selects a path from the inputs you provide. Lineage names are read
from the ancestry file (any number N).

### Autopolyploid (`--ploidy auto`)

| # | short | long | route |
|---|---|---|---|
| A1 | ✓ | | Theta k-mer (01) → EM |
| A2 | ✓ | ✓ | long-read Theta (01_hybrid) → EM |

### Allopolyploid (`--ploidy allo`)

| # | short | long | ancestor | VCF | MSA | route |
|---|---|---|---|---|---|---|
| B1 | ✓ | | ✓ | | | Theta k-mer + ancestor-k-mer lineage → EM |
| B2 | ✓ | | | ✓ | | Theta k-mer + VCF SNP lineage → EM |
| B3 | ✓ | | ✓ | ✓ | | Theta k-mer + ancestor-k-mer + VCF SNP → **PoE** → EM |
| B4 | ✓ | ✓ | ✓ | | | long-read Theta + ancestor-k-mer lineage → EM |
| B5 | ✓ | ✓ | | | ✓ | long-read Theta + MSA SNP → EM |
| B6 | ✓ | ✓ | ✓ | | ✓ | long-read Theta + ancestor-k-mer + MSA SNP → **PoE** → EM |
| B7 | ✓ | ✓ | | ✓ | | long-read Theta + VCF SNP lineage → EM |
| B8 | ✓ | ✓ | ✓ | ✓ | | long-read Theta + ancestor-k-mer + VCF SNP → **PoE** → EM |

The MSA route works without long reads as well. With `--ploidy allo` but no lineage
signal, the EM runs without lineage probabilities (equivalent to the auto route).

---

## Input file formats

| Argument | Format |
|---|---|
| `--fasta` | Transcriptome (mRNA) FASTA — every allele copy a separate record |
| `--clusters` | `ClusterID<TAB>Allele1,Allele2,...` (one cluster per line) |
| `--ancestry` | `GeneID<TAB>LineageName` |
| `--target-ids` | one gene ID per line (allopolyploid) |
| `--orphan` | `OrphanID<TAB>GeneID` (single-copy genes; used by `matrix`) |
| `--ancestor` | `NAME:fasta,gff` per ancestral lineage (≥2; allopolyploid) |
| `--markers` | `NAME:fasta` pre-built lineage markers (skips the KMC build) |
| `--vcf` + `--gff` | population VCF (plain or bgzip, not BCF) and the reference GFF3 (VCF SNP route) |
| `--sample-lists` | `NAME:file` per lineage, sample names one per line (with `--vcf`) |
| `--pop-samples` | population FASTQ manifest `sample_id<TAB>lineage<TAB>r1[<TAB>r2]` (native `snpdb-pop` route) |
| `--phased-fasta` / `--msa-snp` | MSA SNP route: separate phased CDS FASTA / use the main `--fasta` |
| `--longread` | long-read BAM (`minimap2 -a -N 50 -p 0.95` → transcriptome), any sort order |
| FASTQ (in `--data-dir`) | paired, gzipped; `.R1.fq.gz`, `_R1.fastq.gz`, `_1.fq.gz`, `_R1_001.fastq.gz`, … auto-detected |

Gene IDs are derived from transcript IDs by removing the last `.N` suffix, so
`Gene.1` and `Gene.2` are isoforms of `Gene`.

---

## Output

Per sample (`<out-dir>/<sample>/`):

| File | Description |
|---|---|
| `<sample>.lqres` | binary result: EM per target (Theta, EM-assigned fragments, final Theta), effective lengths the EM used, per-reference alignment counts |
| `Global_Theta_Matrix.lqb` | binary per-copy Theta priors |
| `EM_Final_Expression.tsv` (`EM_Final_Hybrid.tsv` with long reads) | text of the EM: `ClusterID, AlleleID, Ancestry, Initial_Theta, EM_Allocated_Reads, Final_Theta, EM_Iter, EM_LogLik`; single-copy genes have `ClusterID = ORPHAN` |
| `<sample>.idxstats.tsv`, `<sample>.efflen.tsv`, `Global_Theta_Matrix.tsv` | text of the per-reference counts (samtools idxstats format), effective lengths (`Target, Length, EffectiveLength, GC_Factor`) and Theta |
| `<sample>.uncertainty.tsv` | (when `--bootstrap N > 0`) per-target bootstrap mean/SD/90% CI for allocated reads & Theta, dominant probability, unique fragment fraction, identical pool size |
| `<sample>.identifiability.tsv` | (when `--bootstrap N > 0`) per-cluster copy/lineage bootstrap TVD, dominant stability, identifiability score, and 4-tier confidence class (`High`, `Moderate`, `Lineage_Only`, `Low`, `NoData`) |
| `<sample>.bowtie2.log` / `.salmon.log` | aligner summary (only for optional `--aligner bowtie2` / `sa`) |
| `aligner.txt` | aligner used for this sample directory |

The quantification writes only the binary files; the text files (the files of 1.0.0, byte for byte) are
written from them after each sample and are not counted in the quantification time — the log reports both
(`[DONE] quantification ... | text files ..., not counted`). `--no-text` skips them; `lq export`
writes them from a `.lqres` / `.lqb` at any time. Layouts: [docs/FORMATS.md](docs/FORMATS.md).

Expression matrix (`lq matrix`, `<out-dir>/LineageQuant_Final_Merged_TPM.tsv`), one row per gene/copy,
the same file as Step 04 of 1.0.0:

| Column | Description |
|---|---|
| `GeneID` | gene / allele copy |
| `Type` | `Polyploid(EM)` allele copy · `Orphan(EM)` single-copy gene · `Orphan(BAM_Base)` counted from the per-reference counts (fallback) |
| `Length_bp` | longest transcript length |
| `<sample>_RawReads` | EM-assigned fragments (use these for count-based analyses such as DESeq2/edgeR) |
| `<sample>_TPM` | RawReads per kb of `Length_bp` (`--tpm-length eff`: per effective length), scaled to one million |

Subgenome-level expression is the sum of `RawReads` over the copies of a
lineage within a cluster (lineages from `--ancestry`). When the reference lacks copies (collapsed or
unannotated), copy-level shares are biased while lineage-level shares stay robust; read results at the
lineage level first.

---

## Commands

Every operator lives in the single `lq` (`lineagequant` / `lqcore`) executable. Run `lq <command> -h` for the full option list of any subcommand.

```
pipeline & quantification
  lq run                  whole pipeline (reference preparation + Theta + quant for every sample)
  lq quant                one sample (= lqcore run): alignment -> lineage evidence -> EM
  lq theta                per-copy prior from cluster-unique k-mers (Step 01)
  lq markers              build/cache shared lineage k-mer marker index (supports --marker-clean)
  lq em                   global EM from SAM/BAM or merged --parts from chunked `lq quant`
  lq map                  standalone built-in aligner (lqmapper / lqmap / lqmapall) -> SAM on stdout
  lq lrpick / lq lrcount  long-read molecule deduplication / per-copy molecule counting (Step 00b)

reference preparation (run automatically by `lq run` when needed; also usable standalone)
  lq normalize-clusters   standardize allele clusters from external tools (+ ancestry, orphans)
  lq extract-transcripts  progenitor genome + GFF -> transcript FASTA (seqid reconciliation, gffread)
  lq build-markers        lineage-specific k-mer markers via KMC (ancestor / ancestor_x_poly / poly)
  lq snpdb-msa            SNP database from MAFFT alignments of the copies in each cluster
  lq snpdb-vcf            SNP database from an external population VCF + GFF3
  lq snpdb-pop            native C++ population SNP caller & #LQSNP / VCF 4.2 builder (CDS or genome)

post-processing & utilities
  lq matrix               cohort expression matrix (RawReads + TPM) from .lqres or 1.0.0 text outputs
  lq export               convert binary .lqres / .lqb outputs to 1.0.0 text TSV tables
  lq version              print program name and version
```

### Standalone operator reference & examples

#### `lq snpdb-pop` — Native C++ population SNP caller & database builder (zero external tools, no BAMs)

Calls biallelic SNVs directly from progenitor WGS or RNA-seq FASTQs (paired-end or single-end, plain or `.gz`), deterministic across thread counts (`-t 1` == `-t N`). Supports two modes:

- **`--mode cds` (default)**: fast CDS/transcriptome-targeted calling. Uses canonical minimizers + overhang-aware Kadane local alignment (soft-clips exon-intron junctions of WGS reads spanning CDS edges and trims `--edge-trim 3` bp from soft-clipped ends). Accepts either a transcriptome FASTA directly or multiple independent haploid subgenome FASTAs (`--ref R3:R3.fa --ref R4:R4.fa ...`) with `--gff3` (spliced on the fly in one FASTQ pass).
- **`--mode genome`**: chunked whole-genome calling (`--chunk-mb 64` default, bounded RAM on multi-Gb polyploid genomes) across **both coding and non-coding / intronic / intergenic / regulatory regions**. Emits standard **VCF 4.2** (`--vcf-out`, pooled per-lineage `GT:DP:AD:NC` or per-sample `--per-sample-vcf` `GT:DP:AD`), supports `--bed` target masks, and when `--gff3` + `--out` are also given, projects coding SNPs onto transcript coordinates with minus-strand `REF/ALT` complementation.

```bash
# 1) Default CDS mode: multi-subgenome single-pass build + directional --snp-clean
lq snpdb-pop \
  --ref R3:R3.fa --ref R4:R4.fa --ref S1:S1.fa --ref S2:S2.fa \
  --gff3 R3:R3.gff3 --gff3 R4:R4.gff3 --gff3 S1:S1.gff3 --gff3 S2:S2.gff3 \
  --samples samples.tsv --ancestry ancestry.tsv --snp-clean \
  --out SNP_DB_population.clean.lq.tsv --vcf-out pop_cds.vcf -t 16

# 2) Whole-genome mode: coding + non-coding VCF 4.2 + simultaneous GFF3-projected #LQSNP
lq snpdb-pop --mode genome \
  --ref genome.fa --gff3 ref.gff3 --samples samples.tsv \
  --chunk-mb 64 --per-sample-vcf \
  --vcf-out pop_wholegenome.vcf --out SNP_DB_cds.lq.tsv -t 16

# 3) Targeted genomic regions via BED3+ mask (e.g., regulatory / promoter / custom loci)
lq snpdb-pop --mode genome \
  --ref genome.fa --bed target_regions.bed --samples samples.tsv \
  --vcf-out pop_targets.vcf -t 16
```

Key `lq snpdb-pop` options:

| Option | Default | Description |
|---|---|---|
| `--mode cds\|genome` | `cds` | `cds`: fast CDS/transcript-targeted calling; `genome`: chunked whole-genome (coding + non-coding) |
| `--ref [GROUP:]FASTA` | required | Reference FASTA (repeatable; named groups are aligned independently in one pass) |
| `--gff3 [GROUP:]FILE` | — | Optional GFF3 (repeatable); extracts CDS/exon in `cds` mode, projects to `#LQSNP` in `genome` mode |
| `--feature auto\|cds\|exon` | `auto` | GFF3 feature selection (`auto` = `CDS` per transcript if present, else `exon`) |
| `--bed FILE` | — | Optional BED3+ target interval mask in `--mode genome` (omit for whole genome) |
| `--samples MANIFEST.tsv` | — | Tab-separated manifest: `sample_id<TAB>lineage<TAB>r1.fq[.gz][<TAB>r2.fq[.gz]]` |
| `--sample LIN:ID:R1[,R2]` | — | Add a single sample on the command line (repeatable) |
| `--out FILE` | — | Output `#LQSNP` population SNP database (for `lq quant --snp-db`) |
| `--vcf-out FILE` | — | Output standard biallelic SNV VCF 4.2 |
| `--per-sample-vcf` | off | Emit per-sample `GT:DP:AD` columns in VCF instead of per-lineage pooled `GT:DP:AD:NC` |
| `--snp-clean --ancestry FILE` | off | Drop directional ILS/contradictory SNPs (`AF_other - AF_own < diff`) and `0.5`-fallback sites from `--out` |
| `--min-dp` / `--max-dp` | `3` / `200` | Per-sample read depth bounds for calling at a site |
| `--min-called` / `--min-alt-reads` | `3` / `3` | Min called samples per lineage (else `0.5` fallback) / min pooled ALT reads |
| `--min-qual` / `--min-af-diff` | `20` / `0.0` | Min Phred base quality / min `max(AF)-min(AF)` (`0.2` when `--snp-clean` is set) |
| `--max-third-allele` / `--no-half-fallback` | `0.05` / off | Biallelic 3rd-allele filter / drop sites with any uncalled (`0.5`) lineage |
| `--k` / `--w` / `--max-occ` | `19/9` (`cds`), `21/11` (`genome`), `100` | Minimizer k-mer, window size, and repeat occurrence cap |
| `--min-match` / `--max-mm-frac` | `45` / `0.08` | Min local aligned length (bp) and max mismatch fraction |
| `--min-mapq-diff` / `--max-ins` / `--edge-trim` | `2` / `1000` / `3` | Unique-best margin (mismatch-equiv), max FR insert size, soft-clip edge trim (bp) |
| `--max-reads N` / `--chunk-mb N` / `-t N` | `0` / `256` (`cds`), `64` (`genome`) / `8` | Per-sample read cap (`0` = all), reference chunk budget (MB), worker threads |

#### `lq snpdb-vcf` — Population SNP database from an existing VCF

```bash
lq snpdb-vcf \
  --vcf pop.vcf.gz --gff3 genome.gff3 \
  --sample-lists A:samples_A.txt D:samples_D.txt \
  --feature auto --snp-clean --ancestry ancestry.tsv \
  --min-dp 3 --max-dp 200 --min-called 3 --min-af-diff 0.2 \
  --out SNP_DB_population.lq.tsv
```

- Complements `REF`/`ALT` bases on minus-strand (`-`) transcripts by default (`--no-strand-flip` or `LQ_COMPAT_100=1` restores legacy behavior).
- `--feature auto|cds|exon|both` defaults to `auto` (`CDS` per transcript if present, else `exon`; `both` under `LQ_COMPAT_100=1`).
- Supports `--no-half-fallback` and `--snp-clean --ancestry FILE`.

#### `lq snpdb-msa` — MSA SNP database from phased copies

```bash
lq snpdb-msa --fasta mRNA.fa --cluster clusters.tsv --ancestry ancestry.tsv \
  --out SNP_DB_msa.lq.tsv --threads 16 [--mafft-mode retree1|auto|fast] [--legacy-lineages]
```

#### `lq build-markers` & `lq markers` — Lineage k-mer marker construction & index caching

```bash
# Build lineage-specific marker FASTAs (modes: ancestor | ancestor_x_poly | poly)
lq build-markers \
  --lineage A:ancA_tx.fa --lineage D:ancD_tx.fa \
  -o markers_dir -k 31 -t 16 [--polyploid A:polyA.fa --polyploid D:polyD.fa] [--at-gc-frac 0.8]

# Pre-build shared binary marker cache (optionally cleaned against reference copies)
lq markers --markers A:markers_dir/A.fasta --markers D:markers_dir/D.fasta \
  --kmer-len 31 --marker-cache data/lqcore_markers.k31.clean.bin \
  --marker-clean --fasta mRNA.fa -a ancestry.tsv --threads 16
```

#### `lq map` — Standalone built-in aligner (`lqmapper` / `lqmap` / `lqmapall`)

```bash
lq map --fasta mRNA.fa --r1 S_1.fq.gz --r2 S_2.fq.gz \
  --aligner lqmapper --map-cache data/lqmap.k21.bin --threads 16 > S.sam
# Permissive mode for draft / CDS-only / UTR-incomplete transcriptomes:
lq map --fasta cds.fa --r1 S_1.fq.gz --r2 S_2.fq.gz \
  --aligner lqmapall --map-cache data/lqmap.k21.bin --threads 16 > S.sam
```

Options: `--map-k 21`, `--map-stride 8`, `--map-max-extra 3`, `--map-max-occ 4000`, `--map-max-frag 1000`, `--map-mm-frac 0.1`, `--map-no-rescue`.

#### `lq theta`, `lq quant`, `lq em` — Modular quantification & multi-node chunking

```bash
# Step 01: per-copy Theta prior (add --skip-scan for instant uniform init when --theta-prior-kmer=0)
lq theta -c clusters.tsv -f mRNA.fa -r1 S_1.fq.gz -r2 S_2.fq.gz \
  -k 21 -t 16 -o results/S --index_dir data --index-cache data/lqcore_theta.k21.bin --binary

# Single-sample quantification (default built-in lqmapper; supports joint LR+SR EM & bootstrap)
lq quant --r1 S_1.fq.gz --r2 S_2.fq.gz --map-cache data/lqmap.k21.bin \
  --fasta mRNA.fa -a ancestry.tsv -t results/S/Global_Theta_Matrix.lqb --target-ids targets.txt \
  --markers A:A.fa --markers D:D.fa --marker-clean --snp-db SNP_DB.lq.tsv --snp-clean \
  --lr-ec data/LongRead_ECs.tsv --lr-mode joint --bootstrap 30 \
  --threads 16 -o results/S/S.lqres

# Multi-node chunking (read equivalence classes are additive)
lq quant ... --chunk 1/4 --part-out S.part1   # repeat for i = 1..4 on separate nodes
lq em -a ancestry.tsv -t results/S/Global_Theta_Matrix.lqb --fasta mRNA.fa \
  --parts S.part1 S.part2 S.part3 S.part4 -o results/S/S.lqres --threads 16
```

#### `lq lrpick` / `lq lrcount`, `lq extract-transcripts`, `lq matrix`, `lq export`

```bash
lq lrcount --bam longreads.bam -o LongRead_Counts.tsv --ec-out LongRead_ECs.tsv --threads 8
lq extract-transcripts --fasta ancA.fa --gff ancA.gff --workdir work --out A_tx.fa --id-prefix A
lq matrix -r results -o orphans.tsv [--tpm-length full|eff] [--mode em|idxstats]
lq export results/S/S.lqres -o results/S --name S
lq export results/S/Global_Theta_Matrix.lqb -o results/S/Global_Theta_Matrix.tsv
```

---

## Key parameters

```
Core
--ploidy {auto,allo}            autopolyploid (copy-level) vs allopolyploid (lineage; default allo)
-t, --threads N                 CPU threads (default 16)
--em-accel {squarem,none}       SQUAREM-accelerated EM (default squarem; none = plain 1.0.0 EM)
--em-max-iter N                 max EM iterations (default 20000; 5000 under LQ_COMPAT_100=1)
--em-min-iter N                 min EM iterations (default 50)
--em-tol X                      convergence threshold on largest relative change (default 1e-3)

Alignment
--aligner {lqmapper,lqmap,lqmapall,bowtie2,sa}
                                lqmapper/lqmap (default since 1.2.0, built-in, strict, zero external deps)
                                | lqmapall (built-in, permissive overhang/indel/UTR-boundary)
                                | bowtie2 (optional, RSEM settings; default under LQ_COMPAT_100=1)
                                | sa (optional, Salmon selective alignment)
--max-alignments N              bowtie2 -k alignments per fragment (default 200)
--salmon PATH                   salmon executable for --aligner sa

EM, Joint LR+SR & Bootstrap Uncertainty
--nm-weight {auto,off,λ}        mismatch-count weighting (default auto)
--eff-len {eff,fld,len,off}     effective-length correction (default eff; fld = truncated FLD mean)
--gc-bias                       fragment GC-bias correction of effective lengths (off)
--no-pool-identical             do not pool identical-sequence genes
--p-weight-specific/-conflict/-none, --p-alpha, --p-floor   lineage-probability weighting
--theta-prior-lr/-kmer/-cap     Dirichlet prior from Theta (long-read anchored clusters)
--lr-mode {joint,joint-global,prior}
                                (1.2.0) long-read integration mode: joint (default, cluster-profiled LR+SR
                                equivalence-class EM) | joint-global | prior (1.1.x Dirichlet prior only)
--lr-weight X                   (1.2.0) relative likelihood weight per LR molecule in joint EM (default 1.0)
--lr-ec FILE                    (`lq quant` / `lq em`) path to #LQ_LREC_V1 long-read EC table (`lq lrcount --ec-out`)
--bootstrap N                   (1.2.0) equivalence-class Poisson bootstrap replicates + 4-tier cluster
                                identifiability (default 0 = off; deterministic across thread counts)
--boot-seed S                   (1.2.0) RNG seed for --bootstrap (default 42)
--uncertainty-out / --ident-out (`lq quant` / `lq em`) custom paths for bootstrap TSV outputs

Theta & lineage routes
--kmer N                        Theta k-mer length (default 21)
--kmer-theta                    (1.2.0) force full k-mer Theta FASTQ scan even when --theta-prior-kmer=0
                                (by default `lq run` passes `theta --skip-scan` when --theta-prior-kmer=0)
--lineage-kmer N                lineage marker k-mer length (default 31)
--shrinkage F                   Theta shrinkage (default 10.0); --adaptive-shrinkage
--no-paired-bonus               disable paired-end bonus in Theta
--min-lr-depth N                min long reads to anchor a cluster's Theta (default 5)
--theta-sum {compensated,plain} float summation in Theta (compensated = Python >= 3.12; plain <= 3.11)
--pop-samples MANIFEST.tsv      native C++ population SNP route (`lq snpdb-pop --mode cds`)
--vcf / --gff / --sample-lists  external population VCF SNP route (`lq snpdb-vcf`)
--msa-snp / --phased-fasta      MSA SNP route (`lq snpdb-msa`); --legacy-lineages (1.0.0 list)
--error-rate F                  SNP base error rate (default 0.01); --no-chimeric
--marker-clean                  drop marker k-mers occurring in another lineage's reference copy (off)
--snp-clean                     drop directional ILS/contradictory population SNPs vs --ancestry (off)
--snp-clean-diff X              min AF_other - AF_own for --snp-clean (default 0.2)
--no-snp-tie-guard              disable cross-lineage min_nm tie immunity (default on; off under LQ_COMPAT_100=1)
--lineage-rescue                route Specific-lineage fragments absent from best candidates to their
                                lineage copies or <cluster>|unassembled_<LINEAGE> (off)
--unassembled-copies            inject missing-lineage copies as virtual candidates at scan time using
                                continuous lineage posterior (mutually exclusive with --lineage-rescue; off)
--unassembled-nm-credit N       (1.2.0) mismatch credit (default 2; 0 = 1.1.1) for --unassembled-copies when
                                best_nm >= 1 and posterior >= --specific-thresh
--calibrate-lineage {off,auto,force}  empirical lineage-factor calibration from uniquely aligned fragments
--calib-min-bucket N            min unique fragments per calibration bucket (default 200)

Outputs & control
--no-text                       binary outputs only (default: also export 1.0.0 text files after each sample)
--dry-run                       print the resolved route and exit
```

Expert override for Step 00 (environment variable): `LQ_BT2_OPTS` replaces the
bowtie2 option string. `lq run --help` lists every option; options of 1.0.0 without
an effect in 1.1.0 (`--engine cpp`, `--lqcore`, `--theta-threads`, the calibration and legacy-EM options)
still parse.

---

## Run time and resources

- Default quantification (`--aligner lqmapper`, `SQUAREM-CC` EM, automatic `theta --skip-scan`)
  streams alignments directly into the equivalence-class scanner in a single pass with no sorting,
  no BAM files, and no per-read probability tables.
- The `lqmap.k21.bin` transcriptome index is built once in `--data-dir` and reused across all samples.
- Per-sample binary outputs (`.lqres`, `.lqb`) are a few MB; the cohort expression matrix is assembled
  afterwards by `lq matrix`.
- For large cohorts or distributed compute clusters, `lq quant --chunk i/N --part-out` splits a single
  sample across independent nodes and `lq em --parts` merges the additive equivalence-class evidence.

---

## Equivalence with 1.0.0

`bash tests/run_all.sh /path/to/LineageQuant_v1.0.0/lineagequant` (minutes, synthetic data; needs python3 with
numpy and pandas; MAFFT, KMC, gffread, Biopython, pysam and cyvcf2 are replaced by stand-ins used by both
sides) compares every step with the Python of 1.0.0, byte for byte:

| Test | Compared with (1.0.0) |
|---|---|
| EM, 36 configurations, 1/2/4 threads | `core/em_global.py` |
| k-mer rows, SNP rows, fused table, EM, read chunks | `snipe_kmer.py`, `snipe_snp.py`, `merge_poe.py` + `em_global.py` |
| Theta, 36 configurations (+ binary + export) | `theta/global_theta.py` |
| long-read counts, 80 comparisons | `longread/extract_prior.py` |
| lqmap | an exhaustive ungapped aligner |
| binary outputs → export; matrix (incl. 30,000 genes) | the text writers; `core/aggregator.py` |
| normalize-clusters, extract-transcripts, build-markers (3 modes), snpdb-msa, snpdb-vcf | the Python modules |
| the whole pipeline, 4 routes (ancestor + MSA, auto, markers + VCF + SQUAREM, bowtie2) | `cli.py` / `router.py` |

Two deliberate differences:

- The SNP row of a fragment aligned to several transcripts comes from one fixed transcript (fewest
  mismatches → most SNPs covered → lowest index); 1.0.0 took the last row of an intermediate file, which
  depended on process scheduling.
- The MSA SNP database lists **every lineage of the ancestry file**. 1.0.0 took the lineages of the
  first SNP in the database only, and looked the copies up by their id without its last "." field; a lineage
  missing from the first cluster (or ids with several dots) silently lost its SNP evidence.
  `--legacy-lineages` reproduces 1.0.0 exactly (tested); when the first cluster holds every lineage
  the two are identical (tested). The pipeline warns when it finds a database built the 1.0.0 way.

Pre-1.0 behaviour (HISAT2, per-cluster EM) and the `--auto-idxstats` ablation need LineageQuant 1.0.0;
`lq matrix --mode idxstats` gives the same kind of counts (every reported alignment counted in
full, featureCounts `-M -O`) from 1.1.0 outputs.

---

## Benchmark summary

Twelve species spanning three ploidy classes (three diploids plus a reference
diploid, two autopolyploids, six allopolyploids including the AAB *Musa*
triploids and pentaploid *Rosa canina*), reads simulated from each species'
transcriptome with known read-level truth (three replicates), compared with
Kallisto, Salmon (`--keepDuplicates`) and featureCounts (`-M -O`):

- **Gene level** (fraction of genes within ±10% of truth): best or tied in 9 of
  12 species; the three remaining differences are ≤ 0.13 percentage points.
  Mean absolute percentage error: best or tied in 11 of 12.
- **Subgenome level** (six allopolyploids): lowest homoeolog-expression-bias
  call error in 6 of 6; mean absolute error of subgenome shares lower than
  Kallisto in 6 of 6 and lower than Salmon in 3 of 6 (others within 0.016
  percentage points).

Details are in the accompanying manuscript.

---

## Limitations

- Default alignment (`bowtie2` and `lqmapper` / `lqmap`) is end-to-end and concordant:
  fragments with a mate outside the annotated transcript (unannotated isoforms or UTR
  extensions) are not counted. For draft, CDS-only, or UTR-incomplete annotations, use
  `--aligner lqmapall`, which enables terminal overhang soft-clipping, ±3 bp banded
  indels, and missing-UTR boundary mate rescue.
- Copies identical in sequence cannot be resolved by any read; they are reported
  with equal shares.
- Effective length uses the longest transcript of a gene (allele copies with several
  isoforms are one EM target).
- `--gc-bias` uses one fragment-GC model (Salmon additionally conditions it on the GC of
  the fragment ends and models 5′/3′ sequence bias).
- `--subgenome-tag` regexes use ECMAScript syntax (the usual `^PREFIX` / `_A$` patterns are the same as
  in Python).

---

## Troubleshooting

- **`tool 'bowtie2' not on PATH`** — only occurs if you explicitly pass `--aligner bowtie2`
  (or `LQ_COMPAT_100=1`). Use the zero-dependency default (`--aligner lqmapper`), or install
  bowtie2 (`conda install -c bioconda "bowtie2>=2.4"`).
- **`GLIBC_2.xx not found`** — build on the machine (cluster) where it will run: `bash build.sh`, or use the
  static binary of the GitHub release.
- **`this output directory was aligned with ...`** — the directory comes from a run
  with another aligner; use a new `--out-dir`.
- **`--r1 is an option of one sample`** — `lq run` is the pipeline; one sample is
  `lq quant` (or `lqcore run`).
- **Resuming** — rerun the same command; delete a `.done` marker to re-run that step. Sample directories
  written by 1.0.0 with `--engine cpp` are resumed too (their text Theta / EM files are used).

---

## Citation

Manuscript in preparation. Until then, please cite this repository and the
version used (`lq version`).

## Authors

Yi Chen, Gengrui Zhu

## License

This project is licensed under a **Non-Commercial Research License**. Free for
academic and research use only; commercial use is strictly prohibited. See
[LICENSE](LICENSE).
