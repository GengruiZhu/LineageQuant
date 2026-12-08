#!/bin/bash
# LineageQuant 1.1.2 comprehensive selftest for:
#   1. `lq snpdb-vcf` minus-strand REF/ALT complementation, --feature auto, --no-half-fallback,
#      --snp-clean, and LQ_COMPAT_100=1 legacy compatibility
#   2. `lq snpdb-pop --mode cds` (default): multi-subgenome single-pass, GFF3 +/- strand extraction,
#      overhang WGS exon-intron boundary soft-clipping, --snp-clean, --max-reads, -t 1 == -t 4 determinism
#   3. `lq snpdb-pop --mode genome`: coding + non-coding/intronic/intergenic whole-genome VCF 4.2,
#      GFF3 projection to #LQSNP with minus-strand complementation, --bed target mask,
#      --per-sample-vcf round-trip through `lq snpdb-vcf`, and -t 1 == -t 4 determinism
#   4. End-to-end `lq quant` with population SNP DB, runtime --snp-clean, cross-lineage min_nm
#      tie immunity (default ON vs --no-snp-tie-guard), and Scenario c rescue (1a & 1c)
set -euo pipefail
H=$(cd "$(dirname "$0")/.." && pwd)
LQ="$H/bin/lq"
[ -x "$LQ" ] || { echo "build first: bash build.sh"; exit 2; }

W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
echo "[TEST] workspace: $W"
echo "[TEST] binary: $($LQ version)"

python3 - "$W" "$LQ" <<'PY'
import os, sys, random, subprocess, shutil

W = sys.argv[1]
LQ = sys.argv[2]
rng = random.Random(20261207)

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
def revcomp(s):
    return s.translate(COMP)[::-1]

def alt_base(b):
    return {"A": "G", "G": "A", "C": "T", "T": "C"}[b]

def rand_seq(n):
    return "".join(rng.choice("ACGT") for _ in range(n))

def run_cmd(cmd, env=None):
    e = os.environ.copy()
    if env:
        e.update(env)
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=e)
    if r.returncode != 0:
        print("COMMAND FAILED:", " ".join(cmd))
        print(r.stdout)
        sys.exit(1)
    return r.stdout

def parse_lqsnp(path):
    hdr = None
    rows = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#LQSNP"):
                hdr = line
                continue
            p = line.split("\t")
            rows.append((p[0], int(p[1]), p[2], p[3], [float(x) for x in p[4].split(",")]))
    return hdr, rows

def parse_vcf(path):
    samples = []
    recs = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.split("\t")[9:]
                continue
            if not line:
                continue
            p = line.split("\t")
            info = {}
            for kv in p[7].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    info[k] = v
            recs.append({
                "chrom": p[0], "pos": int(p[1]), "ref": p[3], "alt": p[4],
                "qual": float(p[5]), "info": info, "fmt": p[8], "vals": p[9:]
            })
    return samples, recs

# ==============================================================================
# TEST 1: `lq snpdb-vcf` minus-strand complementation + --feature auto + --snp-clean + LQ_COMPAT_100
# ==============================================================================
print("\n=== TEST 1: lq snpdb-vcf (minus-strand fix, --feature auto, --no-half-fallback, --snp-clean, LQ_COMPAT_100) ===")
t1 = os.path.join(W, "t1")
os.makedirs(t1)
chr1 = rand_seq(2000)

# Plus gene: CDS [101, 300] (len 200), exon [81, 320] (includes 20bp UTRs on each side)
tx_plus_seq = chr1[100:300]
# Minus gene: CDS [601, 800] (len 200), exon [581, 820]
tx_minus_seq = revcomp(chr1[600:800])

gff1 = os.path.join(t1, "ref.gff3")
with open(gff1, "w") as f:
    f.write("##gff-version 3\n")
    f.write("chr1\tsim\texon\t81\t320\t.\t+\t.\tID=e1;Parent=tx_plus\n")
    f.write("chr1\tsim\tCDS\t101\t300\t.\t+\t0\tID=c1;Parent=tx_plus\n")
    f.write("chr1\tsim\texon\t581\t820\t.\t-\t.\tID=e2;Parent=tx_minus\n")
    f.write("chr1\tsim\tCDS\t601\t800\t.\t-\t0\tID=c2;Parent=tx_minus\n")

anc1 = os.path.join(t1, "ancestry.tsv")
with open(anc1, "w") as f:
    f.write("GeneID\tLineage\n")
    f.write("tx_plus\tR\n")
    f.write("tx_minus\tS\n")

with open(os.path.join(t1, "list_R.txt"), "w") as f:
    f.write("R1\nR2\nR3\n")
with open(os.path.join(t1, "list_S.txt"), "w") as f:
    f.write("S1\nS2\nS3\n")

# 4 SNPs:
# 1) pos 150 (tx_plus tpos=49): clean diagnostic for R-copy (AF_R=0.0, AF_S=1.0)
# 2) pos 200 (tx_plus tpos=99): poison ILS on R-copy (AF_R=1.0, AF_S=0.0 -> AF_other - AF_own = -1.0)
# 3) pos 250 (tx_plus tpos=149): half-fallback (R has only 1 sample with DP>=3)
# 4) pos 750 (tx_minus tpos=800-750=50): clean diagnostic for S-copy (AF_R=1.0, AF_S=0.0)
vcf1 = os.path.join(t1, "pop.vcf")
with open(vcf1, "w") as f:
    f.write("##fileformat=VCFv4.2\n")
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR1\tR2\tR3\tS1\tS2\tS3\n")
    def row(pos1, r_ads, s_ads):
        r = chr1[pos1 - 1]
        a = alt_base(r)
        cols = []
        for rr, aa in r_ads + s_ads:
            dp = rr + aa
            gt = "./." if dp == 0 else ("0/0" if aa == 0 else ("1/1" if rr == 0 else "0/1"))
            cols.append(f"{gt}:{dp}:{rr},{aa}")
        f.write(f"chr1\t{pos1}\t.\t{r}\t{a}\t99\tPASS\t.\tGT:DP:AD\t" + "\t".join(cols) + "\n")
    row(150, [(20, 0), (20, 0), (20, 0)], [(0, 20), (0, 20), (0, 20)])
    row(200, [(0, 20), (0, 20), (0, 20)], [(20, 0), (20, 0), (20, 0)])
    row(250, [(20, 0), (0, 0), (0, 0)], [(0, 20), (0, 20), (0, 20)])
    row(750, [(0, 20), (0, 20), (0, 20)], [(20, 0), (20, 0), (20, 0)])

# Default 1.1.2 snpdb-vcf
out1_def = os.path.join(t1, "db_def.lq.tsv")
run_cmd([LQ, "snpdb-vcf", "--vcf", vcf1, "--gff3", gff1, "--sample-lists",
         f"R:{t1}/list_R.txt", f"S:{t1}/list_S.txt", "--out", out1_def])
_, rows_def = parse_lqsnp(out1_def)
rmap = {(r[0], r[1]): r for r in rows_def}
assert ("tx_plus", 49) in rmap, f"missing tx_plus@49 (feature=auto should use CDS, not exon+CDS!): {rmap}"
assert rmap[("tx_plus", 49)][2] == tx_plus_seq[49], "tx_plus REF mismatch"
assert ("tx_minus", 50) in rmap, f"missing tx_minus@50: {rmap}"
assert rmap[("tx_minus", 50)][2] == tx_minus_seq[50], (
    f"tx_minus REF not complemented! got {rmap[('tx_minus', 50)][2]} vs tx {tx_minus_seq[50]}"
)
assert rmap[("tx_minus", 50)][3] == alt_base(tx_minus_seq[50]), "tx_minus ALT not complemented"
assert ("tx_plus", 149) in rmap and rmap[("tx_plus", 149)][4][0] == 0.5, "expected 0.5 fallback without --no-half-fallback"

# With --no-half-fallback
out1_nh = os.path.join(t1, "db_nh.lq.tsv")
run_cmd([LQ, "snpdb-vcf", "--vcf", vcf1, "--gff3", gff1, "--sample-lists",
         f"R:{t1}/list_R.txt", f"S:{t1}/list_S.txt", "--no-half-fallback", "--out", out1_nh])
_, rows_nh = parse_lqsnp(out1_nh)
assert ("tx_plus", 149) not in {(r[0], r[1]) for r in rows_nh}, "--no-half-fallback failed to drop 0.5 site"

# With --snp-clean --ancestry
out1_cl = os.path.join(t1, "db_clean.lq.tsv")
run_cmd([LQ, "snpdb-vcf", "--vcf", vcf1, "--gff3", gff1, "--sample-lists",
         f"R:{t1}/list_R.txt", f"S:{t1}/list_S.txt", "--snp-clean", "--ancestry", anc1, "--out", out1_cl])
_, rows_cl = parse_lqsnp(out1_cl)
cl_keys = {(r[0], r[1]) for r in rows_cl}
assert cl_keys == {("tx_plus", 49), ("tx_minus", 50)}, f"--snp-clean should keep only 2 clean directional SNPs, got {cl_keys}"

# With LQ_COMPAT_100=1 (must disable strand flip and use feature=both)
out1_c100 = os.path.join(t1, "db_c100.lq.tsv")
run_cmd([LQ, "snpdb-vcf", "--vcf", vcf1, "--gff3", gff1, "--sample-lists",
         f"R:{t1}/list_R.txt", f"S:{t1}/list_S.txt", "--out", out1_c100], env={"LQ_COMPAT_100": "1"})
_, rows_c100 = parse_lqsnp(out1_c100)
minus_c100 = [r for r in rows_c100 if r[0] == "tx_minus"]
assert minus_c100 and minus_c100[0][2] == chr1[749], "LQ_COMPAT_100=1 should keep genomic uncomplemented REF"
print("  [PASS] TEST 1: snpdb-vcf minus-strand complementation (100%), --feature auto, --no-half-fallback, --snp-clean, LQ_COMPAT_100=1")

# ==============================================================================
# TEST 2 & 3: `lq snpdb-pop` in BOTH `--mode cds` (default) AND `--mode genome`
# ==============================================================================
print("\n=== TEST 2 & 3: lq snpdb-pop (--mode cds default & --mode genome whole-genome + non-coding) ===")
t2 = os.path.join(W, "t2")
os.makedirs(t2)

# Build 2 independent haploid subgenome references (R3 and S1), each with a 6000 bp chromosome:
#   - R3 chrR:
#       geneR_plus (+): exon1 [501..900] (400bp), intron [901..1400], exon2 [1401..1800] (400bp) -> CDS len 800
#       geneR_minus (-): exon1 [2501..2900] (400bp), intron [2901..3400], exon2 [3401..3800] (400bp) -> CDS len 800
#       intergenic non-coding region: [4200..5500]
#   - S1 chrS:
#       geneS_plus (+): exon1 [501..900], exon2 [1401..1800] -> CDS len 800
#       geneS_minus (-): exon1 [2501..2900], exon2 [3401..3800] -> CDS len 800
#       intergenic non-coding region: [4200..5500]
chrR = list(rand_seq(6000))
chrS = list(rand_seq(6000))

r3_fa = os.path.join(t2, "R3.fa")
s1_fa = os.path.join(t2, "S1.fa")
with open(r3_fa, "w") as f:
    f.write(">chrR\n" + "".join(chrR) + "\n")
with open(s1_fa, "w") as f:
    f.write(">chrS\n" + "".join(chrS) + "\n")

r3_gff = os.path.join(t2, "R3.gff3")
s1_gff = os.path.join(t2, "S1.gff3")
with open(r3_gff, "w") as f:
    f.write("##gff-version 3\n")
    f.write("chrR\tsim\tCDS\t501\t900\t.\t+\t0\tID=c1;Parent=geneR_plus\n")
    f.write("chrR\tsim\tCDS\t1401\t1800\t.\t+\t0\tID=c2;Parent=geneR_plus\n")
    f.write("chrR\tsim\tCDS\t2501\t2900\t.\t-\t0\tID=c3;Parent=geneR_minus\n")
    f.write("chrR\tsim\tCDS\t3401\t3800\t.\t-\t0\tID=c4;Parent=geneR_minus\n")
with open(s1_gff, "w") as f:
    f.write("##gff-version 3\n")
    f.write("chrS\tsim\tCDS\t501\t900\t.\t+\t0\tID=c5;Parent=geneS_plus\n")
    f.write("chrS\tsim\tCDS\t1401\t1800\t.\t+\t0\tID=c6;Parent=geneS_plus\n")
    f.write("chrS\tsim\tCDS\t2501\t2900\t.\t-\t0\tID=c7;Parent=geneS_minus\n")
    f.write("chrS\tsim\tCDS\t3401\t3800\t.\t-\t0\tID=c8;Parent=geneS_minus\n")

anc2 = os.path.join(t2, "ancestry.tsv")
with open(anc2, "w") as f:
    f.write("GeneID\tLineage\n")
    f.write("geneR_plus\tR\n")
    f.write("geneR_minus\tR\n")
    f.write("geneS_plus\tS\n")
    f.write("geneS_minus\tS\n")

# Ground-truth transcript sequences
tx_seqs = {
    "geneR_plus":  "".join(chrR[500:900] + chrR[1400:1800]),
    "geneR_minus": revcomp("".join(chrR[3400:3800])) + revcomp("".join(chrR[2500:2900])),
    "geneS_plus":  "".join(chrS[500:900] + chrS[1400:1800]),
    "geneS_minus": revcomp("".join(chrS[3400:3800])) + revcomp("".join(chrS[2500:2900])),
}

# Plant ground-truth genomic SNPs (1-based pos -> (af_R, af_S, label))
#   On chrR:
#     pos 650  (geneR_plus exon1, tpos=149): clean diagnostic (af_R=0.0, af_S=1.0)
#     pos 1550 (geneR_plus exon2, tpos=549): poison ILS on R copy (af_R=1.0, af_S=0.0)
#     pos 3600 (geneR_minus exon2, tpos=3800-3600=200): clean diagnostic on MINUS strand (af_R=0.0, af_S=1.0)
#     pos 1150 (intronic non-coding!): (af_R=0.0, af_S=1.0)
#     pos 4800 (intergenic non-coding!): (af_R=0.0, af_S=1.0)
#   On chrS:
#     pos 700  (geneS_plus exon1, tpos=199): clean diagnostic on S copy (af_R=1.0, af_S=0.0)
#     pos 2700 (geneS_minus exon1, tpos=400+(2900-2700)=600): clean diagnostic on MINUS strand S copy (af_R=1.0, af_S=0.0)
#     pos 5000 (intergenic non-coding!): (af_R=1.0, af_S=0.0)
snps_R = {
    650:  (0.0, 1.0),
    1550: (1.0, 0.0),  # directional ILS poison on R-copy
    3600: (0.0, 1.0),  # minus-strand coding
    1150: (0.0, 1.0),  # intronic non-coding
    4800: (0.0, 1.0),  # intergenic non-coding
}
snps_S = {
    700:  (1.0, 0.0),
    2700: (1.0, 0.0),  # minus-strand coding
    5000: (1.0, 0.0),  # intergenic non-coding
}

def mutate_genome(base_list, snp_dict, is_S):
    s = list(base_list)
    for pos1, (afR, afS) in snp_dict.items():
        af = afS if is_S else afR
        if af >= 0.99:
            s[pos1 - 1] = alt_base(s[pos1 - 1])
    return "".join(s)

# Simulate 4 R samples and 4 S samples: 120 bp PE WGS reads (insert 250..320) covering BOTH chrR and chrS
# (explicitly includes reads crossing exon-intron boundaries at 500, 900, 1400, 1800, 2500, 2900, 3400, 3800!)
manifest = os.path.join(t2, "samples.tsv")
sample_list_R = os.path.join(t2, "sR.txt")
sample_list_S = os.path.join(t2, "sS.txt")
with open(manifest, "w") as mf, open(sample_list_R, "w") as sr, open(sample_list_S, "w") as ss:
    mf.write("sample_id\tlineage\tr1\tr2\n")
    for lin in ("R", "S"):
        is_S = (lin == "S")
        hapR = mutate_genome(chrR, snps_R, is_S)
        hapS = mutate_genome(chrS, snps_S, is_S)
        for idx in range(1, 5):
            sid = f"{lin}_samp{idx}"
            (ss if is_S else sr).write(sid + "\n")
            fq1 = os.path.join(t2, f"{sid}_1.fq")
            fq2 = os.path.join(t2, f"{sid}_2.fq")
            mf.write(f"{sid}\t{lin}\t{fq1}\t{fq2}\n")
            rid = 0
            with open(fq1, "w") as f1, open(fq2, "w") as f2:
                for hap in (hapR, hapS):
                    # Uniform ~24x WGS tiling across entire 6000 bp chromosome (1200 PE fragments per hap)
                    for _ in range(1000):
                        ins = rng.randint(240, 310)
                        st = rng.randint(0, len(hap) - ins)
                        r1 = hap[st:st + 120]
                        r2 = revcomp(hap[st + ins - 120:st + ins])
                        rid += 1
                        q = "I" * 120
                        f1.write(f"@{sid}_{rid}/1\n{r1}\n+\n{q}\n")
                        f2.write(f"@{sid}_{rid}/2\n{r2}\n+\n{q}\n")

# --- 2a. `lq snpdb-pop --mode cds` (default) with -t 1 vs -t 4
cds_lq_t1 = os.path.join(t2, "cds_t1.lq.tsv")
cds_vcf_t1 = os.path.join(t2, "cds_t1.vcf")
cds_lq_t4 = os.path.join(t2, "cds_t4.lq.tsv")
cds_vcf_t4 = os.path.join(t2, "cds_t4.vcf")

for th, lq_o, vcf_o in [(1, cds_lq_t1, cds_vcf_t1), (4, cds_lq_t4, cds_vcf_t4)]:
    run_cmd([
        LQ, "snpdb-pop",
        "--ref", f"R3:{r3_fa}", "--ref", f"S1:{s1_fa}",
        "--gff3", f"R3:{r3_gff}", "--gff3", f"S1:{s1_gff}",
        "--samples", manifest,
        "--out", lq_o, "--vcf-out", vcf_o,
        "--min-called", "3", "--min-dp", "3", "-t", str(th)
    ])

# Thread determinism check
assert open(cds_lq_t1).read() == open(cds_lq_t4).read(), "cds mode #LQSNP not deterministic (-t 1 vs -t 4)!"
assert open(cds_vcf_t1).read() == open(cds_vcf_t4).read(), "cds mode VCF not deterministic (-t 1 vs -t 4)!"

_, cds_rows = parse_lqsnp(cds_lq_t4)
cds_map = {(r[0], r[1]): r for r in cds_rows}
expected_cds = {
    ("geneR_plus",  149): (0.0, 1.0),
    ("geneR_plus",  549): (1.0, 0.0),
    ("geneR_minus", 200): (0.0, 1.0),
    ("geneS_plus",  199): (1.0, 0.0),
    ("geneS_minus", 600): (1.0, 0.0),
}
assert set(cds_map.keys()) == set(expected_cds.keys()), (
    f"cds mode expected exact 5 coding SNPs (0 junction FPs!), got {sorted(cds_map.keys())}"
)
for (tid, tpos), (eafR, eafS) in expected_cds.items():
    _, _, refc, altc, afs = cds_map[(tid, tpos)]
    assert refc == tx_seqs[tid][tpos], f"{tid}@{tpos}: REF {refc} != tx {tx_seqs[tid][tpos]}"
    assert altc == alt_base(tx_seqs[tid][tpos]), f"{tid}@{tpos}: ALT mismatch"
    assert abs(afs[0] - eafR) < 0.02 and abs(afs[1] - eafS) < 0.02, f"{tid}@{tpos}: AF mismatch {afs} vs {(eafR, eafS)}"

# Verify cds mode VCF has genomic coordinates and plus-strand bases (including minus-strand genes!)
_, cds_vrecs = parse_vcf(cds_vcf_t4)
cds_vmap = {(r["chrom"], r["pos"]): r for r in cds_vrecs}
assert set(cds_vmap.keys()) == {("chrR", 650), ("chrR", 1550), ("chrR", 3600), ("chrS", 700), ("chrS", 2700)}, (
    f"cds mode VCF genomic positions mismatch: {sorted(cds_vmap.keys())}"
)
assert cds_vmap[("chrR", 3600)]["ref"] == chrR[3599], "cds VCF minus-strand gene should be genomic + strand"

# --- 2b. `lq snpdb-pop --mode cds --snp-clean --ancestry`
cds_clean = os.path.join(t2, "cds_clean.lq.tsv")
run_cmd([
    LQ, "snpdb-pop",
    "--ref", f"R3:{r3_fa}", "--ref", f"S1:{s1_fa}",
    "--gff3", f"R3:{r3_gff}", "--gff3", f"S1:{s1_gff}",
    "--samples", manifest, "--out", cds_clean,
    "--snp-clean", "--ancestry", anc2, "--min-called", "3", "--max-reads", "1900", "-t", "4"
])
_, clean_rows = parse_lqsnp(cds_clean)
clean_keys = {(r[0], r[1]) for r in clean_rows}
assert clean_keys == {("geneR_plus", 149), ("geneR_minus", 200), ("geneS_plus", 199), ("geneS_minus", 600)}, (
    f"cds --snp-clean should drop poison geneR_plus@549 and keep 4 clean SNPs, got {sorted(clean_keys)}"
)
print("  [PASS] TEST 2: snpdb-pop --mode cds (5/5 coding SNPs, 0 junction FPs, +/- strand 100%, --snp-clean, --max-reads, -t 1 == -t 4)")

# --- 3a. `lq snpdb-pop --mode genome` (coding + intronic + intergenic non-coding + GFF3 #LQSNP projection + determinism)
gen_lq_t1 = os.path.join(t2, "gen_t1.lq.tsv")
gen_vcf_t1 = os.path.join(t2, "gen_t1.vcf")
gen_lq_t4 = os.path.join(t2, "gen_t4.lq.tsv")
gen_vcf_t4 = os.path.join(t2, "gen_t4.vcf")

for th, lq_o, vcf_o in [(1, gen_lq_t1, gen_vcf_t1), (4, gen_lq_t4, gen_vcf_t4)]:
    run_cmd([
        LQ, "snpdb-pop", "--mode", "genome",
        "--ref", f"R3:{r3_fa}", "--ref", f"S1:{s1_fa}",
        "--gff3", f"R3:{r3_gff}", "--gff3", f"S1:{s1_gff}",
        "--samples", manifest,
        "--vcf-out", vcf_o, "--out", lq_o,
        "--min-called", "3", "--min-dp", "3", "-t", str(th)
    ])

assert open(gen_lq_t1).read() == open(gen_lq_t4).read(), "genome mode #LQSNP not deterministic (-t 1 vs -t 4)!"
assert open(gen_vcf_t1).read() == open(gen_vcf_t4).read(), "genome mode VCF not deterministic (-t 1 vs -t 4)!"

_, gen_vrecs = parse_vcf(gen_vcf_t4)
gen_vmap = {(r["chrom"], r["pos"]): r for r in gen_vrecs}
expected_all_genomic = {
    ("chrR", 650), ("chrR", 1550), ("chrR", 3600), ("chrR", 1150), ("chrR", 4800),
    ("chrS", 700), ("chrS", 2700), ("chrS", 5000),
}
assert set(gen_vmap.keys()) == expected_all_genomic, (
    f"genome mode expected all 8 SNPs (5 coding + 3 non-coding), got {sorted(gen_vmap.keys())}"
)
# Check non-coding intronic & intergenic sites specifically
for nc_site, exp_r, exp_s in [(("chrR", 1150), 0.0, 1.0), (("chrR", 4800), 0.0, 1.0), (("chrS", 5000), 1.0, 0.0)]:
    rec = gen_vmap[nc_site]
    assert abs(float(rec["info"]["AF_R"]) - exp_r) < 0.02 and abs(float(rec["info"]["AF_S"]) - exp_s) < 0.02, (
        f"non-coding site {nc_site} AF mismatch: {rec['info']}"
    )

# Genome-mode GFF3-projected #LQSNP must match CDS-mode #LQSNP (including minus-strand complementation!)
assert open(gen_lq_t4).read() == open(cds_lq_t4).read(), (
    "genome mode GFF3-projected #LQSNP should match cds mode #LQSNP!"
)

# --- 3b. `--bed` target mask in `--mode genome` (keep ONLY intergenic non-coding regions!)
bed_nc = os.path.join(t2, "noncoding.bed")
with open(bed_nc, "w") as f:
    f.write("chrR\t4500\t5200\n")
    f.write("chrS\t4500\t5200\n")
bed_vcf = os.path.join(t2, "gen_bed.vcf")
run_cmd([
    LQ, "snpdb-pop", "--mode", "genome",
    "--ref", f"R3:{r3_fa}", "--ref", f"S1:{s1_fa}",
    "--bed", bed_nc, "--samples", manifest,
    "--vcf-out", bed_vcf, "--min-called", "3", "-t", "4"
])
_, bed_vrecs = parse_vcf(bed_vcf)
bed_keys = {(r["chrom"], r["pos"]) for r in bed_vrecs}
assert bed_keys == {("chrR", 4800), ("chrS", 5000)}, f"--bed filter mismatch: {sorted(bed_keys)}"

# --- 3c. `--per-sample-vcf` + round-trip back through `lq snpdb-vcf`!
ps_vcf = os.path.join(t2, "gen_persamp.vcf")
run_cmd([
    LQ, "snpdb-pop", "--mode", "genome", "--per-sample-vcf",
    "--ref", f"R3:{r3_fa}", "--ref", f"S1:{s1_fa}",
    "--samples", manifest, "--vcf-out", ps_vcf, "--min-called", "3", "-t", "4"
])
ps_samps, ps_vrecs = parse_vcf(ps_vcf)
assert len(ps_samps) == 8, f"expected 8 sample columns in --per-sample-vcf, got {ps_samps}"
assert len(ps_vrecs) == 8, f"expected 8 SNPs in --per-sample-vcf, got {len(ps_vrecs)}"
# Combine R3+S1 GFF3 and round-trip through `lq snpdb-vcf`
both_gff = os.path.join(t2, "both.gff3")
with open(both_gff, "w") as out:
    out.write(open(r3_gff).read())
    out.write(open(s1_gff).read())
rt_lq = os.path.join(t2, "roundtrip.lq.tsv")
run_cmd([
    LQ, "snpdb-vcf", "--vcf", ps_vcf, "--gff3", both_gff,
    "--sample-lists", f"R:{sample_list_R}", f"S:{sample_list_S}",
    "--min-called", "3", "--out", rt_lq
])
_, rt_rows = parse_lqsnp(rt_lq)
rt_keys = {(r[0], r[1]) for r in rt_rows}
assert rt_keys == set(expected_cds.keys()), f"per-sample VCF -> snpdb-vcf round-trip mismatch: {sorted(rt_keys)}"
print("  [PASS] TEST 3: snpdb-pop --mode genome (8/8 coding+non-coding SNPs, GFF3 projection==CDS mode, --bed, --per-sample-vcf round-trip, -t 1 == -t 4)")

# ==============================================================================
# TEST 4: End-to-End `lq quant`: cross-lineage min_nm tie immunity + runtime --snp-clean + Scenario c rescue (1a & 1c)
# ==============================================================================
print("\n=== TEST 4: lq quant (cross-lineage min_nm tie immunity + --snp-clean + Scenario c rescue 1a & 1c) ===")
t4 = os.path.join(W, "t4")
os.makedirs(t4)

# Cluster 1 (intact R + S: identical conserved domain [0..880], 2 divergent bases at [920, 960] so NOT identical-pooled;
#            asymmetric SNP annotated ONLY on c1_R inside [150..750] -> exact real-world cross-lineage tie-theft trap!)
seq_c1_R = rand_seq(1000)
seq_c1_S = list(seq_c1_R)
for p in (920, 960):
    seq_c1_S[p] = alt_base(seq_c1_S[p])
seq_c1_S = "".join(seq_c1_S)
# Cluster 2 (Scenario c: ONLY c2_R assembled in reference; c2_S is missing and differs at 12 SNP positions!)
seq_c2_R = list(rand_seq(1000))
seq_c2_S = list(seq_c2_R)
c2_snp_pos = [120, 180, 240, 300, 360, 420, 480, 540, 600, 660, 720, 780]
for p in c2_snp_pos:
    seq_c2_S[p] = alt_base(seq_c2_S[p])
seq_c2_R = "".join(seq_c2_R)
seq_c2_S = "".join(seq_c2_S)
# Single-copy anchor gene so FLD/EM has clean background
seq_bg = rand_seq(1000)

ref4 = os.path.join(t4, "tx.fa")
with open(ref4, "w") as f:
    f.write(f">c1_R\n{seq_c1_R}\n>c1_S\n{seq_c1_S}\n>c2_R\n{seq_c2_R}\n>bg_R\n{seq_bg}\n")

cl4 = os.path.join(t4, "clusters.tsv")
with open(cl4, "w") as f:
    f.write("CL1\tc1_R,c1_S\n")
    f.write("CL2\tc2_R\n")
    f.write("BG1\tbg_R\n")

anc4 = os.path.join(t4, "ancestry.tsv")
with open(anc4, "w") as f:
    f.write("GeneID\tLineage\n")
    f.write("c1_R\tR\nc1_S\tS\nc2_R\tR\nbg_R\tR\n")

tgt4 = os.path.join(t4, "targets.txt")
with open(tgt4, "w") as f:
    f.write("c1_R\nc1_S\nc2_R\n")

# Population SNP DB:
#  - c1_R carries 8 clean diagnostic SNPs (AF_R=0.0, AF_S=1.0), while c1_S has NO SNP entries (asymmetric!)
#    Because c1_R == c1_S identically, every read from c1_R or c1_S has NM=0 on BOTH copies and matches REF!
#    Without tie-guard, SNP engine evaluates c1_R (p_R ~ 0.99) and biases ALL 400 reads to c1_R (400 vs 0)!
#    With 1.1.2 tie-guard, cross-lineage min_nm tie suppresses SNP scoring -> exact 200 vs 200!
#  - c2_R carries the 12 clean diagnostic SNPs (AF_R=0.0, AF_S=1.0) PLUS 4 poison ILS SNPs (AF_R=1.0, AF_S=0.0)
#    at positions where c2_R and c2_S are identical (runtime --snp-clean must drop the 4 poison SNPs!)
snp4 = os.path.join(t4, "pop.lq.tsv")
rows4 = []
for p in [150, 250, 350, 450, 550, 650, 750]:
    rows4.append(("c1_R", p, seq_c1_R[p], alt_base(seq_c1_R[p]), "0.0,1.0"))
c2_all = []
for p in c2_snp_pos:
    c2_all.append((p, seq_c2_R[p], alt_base(seq_c2_R[p]), "0.0,1.0"))
for p in [140, 340, 520, 740]:  # directional poison ILS (AF_R=1.0, AF_S=0.0 on an R copy!)
    c2_all.append((p, seq_c2_R[p], alt_base(seq_c2_R[p]), "1.0,0.0"))
c2_all.sort()
for p, r, a, af in c2_all:
    rows4.append(("c2_R", p, r, a, af))
with open(snp4, "w") as f:
    f.write(f"#LQSNP\tmode=population\tlineages=R,S\tn={len(rows4)}\n")
    for tid, p, r, a, af in rows4:
        f.write(f"{tid}\t{p}\t{r}\t{a}\t{af}\n")

# Simulate RNA-seq sample:
#   - 400 conserved-region PE fragments [50..760] where c1_R == c1_S (NM=0 on both!) + 50 unique 3' anchor frags each
#     -> true c1_R = 250, c1_S = 250
#   - 100 PE fragments from c2_R + 100 from MISSING c2_S (true c2_R=100, CL2|unassembled_S=100)
#   - 100 PE fragments from bg_R
r1_4 = os.path.join(t4, "rna_1.fq")
r2_4 = os.path.join(t4, "rna_2.fq")
rid = 0
with open(r1_4, "w") as f1, open(r2_4, "w") as f2:
    def sim_frags(seq, n, lo=50, hi=None):
        global rid
        ins = 240
        if hi is None:
            hi = len(seq) - ins - 50
        for _ in range(n):
            st = rng.randint(lo, hi)
            s1 = seq[st:st + 100]
            s2 = revcomp(seq[st + ins - 100:st + ins])
            rid += 1
            q = "I" * 100
            f1.write(f"@r{rid}/1\n{s1}\n+\n{q}\n")
            f2.write(f"@r{rid}/2\n{s2}\n+\n{q}\n")
    sim_frags(seq_c1_R, 400, lo=50, hi=540)   # conserved [50..780]: identical on c1_R & c1_S!
    sim_frags(seq_c1_R, 50,  lo=740, hi=755)  # unique 3' anchor covering 920/960 on c1_R
    sim_frags(seq_c1_S, 50,  lo=740, hi=755)  # unique 3' anchor covering 920/960 on c1_S
    sim_frags(seq_c2_R, 100)
    sim_frags(seq_c2_S, 100)
    sim_frags(seq_bg, 100)

# Step 01 Theta
run_cmd([LQ, "theta", "-c", cl4, "-f", ref4, "-r1", r1_4, "-r2", r2_4, "-k", "21", "-t", "2", "-o", t4, "--binary"])
theta4 = os.path.join(t4, "Global_Theta_Matrix.lqb")

def run_quant_and_read(tag, extra_args):
    out_tsv = os.path.join(t4, f"em_{tag}.tsv")
    run_cmd([
        LQ, "quant", "--r1", r1_4, "--r2", r2_4, "--aligner", "lqmapper",
        "--fasta", ref4, "-a", anc4, "-t", theta4, "--target-ids", tgt4,
        "--snp-db", snp4, "--snp-clean", "--threads", "2", "-o", out_tsv
    ] + extra_args)
    res = {}
    with open(out_tsv) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix_g = hdr.index("AlleleID")
        ix_r = hdr.index("EM_Allocated_Reads")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) > max(ix_g, ix_r):
                res[p[ix_g]] = float(p[ix_r])
    return res

# (a) --no-snp-tie-guard + --lineage-rescue: confirm tie theft bias exists when tie-guard is OFF
res_notg = run_quant_and_read("notg", ["--no-snp-tie-guard", "--lineage-rescue"])
print(f"  [no-tie-guard 1a] c1_R={res_notg.get('c1_R', 0):.1f}, c1_S={res_notg.get('c1_S', 0):.1f}, c2_R={res_notg.get('c2_R', 0):.1f}, CL2|unasm_S={res_notg.get('CL2|unassembled_S', 0):.1f}")
assert abs(res_notg["c1_R"] - res_notg["c1_S"]) > 100.0, "expected strong asymmetric tie-theft bias when --no-snp-tie-guard is set"

# (b) Default 1.1.2 tie-guard + --snp-clean + --lineage-rescue (1a)
res_1a = run_quant_and_read("tg_1a", ["--lineage-rescue"])
print(f"  [tie-guard 1a]    c1_R={res_1a.get('c1_R', 0):.1f}, c1_S={res_1a.get('c1_S', 0):.1f}, c2_R={res_1a.get('c2_R', 0):.1f}, CL2|unasm_S={res_1a.get('CL2|unassembled_S', 0):.1f}")
assert abs(res_1a["c1_R"] - 250.0) < 2.0 and abs(res_1a["c1_S"] - 250.0) < 2.0, (
    f"tie-guard 1a failed to keep exact unbiased 250/250 split on CL1: {res_1a}"
)
assert res_1a.get("CL2|unassembled_S", 0.0) > 80.0 and abs(res_1a.get("c2_R", 0.0) - 100.0) < 20.0, (
    f"tie-guard 1a failed to rescue missing CL2 S copy: {res_1a}"
)

# (c) Default 1.1.2 tie-guard + --snp-clean + --unassembled-copies (1c)
res_1c = run_quant_and_read("tg_1c", ["--unassembled-copies"])
print(f"  [tie-guard 1c]    c1_R={res_1c.get('c1_R', 0):.1f}, c1_S={res_1c.get('c1_S', 0):.1f}, c2_R={res_1c.get('c2_R', 0):.1f}, CL2|unasm_S={res_1c.get('CL2|unassembled_S', 0):.1f}")
assert abs(res_1c["c1_R"] - 250.0) < 2.0 and abs(res_1c["c1_S"] - 250.0) < 2.0, (
    f"tie-guard 1c failed to keep exact unbiased 250/250 split on CL1: {res_1c}"
)
assert res_1c.get("CL2|unassembled_S", 0.0) > 80.0 and abs(res_1c.get("c2_R", 0.0) - 100.0) < 20.0, (
    f"tie-guard 1c failed to rescue missing CL2 S copy: {res_1c}"
)
print("  [PASS] TEST 4: tie-guard keeps exact 250/250 on intact tied cluster AND rescues missing-copy Scenario c in both 1a & 1c!")
print("\nALL LineageQuant 1.1.2 pop-SNP & tie-guard selftests PASSED!")
PY
