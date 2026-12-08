#!/bin/bash
###############################################################################
# tests/lqmap_v112_selftest_and_bench.sh
# 1) Functional unit self-test for v1.1.2 lqmapper (strict) + lqmapall (permissive):
#    verifies overhang soft-clipping, missing-UTR boundary mate rescue, 1-2 bp indels,
#    exact polyploid allele separation, and 0% false positives on random noise.
# 2) Realistic-scale WSL benchmark comparing v1.1.1 baseline vs v1.1.2 lqmapper vs v1.1.2 lqmapall
#    (8,000 polyploid transcripts x 300,000 paired-end 150 bp reads, 8 threads).
###############################################################################
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
LQ_NEW="${1:-$HERE/../bin/lq}"
LQ_OLD="${2:-$HERE/../bin/lq.baseline_111}"
THREADS="${THREADS:-8}"

[ -x "$LQ_NEW" ] || { echo "x missing $LQ_NEW"; exit 1; }
W=$(mktemp -d /tmp/lq112_test_XXXXXX)
trap 'rm -rf "$W"' EXIT

echo "========================================================================"
echo "PART 1: lqmapper vs lqmapall functional unit self-test"
echo "  new: $LQ_NEW ($("$LQ_NEW" version))"
echo "========================================================================"

python3 - "$W/unit" <<'PY'
import gzip, os, random, sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
R = random.Random(20261204)
B = "ACGT"
def rnd(n): return "".join(R.choice(B) for _ in range(n))
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def mut_n(s, n):
    arr = list(s)
    for idx in R.sample(range(len(s)), n):
        arr[idx] = R.choice(B.replace(arr[idx], ""))
    return "".join(arr)

# Build 20 clusters x 2 alleles (3% diverged) with explicit 300 bp unannotated 5' and 3' UTRs
tx_cds = {}
tx_full = {}
anc_rows = ["GeneID\tAncestry"]
for c in range(20):
    full_a = rnd(1800)  # [0:300]=5'UTR, [300:1500]=CDS (1200bp), [1500:1800]=3'UTR
    full_b = mut_n(full_a, 54)  # 3% diverged paralog
    tx_full[f"C{c:02d}_A"] = full_a
    tx_full[f"C{c:02d}_B"] = full_b
    tx_cds[f"C{c:02d}_A"] = full_a[300:1500]
    tx_cds[f"C{c:02d}_B"] = full_b[300:1500]
    anc_rows.append(f"C{c:02d}_A\tA")
    anc_rows.append(f"C{c:02d}_B\tB")

with open(f"{out}/cds.fa", "w") as f:
    for k, v in tx_cds.items():
        f.write(f">{k}\n{v}\n")
with open(f"{out}/anc.tsv", "w") as f:
    f.write("\n".join(anc_rows) + "\n")

r1_lines, r2_lines = [], []
def add_pair(name, s1, s2):
    q = "I" * len(s1)
    r1_lines.append(f"@{name}/1\n{s1}\n+\n{q}\n")
    r2_lines.append(f"@{name}/2\n{s2}\n+\n{q}\n")

# Class A: 200 clean interior CDS pairs from allele A (150 bp, frag 300 bp)
for i in range(200):
    c = i % 20
    s = tx_cds[f"C{c:02d}_A"]
    p = 200 + (i * 17) % 600
    add_pair(f"clsA_C{c:02d}_A_{i}", s[p:p+150], rc(s[p+150:p+300]))

# Class B: 200 missing-UTR overhang pairs (mate 2 overhangs 45 bp past 3' CDS stop into 3'UTR!)
for i in range(200):
    c = i % 20
    full = tx_full[f"C{c:02d}_A"]
    # CDS is [300:1500]. Fragment [1245:1545] -> R1=[1245:1395] (inside CDS), R2=rc([1395:1545]) (105bp CDS + 45bp 3'UTR!)
    add_pair(f"clsB_C{c:02d}_A_{i}", full[1245:1395], rc(full[1395:1545]))

# Class C: 200 missing-UTR boundary mate pairs (mate 1 near 3' CDS end, mate 2 completely in 3'UTR!)
for i in range(200):
    c = i % 20
    full = tx_full[f"C{c:02d}_A"]
    # Fragment [1340:1670] -> R1=[1340:1490] (clean inside CDS), R2=rc([1520:1670]) (100% outside CDS in 3'UTR!)
    add_pair(f"clsC_C{c:02d}_A_{i}", full[1340:1490], rc(full[1520:1670]))

# Class D: 200 1-2bp indel pairs inside CDS (R1 has 1bp deletion at pos 75 or 2bp insertion at pos 75)
for i in range(200):
    c = i % 20
    s = tx_cds[f"C{c:02d}_A"]
    p = 250 + (i * 13) % 500
    if i % 2 == 0:
        # 1bp deletion in read relative to ref (ref spans 151bp)
        m1 = s[p:p+75] + s[p+76:p+151]
    else:
        # 2bp insertion in read relative to ref (ref spans 148bp)
        m1 = s[p:p+75] + "AC" + s[p+75:p+148]
    m2 = rc(s[p+160:p+310])
    add_pair(f"clsD_C{c:02d}_A_{i}", m1, m2)

# Class E: 200 purely random noise pairs (must stay 0% mapped!)
for i in range(200):
    add_pair(f"clsE_noise_{i}", rnd(150), rnd(150))

with gzip.open(f"{out}/R1.fq.gz", "wt") as f: f.writelines(r1_lines)
with gzip.open(f"{out}/R2.fq.gz", "wt") as f: f.writelines(r2_lines)
print("Built unit test: 40 CDS transcripts, 1000 pairs (200 each of A/B/C/D/E)")
PY

"$LQ_NEW" map --aligner lqmapper --fasta "$W/unit/cds.fa" --r1 "$W/unit/R1.fq.gz" --r2 "$W/unit/R2.fq.gz" --threads 4 > "$W/unit/strict.sam" 2> "$W/unit/strict.log"
"$LQ_NEW" map --aligner lqmapall --fasta "$W/unit/cds.fa" --r1 "$W/unit/R1.fq.gz" --r2 "$W/unit/R2.fq.gz" --threads 4 > "$W/unit/all.sam" 2> "$W/unit/all.log"

python3 - "$W/unit/strict.sam" "$W/unit/all.sam" <<'PY'
import sys
from collections import defaultdict

def parse(path):
    # qname -> set of mapped rnames, primary rname, and cigars
    mp = defaultdict(set)
    prim = {}
    cigs = defaultdict(list)
    for line in open(path):
        if line.startswith("@"): continue
        p = line.rstrip("\n").split("\t")
        qn, flg, rn, cig = p[0], int(p[1]), p[2], p[5]
        if not (flg & 4) and rn != "*":
            mp[qn].add(rn)
            if not (flg & 256) and qn not in prim:
                prim[qn] = rn
            cigs[qn].append(cig)
    return mp, prim, cigs

st_mp, st_prim, st_cig = parse(sys.argv[1])
al_mp, al_prim, al_cig = parse(sys.argv[2])

fail = 0
def check(cond, msg):
    global fail
    print(("  ok   " if cond else "  FAIL ") + msg)
    if not cond: fail = 1

for cls, label in [
    ("clsA", "Interior CDS"),
    ("clsB", "3'UTR Overhang (45bp)"),
    ("clsC", "3'UTR Boundary Mate"),
    ("clsD", "1-2bp Indel in CDS"),
    ("clsE", "Random Noise (FP check)"),
]:
    st_hit = st_top = al_hit = al_top = 0
    for i in range(200):
        c = i % 20
        qn = f"{cls}_noise_{i}" if cls == "clsE" else f"{cls}_C{c:02d}_A_{i}"
        truth = f"C{c:02d}_A"
        if qn in st_mp:
            st_hit += 1
            if st_prim.get(qn) == truth: st_top += 1
        if qn in al_mp:
            al_hit += 1
            if al_prim.get(qn) == truth: al_top += 1
    print(f"  [{cls}] {label:<24s} | lqmapper: {st_hit:3d}/200 (top=truth {st_top:3d}) | lqmapall: {al_hit:3d}/200 (top=truth {al_top:3d})")
    if cls == "clsA":
        check(st_hit == 200 and st_top == 200 and al_hit == 200 and al_top == 200, "Class A: both 200/200 top=truth")
    elif cls == "clsB":
        check(st_hit == 0 and al_hit >= 198 and al_top >= 198, "Class B: lqmapper 0/200, lqmapall rescues overhang with top=truth")
    elif cls == "clsC":
        check(st_hit == 0 and al_hit >= 198 and al_top >= 198, "Class C: lqmapper 0/200, lqmapall rescues missing-UTR boundary mate with top=truth")
    elif cls == "clsD":
        check(st_hit == 0 and al_hit >= 195 and al_top >= 195, "Class D: lqmapper 0/200, lqmapall rescues 1-2bp indels with top=truth")
    elif cls == "clsE":
        check(st_hit == 0 and al_hit == 0, "Class E: 0/200 false positives on random noise")

# Verify CIGAR contains S for clsB and I/D for clsD in lqmapall
b_s = sum(1 for i in range(200) if any("S" in cg for cg in al_cig.get(f"clsB_C{i%20:02d}_A_{i}", [])))
d_id = sum(1 for i in range(200) if any(("I" in cg or "D" in cg) for cg in al_cig.get(f"clsD_C{i%20:02d}_A_{i}", [])))
check(b_s >= 195, f"Class B soft-clip CIGARs emitted: {b_s}/200")
check(d_id >= 195, f"Class D indel (I/D) CIGARs emitted: {d_id}/200")

sys.exit(1 if fail else 0)
PY

echo
echo "========================================================================"
echo "PART 2: Realistic-scale speed & accuracy benchmark (8,000 tx x 300k pairs, $THREADS threads)"
echo "========================================================================"

python3 - "$W/bench" <<'PY'
import gzip, os, random, sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
R = random.Random(20261205)
B = "ACGT"
def rnd(n): return "".join(R.choice(B) for _ in range(n))
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def mut_rate(s, rate):
    arr = list(s)
    n = int(len(s) * rate)
    for idx in R.sample(range(len(s)), min(n, len(s))):
        arr[idx] = R.choice(B.replace(arr[idx], ""))
    return "".join(arr)

# 1,000 clusters x 8 paralogs = 8,000 transcripts (~10.4 Mb)
tx_cds = []
tx_full = []
tx_names = []
with open(f"{out}/tx.fa", "w") as fa, open(f"{out}/anc.tsv", "w") as an:
    an.write("GeneID\tAncestry\n")
    for c in range(1000):
        base = rnd(1700)  # [0:200] 5'UTR, [200:1500] CDS (1300bp), [1500:1700] 3'UTR
        for a in range(8):
            full = base if a == 0 else mut_rate(base, 0.01 + 0.005 * (a % 4))
            cds = full[200:1500]
            nm = f"G{c:04d}_{a}.t1"
            tx_names.append(nm)
            tx_cds.append(cds)
            tx_full.append(full)
            fa.write(f">{nm}\n{cds}\n")
            an.write(f"{nm}\tH{a%2+1}\n")

N = 300000
q = "I" * 150
with gzip.open(f"{out}/R1.fq.gz", "wt", compresslevel=1) as f1, gzip.open(f"{out}/R2.fq.gz", "wt", compresslevel=1) as f2:
    for i in range(N):
        u = R.random()
        if u < 0.25:
            # 25% truly unmapped background (intronic/intergenic/rRNA)
            s1, s2 = rnd(150), rnd(150)
        else:
            idx = R.randrange(len(tx_cds))
            cds, full = tx_cds[idx], tx_full[idx]
            if u < 0.65:
                # 40% normal interior CDS pairs with 0.5% seq error
                p = R.randrange(0, len(cds) - 310)
                s1 = mut_rate(cds[p:p+150], 0.005)
                s2 = mut_rate(rc(cds[p+150:p+300]), 0.005)
            elif u < 0.80:
                # 15% unseen divergent allele (4% divergence)
                div = mut_rate(cds, 0.04)
                p = R.randrange(0, len(div) - 310)
                s1 = div[p:p+150]
                s2 = rc(div[p+150:p+300])
            elif u < 0.90:
                # 10% missing-UTR overhang (3' overhang 30..60bp)
                ov = R.randint(30, 60)
                end = 1500 + ov
                s1 = full[end-300:end-150]
                s2 = rc(full[end-150:end])
            elif u < 0.95:
                # 5% missing-UTR boundary mate (R1 near 3' CDS end, R2 completely in 3'UTR)
                s1 = full[1340:1490]
                s2 = rc(full[1520:1670])
            else:
                # 5% 1bp indel in R1
                p = R.randrange(0, len(cds) - 320)
                s1 = cds[p:p+70] + cds[p+71:p+151]
                s2 = rc(cds[p+155:p+305])
        f1.write(f"@p{i}/1\n{s1}\n+\n{q}\n")
        f2.write(f"@p{i}/2\n{s2}\n+\n{q}\n")
print(f"Built benchmark: 8,000 transcripts (10.4 Mb), {N:,} paired-end 150bp reads")
PY

# Pre-build shared lqmap.k21.bin index once so timing measures pure align+scan+EM
"$LQ_NEW" map --fasta "$W/bench/tx.fa" --r1 "$W/unit/R1.fq.gz" --r2 "$W/unit/R2.fq.gz" --map-cache "$W/bench/lqmap.k21.bin" --threads "$THREADS" > /dev/null 2>&1 || true

run_one () {
  local label=$1 bin=$2 aln=$3 out=$4
  local t0 t1
  t0=$(python3 -c 'import time; print(time.perf_counter())')
  "$bin" quant --r1 "$W/bench/R1.fq.gz" --r2 "$W/bench/R2.fq.gz" \
    --aligner "$aln" --map-cache "$W/bench/lqmap.k21.bin" --threads "$THREADS" \
    --fasta "$W/bench/tx.fa" -a "$W/bench/anc.tsv" \
    --nm-weight auto --eff-len eff --em-accel squarem \
    -o "$out" > "$W/bench/${label}.log" 2>&1
  t1=$(python3 -c 'import time; print(time.perf_counter())')
  local dt=$(python3 -c "print(f'{$t1 - $t0:.2f}')")
  echo "  [$label] wall=${dt}s  |  $(grep -m1 'overall ' "$W/bench/${label}.log")"
}

if [ -x "$LQ_OLD" ]; then
  run_one "v1.1.1_lqmap" "$LQ_OLD" "lqmap" "$W/bench/em_111.tsv"
fi
run_one "v1.1.2_lqmapper" "$LQ_NEW" "lqmapper" "$W/bench/em_112_strict.tsv"
run_one "v1.1.2_lqmapall" "$LQ_NEW" "lqmapall" "$W/bench/em_112_all.tsv"

if [ -s "$W/bench/em_111.tsv" ]; then
  python3 - "$W/bench/em_111.tsv" "$W/bench/em_112_strict.tsv" "$W/bench/em_112_all.tsv" <<'PY'
import math, sys

def load(p):
    d = {}
    with open(p) as f:
        h = f.readline().rstrip("\n").split("\t")
        ia, ir = h.index("AlleleID"), h.index("EM_Allocated_Reads")
        for l in f:
            x = l.rstrip("\n").split("\t")
            d[x[ia]] = float(x[ir])
    return d

d111, d112, dall = load(sys.argv[1]), load(sys.argv[2]), load(sys.argv[3])
keys = sorted(d111.keys())
s111 = sum(d111.values())
s112 = sum(d112.values())
sall = sum(dall.values())
diffs = [abs(d111[k] - d112[k]) for k in keys]
max_d = max(diffs)
mean_d = sum(diffs) / len(diffs)
# Pearson r between 1.1.1 and 1.1.2 strict
xs = [d111[k] for k in keys]
ys = [d112[k] for k in keys]
mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
r = sum((a-mx)*(b-my) for a,b in zip(xs,ys)) / math.sqrt(sum((a-mx)**2 for a in xs)*sum((b-my)**2 for b in ys))
exact_same = sum(1 for d in diffs if d <= 1e-6)
print(f"  [Equivalence v1.1.1 vs v1.1.2 lqmapper]")
print(f"    total reads: {s111:,.2f} vs {s112:,.2f} (diff {s112 - s111:+.2f})")
print(f"    exact targets (|diff|<=1e-6): {exact_same}/{len(keys)} | max_diff={max_d:.4f} | mean_diff={mean_d:.6f} | Pearson r={r:.8f}")
print(f"  [Recovery v1.1.2 lqmapall]")
print(f"    total reads: {sall:,.2f} (+{sall - s112:,.0f} rescued reads, +{100.0*(sall-s112)/300000:.2f}% of library)")
PY
fi

echo "ALL_V112_BENCH_DONE"
