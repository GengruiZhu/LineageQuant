#!/bin/bash
###############################################################################
# tests/calibrate_lineage_selftest.sh -- 1.1.1 "1b": lineage factor calibrated from a confusion matrix of
# uniquely-aligned fragments (--calibrate-lineage)
#   bash tests/calibrate_lineage_selftest.sh [path/to/lq]        (default: bin/lq of this package)
#
# Two FULLY INDEPENDENT synthetic datasets ("small", "large" -- own tx.fa/ancestry/theta/markers/reads each, no
# shared file), built by the same generator with different sizes, so one is below and the other above the
# default --calib-min-bucket (200). Each dataset has:
#   - a padding cluster {S1 (lineage S), R1 (lineage R)}, identical sequence, lineage-diagnostic columns --
#     orphan_factor_selftest.sh's own proven setup, present only to keep the file shapes known-good. Every one
#     of its fragments ties S1/R1 (ents.size() == 2) and never reaches the ents.size() == 1 path "1b"
#     calibrates from, so it contributes nothing to the matrix either way.
#   - "good" orphan genes, single-copy, labelled lineage S in ancestry.tsv, each given its OWN non-overlapping
#     300bp slice of a long S-marker source sequence (every slice is spaced a full 300bp apart, so no two
#     orphans -- good, bad, in either dataset -- share so much as one 25-mer; verified locally before this was
#     staged, after an earlier, overlapping-slice version of this generator was caught failing exactly that).
#     Every 25-mer anywhere in the source is chunked into the marker FASTA, so every fragment of a "good"
#     orphan is deterministically classified Specific(S) (true lineage S, marker calls S -- a CORRECT call).
#   - "bad" orphan genes: same construction, but sliced from an R-marker source while still labelled S in
#     ancestry.tsv -> every fragment is classified Specific(R) (true lineage S, marker calls R -- a
#     DELIBERATE, 100%-reproducible MISCALL). There is no sampling noise anywhere in this: every orphan of a
#     group behaves identically, so with G good and B bad orphans x R read pairs each, pass 1 must see
#     P(call=S|true=S) = G/(G+B) and P(call=R|true=S) = B/(G+B) EXACTLY, aggregated over however many
#     hit-count buckets the matrix actually lands in (the check below does not assume any particular bucket
#     count -- it weights by each bucket's own fragment count, which is correct regardless of binning).
#   small dataset: 3 good + 1 bad orphans x 5 read pairs = 20 fragments (< the default --calib-min-bucket 200)
#   large dataset: 18 good + 6 bad orphans x 10 read pairs = 240 fragments (>= 200), same 3:1 ratio
# checking:
#   1  small, --calibrate-lineage auto (no override): dies (too few fragments), names --calib-min-bucket/force
#   2  small, --calibrate-lineage force: does NOT die, warns, and the finalised matrix matches 3:1 exactly
#   3  small, --calibrate-lineage auto --calib-min-bucket 15: succeeds (20 >= 15), same matrix
#   4  large, --calibrate-lineage auto (default --calib-min-bucket 200): succeeds, matrix matches 3:1 exactly
#   5  large, --calibrate-lineage off vs no flag at all: byte-identical .part (off is a true no-op)
#   6  an aligner this feature does not support (bowtie2) with --calibrate-lineage: dies with that explanation
# Needs python3 (standard library only). Writes to a temporary directory and removes it.
###############################################################################
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LQ=${1:-$HERE/../bin/lq}
[ -x "$LQ" ] || { echo "x no executable $LQ (bash build.sh first)"; exit 1; }
"$LQ" quant -h 2>&1 | grep -q "calibrate-lineage" || { echo "x $LQ has no --calibrate-lineage (not the 1.1.1 \"1b\" build)"; exit 1; }
unset LQ_COMPAT_100 LQ_COMPAT_LINEAGE LQ_DEBUG_1A LQ_DEBUG_CALIB
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
fail=0
ok () { echo "  ok   $*"; }
bad () { echo "  FAIL $*"; fail=1; }

python3 - "$T" <<'PY'
import gzip, os, random, sys
T = sys.argv[1]
B = "ACGT"
K = 25

def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def chunks(seq): return [seq[i:i + K] for i in range(len(seq) - K + 1)]

def make_dataset(d, seed, n_good, n_bad, reads_each, n_pad_reads):
    os.makedirs(d + "/data", exist_ok=True)
    R = random.Random(seed)
    def rnd(n): return "".join(R.choice(B) for _ in range(n))

    # padding cluster (orphan_factor_selftest.sh's own proven setup)
    L = 1000
    base = [R.choice(B) for _ in range(L)]
    sites = list(range(20, L - 20, 25))
    R1l = base[:]
    for p in sites: R1l[p] = R.choice([b for b in B if b != base[p]])
    S1, R1 = "".join(base), "".join(R1l)

    # marker sources, long enough for every orphan to get its own 300bp slice spaced 300bp apart (no overlap)
    SMK = rnd(n_good * 300 + 500)
    RMK = rnd(n_bad * 300 + 500)
    mk_s, mk_r = chunks(SMK), chunks(RMK)

    tx = [(">S1", S1), (">R1", R1)]
    anc = [("S1", "S"), ("R1", "R")]
    ids = ["S1", "R1"]
    r1, r2 = [], []
    rid = [0]

    def add_orphan(tag, i, source, off):
        name = f"{tag}{i}"
        window = source[off:off + 300]
        tx.append((f">{name}", window))
        anc.append((name, "S"))   # both groups are labelled lineage S -- "bad" orphans are a deliberate miscall
        ids.append(name)
        m1, m2 = window[:150], rc(window[150:300])
        for _ in range(reads_each):
            rid[0] += 1
            r1.append(f"@o{rid[0]}\n{m1}\n+\n{'I' * len(m1)}\n")
            r2.append(f"@o{rid[0]}\n{m2}\n+\n{'I' * len(m2)}\n")

    off = 0
    for i in range(n_good): add_orphan("g", i, SMK, off); off += 300
    off = 0
    for i in range(n_bad): add_orphan("b", i, RMK, off); off += 300

    pm1, pm2 = S1[400:550], rc(S1[700:850])
    for i in range(n_pad_reads):
        rid[0] += 1
        r1.append(f"@p{rid[0]}\n{pm1}\n+\n{'I' * len(pm1)}\n")
        r2.append(f"@p{rid[0]}\n{pm2}\n+\n{'I' * len(pm2)}\n")

    open(d + "/tx.fa", "w").write("".join(f"{h}\n{s}\n" for h, s in tx))
    open(d + "/ancestry.tsv", "w").write("GeneID\tAncestry\n" + "".join(f"{g}\t{l}\n" for g, l in anc))
    open(d + "/theta.tsv", "w").write("Cluster_ID\tAllele_ID\tUnique_Probes\tRaw_Hits\tLR_Count\tTheta\tPrior_Status\tShrinkage_Used\n"
                                       "C1\tS1\t3\t30\t0\t0.5\tKmer_Inferred\tNA\nC1\tR1\t3\t30\t0\t0.5\tKmer_Inferred\tNA\n")
    open(d + "/ids.txt", "w").write("".join(i + "\n" for i in ids))
    open(d + "/mk_S.fa", "w").write("".join(f">s{i}\n{k}\n" for i, k in enumerate(mk_s)))
    open(d + "/mk_R.fa", "w").write("".join(f">r{i}\n{k}\n" for i, k in enumerate(mk_r)))
    with gzip.open(d + "/data/frag_R1.fq.gz", "wt") as f: f.writelines(r1)
    with gzip.open(d + "/data/frag_R2.fq.gz", "wt") as f: f.writelines(r2)
    return n_good + n_bad, (n_good + n_bad) * reads_each

os.makedirs(T + "/small"); os.makedirs(T + "/large")
n_orph_s, n_frag_s = make_dataset(T + "/small", 2026120301, 3, 1, 5, 20)
n_orph_l, n_frag_l = make_dataset(T + "/large", 2026120302, 18, 6, 10, 100)
print(f"small: {n_orph_s} orphans, {n_frag_s} calibration fragments (ratio 3:1)", file=sys.stderr)
print(f"large: {n_orph_l} orphans, {n_frag_l} calibration fragments (ratio 3:1)", file=sys.stderr)
PY

EMO=(--nm-weight auto --theta-prior-lr 1.0 --theta-prior-kmer 0.0 --theta-prior-cap 0.0 --eff-len eff
     --p-weight-specific 1.0 --p-weight-conflict 0.0 --p-weight-none 0.0 --p-alpha 0.0 --p-floor 0.001)
quant () {   # name  dataset(small|large)  extra-args...
  local n=$1 d=$2; shift 2
  LQ_DEBUG_CALIB=1 "$LQ" quant --r1 "$T/$d/data/frag_R1.fq.gz" --r2 "$T/$d/data/frag_R2.fq.gz" --aligner lqmap \
    --map-cache "$T/$d/lqmap.k21.bin" --threads 2 -a "$T/$d/ancestry.tsv" -t "$T/$d/theta.tsv" --fasta "$T/$d/tx.fa" \
    --no-pool "${EMO[@]}" --target-ids "$T/$d/ids.txt" --markers "S:$T/$d/mk_S.fa" --markers "R:$T/$d/mk_R.fa" \
    --kmer-len 25 --marker-cache "$T/$d/mk_$n.k25.bin" --part-out "$T/p_$n.part" "$@" > "$T/quant_$n.log" 2>&1
  return $?
}
check_matrix () {   # logfile  expect_S_given_S  expect_R_given_S
  python3 - "$1" "$2" "$3" <<'PY'
import re, sys
log, exp_ss, exp_rs = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
rows = {}   # (bucket, true, call) -> P
bucket_n = {}   # bucket -> n (bucket-wide total; the same value is printed on every (true,call) line of it)
for l in open(log):
    if not l.startswith("[calib-debug]"): continue
    m = re.match(r"\[calib-debug\] bucket=(\d+) edge=(-?\d+) n=(\d+) true=\d+\((\w+)\) call=\d+\((\w+)\) P=([\d.]+)", l.strip())
    if not m: print(f"  FAIL unparseable calib-debug line: {l.strip()}"); sys.exit(1)
    b = int(m[1])
    rows[(b, m[4], m[5])] = float(m[6])
    bucket_n[b] = int(m[3])
if not rows:
    print("  FAIL no [calib-debug] lines at all"); sys.exit(1)
# every true=S fragment in this test IS a uniquely-aligned fragment with true lineage S (there are zero
# true=R calibration fragments anywhere in the generator: only "good"/"bad" S-labelled orphans feed pass 1,
# the padding cluster's S1/R1 never reach ents.size() == 1), so each bucket's n IS exactly its true=S count --
# weight by it directly. Correct regardless of how many buckets the hit counts actually split into.
buckets = sorted(b for b in bucket_n if (b, "S", "S") in rows or (b, "S", "R") in rows)
den = sum(bucket_n[b] for b in buckets)
ok = True
for c, exp in (("S", exp_ss), ("R", exp_rs)):
    num = sum(bucket_n[b] * rows[(b, "S", c)] for b in buckets if (b, "S", c) in rows)
    agg = num / den if den > 0 else float("nan")
    if den == 0 or abs(agg - exp) > 1e-6:
        print(f"  FAIL true=S call={c}: aggregate P={agg} over {len(buckets)} bucket(s) (expected {exp} exactly, total n={den})"); ok = False
    else:
        print(f"  ok   true=S call={c}: aggregate P={agg} over {len(buckets)} bucket(s) (total n={den})")
sys.exit(0 if ok else 1)
PY
}

# 1: small, auto (default min-bucket 200) -> must die, naming calib-min-bucket and force
quant small_auto small --calibrate-lineage auto
rc1=$?
if [ $rc1 -ne 0 ] && grep -q "calib-min-bucket" "$T/quant_small_auto.log" && grep -q "force" "$T/quant_small_auto.log"; then
  ok "small + auto (20 < 200): dies, names --calib-min-bucket and force"
else
  bad "small + auto: rc=$rc1 (expected nonzero); $(tail -3 "$T/quant_small_auto.log")"
fi

# 2: small, force -> does not die, warns, aggregate matrix matches 3:1 exactly
quant small_force small --calibrate-lineage force
rc2=$?
if [ $rc2 -eq 0 ] && grep -q "WARN.*force" "$T/quant_small_force.log"; then
  ok "small + force: rc=0, warns about the thin bucket"
else
  bad "small + force: rc=$rc2 (expected 0 with a WARN); $(tail -5 "$T/quant_small_force.log")"
fi
check_matrix "$T/quant_small_force.log" 0.75 0.25 || fail=1

# 3: small, auto with a lowered --calib-min-bucket -> succeeds (20 >= 15), same matrix
quant small_lowered small --calibrate-lineage auto --calib-min-bucket 15
rc3=$?
[ $rc3 -eq 0 ] && ok "small + auto --calib-min-bucket 15: rc=0 (20 >= 15)" || bad "small + auto --calib-min-bucket 15: rc=$rc3"
check_matrix "$T/quant_small_lowered.log" 0.75 0.25 || fail=1

# 4: large, auto (default min-bucket 200) -> succeeds, aggregate matrix matches 3:1 exactly
quant large_auto large --calibrate-lineage auto
rc4=$?
[ $rc4 -eq 0 ] && ok "large + auto (240 >= 200): rc=0" || bad "large + auto: rc=$rc4; $(tail -5 "$T/quant_large_auto.log")"
check_matrix "$T/quant_large_auto.log" 0.75 0.25 || fail=1

# 5: off is a true no-op (byte-identical .part to not passing the flag at all) -- share one marker-cache
# path for this pair so the only difference between the two commands is the flag itself
cp "$T/large/mk_large_auto.k25.bin" "$T/large/mk_large_off.k25.bin" 2>/dev/null
quant large_off large --calibrate-lineage off
cp "$T/large/mk_large_off.k25.bin" "$T/large/mk_large_bare.k25.bin" 2>/dev/null
quant large_bare large
if cmp -s "$T/p_large_off.part" "$T/p_large_bare.part"; then
  ok "--calibrate-lineage off == no flag at all (byte-identical .part)"
else
  bad "--calibrate-lineage off differs from no flag: $(cmp "$T/p_large_off.part" "$T/p_large_bare.part" 2>&1 | head -1)"
fi

# 6: an unsupported aligner dies with the documented explanation, before doing any real work
"$LQ" quant --r1 "$T/large/data/frag_R1.fq.gz" --r2 "$T/large/data/frag_R2.fq.gz" --aligner bowtie2 -x "$T/nonexistent_index" \
  -a "$T/large/ancestry.tsv" -t "$T/large/theta.tsv" --calibrate-lineage auto -o "$T/bt2.tsv" > "$T/quant_bt2.log" 2>&1
rc6=$?
if [ $rc6 -ne 0 ] && grep -q "second scan" "$T/quant_bt2.log"; then
  ok "--aligner bowtie2 + --calibrate-lineage: dies up front with the documented reason"
else
  bad "--aligner bowtie2 + --calibrate-lineage: rc=$rc6 (expected a die naming the second-scan limitation); $(tail -3 "$T/quant_bt2.log")"
fi

echo; [ $fail = 0 ] && echo "calibrate-lineage self-test: all passed ($("$LQ" version))" || { echo "calibrate-lineage self-test: FAILED"; exit 1; }
