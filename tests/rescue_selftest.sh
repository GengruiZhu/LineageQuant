#!/bin/bash
###############################################################################
# tests/rescue_selftest.sh —— LineageQuant 1.1.1 --lineage-rescue: self-contained check on synthetic data (seconds)
#   bash tests/rescue_selftest.sh [path/to/lq]        (default: bin/lq of this package)
# Builds three clusters (two with a copy missing from the reference, one complete), k-mer markers and error-free reads,
# then checks:
#   1  missing copies: without rescue their fragments land on the other lineage; with rescue they go to
#      <cluster>|unassembled_<LINEAGE> and the cluster shares sum to one
#   2  restrict path: a missing copy close to a present copy of its own lineage -> fragments restricted to that copy
#   3  complete reference: rescue changes nothing
#   4  lq quant --part-out + lq em (on / off) == lq run in one process
#   5  1 vs 4 threads: identical output with rescue
# Needs python3 (standard library only). Writes to a temporary directory and removes it.
###############################################################################
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LQ=${1:-$HERE/../bin/lq}
[ -x "$LQ" ] || { echo "x no executable $LQ (bash build.sh first)"; exit 1; }
"$LQ" em -h 2>&1 | grep -q -- "--lineage-rescue" || { echo "x $LQ has no --lineage-rescue (not 1.1.1)"; exit 1; }
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
fail=0
ok () { echo "  ok   $*"; }
bad () { echo "  FAIL $*"; fail=1; }

python3 - "$T" <<'PY'
import random, gzip, os, sys
T = sys.argv[1]
B = "ACGT"
def rnd(R, n): return "".join(R.choice(B) for _ in range(n))
def mut(R, s, r):
    s = list(s)
    for i in range(len(s)):
        if R.random() < r: s[i] = R.choice([b for b in B if b != s[i]])
    return "".join(s)
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
K = 25
def kms(s): return {s[i:i + K] for i in range(len(s) - K + 1)}
def case(name, ref, src, clusters, anc, nreads, seed):
    R = random.Random(seed)
    d = os.path.join(T, name); os.makedirs(os.path.join(d, "data"), exist_ok=True)
    open(f"{d}/tx.fa", "w").write("".join(f">{k}\n{src[k]}\n" for k in ref))
    open(f"{d}/clusters.tsv", "w").write("".join(f"{c}\t{','.join(m)}\n" for c, m in clusters))
    open(f"{d}/ancestry.tsv", "w").write("".join(f"{k}\t{anc[k]}\n" for k in ref))
    open(f"{d}/target_ids.txt", "w").write("".join(f"{k}\n" for k in ref))
    L = sorted(set(anc.values()))
    ks = {l: set().union(*[kms(src[g]) for g in src if anc[g] == l]) for l in L}
    for l in L:
        other = set().union(*[ks[o] for o in L if o != l])
        open(f"{d}/mk_{l}.fa", "w").write("".join(f">{i}\n{k}\n" for i, k in enumerate(sorted(ks[l] - other))))
    r1, r2, i = [], [], 0
    for g, n in nreads.items():
        s = src[g]
        for _ in range(n):
            p = R.randint(0, len(s) - 300); f = s[p:p + 300]; i += 1
            r1.append(f"@r{i}/{g}\n{f[:100]}\n+\n{'I' * 100}\n"); r2.append(f"@r{i}/{g}\n{rc(f)[:100]}\n+\n{'I' * 100}\n")
    with gzip.open(f"{d}/data/S1_R1.fq.gz", "wt") as f: f.writelines(r1)
    with gzip.open(f"{d}/data/S1_R2.fq.gz", "wt") as f: f.writelines(r2)
R = random.Random(3)
b1 = rnd(R, 1500); a2 = mut(R, b1, 0.012); a1 = mut(R, b1, 0.08)
b2 = rnd(R, 1500); b3 = mut(R, b2, 0.06); a3 = mut(R, b2, 0.012)
b4 = rnd(R, 1500); a4 = mut(R, b4, 0.05)
src = dict(a1=a1, b1=b1, a2=a2, b2=b2, b3=b3, a3=a3, a4=a4, b4=b4)
anc = dict(a1="A", b1="B", a2="A", b2="B", b3="B", a3="A", a4="A", b4="B")
nr = dict(a1=600, b1=600, a2=900, b2=500, b3=500, a3=900, a4=600, b4=600)
case("missing", ["a1", "b1", "b2", "b3", "a4", "b4"], src, [("C1", ["a1", "b1"]), ("C2", ["b2", "b3"]), ("C3", ["a4", "b4"])], anc, nr, 1)
case("complete", list(src), src, [("C1", ["a1", "b1", "a2"]), ("C2", ["b2", "b3", "a3"]), ("C3", ["a4", "b4"])], anc, nr, 1)
R = random.Random(5)
b1 = rnd(R, 1500); a2 = mut(R, b1, 0.010); a1 = mut(R, a2, 0.012)
case("restrict", ["a1", "b1"], dict(a1=a1, b1=b1, a2=a2), [("C1", ["a1", "b1"])], dict(a1="A", b1="B", a2="A"), dict(a1=500, b1=500, a2=800), 2)
PY

run () {   # run CASE OUT THREADS [--lineage-rescue]
  local c=$T/$1 o=$2 t=$3; shift 3
  "$LQ" run --fasta "$c/tx.fa" --clusters "$c/clusters.tsv" --ancestry "$c/ancestry.tsv" --target-ids "$c/target_ids.txt" --ploidy allo \
    --markers "A:$c/mk_A.fa" --markers "B:$c/mk_B.fa" --lineage-kmer 25 --aligner lqmap -d "$c/data" -o "$c/$o" -t "$t" "$@" > "$c/$o.log" 2>&1
}
col () { awk -F'\t' -v g="$2" '$2 == g {print $5}' "$1"; }
share () { awk -F'\t' -v g="$2" '$2 == g {print $6}' "$1"; }

echo "== 1 missing copies"
run missing off 2 && run missing on 2 --lineage-rescue || bad "lq run failed (see $T/missing/*.log)"
E0=$T/missing/off/S1/EM_Final_Expression.tsv; E1=$T/missing/on/S1/EM_Final_Expression.tsv
u1=$(col "$E1" "C1|unassembled_A"); u2=$(col "$E1" "C2|unassembled_A")
awk -v x="${u1:-0}" 'BEGIN{exit !(x > 700)}' && ok "C1|unassembled_A = $u1 (900 fragments from the missing copy)" || bad "C1|unassembled_A = ${u1:-missing}"
awk -v x="${u2:-0}" 'BEGIN{exit !(x > 700)}' && ok "C2|unassembled_A = $u2 (900)" || bad "C2|unassembled_A = ${u2:-missing}"
awk -v a="$(col "$E0" b1)" -v b="$(col "$E1" b1)" 'BEGIN{exit !(a > 1400 && b < 800)}' && ok "b1: $(col "$E0" b1) -> $(col "$E1" b1) (600 true)" || bad "b1 not corrected"
s=$(awk -F'\t' '$1 == "C1" {s += $6} END {printf "%.4f", s}' "$E1"); [ "$s" = "1.0000" ] && ok "C1 shares sum to $s" || bad "C1 shares sum to $s"
awk -v x="$(col "$E1" a4)" -v y="$(col "$E0" a4)" 'BEGIN{exit !(x == y)}' && ok "complete cluster C3 unchanged" || bad "C3 changed"

echo "== 2 restrict path"
run restrict off 2 && run restrict on 2 --lineage-rescue || bad "lq run failed"
grep -q "restricted to candidates of their lineage" "$T/restrict/on.log" && n=$(grep -o "[0-9,]* restricted" "$T/restrict/on.log" | head -1)
awk -v a="$(col "$T/restrict/off/S1/EM_Final_Expression.tsv" a1)" -v b="$(col "$T/restrict/on/S1/EM_Final_Expression.tsv" a1)" 'BEGIN{exit !(b > a + 100)}' \
  && ok "a1: $(col "$T/restrict/off/S1/EM_Final_Expression.tsv" a1) -> $(col "$T/restrict/on/S1/EM_Final_Expression.tsv" a1) (${n:-?})" || bad "restrict path"

echo "== 3 complete reference"
run complete off 2 && run complete on 2 --lineage-rescue || bad "lq run failed"
cmp -s <(cut -f1-6 "$T/complete/off/S1/EM_Final_Expression.tsv") <(cut -f1-6 "$T/complete/on/S1/EM_Final_Expression.tsv") \
  && ok "identical with and without rescue" || bad "rescue changed a complete reference"

echo "== 4 quant --part-out + em == run"
c=$T/missing; TH=$c/on/S1/Global_Theta_Matrix.lqb
EMO=(--nm-weight auto --theta-prior-lr 1.0 --theta-prior-kmer 0.0 --theta-prior-cap 0.0 --eff-len eff --p-weight-specific 1.0
     --p-weight-conflict 0.0 --p-weight-none 0.0 --p-alpha 0.0 --p-floor 0.001)
"$LQ" quant --r1 "$c/data/S1_R1.fq.gz" --r2 "$c/data/S1_R2.fq.gz" --aligner lqmap --map-cache "$c/data/lqmap.k21.bin" --threads 2 -a "$c/ancestry.tsv" \
  -t "$TH" --fasta "$c/tx.fa" "${EMO[@]}" --target-ids "$c/target_ids.txt" --markers "A:$c/mk_A.fa" --markers "B:$c/mk_B.fa" --kmer-len 25 \
  --marker-cache "$c/data/lqcore_markers.k25.bin" --lineage-rescue --part-out "$c/p.part" > "$c/q.log" 2>&1 || bad "quant --part-out"
for m in off on; do
  x=(); [ $m = on ] && x=(--lineage-rescue)
  "$LQ" em -a "$c/ancestry.tsv" -t "$TH" --fasta "$c/tx.fa" --threads 2 "${EMO[@]}" --parts "$c/p.part" ${x[@]+"${x[@]}"} -o "$c/em_$m.tsv" > "$c/em_$m.log" 2>&1 || bad "em $m"
  cmp -s <(cut -f1-6 "$c/em_$m.tsv") <(cut -f1-6 "$c/$m/S1/EM_Final_Expression.tsv") && ok "em --parts rescue $m == run" || bad "em --parts rescue $m differs from run"
done

echo "== 5 threads"
run missing t1 1 --lineage-rescue && run missing t4 4 --lineage-rescue || bad "lq run failed"
cmp -s "$T/missing/t1/S1/EM_Final_Expression.tsv" "$T/missing/t4/S1/EM_Final_Expression.tsv" && ok "1 vs 4 threads identical" || bad "thread-dependent output"

echo; [ $fail = 0 ] && echo "rescue self-test: all passed ($("$LQ" version))" || { echo "rescue self-test: FAILED"; exit 1; }
