#!/bin/bash
###############################################################################
# tests/orphan_factor_selftest.sh -- lineage factor of single-copy targets in the EM (1.1.1 fix)
#   bash tests/orphan_factor_selftest.sh [path/to/lq]        (default: bin/lq of this package)
#
# One allele cluster {S1, R1} plus one single-copy gene O1 that is labelled S in the ancestry table and has the same
# sequence as S1 (--no-pool keeps them apart). Every read pair comes from O1, so a correct EM gives O1 about half of
# them (the rest goes to the indistinguishable S1) and almost nothing to R1. Before the fix O1 had no lineage (it is
# not a cluster member), entered the class with the neutral factor 1/L and lost two thirds of its own reads to S1.
# Expects: O1 >= 0.42 of the reads, S1 <= 0.58, R1 <= 0.02.
# Runs quant --part-out + em --parts --init uniform, so only the lineage factors decide the S1 / O1 split.
# Needs python3 (standard library only). Writes to a temporary directory and removes it.
###############################################################################
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LQ=${1:-$HERE/../bin/lq}
[ -x "$LQ" ] || { echo "x no executable $LQ (bash build.sh first)"; exit 1; }
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT

python3 - "$T" <<'PY'
import gzip, os, random, sys
T = sys.argv[1]
R = random.Random(11)
B = "ACGT"
K = 25
os.makedirs(T + "/data", exist_ok=True)
L = 1000
base = [R.choice(B) for _ in range(L)]
sites = list(range(20, L - 20, 25))                    # lineage-diagnostic columns
R1 = base[:]
for p in sites:
    R1[p] = R.choice([b for b in B if b != base[p]])
S1 = "".join(base); R1 = "".join(R1); O1 = S1          # O1: same sequence as S1, single-copy gene, lineage S
open(T + "/tx.fa", "w").write(f">S1\n{S1}\n>R1\n{R1}\n>O1\n{O1}\n")
open(T + "/ancestry.tsv", "w").write("GeneID\tAncestry\nS1\tS\nR1\tR\nO1\tS\n")
open(T + "/theta.tsv", "w").write("Cluster_ID\tAllele_ID\tUnique_Probes\tRaw_Hits\tLR_Count\tTheta\tPrior_Status\tShrinkage_Used\n"
                                  "C1\tS1\t3\t30\t0\t0.5\tKmer_Inferred\tNA\nC1\tR1\t3\t30\t0\t0.5\tKmer_Inferred\tNA\n")
open(T + "/ids.txt", "w").write("S1\nR1\nO1\n")

def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def kms(s): return {s[i:i + K] for i in range(len(s) - K + 1)}
ks, kr = kms(S1), kms(R1)
for lin, sel in (("S", sorted(ks - kr)), ("R", sorted(kr - ks))):
    with open(f"{T}/mk_{lin}.fa", "w") as f:
        f.write("".join(f">{i}\n{k}\n" for i, k in enumerate(sel)))

r1, r2, i = [], [], 0
for _ in range(600):                                    # every read pair comes from O1
    p = R.randint(0, L - 300); f = S1[p:p + 250]; i += 1
    r1.append(f"@r{i}\n{f[:100]}\n+\n{'I' * 100}\n"); r2.append(f"@r{i}\n{rc(f)[-100:]}\n+\n{'I' * 100}\n")
with gzip.open(T + "/data/S1_R1.fq.gz", "wt") as f: f.writelines(r1)
with gzip.open(T + "/data/S1_R2.fq.gz", "wt") as f: f.writelines(r2)
PY

EMO=(--nm-weight auto --theta-prior-lr 1.0 --theta-prior-kmer 0.0 --theta-prior-cap 0.0 --eff-len eff
     --p-weight-specific 1.0 --p-weight-conflict 0.0 --p-weight-none 0.0 --p-alpha 0.0 --p-floor 0.001)
"$LQ" quant --r1 "$T/data/S1_R1.fq.gz" --r2 "$T/data/S1_R2.fq.gz" --aligner lqmap --map-cache "$T/lqmap.k21.bin" \
  --threads 2 -a "$T/ancestry.tsv" -t "$T/theta.tsv" --fasta "$T/tx.fa" --no-pool "${EMO[@]}" --target-ids "$T/ids.txt" \
  --markers "S:$T/mk_S.fa" --markers "R:$T/mk_R.fa" --kmer-len 25 --marker-cache "$T/mk.k25.bin" --part-out "$T/p.part" \
  > "$T/quant.log" 2>&1 || { echo "x lq quant failed"; tail -5 "$T/quant.log"; exit 1; }
"$LQ" em -a "$T/ancestry.tsv" -t "$T/theta.tsv" --fasta "$T/tx.fa" --no-pool --threads 2 "${EMO[@]}" --init uniform \
  --parts "$T/p.part" -o "$T/em.tsv" > "$T/em.log" 2>&1 || { echo "x lq em failed"; tail -5 "$T/em.log"; exit 1; }
E=$T/em.tsv
[ -s "$E" ] || { echo "x no $E"; exit 1; }
grep -q "lineage labels:" "$T/em.log" && sed -n 's/.*\(lineage labels:.*\)/  \1/p' "$T/em.log"
read -r O S RR < <(awk -F'\t' 'NR > 1 {n += $5; c[$2] = $5} END {t = n > 0 ? n : 1; printf "%.4f %.4f %.4f\n", c["O1"] / t, c["S1"] / t, c["R1"] / t}' "$E")
fail=0
ok () { echo "  ok   $*"; }
bad () { echo "  FAIL $*"; fail=1; }
awk -v x="$O" 'BEGIN{exit !(x >= 0.42 && x <= 0.58)}' && ok "O1 (single-copy gene, lineage S) gets $O of the reads (expected ~0.50)" || bad "O1 gets $O (1/L bug: 0.00)"
awk -v x="$S" 'BEGIN{exit !(x >= 0.42 && x <= 0.58)}' && ok "S1 (indistinguishable cluster copy) gets $S (expected ~0.50)" || bad "S1 gets $S"
awk -v x="$RR" 'BEGIN{exit !(x <= 0.02)}' && ok "R1 (other lineage) gets $RR" || bad "R1 gets $RR"
echo; [ $fail = 0 ] && echo "orphan lineage-factor self-test: all passed ($("$LQ" version))" || { echo "orphan lineage-factor self-test: FAILED"; exit 1; }
