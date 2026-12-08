#!/bin/bash
###############################################################################
# tests/marker_clean_selftest.sh -- --marker-clean must drop a marker k-mer that also occurs in a reference copy of
# another lineage (1.1.1 fix; before it such k-mers stayed in the set and produced hits from the wrong lineage)
#   bash tests/marker_clean_selftest.sh [path/to/lq]        (default: bin/lq of this package)
#
# Reference: R1 (lineage R) = A + B, S1 (lineage S) = B + C. Markers: R = {A, B}, S = {C}.
# B occurs in both lineages -> it must be removed from R; A (R only) and C (S only) stay.
# Expects the cleaning log line to report R 2 -> 1 and S 1 -> 1.
# Needs python3 (standard library only). Writes to a temporary directory and removes it.
###############################################################################
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LQ=${1:-$HERE/../bin/lq}
[ -x "$LQ" ] || { echo "x no executable $LQ (bash build.sh first)"; exit 1; }
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT

python3 - "$T" <<'PY'
import random, sys
T = sys.argv[1]
R = random.Random(7)
B = "ACGT"
def rs(n): return "".join(R.choice(B) for _ in range(n))
A, Bk, C = rs(25), rs(25), rs(25)
open(T + "/ref.fa", "w").write(f">R1\n{A}{Bk}{rs(60)}\n>S1\n{Bk}{C}{rs(60)}\n")
open(T + "/anc.tsv", "w").write("GeneID\tAncestry\nR1\tR\nS1\tS\n")
open(T + "/mk_R.fa", "w").write(f">0\n{A}\n>1\n{Bk}\n")
open(T + "/mk_S.fa", "w").write(f">0\n{C}\n")
PY

"$LQ" markers --markers "R:$T/mk_R.fa" --markers "S:$T/mk_S.fa" --kmer-len 25 --marker-cache "$T/c.bin" \
  --threads 2 --marker-clean --fasta "$T/ref.fa" -a "$T/anc.tsv" > "$T/m.log" 2>&1 || { echo "x lq markers failed"; tail -5 "$T/m.log"; exit 1; }
grep -h "marker cleaning" "$T/m.log" | sed 's/^\[[^]]*\] //; s/^/  /'
fail=0
ok () { echo "  ok   $*"; }
bad () { echo "  FAIL $*"; fail=1; }
grep -q "R 2 -> 1 (-50.00%)" "$T/m.log" && ok "shared k-mer removed from R (2 -> 1)" || bad "R markers not cleaned (expected 2 -> 1)"
grep -q "S 1 -> 1" "$T/m.log" && ok "S marker kept (1 -> 1)" || bad "S markers changed unexpectedly"
echo; [ $fail = 0 ] && echo "marker-clean self-test: all passed ($("$LQ" version))" || { echo "marker-clean self-test: FAILED"; exit 1; }
