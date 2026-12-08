#!/bin/bash
###############################################################################
# tests/em_defaults_selftest.sh -- EM defaults of LineageQuant 1.1.1 on synthetic data (seconds)
#   bash tests/em_defaults_selftest.sh [path/to/lq]        (default: bin/lq of this package)
#   1  LQ_COMPAT_100=1 = --em-accel none --max-iter 5000 + LQ_COMPAT_LINEAGE=1 (the EM of 1.0.0, lineage factor held
#      equal on both sides so this isolates the EM-only comparison): same rows, reads, Initial_Theta and
#      iterations; EM_LogLik 0 only under LQ_COMPAT_100
#   2  the default (SQUAREM, --max-iter 20000) reaches the fixed point of the plain EM run to --tol 1e-7
#   3  EM_LogLik: one finite value per table; default >= plain EM stopped after 7 iterations; ~ plain EM at 1e-7
#   4  1 vs 4 threads: byte-identical with the defaults
#   5  clusters with < 1 assigned fragment: Final_Theta = Initial_Theta normalised in the cluster
# Needs python3 (standard library only). Writes to a temporary directory and removes it.
###############################################################################
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LQ=${1:-$HERE/../bin/lq}
[ -x "$LQ" ] || { echo "x no executable $LQ (bash build.sh first)"; exit 1; }
"$LQ" em -h 2>&1 | grep -q "LQ_COMPAT_100" || { echo "x $LQ has no LQ_COMPAT_100 (not the 1.1.1 EM defaults)"; exit 1; }
unset LQ_COMPAT_100
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
fail=0
ok () { echo "  ok   $*"; }
bad () { echo "  FAIL $*"; fail=1; }

python3 "$HERE/make_em_case.py" "$T/c" 7 20000 > /dev/null || { echo "x make_em_case.py failed"; exit 1; }
B=(-a "$T/c/ancestry.tsv" -t "$T/c/theta.tsv" -p "$T/c/pvals.tsv" --fasta "$T/c/ref.fa" --sam "$T/c/case.sam")
em () {   # name LQ_COMPAT_100 LQ_COMPAT_LINEAGE extra-args...
  local n=$1 c=$2 cl=$3; shift 3
  env LQ_COMPAT_100="$c" LQ_COMPAT_LINEAGE="$cl" "$LQ" em "${B[@]}" -o "$T/$n.tsv" "$@" > "$T/$n.log" 2>&1 \
    || { bad "lq em ($n) failed"; tail -3 "$T/$n.log"; return 1; }
  printf "  %-7s %s\n" "$n" "$(grep -hoE 'EM (converged|stopped at [^;(]*)[^;(]*' "$T/$n.log" | tail -1)"
}
# "legacy" sets the 1.0.0 EM options explicitly (--em-accel none --max-iter 5000) WITHOUT LQ_COMPAT_100, so it must
# also force LQ_COMPAT_LINEAGE=1 itself (1.1.1 "1a", 2026-11-30: lineage-factor compat is its own switch, no longer
# implied by explicit EM options) to stay a fair comparison against "compat" (LQ_COMPAT_100=1) in check 1 below --
# both must then use the SAME (legacy, flat) lineage factor, isolating the EM-only equivalence check 1 is for.
em def    0 ""  --threads 1                                                  || exit 1
em def4   0 ""  --threads 4                                                  || exit 1
em compat 1 ""  --threads 2                                                  || exit 1
em legacy 0 1   --threads 2 --em-accel none --max-iter 5000                  || exit 1
em plain  0 ""  --threads 2 --em-accel none --max-iter 200000 --tol 1e-7     || exit 1
em early  0 ""  --threads 2 --em-accel none --max-iter 7 --min-iter 3        || exit 1
grep -q "accel=squarem" "$T/def.log" && grep -q "max_iter=20000" "$T/def.log" && ok "defaults: squarem, max_iter 20000" \
  || bad "defaults are not squarem / 20000: $(grep -m1 'EM (global)' "$T/def.log")"
grep -q "accel=none" "$T/compat.log" && grep -q "max_iter=5000" "$T/compat.log" && ok "LQ_COMPAT_100=1: none, max_iter 5000" \
  || bad "LQ_COMPAT_100=1 is not none / 5000: $(grep -m1 'EM (global)' "$T/compat.log")"
cmp -s "$T/def.tsv" "$T/def4.tsv" && ok "1 vs 4 threads identical" || bad "thread-dependent output"

python3 - "$T" <<'PY' || fail=1
import sys, math
from collections import defaultdict
T = sys.argv[1]
def rd(n):
    L = [l.rstrip("\n").split("\t") for l in open(f"{T}/{n}.tsv")]
    return L[1:]
D, C, G, P, E = rd("def"), rd("compat"), rd("legacy"), rd("plain"), rd("early")
bad = 0
def res(good, msg):
    global bad
    print(("  ok   " if good else "  FAIL ") + msg)
    bad |= not good
# 1 compat = explicit 1.0.0 options (cols 1-5 and 7); EM_LogLik 0 only under compat
same = len(C) == len(G) and all(c[:5] == g[:5] and c[6] == g[6] for c, g in zip(C, G))
res(same, "LQ_COMPAT_100=1 = --em-accel none --max-iter 5000 + LQ_COMPAT_LINEAGE=1 (rows, reads, Initial_Theta, iterations)")
res({r[7] for r in C} == {"0"}, "LQ_COMPAT_100=1: EM_LogLik 0 (as 1.0.0)")
# 2 default vs plain EM at 1e-7
dmax, worst, tot = 0.0, 0, len(D)
for d, p in zip(D, P):
    a, b = float(d[4]), float(p[4])
    dmax = max(dmax, abs(a - b))
    if abs(a - b) > 1.0 + 0.01 * b: worst += 1
res(worst == 0, f"default reads = plain EM at tol 1e-7 within 1 + 1% (max |diff| {dmax:.2f}; {worst} of {tot} outside)")
cl = defaultdict(list)
for d, p in zip(D, P):
    if d[0] != "ORPHAN": cl[d[0]].append((float(d[4]), float(p[4])))
tv = []
for g in cl.values():
    s0, s1 = sum(x for x, _ in g), sum(y for _, y in g)
    if s0 >= 10 and s1 >= 10: tv.append(0.5 * sum(abs(x / s0 - y / s1) for x, y in g))
res((max(tv) if tv else 0) <= 0.01, f"within-cluster share TVD default vs plain: max {max(tv) if tv else 0:.5f} over {len(tv)} clusters (<= 0.01)")
# 3 log-likelihood
def ll(rows):
    v = {r[7] for r in rows}
    if len(v) != 1: return None
    x = float(v.pop())
    return x if math.isfinite(x) and x != 0 else None
ld, lp, le = ll(D), ll(P), ll(E)
res(None not in (ld, lp, le), f"EM_LogLik: one finite value per table (default {ld}, plain 1e-7 {lp}, 7 iterations {le})")
if None not in (ld, lp, le):
    res(ld >= le, f"default log-likelihood >= after 7 plain iterations ({ld:.4f} vs {le:.4f})")
    res(abs(ld - lp) <= 1e-5 * abs(lp) + 1.0, f"default log-likelihood ~ plain EM at 1e-7 (diff {ld - lp:.4f})")
# 5 clusters with < 1 fragment
S, Z = defaultdict(float), defaultdict(float)
for d in D:
    if d[0] != "ORPHAN": S[d[0]] += float(d[4]); Z[d[0]] += float(d[3])
low = [c for c in S if S[c] < 0.9]
if not low:
    print("  --   no cluster with < 1 assigned fragment in this case (check 5 skipped)")
else:
    off = 0
    for d in D:
        if d[0] in low:
            exp = float(d[3]) / Z[d[0]] if Z[d[0]] > 0 else 0.0
            if abs(float(d[5]) - exp) > 2e-6: off += 1
    res(off == 0, f"{len(low)} clusters with < 1 fragment: Final_Theta = normalised Initial_Theta ({off} rows off)")
sys.exit(1 if bad else 0)
PY

echo; [ $fail = 0 ] && echo "EM defaults self-test: all passed ($("$LQ" version))" || { echo "EM defaults self-test: FAILED"; exit 1; }
