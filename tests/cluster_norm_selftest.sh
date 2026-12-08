#!/bin/bash
###############################################################################
# tests/cluster_norm_selftest.sh -- lineage factor only arbitrates within a cluster (1.1.1 fix "1a")
#   bash tests/cluster_norm_selftest.sh [path/to/lq]        (default: bin/lq of this package)
#
# One allele cluster {TR (lineage R), TS (lineage S)} plus one single-copy gene TO (lineage S). All three have the
# EXACT SAME sequence (--no-pool keeps them apart), so every read pair ties all three with 0 mismatches and only
# the lineage factor can tell them apart. S markers are 196 overlapping 25-mers sliding across a 220 bp window that
# covers mate1 (so every fragment gets >= 10 S hits, well past the Specific threshold); R markers are the same
# number of 25-mers sliced from an unrelated random sequence, so R never hits.
#
# 2026-12-01 rewrite: the first version of this test wrote each marker as ONE 220 bp FASTA record. MarkerIndex::build
# (lineage.cpp) indexes only the FIRST k bases of a FASTA line -- it does not slide a window itself, unlike this
# test's generator, which must slice every k-mer explicitly (as the passing tests, e.g. orphan_factor_selftest.sh,
# already do). That earlier version silently fed in a single, wrong-offset k-mer that never matched anything, so
# EVERY fragment had 0 marker hits (P(S)=P(R)=0.5, Ambiguous_None) and the flat 1/3 TR/TS/TO split it measured was
# the EM's default behaviour on fragments with NO lineage evidence at all, not a test of 1a.
#
# Fixing the markers exposed a second problem with the original design, not with 1a: TR, TS and TO are three
# byte-identical sequences that ALWAYS fall in the same, single equivalence class (every one of the 300 synthetic
# fragments produces the identical class) -- there is no other evidence anywhere to compete with it. EM is a
# multiplicative update; iterated 50 times, even a modest, legitimate ~2:1 odds ratio in that one class is amplified
# into a winner-take-all corner solution (TS keeps ~all the reads, TO gets ~none) rather than settling near the
# ratio 1a actually computes. That is expected behaviour of the EM on a degenerate single-class input, not a defect
# in 1a's grouping arithmetic -- so this rewrite does not run `lq em` or assert an EM share ratio at all. Instead it
# reads the exact per-target factor 1a computes directly off `lq quant`'s internal LQ_DEBUG_1A diagnostic (an
# env-gated stderr line, in the same spirit as the existing LQ_COMPAT_100 / LQ_COMPAT_LINEAGE switches -- not a
# documented, --help-listed flag, just a zero-cost-when-unset debugging aid for this test) and checks the grouping
# math itself: raw per-target P(lineage|r), which group each target landed in, and the rescaled factor, bypassing
# EM's amplification entirely.
#
# Expected numbers (verified against the installed 1.1.1 "1a" build before writing these assertions):
#   TR raw ~ 0.02 (tiny: markers are S-specific, R never hits)         TS raw ~ 0.98 (strong S call)
#   TO raw == TS raw (same lineage label S; markers see lineages, not individual genes)
#   TR and TS: same group (cluster C1);  TO: its own group (not a cluster member)
#   rescale by group mean: TR gfac = TR_raw / mean(TR_raw,TS_raw) (pushed toward 0), TS gfac = TS_raw / mean (~2x);
#   TO gfac = 1.0 EXACTLY, regardless of its raw value, because a group of one has nothing to decide.
# Needs python3 (standard library only). Writes to a temporary directory and removes it.
###############################################################################
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LQ=${1:-$HERE/../bin/lq}
[ -x "$LQ" ] || { echo "x no executable $LQ (bash build.sh first)"; exit 1; }
"$LQ" em -h 2>&1 | grep -q "LQ_COMPAT_100\|compat" || echo "  (note: cannot confirm LQ_COMPAT_100 support from help text, proceeding anyway)"
unset LQ_COMPAT_100 LQ_COMPAT_LINEAGE LQ_DEBUG_1A
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
fail=0
ok () { echo "  ok   $*"; }
bad () { echo "  FAIL $*"; fail=1; }

python3 - "$T" <<'PY'
import gzip, os, random, sys
T = sys.argv[1]
R = random.Random(2026)
B = "ACGT"
K = 25
os.makedirs(T + "/data", exist_ok=True)
L = 1000
SEQ = "".join(R.choice(B) for _ in range(L))

def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def chunks(seq):   # every overlapping k-mer, one FASTA record each -- MarkerIndex::build does NOT slide a window
    return [seq[i:i + K] for i in range(len(seq) - K + 1)]

# TR, TS: one cluster, two copies; TO: single-copy gene (orphan). All three byte-identical.
open(T + "/tx.fa", "w").write(f">TR\n{SEQ}\n>TS\n{SEQ}\n>TO\n{SEQ}\n")
open(T + "/ancestry.tsv", "w").write("GeneID\tAncestry\nTR\tR\nTS\tS\nTO\tS\n")
open(T + "/theta.tsv", "w").write("Cluster_ID\tAllele_ID\tUnique_Probes\tRaw_Hits\tLR_Count\tTheta\tPrior_Status\tShrinkage_Used\n"
                                  "C1\tTR\t0\t0\t0\t0.5\tKmer_Inferred\tNA\nC1\tTS\t0\t0\t0\t0.5\tKmer_Inferred\tNA\n")
open(T + "/ids.txt", "w").write("TR\nTS\nTO\n")

# S marker: 196 overlapping 25-mers sliced from SEQ[380:600] (the window mate1, SEQ[400:550], sits inside).
# R marker: the same number of 25-mers sliced from an unrelated random 220 bp sequence -- never hits.
mk_s_region = SEQ[380:600]
mk_r_region = "".join(R.choice(B) for _ in range(220))
open(T + "/mk_S.fa", "w").write("".join(f">s{i}\n{k}\n" for i, k in enumerate(chunks(mk_s_region))))
open(T + "/mk_R.fa", "w").write("".join(f">r{i}\n{k}\n" for i, k in enumerate(chunks(mk_r_region))))

# every read pair: mate1 inside the marker region (plenty of S hits), mate2 elsewhere; both 0-mismatch to TR/TS/TO.
m1 = SEQ[400:550]
m2 = rc(SEQ[700:850])
r1, r2 = [], []
for i in range(300):
    r1.append(f"@r{i}\n{m1}\n+\n{'I' * len(m1)}\n")
    r2.append(f"@r{i}\n{m2}\n+\n{'I' * len(m2)}\n")
with gzip.open(T + "/data/frag_R1.fq.gz", "wt") as f: f.writelines(r1)
with gzip.open(T + "/data/frag_R2.fq.gz", "wt") as f: f.writelines(r2)
PY

EMO=(--nm-weight auto --theta-prior-lr 1.0 --theta-prior-kmer 0.0 --theta-prior-cap 0.0 --eff-len eff
     --p-weight-specific 1.0 --p-weight-conflict 0.0 --p-weight-none 0.0 --p-alpha 0.0 --p-floor 0.001)
quant () {   # name  LQ_COMPAT_LINEAGE  LQ_DEBUG_1A
  local n=$1 cl=$2 dbg=$3
  env LQ_COMPAT_LINEAGE="$cl" LQ_DEBUG_1A="$dbg" "$LQ" quant --r1 "$T/data/frag_R1.fq.gz" --r2 "$T/data/frag_R2.fq.gz" \
    --aligner lqmap --map-cache "$T/lqmap.k21.bin" --threads 2 -a "$T/ancestry.tsv" -t "$T/theta.tsv" --fasta "$T/tx.fa" \
    --no-pool "${EMO[@]}" --target-ids "$T/ids.txt" --markers "S:$T/mk_S.fa" --markers "R:$T/mk_R.fa" --kmer-len 25 \
    --marker-cache "$T/mk_$n.k25.bin" --part-out "$T/p_$n.part" > "$T/quant_$n.log" 2>&1 \
    || { bad "lq quant ($n) failed"; tail -8 "$T/quant_$n.log"; return 1; }
}

# 1a-active (default: LQ_COMPAT_LINEAGE unset / 0)
quant default 0 1 || exit 1
grep -oE 'Specific [0-9]+ \([0-9.]+%\)' "$T/quant_default.log" | head -1
grep -q "Specific 300 (100.00%)" "$T/quant_default.log" && ok "markers classify all 300 fragments Specific (sanity: the marker fix worked)" \
  || bad "fragments are not all Specific: $(grep -oE 'k-mer: Specific[^;]*' "$T/quant_default.log" | head -1)"

python3 - "$T/quant_default.log" <<'PY'
import re, sys
lines = [l for l in open(sys.argv[1]) if l.startswith("[1a-debug]")]
fail = 0
def ok(msg): print("  ok   " + msg)
def bad(msg):
    global fail
    print("  FAIL " + msg); fail = 1

if not lines:
    bad("no [1a-debug] lines at all: the 1a grouping branch did not run (wrong build? LQ_COMPAT_LINEAGE leaking in?)")
    sys.exit(1)
pat = re.compile(r"\[1a-debug\] n=(\d+) t=\d+\((\w+)\) raw=([\d.]+) grp=(-?\d+) gfac=([\d.]+)")
by_name = {}
for l in lines:
    m = pat.match(l.strip())
    if not m: bad(f"unparseable line: {l.strip()}"); continue
    n, name, raw, grp, gfac = int(m[1]), m[2], float(m[3]), int(m[4]), float(m[5])
    by_name.setdefault(name, set()).add((n, raw, grp, gfac))
ok(f"{len(lines)} [1a-debug] lines parsed, covering {len(by_name)} distinct target names")
missing = {"TR", "TS", "TO"} - set(by_name)
if missing:
    bad(f"missing targets in the debug output: {sorted(missing)}"); sys.exit(1)
consistent = True
for name, vals in by_name.items():
    if len(vals) != 1:
        bad(f"{name}: not consistent across fragments ({len(vals)} distinct value-sets, expected 1): {sorted(vals)[:3]}")
        consistent = False
if consistent:
    ok("TR, TS, TO: identical (n, raw, grp, gfac) on every one of the 300 fragments (fully symmetric synthetic case, as expected)")
(nR, rawR, grpR, gfacR), = by_name["TR"]
(nS, rawS, grpS, gfacS), = by_name["TS"]
(nO, rawO, grpO, gfacO), = by_name["TO"]
print(f"  --   TR raw={rawR} grp={grpR} gfac={gfacR}   TS raw={rawS} grp={grpS} gfac={gfacS}   TO raw={rawO} grp={grpO} gfac={gfacO}")

(ok if nR == nS == nO == 3 else bad)(f"n=3 candidates per fragment for all three targets (got {nR},{nS},{nO})")
(ok if abs(rawS - rawO) < 1e-6 else bad)(f"TS raw == TO raw (same lineage S, markers do not distinguish genes): {rawS} vs {rawO}")
(ok if rawR <= 0.1 * rawS else bad)(f"TR raw << TS raw (R never hits S markers): TR={rawR} TS={rawS}")
(ok if grpR == grpS else bad)(f"TR and TS land in the SAME group (cluster C1): grpR={grpR} grpS={grpS}")
(ok if grpO != grpR and grpO < 0 else bad)(f"TO is its OWN group (negative synthetic id, not shared with TR/TS): grpO={grpO} (grpR={grpR})")
(ok if abs(gfacO - 1.0) < 1e-9 else bad)(f"TO gfac == 1.0 EXACTLY (a group of one gets the neutral factor): gfac={gfacO}")
mean_rs = (rawR + rawS) / 2
exp_gfacR = rawR / mean_rs if mean_rs else float("nan")
exp_gfacS = rawS / mean_rs if mean_rs else float("nan")
(ok if mean_rs > 0 and abs(gfacR - exp_gfacR) < 2e-4 and abs(gfacS - exp_gfacS) < 2e-4
    else bad)(f"TR/TS rescaled by their OWN group mean ({mean_rs:.6f}): expected gfacR~{exp_gfacR:.6f} got {gfacR}; "
              f"expected gfacS~{exp_gfacS:.6f} got {gfacS}")
(ok if abs(rawR / rawS - gfacR / gfacS) < 1e-3 else bad)(f"within-cluster odds preserved exactly (f_TR/f_TS unchanged by rescaling): "
    f"raw ratio {rawR / rawS:.6f} vs gfac ratio {gfacR / gfacS:.6f}")
(ok if gfacS > gfacO > gfacR else bad)(f"cross-group ordering gfacS > gfacO(=1.0) > gfacR: {gfacS} > {gfacO} > {gfacR}")
sys.exit(1 if fail else 0)
PY
[ $? = 0 ] || fail=1

# legacy (LQ_COMPAT_LINEAGE=1): the 1a branch must not run at all, but classification is unaffected
quant legacy 1 1 || exit 1
n_legacy=$(grep -c '^\[1a-debug\]' "$T/quant_legacy.log")
[ "$n_legacy" = 0 ] && ok "LQ_COMPAT_LINEAGE=1: 0 [1a-debug] lines (the grouping branch did not run)" \
  || bad "LQ_COMPAT_LINEAGE=1: $n_legacy [1a-debug] lines (the legacy branch should skip this entirely)"
grep -q "Specific 300 (100.00%)" "$T/quant_legacy.log" && ok "LQ_COMPAT_LINEAGE=1: classification unaffected (still 300/300 Specific)" \
  || bad "LQ_COMPAT_LINEAGE=1 changed the classification: $(grep -oE 'k-mer: Specific[^;]*' "$T/quant_legacy.log" | head -1)"

echo; [ $fail = 0 ] && echo "cluster-normalisation self-test: all passed ($("$LQ" version))" || { echo "cluster-normalisation self-test: FAILED"; exit 1; }
