#!/bin/bash
###############################################################################
# tests/unassembled_copies_selftest.sh -- 1.1.1 "1c": inject each cluster's missing-lineage copies as extra,
# unpenalized scan-time candidates (--unassembled-copies)
#   bash tests/unassembled_copies_selftest.sh [path/to/lq]        (default: bin/lq of this package)
#
# One target S1 (lineage S), alone in cluster C1 -- C1 is missing lineage R entirely (no R member). S1's own
# sequence is built from two back-to-back, non-overlapping 300bp regions: regionA sliced from a long S-marker
# source (every 25-mer chunked into mk_S.fa), regionB sliced from a long R-marker source (mk_R.fa) -- verified
# locally before staging that regionA/regionB/regionC below share not one single 25-mer with each other or with
# the C2 pair's sequence, so marker calls are 100% clean and deterministic, no sampling noise:
#   Set A (n=300): read pair sliced from regionA -> ties ONLY S1 (0 mismatches) AND marker-calls S (pv[R] stays
#                  at the --p-floor, since there is zero R content anywhere in the read) -> NO missing-lineage
#                  signal -> must NOT inject anything (the "don't fire on nothing" check).
#   Set B (n=300): read pair sliced from regionB -> ties ONLY S1 (same target, 0 mismatches: regionB is still
#                  literally part of S1's own sequence) but marker-calls R (pv[R] high) -> the realistic "an
#                  R-lineage read mapped to the nearest available paralog because the true R copy was never
#                  assembled" case -- MUST inject C1's missing R copy, tied with S1 (0 extra mismatches).
# A second cluster C2 = {S2a (lineage S), R2a (lineage R)}, byte-identical sequences, built from regionC (a
# THIRD non-overlapping slice of the R-marker source) -- C2 already has BOTH lineages, nothing missing:
#   Set C (n=200): read pair sliced from regionC -> ties S2a and R2a (0 mismatches each) and marker-calls R,
#                  exactly like Set B's signal, but must NOT inject anything (the lineage is already present).
#
# Verified via --debug-frag (Read_Name N Targets(extra_mismatches) P(lineages), already existing since 1.1.1)
# rather than running the EM to convergence: a single-cluster class with a factor odds ratio, iterated 50+
# times, is exactly the multiplicative-amplification trap "1a"'s own self-test hit twice this session -- this
# avoids it entirely by reading the scan-time candidate list straight from quant.log's own per-fragment table.
# A representative Set B fragment's exact factor math (does the virtual target's raw factor equal its own
# pv[R]; does "1a" group it with S1; are the within-cluster odds preserved after rescaling) is cross-checked
# against --debug-kmer's raw posterior (ground truth, read before --p-floor/--p-alpha/pow are applied) via the
# existing LQ_DEBUG_1A diagnostic (env-gated, same spirit as LQ_DEBUG_CALIB) -- no new debug hook needed, since
# the injected virtual candidate flows through "1a"'s existing grouping code unmodified.
# checking:
#   1  --unassembled-copies: Set A rows stay N=1 (no injection on clean S-only signal)
#   2  --unassembled-copies: Set B rows become N=2, with C1|unassembled_R tied at 0 extra mismatches
#   3  --unassembled-copies: Set C rows stay N=2 (S2a,R2a only) -- no "unassembled_" string anywhere in the log
#   4  --unassembled-copies: the injected candidate's raw/grouped factor matches --debug-kmer's own posterior,
#      shares S1's group (same cluster), and preserves the within-cluster odds after "1a" rescaling
#   5  without the flag: Set B rows stay N=1 (exactly like Set A) -- confirms zero behavior change when off
#   6  --lineage-rescue --unassembled-copies together: dies, names "mutually exclusive"
# Needs python3 (standard library only). Writes to a temporary directory and removes it.
###############################################################################
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LQ=${1:-$HERE/../bin/lq}
[ -x "$LQ" ] || { echo "x no executable $LQ (bash build.sh first)"; exit 1; }
"$LQ" quant -h 2>&1 | grep -q "unassembled-copies" || { echo "x $LQ has no --unassembled-copies (not the 1.1.1 \"1c\" build)"; exit 1; }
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
os.makedirs(T + "/data", exist_ok=True)
R = random.Random(20261203)

def rnd(n): return "".join(R.choice(B) for _ in range(n))
def chunks(seq): return [seq[i:i + K] for i in range(len(seq) - K + 1)]
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))

SMK = rnd(3000)
RMK = rnd(3000)
regionA = SMK[0:300]     # S1's own sequence, part 1: clean S-marker content
regionB = RMK[0:300]     # S1's own sequence, part 2: clean R-marker content (the "missing R copy" signal)
regionC = RMK[600:900]   # C2's shared sequence: clean R-marker content, independent slice

S1 = regionA + regionB
S2a = regionC
R2a = regionC

open(T + "/tx.fa", "w").write(f">S1\n{S1}\n>S2a\n{S2a}\n>R2a\n{R2a}\n")
open(T + "/ancestry.tsv", "w").write("GeneID\tAncestry\nS1\tS\nS2a\tS\nR2a\tR\n")
open(T + "/theta.tsv", "w").write("Cluster_ID\tAllele_ID\tUnique_Probes\tRaw_Hits\tLR_Count\tTheta\tPrior_Status\tShrinkage_Used\n"
                                  "C1\tS1\t0\t0\t0\t1.0\tKmer_Inferred\tNA\n"
                                  "C2\tS2a\t3\t30\t0\t0.5\tKmer_Inferred\tNA\nC2\tR2a\t3\t30\t0\t0.5\tKmer_Inferred\tNA\n")
open(T + "/ids.txt", "w").write("S1\nS2a\nR2a\n")
open(T + "/mk_S.fa", "w").write("".join(f">s{i}\n{k}\n" for i, k in enumerate(chunks(SMK))))
open(T + "/mk_R.fa", "w").write("".join(f">r{i}\n{k}\n" for i, k in enumerate(chunks(RMK))))

def pairs(region, n, prefix):
    m1, m2 = region[:150], rc(region[150:300])
    r1, r2 = [], []
    for i in range(n):
        r1.append(f"@{prefix}{i}\n{m1}\n+\n{'I' * len(m1)}\n")
        r2.append(f"@{prefix}{i}\n{m2}\n+\n{'I' * len(m2)}\n")
    return r1, r2

a1, a2 = pairs(regionA, 300, "a")
b1, b2 = pairs(regionB, 300, "b")
c1, c2 = pairs(regionC, 200, "c")
with gzip.open(T + "/data/frag_R1.fq.gz", "wt") as f: f.writelines(a1 + b1 + c1)
with gzip.open(T + "/data/frag_R2.fq.gz", "wt") as f: f.writelines(a2 + b2 + c2)
print(f"built: regionA/B/C each 300bp, S1={len(S1)}bp, {300+300+200} read pairs total", file=sys.stderr)
PY

EMO=(--nm-weight auto --theta-prior-lr 1.0 --theta-prior-kmer 0.0 --theta-prior-cap 0.0 --eff-len eff
     --p-weight-specific 1.0 --p-weight-conflict 0.0 --p-weight-none 0.0 --p-alpha 0.0 --p-floor 0.001)
quant () {   # name extra-args...
  local n=$1; shift
  LQ_DEBUG_1A=1 "$LQ" quant --r1 "$T/data/frag_R1.fq.gz" --r2 "$T/data/frag_R2.fq.gz" --aligner lqmap \
    --map-cache "$T/lqmap.k21.bin" --threads 2 -a "$T/ancestry.tsv" -t "$T/theta.tsv" --fasta "$T/tx.fa" \
    --no-pool "${EMO[@]}" --target-ids "$T/ids.txt" --markers "S:$T/mk_S.fa" --markers "R:$T/mk_R.fa" \
    --kmer-len 25 --marker-cache "$T/mk_$n.k25.bin" --part-out "$T/p_$n.part" \
    --debug-frag "$T/frag_$n.tsv" --debug-kmer "$T/kmer_$n.tsv" "$@" > "$T/quant_$n.log" 2>&1
  return $?
}

# 1-4: --unassembled-copies on
quant on --unassembled-copies
rc_on=$?
[ $rc_on -eq 0 ] || { bad "quant (on) failed, rc=$rc_on: $(tail -5 "$T/quant_on.log")"; echo "unassembled-copies self-test: FAILED"; exit 1; }

python3 - "$T/frag_on.tsv" "$T/kmer_on.tsv" "$T/quant_on.log" <<'PY'
import re, sys
frag_f, kmer_f, log_f = sys.argv[1], sys.argv[2], sys.argv[3]
fail = 0
def ok(m): print("  ok   " + m)
def bad(m):
    global fail
    print("  FAIL " + m); fail = 1

frag_rows = {}   # read_name -> (N, {target: extra_mm}, [pv...])
for l in open(frag_f):
    p = l.rstrip("\n").split("\t")
    if p[0] == "Read_Name": header = p; continue
    name, n = p[0], int(p[1])
    tg = {}
    for tok in p[2].split(","):
        t, mm = tok.rsplit(":", 1)
        tg[t] = int(mm)
    pv = [float(x) if x != "NA" else None for x in p[3:]]
    frag_rows[name] = (n, tg, pv)

# check 1: Set A (prefix 'a') rows stay N=1, Targets = {S1: 0} only
a_ok = all(frag_rows[f"a{i}"][0] == 1 and frag_rows[f"a{i}"][1] == {"S1": 0} for i in range(300))
(ok if a_ok else bad)("Set A: all 300 rows stay N=1, Targets={S1:0} (no injection on clean S-only signal)")

# check 2: Set B (prefix 'b') rows become N=2, {S1:0, C1|unassembled_R:0}
b_ok = all(frag_rows[f"b{i}"][0] == 2 and frag_rows[f"b{i}"][1] == {"S1": 0, "C1|unassembled_R": 0} for i in range(300))
(ok if b_ok else bad)("Set B: all 300 rows become N=2, Targets={S1:0, C1|unassembled_R:0} (tied, unpenalized)")

# check 3: Set C (prefix 'c') rows stay N=2, {S2a:0, R2a:0} -- no "unassembled_" anywhere
c_ok = all(frag_rows[f"c{i}"][0] == 2 and frag_rows[f"c{i}"][1] == {"S2a": 0, "R2a": 0} for i in range(200))
no_unassembled_leak = "unassembled_" not in "".join(str(frag_rows[f"c{i}"][1]) for i in range(200))
(ok if c_ok and no_unassembled_leak else bad)("Set C: all 200 rows stay N=2, Targets={S2a:0, R2a:0} (lineage R already present -> no injection)")

# check 4: factor math for a representative Set B fragment, against --debug-kmer ground truth
kmer_rows = {}
for l in open(kmer_f):
    p = l.rstrip("\n").split("\t")
    if p[0] == "Read_Name": khdr = p; continue
    kmer_rows[p[0]] = p
# header is Read_Name P(<lin1>) P(<lin2>) Lineage_Status N_Hits -- find S/R column indices from khdr
lin_cols = [c[2:-1] for c in khdr[1:-2]]  # strip "P(" and ")"
si, ri = lin_cols.index("S"), lin_cols.index("R")
p_floor = 0.001
b0 = kmer_rows["b0"]
pk_s, pk_r = float(b0[1 + si]), float(b0[1 + ri])
exp_pv_s, exp_pv_r = max(pk_s, p_floor), max(pk_r, p_floor)

lines = [l for l in open(log_f) if l.startswith("[1a-debug]")]
# find the class with exactly {S1, C1|unassembled_R} (n=2) -- every b-fragment produces the identical class
rows = None
for i in range(0, len(lines), 2):
    pair = lines[i:i + 2]
    names = [re.search(r"t=\d+\((\S+)\)", l).group(1) for l in pair]
    if set(names) == {"S1", "C1|unassembled_R"}:
        rows = {re.search(r"t=\d+\((\S+)\)", l).group(1): l for l in pair}
        break
if rows is None:
    bad(f"no [1a-debug] class with exactly {{S1, C1|unassembled_R}} found ({len(lines)} debug lines total)")
else:
    def field(l, name):
        return float(re.search(name + r"=(-?[\d.]+)", l).group(1))
    raw_s, grp_s, gfac_s = field(rows["S1"], "raw"), field(rows["S1"], "grp"), field(rows["S1"], "gfac")
    raw_r, grp_r, gfac_r = field(rows["C1|unassembled_R"], "raw"), field(rows["C1|unassembled_R"], "grp"), field(rows["C1|unassembled_R"], "gfac")
    (ok if abs(raw_s - exp_pv_s) < 2e-4 else bad)(f"S1 raw factor {raw_s} matches --debug-kmer-derived pv[S] {exp_pv_s:.4f}")
    (ok if abs(raw_r - exp_pv_r) < 2e-4 else bad)(f"C1|unassembled_R raw factor {raw_r} matches --debug-kmer-derived pv[R] {exp_pv_r:.4f}")
    (ok if grp_s == grp_r and grp_s >= 0 else bad)(f"S1 and C1|unassembled_R share the same (non-orphan) group: grp_s={grp_s} grp_r={grp_r}")
    mean = (raw_s + raw_r) / 2
    exp_gfac_s, exp_gfac_r = (raw_s / mean if mean else float("nan")), (raw_r / mean if mean else float("nan"))
    (ok if abs(gfac_s - exp_gfac_s) < 2e-4 and abs(gfac_r - exp_gfac_r) < 2e-4
        else bad)(f"both rescaled by their shared group mean {mean:.6f}: expected ({exp_gfac_s:.4f},{exp_gfac_r:.4f}) got ({gfac_s},{gfac_r})")
    (ok if abs(raw_s / raw_r - gfac_s / gfac_r) < 1e-3 else bad)(f"within-cluster odds preserved: raw ratio {raw_s/raw_r:.6f} vs gfac ratio {gfac_s/gfac_r:.6f}")

sys.exit(1 if fail else 0)
PY
[ $? = 0 ] || fail=1

# 5: without the flag, Set B rows stay N=1 (exactly like Set A) -- zero behavior change when off
quant off
rc_off=$?
[ $rc_off -eq 0 ] || { bad "quant (off) failed, rc=$rc_off: $(tail -5 "$T/quant_off.log")"; fail=1; }
python3 - "$T/frag_off.tsv" <<'PY'
import sys
rows = {}
for l in open(sys.argv[1]):
    p = l.rstrip("\n").split("\t")
    if p[0] == "Read_Name": continue
    rows[p[0]] = p[1]
off_ok = all(rows[f"b{i}"] == "1" for i in range(300))
print(("  ok   " if off_ok else "  FAIL ") + "without --unassembled-copies: Set B rows stay N=1 (no injection, matches Set A / pre-1c behavior)")
sys.exit(0 if off_ok else 1)
PY
[ $? = 0 ] || fail=1

# 6: --lineage-rescue + --unassembled-copies together dies, naming "mutually exclusive"
"$LQ" quant --r1 "$T/data/frag_R1.fq.gz" --r2 "$T/data/frag_R2.fq.gz" --aligner lqmap --map-cache "$T/lqmap2.k21.bin" \
  --threads 2 -a "$T/ancestry.tsv" -t "$T/theta.tsv" --fasta "$T/tx.fa" --no-pool "${EMO[@]}" --target-ids "$T/ids.txt" \
  --markers "S:$T/mk_S.fa" --markers "R:$T/mk_R.fa" --kmer-len 25 --marker-cache "$T/mk_both.k25.bin" \
  --lineage-rescue --unassembled-copies --part-out "$T/p_both.part" > "$T/quant_both.log" 2>&1
rc_both=$?
if [ $rc_both -ne 0 ] && grep -qi "mutually exclusive" "$T/quant_both.log"; then
  ok "--lineage-rescue + --unassembled-copies: dies, names \"mutually exclusive\""
else
  bad "--lineage-rescue + --unassembled-copies: rc=$rc_both (expected nonzero, mentioning mutually exclusive); $(tail -3 "$T/quant_both.log")"
fi

echo; [ $fail = 0 ] && echo "unassembled-copies self-test: all passed ($("$LQ" version))" || { echo "unassembled-copies self-test: FAILED"; exit 1; }
