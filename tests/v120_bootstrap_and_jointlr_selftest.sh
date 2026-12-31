#!/bin/bash
###############################################################################
# tests/v120_bootstrap_and_jointlr_selftest.sh
# End-to-end mathematical & thread-invariance verification for LineageQuant 1.2.0:
#   TEST 1: Bootstrap determinism (-t 1 == -t 4 byte-for-byte on uncertainty + identifiability)
#   TEST 2: 4-tier Cluster Identifiability & Flat-Ridge Detection
#           - Cluster High (divergent copies, unique SR, 80:20) -> High tier, Copy_Boot_TVD < 0.05
#           - Cluster LinOnly (R1==R2 identical pooled + divergent S1) -> Lineage_Only tier, Copy_Boot_TVD > 0.15 & Lineage_Boot_TVD < 0.05
#           - Cluster FlatRidge (2 non-pooled copies, 100% shared SR) -> Low tier, Copy_Boot_TVD > 0.15
#           - Cluster EqualHigh (2 divergent copies, 50:50 tie, 400+400 unique) -> High tier (not falsely demoted!)
#           - Cluster NoData (0 reads) -> NoData tier
#   TEST 3: Joint LR+SR Equivalence-Class EM vs Legacy Prior
#           - 3a: Length-asymmetric copies (1000 bp vs 3000 bp, true 50:50 molar ratio) -> Joint EM recovers 0.50:0.50
#           - 3b: Bidirectional LR tie resolution (100 tied {A,B} + 5 unique A in LR, 80 unique B in SR):
#                 legacy lrcount collapses tied LR to A (wrong!), Joint EM resolves jointly to B >> A!
#           - 3c: Cross-gene PacBio capture bias immunity (20x LR capture difference between C1 & C2):
#                 cluster-profiled Joint EM preserves exact 1.000 SR cluster-total ratio!
#           - 3d: Joint LR collapses FlatRidge uncertainty -> upgrades Low to High & slashes Copy_Boot_TVD!
#           - 3e: lrcount --ec-out round-trip + Joint EM thread-invariance (-t 1 == -t 4 byte-for-byte)
#   TEST 4: Mismatch-aware 1c (--unassembled-copies --unassembled-nm-credit 2 vs 0)
#           - Low-expressed missing R copy (30 reads, NM=2 against surviving S1 which has 300 NM=0 reads):
#             credit=0 collapses/loses missing R reads; credit=2 rescues ~100%, with 0% false rescue on intact NM=0 cluster!
###############################################################################
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
LQ=${1:-$HERE/../bin/lq}
[ -x "$LQ" ] || { echo "x no executable $LQ"; exit 1; }
unset LQ_COMPAT_100 LQ_COMPAT_LINEAGE LQ_DEBUG_1A LQ_DEBUG_CALIB
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
fail=0
ok () { echo "  [PASS] $*"; }
bad () { echo "  [FAIL] $*"; fail=1; }

echo "=== LineageQuant 1.2.0 Self-Test ($("$LQ" version)) ==="

# ---------------------------------------------------------------------------
# Build synthetic datasets for TEST 1, 2, 3
# ---------------------------------------------------------------------------
python3 - "$T" <<'PY'
import os, random, sys
T = sys.argv[1]
R = random.Random(20261230)
B = "ACGT"
def rnd(n): return "".join(R.choice(B) for _ in range(n))
def mut(s, pos_list):
    arr = list(s)
    tr = {"A":"C","C":"G","G":"T","T":"A"}
    for p in pos_list: arr[p] = tr[arr[p]]
    return "".join(arr)

# Cluster 1 (High): C_HIGH = {H_R (1000bp, R), H_S (1000bp, S)}, completely divergent
H_R = rnd(1000); H_S = rnd(1000)

# Cluster 2 (Lineage_Only): C_LIN = {L_R1 (1000bp, R), L_R2 (identical to L_R1, R), L_S1 (1000bp, S)}
L_R = rnd(1000); L_S = rnd(1000)

# Cluster 3 (FlatRidge): C_FLAT = {F_R (1000bp, R), F_S (1000bp, S)} differing ONLY at bp 950 (outside SR coverage 0..500, so NOT pooled!)
F_R = rnd(1000); F_S = mut(F_R, [950])

# Cluster 4 (EqualHigh): C_EQ = {E_R (1000bp, R), E_S (1000bp, S)}, divergent, true 50:50
E_R = rnd(1000); E_S = rnd(1000)

# Cluster 5 (NoData): C_ZERO = {Z_R (1000bp, R), Z_S (1000bp, S)}
Z_R = rnd(1000); Z_S = rnd(1000)

# Cluster 6 (Length-asymmetric for Joint LR Test 3a): C_LEN = {A_1k (1000bp, R), B_3k (3000bp, S)}
A_1k = rnd(1000); B_3k = A_1k + rnd(2000)

# Cluster 7 (Bidirectional LR tie resolution Test 3b): C_TIE = {T_A (1000bp, R), T_B (1000bp, S)}
T_A = rnd(1000); T_B = rnd(1000)

# Cluster 8 & 9 (Cross-gene capture bias Test 3c): C_CAP1 & C_CAP2
CAP1_A = rnd(1000); CAP1_B = rnd(1000)
CAP2_A = rnd(1000); CAP2_B = rnd(1000)

seqs = [
    ("H_R", H_R, "C_HIGH", "R"), ("H_S", H_S, "C_HIGH", "S"),
    ("L_R1", L_R, "C_LIN", "R"), ("L_R2", L_R, "C_LIN", "R"), ("L_S1", L_S, "C_LIN", "S"),
    ("F_R", F_R, "C_FLAT", "R"), ("F_S", F_S, "C_FLAT", "S"),
    ("E_R", E_R, "C_EQ", "R"), ("E_S", E_S, "C_EQ", "S"),
    ("Z_R", Z_R, "C_ZERO", "R"), ("Z_S", Z_S, "C_ZERO", "S"),
    ("A_1k", A_1k, "C_LEN", "R"), ("B_3k", B_3k, "C_LEN", "S"),
    ("T_A", T_A, "C_TIE", "R"), ("T_B", T_B, "C_TIE", "S"),
    ("CAP1_A", CAP1_A, "C_CAP1", "R"), ("CAP1_B", CAP1_B, "C_CAP1", "S"),
    ("CAP2_A", CAP2_A, "C_CAP2", "R"), ("CAP2_B", CAP2_B, "C_CAP2", "S"),
]

with open(T + "/tx.fa", "w") as f:
    for nm, sq, _, _ in seqs: f.write(f">{nm}\n{sq}\n")
with open(T + "/ancestry.tsv", "w") as f:
    f.write("GeneID\tAncestry\n")
    for nm, _, _, lin in seqs: f.write(f"{nm}\t{lin}\n")
with open(T + "/theta.tsv", "w") as f:
    f.write("Cluster_ID\tAllele_ID\tUnique_Probes\tRaw_Hits\tLR_Count\tTheta\tPrior_Status\tShrinkage_Used\n")
    by_cl = {}
    for nm, _, cl, _ in seqs: by_cl.setdefault(cl, []).append(nm)
    for cl, nms in by_cl.items():
        for nm in nms:
            f.write(f"{cl}\t{nm}\t10\t10\t0\t{1.0/len(nms):.6f}\tKmer_Inferred\t10.00\n")

# Write name-grouped SR SAM (proper pairs, 150bp, template len 300bp)
sam_hdr = ["@HD\tVN:1.6\tSO:queryname"] + [f"@SQ\tSN:{nm}\tLN:{len(sq)}" for nm, sq, _, _ in seqs]
sr_lines = list(sam_hdr)
rid = 0
def add_sr(targets, n, pos=100, tlen=300):
    global rid
    s1 = "A" * 150; q1 = "I" * 150
    for _ in range(n):
        rid += 1
        qn = f"sr{rid}"
        for k, t in enumerate(targets):
            f1 = 99 | (256 if k > 0 else 0)
            f2 = 147 | (256 if k > 0 else 0)
            sr_lines.append(f"{qn}\t{f1}\t{t}\t{pos}\t60\t150M\t=\t{pos+150}\t{tlen}\t{s1}\t{q1}\tNM:i:0")
            sr_lines.append(f"{qn}\t{f2}\t{t}\t{pos+150}\t60\t150M\t=\t{pos}\t{-tlen}\t{s1}\t{q1}\tNM:i:0")

# C_HIGH: 400 unique H_R, 100 unique H_S (80:20)
add_sr(["H_R"], 400); add_sr(["H_S"], 100)
# C_LIN: 400 mapped to identical {L_R1, L_R2}, 100 unique L_S1 (80% R, 20% S)
add_sr(["L_R1", "L_R2"], 400); add_sr(["L_S1"], 100)
# C_FLAT: 300 mapped identically to {F_R, F_S} (0 unique reads -> exact flat ridge!)
add_sr(["F_R", "F_S"], 300)
# C_EQ: 400 unique E_R, 400 unique E_S (true 50:50)
add_sr(["E_R"], 400); add_sr(["E_S"], 400)
# C_ZERO: 0 reads
# C_LEN (Test 3a): A_1k (1000bp, eff=701) vs B_3k (3000bp, eff=2701), true generative 50:50 molar ratio
#   At 0.2 frags/eff-bp: A_1k generates 140 frags (in shared 5' 1kb), B_3k generates 140 frags in shared 5' 1kb + 400 unique frags in 3' 2kb
#   Total SR: 280 shared {A_1k, B_3k} + 400 unique B_3k; LR (eff=1): 50 unique A_1k + 50 unique B_3k!
add_sr(["A_1k", "B_3k"], 280)
add_sr(["B_3k"], 400)
# C_TIE (Test 3b): 80 unique SR on T_B, 0 on T_A
add_sr(["T_B"], 80)
# C_CAP1 & C_CAP2 (Test 3c): both have exactly 200 SR (160 A, 40 B)
add_sr(["CAP1_A"], 160); add_sr(["CAP1_B"], 40)
add_sr(["CAP2_A"], 160); add_sr(["CAP2_B"], 40)

open(T + "/sr.sam", "w").write("\n".join(sr_lines) + "\n")

# Write name-grouped LR SAM for `lq lrcount --sam --ec-out`
lr_lines = list(sam_hdr)
lrid = 0
def add_lr(targets, n, alen=800):
    global lrid
    seq = "A" * alen; qual = "I" * alen
    for _ in range(n):
        lrid += 1
        qn = f"lr{lrid}"
        for k, t in enumerate(targets):
            flg = 0 if k == 0 else 256
            lr_lines.append(f"{qn}\t{flg}\t{t}\t1\t60\t{alen}M\t*\t0\t0\t{seq}\t{qual}\tAS:i:{alen}\tNM:i:0")

# For C_FLAT (Test 3d): 80 unique LR on F_R, 20 unique LR on F_S (breaks the flat ridge!)
add_lr(["F_R"], 80); add_lr(["F_S"], 20)
# For C_LEN (Test 3a): 50 unique LR on A_1k, 50 unique LR on B_3k (true 50:50 molar ratio!)
add_lr(["A_1k"], 50); add_lr(["B_3k"], 50)
# For C_TIE (Test 3b): 100 TIED {T_A, T_B} + 5 unique T_A (legacy lrcount collapses all 100 to T_A -> 105:0!)
add_lr(["T_A", "T_B"], 100); add_lr(["T_A"], 5)
# For C_CAP1 vs C_CAP2 (Test 3c): 20x capture rate difference (200 LR on CAP1 vs 10 LR on CAP2, same 80:20 ratio)
add_lr(["CAP1_A"], 160); add_lr(["CAP1_B"], 40)
add_lr(["CAP2_A"], 8); add_lr(["CAP2_B"], 2)

open(T + "/lr.sam", "w").write("\n".join(lr_lines) + "\n")
PY

# Run lq lrcount --ec-out
"$LQ" lrcount --sam "$T/lr.sam" -o "$T/lr_counts.tsv" --ec-out "$T/lr_ecs.tsv" --zmw-dedup off > "$T/lrcount.log" 2>&1
if [ $? -eq 0 ] && [ -s "$T/lr_ecs.tsv" ] && head -1 "$T/lr_ecs.tsv" | grep -q "#LQ_LREC_V1"; then
  ok "lrcount --ec-out wrote valid #LQ_LREC_V1 file"
else
  bad "lrcount --ec-out failed"; cat "$T/lrcount.log"; exit 1
fi

# Also build a legacy LR-anchored theta.tsv from lr_counts.tsv to compare Joint EM vs Legacy Prior!
python3 - "$T/theta.tsv" "$T/lr_counts.tsv" "$T/theta_lr.tsv" <<'PY'
import sys
lr = {}
for l in open(sys.argv[2]):
    if l.startswith("AlleleID"): continue
    p = l.rstrip("\n").split("\t")
    lr[p[0]] = float(p[1])
rows = [l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if not l.startswith("Cluster_ID")]
by_cl = {}
for r in rows: by_cl.setdefault(r[0], []).append(r)
with open(sys.argv[3], "w") as out:
    out.write("Cluster_ID\tAllele_ID\tUnique_Probes\tRaw_Hits\tLR_Count\tTheta\tPrior_Status\tShrinkage_Used\n")
    for cl, rs in by_cl.items():
        tot = sum(lr.get(r[1], 0.0) for r in rs)
        for r in rs:
            lc = lr.get(r[1], 0.0)
            if tot >= 5.0:
                th = lc / tot
                out.write(f"{cl}\t{r[1]}\t10\t10\t{lc:.4f}\t{th:.6f}\tLongRead_Anchored\tNA\n")
            else:
                out.write("\t".join(r) + "\n")
PY

# TEST 1 & 2: Pure SR with --bootstrap 40 at -t 1 vs -t 4
"$LQ" em -a "$T/ancestry.tsv" -t "$T/theta.tsv" --fasta "$T/tx.fa" --sam "$T/sr.sam" \
  --eff-len eff --frag-len 300 --threads 1 --bootstrap 40 --boot-seed 12345 \
  -o "$T/sr_t1.tsv" > "$T/sr_t1.log" 2>&1 || { bad "Pure SR -t 1 failed"; cat "$T/sr_t1.log"; exit 1; }
"$LQ" em -a "$T/ancestry.tsv" -t "$T/theta.tsv" --fasta "$T/tx.fa" --sam "$T/sr.sam" \
  --eff-len eff --frag-len 300 --threads 4 --bootstrap 40 --boot-seed 12345 \
  -o "$T/sr_t4.tsv" > "$T/sr_t4.log" 2>&1 || { bad "Pure SR -t 4 failed"; cat "$T/sr_t4.log"; exit 1; }

if cmp -s "$T/sr_t1.uncertainty.tsv" "$T/sr_t4.uncertainty.tsv" && cmp -s "$T/sr_t1.identifiability.tsv" "$T/sr_t4.identifiability.tsv"; then
  ok "TEST 1: Pure SR bootstrap is 100% byte-identical across -t 1 vs -t 4"
else
  bad "TEST 1: Pure SR bootstrap differs between -t 1 and -t 4!"
fi

# TEST 3: Joint LR+SR EM (-t 1 vs -t 4) + Legacy Prior comparison
"$LQ" em -a "$T/ancestry.tsv" -t "$T/theta_lr.tsv" --fasta "$T/tx.fa" --sam "$T/sr.sam" \
  --eff-len eff --frag-len 300 --threads 1 --lr-ec "$T/lr_ecs.tsv" --lr-mode joint --lr-weight 1.0 \
  --bootstrap 40 --boot-seed 12345 -o "$T/joint_t1.tsv" > "$T/joint_t1.log" 2>&1 || { bad "Joint EM -t 1 failed"; cat "$T/joint_t1.log"; exit 1; }
"$LQ" em -a "$T/ancestry.tsv" -t "$T/theta_lr.tsv" --fasta "$T/tx.fa" --sam "$T/sr.sam" \
  --eff-len eff --frag-len 300 --threads 4 --lr-ec "$T/lr_ecs.tsv" --lr-mode joint --lr-weight 1.0 \
  --bootstrap 40 --boot-seed 12345 -o "$T/joint_t4.tsv" > "$T/joint_t4.log" 2>&1 || { bad "Joint EM -t 4 failed"; cat "$T/joint_t4.log"; exit 1; }

"$LQ" em -a "$T/ancestry.tsv" -t "$T/theta_lr.tsv" --fasta "$T/tx.fa" --sam "$T/sr.sam" \
  --eff-len eff --frag-len 300 --threads 2 --lr-mode prior \
  -o "$T/prior.tsv" > "$T/prior.log" 2>&1 || { bad "Legacy prior failed"; cat "$T/prior.log"; exit 1; }

if cmp -s "$T/joint_t1.tsv" "$T/joint_t4.tsv" && cmp -s "$T/joint_t1.uncertainty.tsv" "$T/joint_t4.uncertainty.tsv" && cmp -s "$T/joint_t1.identifiability.tsv" "$T/joint_t4.identifiability.tsv"; then
  ok "TEST 3e: Joint LR+SR EM + bootstrap is 100% byte-identical across -t 1 vs -t 4"
else
  bad "TEST 3e: Joint LR+SR EM differs between -t 1 and -t 4!"
fi

# Verify all mathematical assertions in Python
python3 - "$T" <<'PY'
import csv, sys
T = sys.argv[1]
fail = 0
def check(cond, msg):
    global fail
    print(("  [PASS] " if cond else "  [FAIL] ") + msg)
    if not cond: fail = 1

def read_tsv(p, key):
    return {r[key]: r for r in csv.DictReader(open(p), delimiter="\t")}

sr_id = read_tsv(T + "/sr_t1.identifiability.tsv", "ClusterID")
jt_id = read_tsv(T + "/joint_t1.identifiability.tsv", "ClusterID")
jt_em = read_tsv(T + "/joint_t1.tsv", "AlleleID")
pr_em = read_tsv(T + "/prior.tsv", "AlleleID")

# TEST 2: 4-tier identifiability
check(sr_id["C_HIGH"]["Confidence_Tier"] == "High" and float(sr_id["C_HIGH"]["Copy_Boot_TVD"]) < 0.05,
      f"TEST 2a (C_HIGH): tier={sr_id['C_HIGH']['Confidence_Tier']} copy_tvd={sr_id['C_HIGH']['Copy_Boot_TVD']}")
check(sr_id["C_LIN"]["Confidence_Tier"] == "Lineage_Only" and float(sr_id["C_LIN"]["Copy_Boot_TVD"]) > 0.15 and float(sr_id["C_LIN"]["Lineage_Boot_TVD"]) < 0.05,
      f"TEST 2b (C_LIN pooled sister copies): tier={sr_id['C_LIN']['Confidence_Tier']} copy_tvd={sr_id['C_LIN']['Copy_Boot_TVD']} lin_tvd={sr_id['C_LIN']['Lineage_Boot_TVD']}")
check(sr_id["C_FLAT"]["Confidence_Tier"] == "Low" and float(sr_id["C_FLAT"]["Copy_Boot_TVD"]) > 0.15,
      f"TEST 2c (C_FLAT non-pooled flat ridge): tier={sr_id['C_FLAT']['Confidence_Tier']} copy_tvd={sr_id['C_FLAT']['Copy_Boot_TVD']}")
check(sr_id["C_EQ"]["Confidence_Tier"] == "High" and float(sr_id["C_EQ"]["Copy_Boot_TVD"]) < 0.05,
      f"TEST 2d (C_EQ 50:50 tie): tier={sr_id['C_EQ']['Confidence_Tier']} copy_tvd={sr_id['C_EQ']['Copy_Boot_TVD']} dom_stab={sr_id['C_EQ']['Dom_Stability']}")
check(sr_id["C_ZERO"]["Confidence_Tier"] == "NoData",
      f"TEST 2e (C_ZERO): tier={sr_id['C_ZERO']['Confidence_Tier']}")

# TEST 3a: Length-asymmetric copies (A_1k eff=701 vs B_3k eff=2701, true 50:50 molar ratio)
th_a = float(jt_em["A_1k"]["Final_Theta"]); th_b = float(jt_em["B_3k"]["Final_Theta"])
r_a = float(jt_em["A_1k"]["EM_Allocated_Reads"]); r_b = float(jt_em["B_3k"]["EM_Allocated_Reads"])
molar_ratio_jt = (r_a / 701.0) / (r_b / 2701.0)
pr_ra = float(pr_em["A_1k"]["EM_Allocated_Reads"]); pr_rb = float(pr_em["B_3k"]["EM_Allocated_Reads"])
molar_ratio_pr = (pr_ra / 701.0) / max(pr_rb / 2701.0, 1e-9)
check(abs(th_a - 0.50) < 0.01 and abs(th_b - 0.50) < 0.01 and abs(molar_ratio_jt - 1.0) < 0.02,
      f"TEST 3a (Length-asymmetry): Joint theta=({th_a:.4f},{th_b:.4f}) TPM-ratio={molar_ratio_jt:.4f} (true=1.00; legacy prior TPM-ratio={molar_ratio_pr:.4f})")

# TEST 3b: Bidirectional LR tie resolution (100 tied {T_A,T_B} + 5 unique T_A in LR, 80 unique T_B in SR)
# Legacy lrcount collapsed all 100 tied LR to T_A -> theta0=(1,0) -> prior puts massive fake prior on T_A!
# Joint EM resolves the 100 tied LR jointly with SR's 80 unique T_B -> T_B >> T_A (~94% T_B vs ~6% T_A)!
jt_tb = float(jt_em["T_B"]["Final_Theta"]); pr_tb = float(pr_em["T_B"]["Final_Theta"])
check(jt_tb > 0.85 and jt_tb > pr_tb + 0.30,
      f"TEST 3b (Bidirectional LR tie resolution): Joint Final_Theta(T_B)={jt_tb:.4f} vs Legacy Prior={pr_tb:.4f} (truth ~0.94)")

# TEST 3c: Cross-gene PacBio capture bias immunity (20x LR capture difference between CAP1 & CAP2)
s1 = float(jt_em["CAP1_A"]["EM_Allocated_Reads"]) + float(jt_em["CAP1_B"]["EM_Allocated_Reads"])
s2 = float(jt_em["CAP2_A"]["EM_Allocated_Reads"]) + float(jt_em["CAP2_B"]["EM_Allocated_Reads"])
check(abs(s1 - 200.0) < 0.1 and abs(s2 - 200.0) < 0.1,
      f"TEST 3c (Cross-gene capture bias immunity): CAP1_SR={s1:.2f} CAP2_SR={s2:.2f} (both exact 200.00 despite 20x LR diff!)")

# TEST 3d: Joint LR collapses FlatRidge uncertainty (Low -> High)
sr_ftvd = float(sr_id["C_FLAT"]["Copy_Boot_TVD"]); jt_ftvd = float(jt_id["C_FLAT"]["Copy_Boot_TVD"])
check(jt_id["C_FLAT"]["Confidence_Tier"] == "High" and jt_ftvd < 0.08 and sr_ftvd > 0.15,
      f"TEST 3d (Joint LR collapses flat ridge): SR tier={sr_id['C_FLAT']['Confidence_Tier']} (TVD={sr_ftvd:.4f}) -> Joint tier={jt_id['C_FLAT']['Confidence_Tier']} (TVD={jt_ftvd:.4f})")

sys.exit(fail)
PY
[ $? -eq 0 ] || fail=1

# ---------------------------------------------------------------------------
# TEST 4: Mismatch-aware 1c (--unassembled-copies --unassembled-nm-credit 2 vs 0)
# ---------------------------------------------------------------------------
python3 - "$T" <<'PY'
import gzip, os, random, sys
T = sys.argv[1]
os.makedirs(T + "/t4", exist_ok=True)
R = random.Random(20261231)
B = "ACGT"
K = 25
def rnd(n): return "".join(R.choice(B) for _ in range(n))
def rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def mut(s, pos):
    tr = {"A":"C","C":"G","G":"T","T":"A"}
    a = list(s)
    for p in pos: a[p] = tr[a[p]]
    return "".join(a)

# Surviving S1 copy (300bp) and true missing R1 copy (differs from S1 at 2 positions -> NM=2!)
# Intact control cluster C_INTACT has ONLY S_ctrl (300bp) and gets 200 exact NM=0 S reads
S1 = rnd(300)
R1_missing = mut(S1, [75, 225])   # 1 mismatch in mate1 (0..150), 1 mismatch in mate2 (150..300) -> pair NM=2
S_ctrl = rnd(300)

# Build clean lineage markers (25-mers unique to S1/S_ctrl vs R1_missing)
def kmers(s): return {s[i:i+K] for i in range(len(s)-K+1)}
mk_s = (kmers(S1) | kmers(S_ctrl)) - kmers(R1_missing)
mk_r = kmers(R1_missing) - (kmers(S1) | kmers(S_ctrl))

open(T + "/t4/tx.fa", "w").write(f">S1\n{S1}\n>S_ctrl\n{S_ctrl}\n")
open(T + "/t4/anc.tsv", "w").write("GeneID\tAncestry\nS1\tS\nS_ctrl\tS\n")
open(T + "/t4/theta.tsv", "w").write(
    "Cluster_ID\tAllele_ID\tUnique_Probes\tRaw_Hits\tLR_Count\tTheta\tPrior_Status\tShrinkage_Used\n"
    "C1\tS1\t10\t10\t0\t1.0\tKmer_Inferred\t10.0\n"
    "C_CTRL\tS_ctrl\t10\t10\t0\t1.0\tKmer_Inferred\t10.0\n")
open(T + "/t4/ids.txt", "w").write("S1\nS_ctrl\n")
open(T + "/t4/mk_S.fa", "w").write("".join(f">s{i}\n{k}\n" for i, k in enumerate(sorted(mk_s))))
open(T + "/t4/mk_R.fa", "w").write("".join(f">r{i}\n{k}\n" for i, k in enumerate(sorted(mk_r))))

# High-expressed S1 (300 exact reads) + low-expressed missing R1 (30 reads, NM=2 against S1!) + 200 intact S_ctrl reads
r1, r2 = [], []
def emit(seq, n, pref):
    m1, m2 = seq[:150], rc(seq[150:300])
    for i in range(n):
        r1.append(f"@{pref}{i}\n{m1}\n+\n{'I'*150}\n")
        r2.append(f"@{pref}{i}\n{m2}\n+\n{'I'*150}\n")
emit(S1, 300, "s1_")
emit(R1_missing, 30, "r1miss_")
emit(S_ctrl, 200, "ctrl_")
with gzip.open(T + "/t4/R1.fq.gz", "wt") as f: f.writelines(r1)
with gzip.open(T + "/t4/R2.fq.gz", "wt") as f: f.writelines(r2)
PY

for cr in 0 2; do
  "$LQ" quant --r1 "$T/t4/R1.fq.gz" --r2 "$T/t4/R2.fq.gz" --aligner lqmap --map-cache "$T/t4/map.bin" \
    --threads 2 -a "$T/t4/anc.tsv" -t "$T/t4/theta.tsv" --fasta "$T/t4/tx.fa" --no-pool \
    --target-ids "$T/t4/ids.txt" --markers "S:$T/t4/mk_S.fa" --markers "R:$T/t4/mk_R.fa" \
    --kmer-len 25 --marker-cache "$T/t4/mk.bin" --unassembled-copies --unassembled-nm-credit "$cr" \
    -o "$T/t4/em_cr${cr}.tsv" > "$T/t4/q_cr${cr}.log" 2>&1 || { bad "TEST 4 quant cr=$cr failed"; cat "$T/t4/q_cr${cr}.log"; exit 1; }
done

python3 - "$T/t4/em_cr0.tsv" "$T/t4/em_cr2.tsv" <<'PY'
import csv, sys
def load(p): return {r["AlleleID"]: float(r["EM_Allocated_Reads"]) for r in csv.DictReader(open(p), delimiter="\t")}
c0, c2 = load(sys.argv[1]), load(sys.argv[2])
r0 = c0.get("C1|unassembled_R", 0.0)
r2 = c2.get("C1|unassembled_R", 0.0)
fp2 = c2.get("C_CTRL|unassembled_R", 0.0)
ok_all = (r2 >= 29.0 and r2 > r0 + 5.0 and fp2 == 0.0)
print(("  [PASS] " if ok_all else "  [FAIL] ") +
      f"TEST 4 (Mismatch-aware 1c): missing-R rescued reads credit=0 -> {r0:.2f}/30 vs credit=2 -> {r2:.2f}/30; intact ctrl FP={fp2:.2f}")
sys.exit(0 if ok_all else 1)
PY
[ $? -eq 0 ] || fail=1

echo
if [ $fail -eq 0 ]; then
  echo "ALL v1.2.0 SELF-TESTS PASSED!"
  exit 0
else
  echo "v1.2.0 SELF-TEST FAILED!"
  exit 1
fi
