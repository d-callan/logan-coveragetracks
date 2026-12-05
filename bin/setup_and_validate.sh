#!/usr/bin/env bash
# setup_and_validate.sh — prepare kmindex on Vista/x86-TACC and validate
# sum-index/sum-query mechanics on the tiny TRANSCRIPTOMIC_INV_10 shard.
#
# Usage: bash setup_and_validate.sh
# Safe to re-run; each step skips if already done.
#
# Key facts encoded here (verified in kmindex v0.7.1 source, 2026-12-04):
#  - sum-index mmaps matrix_<p>.cmbf RAW: 49-byte header + fixed-width rows,
#    no decompression. Vista files match this layout (uniform sizes ending
#    in +49 across all 256 partitions of INV_27_0) despite options.txt lz4=1.
#  - Compressed-in-kmindex-sense indexes use matrices/blocks<p> + compression.cfg
#    instead — Vista shards don't have those, so sum-index won't refuse.
#  - sum output is written INTO the shard dir as matrices/sum_<p>.vec —
#    so we build a symlink farm and never write to the shared tree.
#  - shard resolution: m_path = <global-index-dir>/<shard>; the json 'path'
#    key is NOT used. BUT if <gi>/<shard> ITSELF is a symlink, kmindex
#    resolves it and writes to the TARGET — so farm shard dirs must be real
#    directories. (File-level symlinks inside are safe: writes go only to
#    matrices/sum_<p>.vec in the real shard dir; matrix reads are O_RDONLY.)
#  - the ONLY writes in the sum-index/sum-query paths: matrices/sum_<p>.vec
#    and the -o output dir. index.json is never written. No unlink/rename.
#  - NEVER pass -e/-c: FP correction is lossy and irreversible.

set -euo pipefail

# ---- 0. production-safety preflight ------------------------------------------
PROD=/scratch/projects/BRC_analytics/logan_index_data/TRANSCRIPTOMIC_INV
echo "== production-safety preflight =="
if [ -w "$PROD" ]; then
  echo "WARNING: production tree IS writable by you — the farm guardrails"
  echo "         below are the only thing preventing writes into production."
else
  echo "production tree is not writable by this user (defense in depth: even"
  echo "a farm misconfiguration could not corrupt production)"
fi

SRC=/scratch/projects/BRC_analytics/logan_index_data/TRANSCRIPTOMIC_INV
# If running on an x86 TACC system where Vista scratch is unavailable, use corral:
# SRC=/corral/projects/MCB25044/index_data/TRANSCRIPTOMIC_INV
WORK=$PWD/logan_sums_work
KM=$PWD/kmindex-install

echo "== arch check =="
uname -m

mkdir -p "$WORK" "$KM"

# ---- 1. kmindex binary -------------------------------------------------------
if [ -z "$(find "$KM" -name kmindex -type f -executable 2>/dev/null | head -1)" ]; then
  if [ "$(uname -m)" = "x86_64" ]; then
    echo "== fetching kmindex v0.7.1 static x86_64 binary =="
    wget -q https://github.com/tlemane/kmindex/releases/download/v0.7.1/kmindex-v0.7.1-Linux-x86_64.tar.gz -O /tmp/kmindex.tgz
    tar xzf /tmp/kmindex.tgz -C "$KM" --strip-components=1
  else
    echo "== aarch64: no prebuilt binary — building kmindex v0.7.1 from source =="
    echo "   (needs: module load cmake gcc; ~15-20 min compile)"
    module load cmake gcc 2>/dev/null || true
    if [ ! -d /tmp/kmindex-src ]; then
      git clone --depth 1 --branch v0.7.1 --recurse-submodules \
        https://github.com/tlemane/kmindex /tmp/kmindex-src
    fi
    cmake -S /tmp/kmindex-src -B /tmp/kmindex-build -DCMAKE_BUILD_TYPE=Release
    cmake --build /tmp/kmindex-build -j 32 --target kmindex
    mkdir -p "$KM/bin"
    cp /tmp/kmindex-build/bin/kmindex "$KM/bin/" 2>/dev/null || \
      find /tmp/kmindex-build -name kmindex -type f -executable -exec cp {} "$KM/bin/" \;
  fi
fi
KMINDEX=$(find "$KM" -name kmindex -type f -executable | head -1)
echo "kmindex: $KMINDEX"
"$KMINDEX" --version

# ---- 2. symlink farm ---------------------------------------------------------
# Mirrors the bin structure but matrices/ contains symlinks, so sum_X.vec
# outputs land in OUR tree, not the shared project tree.
echo "== building symlink farm =="
GI="$WORK/TRANSCRIPTOMIC_INV"
mkdir -p "$GI"
cp -n "$SRC/index.json" "$GI/index.json" 2>/dev/null || cp "$SRC/index.json" "$GI/index.json"

make_shard_links() {
  local shard=$1
  local dst="$GI/$shard"
  mkdir -p "$dst/matrices"
  # small non-matrix files: symlink individually at top level
  for f in "$SRC/$shard"/*; do
    base=$(basename "$f")
    [ "$base" = matrices ] && continue
    [ -e "$dst/$base" ] || ln -s "$f" "$dst/$base"
  done
  # matrix files: symlinks inside a REAL matrices dir we own
  for m in "$SRC/$shard/matrices"/matrix_*.cmbf; do
    base=$(basename "$m")
    [ -e "$dst/matrices/$base" ] || ln -s "$m" "$dst/matrices/$base"
  done
}

# CRITICAL: kmindex's constructor parses index.json and loads EVERY shard's
# hash.info + repartition files — even for a command targeting one shard.
# A farm missing any shard -> bare 'std::exception' with no useful message
# (verified by local repro 2026-12-04). So ALL shards must be linked here.
echo "== linking ALL shards (constructor requires every shard loadable) =="
python3 - "$GI/index.json" <<'EOF' > /tmp/shardlist.txt
import json, sys
for k in json.load(open(sys.argv[1]))['index']:
    print(k)
EOF
while read -r shard; do
  make_shard_links "$shard"
done < /tmp/shardlist.txt
echo "farm ready at $GI ($(wc -l < /tmp/shardlist.txt) shards)"

# ---- 2c. preflight: every shard's metadata must be readable through the farm -
echo "== preflight: shard metadata readability =="
preflight_fail=0
while read -r shard; do
  sd="$GI/$shard"
  for req in hash.info repartition_gatb/repartition.minimRepart; do
    if [ ! -r "$sd/$req" ]; then
      echo "  MISSING/UNREADABLE: $shard/$req"
      # show whether the problem exists in production or only in the farm
      if [ -r "$SRC/$shard/$req" ]; then
        echo "    (production copy IS readable — farm symlink broken?)"
      else
        echo "    (production copy also missing/unreadable: $SRC/$shard/$req)"
      fi
      preflight_fail=1
    fi
  done
  # one matrix file spot-check per shard (not all 256 — cheap)
  if [ ! -r "$sd/matrices/matrix_0.cmbf" ]; then
    echo "  MISSING/UNREADABLE: $shard/matrices/matrix_0.cmbf"
    preflight_fail=1
  fi
done < /tmp/shardlist.txt
if [ "$preflight_fail" -ne 0 ]; then
  echo "FATAL: preflight failed — fix the above before running kmindex." >&2
  echo "If production files are genuinely missing, the 0.6.0-era layout may"
  echo "differ from what kmindex v0.7.1 expects — report the shard listing." >&2
  exit 1
fi
echo "preflight OK: all shard metadata readable"

# ---- 2b. farm integrity assertions (must pass before ANY kmindex run) -------
# Write-path analysis of kmindex v0.7.1: the shard path is <gi>/<shard>; if
# that path is a symlink kmindex RESOLVES it and writes sum_<p>.vec into the
# target. Our safety relies on the shard dir being a REAL directory we own.
assert_farm_safe() {
  local shard=$1
  local sd="$GI/$shard"
  if [ -L "$sd" ]; then
    echo "FATAL: $sd is a symlink — kmindex would write into its target. Aborting." >&2
    exit 1
  fi
  if [ ! -d "$sd" ] || [ ! -w "$sd/matrices" ]; then
    echo "FATAL: $sd/matrices is not a writable real directory. Aborting." >&2
    exit 1
  fi
  if [ -L "$sd/matrices" ]; then
    echo "FATAL: $sd/matrices is a symlink — writes would escape the farm. Aborting." >&2
    exit 1
  fi
  case "$(readlink -f "$sd")" in
    "$PROD"*|/corral/projects/MCB25044/*)
      echo "FATAL: $sd resolves inside the production tree. Aborting." >&2
      exit 1 ;;
  esac
  echo "farm safety OK: $shard"
}
while read -r shard; do assert_farm_safe "$shard"; done < /tmp/shardlist.txt

# ---- 3. validate: build sum index on the 2.3 MB shard -----------------------
echo "== sum-index build: TRANSCRIPTOMIC_INV_10 (should take seconds) =="
time "$KMINDEX" sum-index -i "$GI" -n TRANSCRIPTOMIC_INV_10 -t 8
ls -la "$GI/TRANSCRIPTOMIC_INV_10/matrices/" | head -8 || true

# ---- 4. validate: two-way query comparison at k=25 ---------------------------
# The two-way check from the plan: query the same sequences with
#   (a) sum-query  -> counts per position
#   (b) query -r 0 -> presence vectors per position; summing the binary hits
#       across samples must equal the sum-query counts EXACTLY.
echo "== building test fasta (random 10 kb, k=25) =="
python3 - <<'EOF'
import random
random.seed(42)
seq = ''.join(random.choice('ACGT') for _ in range(10000))
with open('/tmp/validate_query.fa', 'w') as fh:
    fh.write('>random10k\n')
    for i in range(0, len(seq), 60):
        fh.write(seq[i:i+60] + '\n')
EOF

echo "== sum-query (NOTE: -t 1 mandatory, v0.7.1 threading bug) =="
rm -rf /tmp/sumq_out /tmp/q_out
"$KMINDEX" sum-query -i "$GI" -n TRANSCRIPTOMIC_INV_10 \
  -q /tmp/validate_query.fa -o /tmp/sumq_out -t 1

echo "== plain query -r 0 (other half of the two-way check) =="
"$KMINDEX" query -i "$GI" -n TRANSCRIPTOMIC_INV_10 \
  -q /tmp/validate_query.fa -o /tmp/q_out -r 0 -t 1

echo "== two-way validation =="
# sum-query gives per-position hit counts; query gives per-sample hit
# FRACTIONS aggregated over the query. These are two views of the same
# position-sample hit matrix, so: sum(abs) == sum_samples(round(frac*npos)).
# Exact integer equality required — any bit-packing error in the sum
# machinery breaks it. Verified against repo test data 2026-12-04.
python3 - <<'EOF'
import json, sys

totals_sq = {}
for line in open('/tmp/sumq_out/TRANSCRIPTOMIC_INV_10.jsonl'):
    rec = json.loads(line)
    totals_sq[rec['query']] = (sum(rec['abs']), len(rec['abs']))

d = json.load(open('/tmp/q_out/TRANSCRIPTOMIC_INV_10.json'))
ok = True
for qry, (s, npos) in totals_sq.items():
    samples = d['TRANSCRIPTOMIC_INV_10'].get(qry, {})
    q = sum(round(frac * npos) for frac in samples.values())
    status = 'MATCH' if s == q else 'MISMATCH'
    if s != q:
        ok = False
    print(f'{qry}: sum-query total={s}  query total={q}  npos={npos}  -> {status}')

print('VALIDATION PASS' if ok else 'VALIDATION FAIL — DO NOT SUBMIT THE ARRAY')
sys.exit(0 if ok else 1)
EOF

echo
echo "== DONE. If VALIDATION PASS above:"
echo "   N=\$(python3 -c \"import json; print(len(json.load(open('logan_sums_work/TRANSCRIPTOMIC_INV/index.json'))['index']))\")"
echo "   sbatch --array=0-\$((N-1))%4 sumindex_array.slurm"
