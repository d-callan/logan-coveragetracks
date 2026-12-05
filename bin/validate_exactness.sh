#!/usr/bin/env bash
# validate_exactness.sh — validation items 1+4: two-way exactness on REAL
# k13 sequence (not random), plus extraction of positive-sample lists for
# the organism-metadata cross-check.
#
# The earlier INV_10 validation used random10k, which is the trivial case:
# random sequence hits almost nowhere, so both methods mostly agree on
# zeros. Real biological sequence exercises HIGH-count positions, where
# the sum-vector counting width (log2(n)+1 bits) and partition boundaries
# actually get stressed.
#
# Method (per the collaborator's original spec):
#   1. sum-query of pf_k13 against one shard -> count per k-mer position
#      (reuses existing track_query_out output if present)
#   2. classical query of the SAME sequence split into individual k-mers,
#      one record each, -r 0 -> per-k-mer, per-sample presence fractions
#   3. for every position: sum-query count MUST equal the number of samples
#      with fraction > 0 in the classical query. Exact, not approximate.
#   4. emit positive-sample lists per position for downstream organism join.
#
# Run from the logan-vista workdir (needs logan_sums_work/ + kmindex-install/):
#   bash $SCRATCH/logan-coveragetracks/bin/validate_exactness.sh [SHARD]
# default shard TRANSCRIPTOMIC_INV_10 (small, fast, previously validated).
set -euo pipefail

SHARD="${1:-TRANSCRIPTOMIC_INV_10}"
GI="$PWD/logan_sums_work/TRANSCRIPTOMIC_INV"
QUERY_FA="$PWD/queries.fa"
KMINDEX=$(find "$PWD/kmindex-install" -name kmindex -type f 2>/dev/null | head -1)
[ -n "$KMINDEX" ] || { echo "kmindex binary not found under kmindex-install/"; exit 1; }
[ -f "$QUERY_FA" ] || { echo "queries.fa missing from workdir"; exit 1; }

WORK="$PWD/validate_exactness_$SHARD"
mkdir -p "$WORK"
echo "shard: $SHARD  workdir: $WORK"

# --- 1. extract pf_k13 sequence, split into individual k-mers -------------
python3 - "$QUERY_FA" "$WORK" <<'EOF'
import sys
seqs, name, buf = {}, None, []
for line in open(sys.argv[1]):
    line = line.strip()
    if line.startswith('>'):
        if name: seqs[name] = ''.join(buf)
        name, buf = line[1:], []
    else: buf.append(line)
if name: seqs[name] = ''.join(buf)

seq = seqs['pf_k13']
K = 25  # Logan transcriptomic index k (see queries/README.md)
n = len(seq) - K + 1
with open(sys.argv[2] + '/k13_kmers.fa', 'w') as fh:
    for p in range(n):
        fh.write(f'>k13pos{p}\n{seq[p:p+K]}\n')
print(f'wrote {n} individual {K}-mer queries')
EOF

# --- 2. classical query: per-k-mer per-sample presence ---------------------
if [ ! -f "$WORK/query.done" ]; then
  rm -rf "$WORK/qout"
  "$KMINDEX" query -i "$GI" -n "$SHARD" -q "$WORK/k13_kmers.fa" \
      -r 0 --format json -o "$WORK/qout" -t 1
  touch "$WORK/query.done"
else
  echo "classical query already done, reusing"
fi

# --- 3. exactness comparison + positive-sample extraction ------------------
# locate outputs: sum-query jsonl from the array run; classical json from qout
SQ="$PWD/track_query_out/$SHARD/$SHARD.jsonl"
[ -f "$SQ" ] || { echo "missing sum-query output $SQ — run the query array first"; exit 1; }

python3 - "$SQ" "$WORK" "$SHARD" <<'EOF'
import json, sys, glob

sq_path, work, shard = sys.argv[1], sys.argv[2], sys.argv[3]

# sum-query counts per position for pf_k13
sq_counts = None
for line in open(sq_path):
    rec = json.loads(line)
    if rec['query'] == 'pf_k13':
        sq_counts = rec['abs']
if sq_counts is None:
    sys.exit('pf_k13 not in sum-query output')

# classical output: one json file in qout; structure {shard: {query: {sample: frac}}}
cj_files = glob.glob(work + '/qout/*.json')
if not cj_files:
    sys.exit('no json in qout — check kmindex query output layout')
cj = json.load(open(cj_files[0]))
inner = cj.get(shard, cj)  # tolerate either nesting level

n_checked = n_exact = n_mismatch = 0
mismatches = []
positive_samples_union = set()
per_pos = {}
for p, count in enumerate(sq_counts):
    key = f'k13pos{p}'
    if key not in inner:
        continue
    samples = inner[key]
    npos = sum(1 for v in samples.values() if v > 0)
    pos_samples = sorted(s for s, v in samples.items() if v > 0)
    per_pos[p] = pos_samples
    positive_samples_union.update(pos_samples)
    n_checked += 1
    if npos == count:
        n_exact += 1
    else:
        n_mismatch += 1
        if len(mismatches) < 10:
            mismatches.append((p, count, npos))

print(f'positions checked: {n_checked}')
print(f'exact matches:     {n_exact}')
print(f'mismatches:        {n_mismatch}')
for p, c, n2 in mismatches:
    print(f'  pos {p}: sum-query={c} classical={n2}')
verdict = 'EXACTNESS PASS' if n_mismatch == 0 and n_checked == len(sq_counts) else 'EXACTNESS FAIL'
print(verdict)

with open(work + '/k13_positive_samples.json', 'w') as fh:
    json.dump({'shard': shard,
               'positions_checked': n_checked,
               'exact_matches': n_exact,
               'mismatches': n_mismatch,
               'verdict': verdict,
               'positive_samples_union': sorted(positive_samples_union),
               'per_position_samples': {str(k): v for k, v in per_pos.items()}}, fh, indent=2)
print(f'positive samples (union): {len(positive_samples_union)}')
print(f'wrote {work}/k13_positive_samples.json')
EOF
