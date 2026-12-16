#!/bin/bash
# proto_scout.slurm — Pass-1 marker scout (docs/cooccur-mask-prototype-plan.md
# step 2): query scout_markers.fa at -r 0.30 across ALL shards of INDEX.
# Output per shard is tiny (samples must cover >=30% of a marker to appear);
# results feed proto_select_shards.py to pick Pf-rich shards and define M_org.
#
# Submit from the workdir containing logan_sums_work/ + kmindex-install/
# (same convention as sumquery_array.slurm):
#   N=$(python3 -c "import json; print(len(json.load(open('logan_sums_work/TRANSCRIPTOMIC_HUMAN/index.json'))['index']))")
#   sbatch --export=ALL,INDEX=TRANSCRIPTOMIC_HUMAN --array=0-$((N-1))%8 proto_scout.slurm
# For a single shard instead of an array:
#   sbatch --export=ALL,INDEX=TRANSCRIPTOMIC_INV,SHARD=TRANSCRIPTOMIC_INV_20 proto_scout.slurm
#
#SBATCH -J km_scout
#SBATCH -o km_scout.%A_%a.out
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 2:00:00
#SBATCH -p gg          # adjust if needed

set -euo pipefail

# clean PATH: Vista's omniphyl-arm64 env has a broken libpython3.11.so.1.0
export PATH=/usr/local/bin:/usr/bin:/bin

INDEX="${INDEX:?FATAL: INDEX unset — submit with --export=ALL,INDEX=<name>}"
if [ -d "$PWD/logan_sums_work/$INDEX" ]; then
  GI="$PWD/logan_sums_work/$INDEX"
else
  GI="/scratch/projects/BRC_analytics/logan_index_data/$INDEX"
fi
echo "index: $GI"
KMINDEX=$(find "$PWD/kmindex-install" -name kmindex -type f -executable | head -1)
QUERY_FA="${QUERY_FA:-$PWD/proto_queries/scout_markers.fa}"
R_THRESH="${R_THRESH:-0.30}"
[ -f "$QUERY_FA" ] || { echo "FATAL: $QUERY_FA missing — run proto_make_queries.py"; exit 1; }

if [ -n "${SHARD:-}" ]; then
  SHARD="$SHARD"
else
  SHARD=$(python3 -c "
import json
keys = list(json.load(open('$GI/index.json'))['index'].keys())
print(keys[$SLURM_ARRAY_TASK_ID])
")
fi
echo "task ${SLURM_ARRAY_TASK_ID:-manual} -> $SHARD (r=$R_THRESH)"
echo "start: $(date)"

# index included in path: scout outputs for INV and HUMAN must never mix —
# aggregate-style globs over a shared root would silently merge bins.
OUTROOT="${OUTROOT:-$PWD/proto_scout_out}"
OUT="$OUTROOT/$INDEX/$SHARD"

if [ -f "$OUT/scout.done" ]; then
  echo "$SHARD already scouted, skipping"
  exit 0
fi
if [ -d "$OUT" ]; then
  echo "removing incomplete output dir $OUT (no sentinel)"
  rm -rf "$OUT"
fi
# kmindex -o semantics (verified 2026-12-15): the output dir must NOT exist
# (CheckFailedError "Directory already exists"), but its parent MUST — a
# missing parent makes the query report "Done" yet write no json.
mkdir -p "$(dirname "$OUT")"

"$KMINDEX" query -i "$GI" -n "$SHARD" -q "$QUERY_FA" \
    -r "$R_THRESH" --format json -o "$OUT" -t 1

# sanity: json parses and contains the shard key
python3 - "$OUT" "$SHARD" <<'EOF'
import json, sys, glob
files = glob.glob(sys.argv[1] + '/*.json')
assert files, 'no json written'
d = json.load(open(files[0]))
inner = d.get(sys.argv[2], d)
assert isinstance(inner, dict), 'unexpected json structure'
print(f"{files[0]}: {len(inner)} query records OK")
EOF

touch "$OUT/scout.done"
echo "done: $(date)"
