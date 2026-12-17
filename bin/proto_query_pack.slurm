#!/bin/bash
# proto_query_pack.slurm — Pass-2 full-resolution query on selected shards
# (docs/cooccur-mask-prototype-plan.md step 3): classical kmindex query at
# -r 0 for one query FASTA (chr5_grid25.fa or chr5_loci_1bp.fa), then pack
# the multi-GB JSON into a compact bitmatrix .npz and delete the JSON.
#
# Submit from the workdir containing logan_sums_work/ + kmindex-install/:
#   sbatch --export=ALL,INDEX=TRANSCRIPTOMIC_HUMAN,QUERY_FA=$PWD/proto_queries/chr5_grid25.fa \
#          --array=0-<N-1> proto_query_pack.slurm
# where --array selects among the shards listed in $SHARDS (newline file) or
# the comma-separated $SHARDS env var (or a literal shard name for a single
# manual run: sbatch --export=ALL,INDEX=...,SHARDS=TRANSCRIPTOMIC_HUMAN_7).
#
# IMPORTANT for TRANSCRIPTOMIC_HUMAN: one shard's query JSON is ~2.4 GB at
# 25.6k k-mers; tasks are I/O + python-bound. Use %4 throttle and keep the
# per-run shard count small (2-3 Pf-rich + 1 negative control is enough —
# see plan step 2). Memory request covers the JSON parse (~3x text size).
#
#SBATCH -J km_qp
#SBATCH -o km_qp.%A_%a.out
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 4:00:00
#SBATCH -p gg          # adjust if needed
# NB: no --mem — gg allocates whole nodes; a per-job memory request is
# rejected with "Memory specification can not be satisfied".

set -euo pipefail

# clean PATH: Vista's omniphyl-arm64 env has a broken libpython3.11.so.1.0
export PATH=/usr/local/bin:/usr/bin:/bin

INDEX="${INDEX:?FATAL: INDEX unset — submit with --export=ALL,INDEX=<name>}"
QUERY_FA="${QUERY_FA:?FATAL: QUERY_FA unset (e.g. proto_queries/chr5_grid25.fa)}"
SHARDS="${SHARDS:?FATAL: SHARDS unset — file path (one shard/line), comma list, or shard name}"
if [ -d "$PWD/logan_sums_work/$INDEX" ]; then
  GI="$PWD/logan_sums_work/$INDEX"
else
  GI="/scratch/projects/BRC_analytics/logan_index_data/$INDEX"
fi
echo "index: $GI"
KMINDEX=$(find "$PWD/kmindex-install" -name kmindex -type f -executable | head -1)
[ -f "$QUERY_FA" ] || { echo "FATAL: $QUERY_FA missing — run proto_make_queries.py"; exit 1; }

# resolve SHARD: array index into shard list, or literal name
if [ -f "$SHARDS" ]; then
  if [ -z "${SLURM_ARRAY_TASK_ID:-}" ]; then
    echo "FATAL: SHARDS is a file but not running as array task"; exit 1
  fi
  SHARD=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$SHARDS")
elif [ "${SHARDS#*,}" != "$SHARDS" ]; then
  SHARD=$(python3 -c "print('$SHARDS'.split(',')[$SLURM_ARRAY_TASK_ID])")
else
  SHARD="$SHARDS"
fi
TAG=$(basename "$QUERY_FA" .fa)
# packer lives in the repo checkout, which need not equal the workdir
PACKER="${PACKER:-$PWD/bin/pack_kmindex_json.py}"
[ -f "$PACKER" ] || { echo "FATAL: packer not found at $PACKER (set PACKER)"; exit 1; }
OUTROOT="${OUTROOT:-$PWD/proto_query_out}"
OUT="$OUTROOT/$INDEX/$TAG/$SHARD"
PACKDIR="${PACKDIR:-$PWD/proto_packed/$INDEX}"
PACK="$PACKDIR/${SHARD}_${TAG}.npz"
mkdir -p "$PACKDIR"

if [ -f "$OUT/pack.done" ]; then
  echo "$SHARD/$TAG already packed, skipping"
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
echo "task ${SLURM_ARRAY_TASK_ID:-manual} -> $SHARD  query: $TAG"
echo "start: $(date)"

"$KMINDEX" query -i "$GI" -n "$SHARD" -q "$QUERY_FA" \
    -r 0 --format json -o "$OUT" -t 1

# the query writes one json into $OUT — locate by glob, do not assume the
# filename equals the shard name
JSON=$(ls "$OUT"/*.json | head -1)

# pack immediately: JSON is ~90x larger than the packed bitmatrix and only
# the bitmatrix is needed downstream (eval engine unpacks on demand)
python3 "$PACKER" "$JSON" "$PACK" \
    --query-fasta "$QUERY_FA" --shard "$SHARD"

rm -f "$OUT"/*.json
touch "$OUT/pack.done"
echo "done: $(date)"
