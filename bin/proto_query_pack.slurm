#!/bin/bash
# proto_query_pack.slurm — Pass-2 full-resolution query on selected shards
# (docs/cooccur-mask-prototype-plan.md step 3): classical kmindex query at
# -r 0 for one query FASTA (chr5_grid25.fa or chr5_loci_1bp.fa), then pack
# the multi-GB JSON into a compact bitmatrix .npz and delete the JSON.
#
# Submit from the workdir containing logan_sums_work/ + kmindex-install/:
#   sbatch --export=ALL,INDEX=TRANSCRIPTOMIC_HUMAN,QUERY_FA='$PWD/proto_queries/chr5_grid25.fa' \
#          --array=0-<N-1> proto_query_pack.slurm
# where --array selects among the shards listed in $SHARDS (newline file) or
# the comma-separated $SHARDS env var (or a literal shard name for a single
# manual run: sbatch --export=ALL,INDEX=...,SHARDS=TRANSCRIPTOMIC_HUMAN_7).
#
# GOTCHA (burned 2026-12-17): sbatch --export comma-splits its own value, so
# SHARDS=a,b,c inside --export arrives as SHARDS=a. Every task then took the
# literal-shard branch and ran the SAME shard concurrently — racing tasks
# rm -rf'd each other's chunk OUT dirs mid-write → 0-byte JSON at pack.
# Pass SHARDS as a FILE PATH, or `export SHARDS` first and use plain
# --export=ALL. Never embed a comma list in --export.
#
# CHUNKED QUERIES (required for large query FASTAs on big shards — a single
# -r 0 query on chr5_grid25 x TRANSCRIPTOMIC_HUMAN_23_0 was OOM-killed at
# ~225 GB, job 1240519): pass a glob of chunk FASTAs made by
# proto_split_fasta.py instead of a single file, e.g.
#   QUERY_FA='/path/proto_queries_chunks/chr5_grid25__c*.fa'
# Each chunk gets its own OUT dir / pack npz / pack.done sentinel named by
# its basename (<TAG>__c<NN>), so interrupted tasks resume per-chunk. Set
# MERGE_TAG=chr5_grid25 to also merge the chunk npzs into the single
# <SHARD>_chr5_grid25.npz that proto_eval_cooccur.py loads (via
# proto_merge_chunks.py; MERGER env overrides its path, default
# $PWD/bin/proto_merge_chunks.py).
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
# QUERY_FA may be a literal .fa path or a glob of chunk FASTAs — expand it
# here (compute node), not on the login node, so pass the pattern quoted
shopt -s nullglob
QFILES=( $QUERY_FA )
[ ${#QFILES[@]} -gt 0 ] || { echo "FATAL: no FASTA matches '$QUERY_FA'"; exit 1; }
echo "query files: ${#QFILES[@]}"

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
# packer lives in the repo checkout, which need not equal the workdir
PACKER="${PACKER:-$PWD/bin/pack_kmindex_json.py}"
[ -f "$PACKER" ] || { echo "FATAL: packer not found at $PACKER (set PACKER)"; exit 1; }
MERGER="${MERGER:-$PWD/bin/proto_merge_chunks.py}"
OUTROOT="${OUTROOT:-$PWD/proto_query_out}"
PACKDIR="${PACKDIR:-$PWD/proto_packed/$INDEX}"
mkdir -p "$PACKDIR"

for QF in "${QFILES[@]}"; do
  TAG=$(basename "$QF" .fa)
  OUT="$OUTROOT/$INDEX/$TAG/$SHARD"
  PACK="$PACKDIR/${SHARD}_${TAG}.npz"

  if [ -f "$OUT/pack.done" ] || [ -f "$PACK" ]; then
    # npz implies pack completed even if the sentinel dir was deleted
    echo "$SHARD/$TAG already packed, skipping"
    continue
  fi
  if [ -d "$OUT" ]; then
    echo "removing incomplete output dir $OUT (no sentinel)"
    rm -rf "$OUT"
  fi
  # kmindex -o semantics (verified 2026-12-15): the output dir must NOT exist
  # (CheckFailedError "Directory already exists"), but its parent MUST — a
  # missing parent makes the query report "Done" yet write no json.
  mkdir -p "$(dirname "$OUT")"
  echo "task ${SLURM_ARRAY_TASK_ID:-manual} -> $SHARD  query: $TAG  start: $(date)"

  "$KMINDEX" query -i "$GI" -n "$SHARD" -q "$QF" \
      -r 0 --format json -o "$OUT" -t 1

  # the query writes one json into $OUT — locate by glob, do not assume the
  # filename equals the shard name. -s catches both a missing file (glob
  # unmatched -> ls prints cwd) and a 0-byte file (e.g. a concurrent task
  # rewrote this OUT dir); a bad path here would otherwise die deep inside
  # the packer with an opaque JSONDecodeError.
  JSON=$(ls "$OUT"/*.json | head -1)
  [ -s "$JSON" ] || { echo "FATAL: kmindex produced no/empty JSON in $OUT"; exit 1; }

  # pack immediately: JSON is ~90x larger than the packed bitmatrix and only
  # the bitmatrix is needed downstream (eval engine unpacks on demand)
  python3 "$PACKER" "$JSON" "$PACK" \
      --query-fasta "$QF" --shard "$SHARD"

  rm -f "$OUT"/*.json
  touch "$OUT/pack.done"
done

# optional: merge per-chunk npzs into the single npz the eval engine loads
if [ -n "${MERGE_TAG:-}" ]; then
  [ -f "$MERGER" ] || { echo "FATAL: merger not found at $MERGER"; exit 1; }
  python3 "$MERGER" --packed-dir "$PACKDIR" --shard "$SHARD" \
      --tag-prefix "$MERGE_TAG"
fi

echo "done: $(date)"
