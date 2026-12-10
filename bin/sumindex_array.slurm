#!/bin/bash
# sumindex_array.slurm — build sum_X.vec for every TRANSCRIPTOMIC_INV shard.
#
# One array task per shard. Shard list is derived from index.json at submit
# time (see submit instructions below). I/O bound: each task streams the
# shard's matrix files once at ~690MB/s; INV total ~10.5TB -> the whole array
# is ~4-5 node-hours of reads regardless of how parallel it is.
#
# Submit (after setup_and_validate.sh passes):
#   cd <dir with logan_sums_work>
#   N=$(python3 -c "import json; print(len(json.load(open('logan_sums_work/TRANSCRIPTOMIC_INV/index.json'))['index']))")
#   sbatch --array=0-$((N-1))%4 sumindex_array.slurm
#
# NOTE the %4: max 4 concurrent tasks. This is a deliberate I/O throttle —
# each task streams matrix files at up to ~690MB/s from the SAME production
# scratch filesystem that live services read. 4 concurrent ≈ 2.8GB/s peak.
# Total work is fixed (~10.5TB) so runtime is ~1h either way; there is no
# prize for finishing faster at the cost of degrading production query
# latency. Raise only after confirming filesystem headroom with TACC staff.
#
#SBATCH -J km_sumindex
#SBATCH -o km_sumindex.%A_%a.out
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH -t 6:00:00
#SBATCH -p gg          # Vista Grace-Grace CPU partition; adjust if needed

set -euo pipefail

KMINDEX=$(find "$PWD/kmindex-install" -name kmindex -type f -executable | head -1)
[ -n "$KMINDEX" ] || { echo "FATAL: no kmindex binary under $PWD/kmindex-install — wrong submit dir?" >&2; exit 1; }
INDEX="${INDEX:?FATAL: INDEX unset — submit with --export=ALL,INDEX=<name> (no default: a silent wrong-index run skips all shards as 'already complete')}"
GI="$PWD/logan_sums_work/$INDEX"
SRC=/scratch/projects/BRC_analytics/logan_index_data/$INDEX
if [ ! -f "$GI/index.json" ]; then
  echo "index.json not present locally — copying from $SRC"
  mkdir -p "$GI"
  cp "$SRC/index.json" "$GI/index.json" || { echo "FATAL: cannot copy $SRC/index.json" >&2; exit 1; }
fi

# shard list straight from index.json — order-stable via jq keys_unsorted
SHARD=$(python3 -c "
import json
keys = list(json.load(open('$GI/index.json'))['index'].keys())
print(keys[$SLURM_ARRAY_TASK_ID])
")

echo "task $SLURM_ARRAY_TASK_ID -> $SHARD"
echo "start: $(date)"

# link ALL shards, not just this one: kmindex's constructor loads every
# shard's hash.info+repartition from index.json regardless of -n target.
# Missing shards -> bare 'std::exception' (verified by local repro).
# (idempotent; normally already done by setup_and_validate.sh)
# SRC=/corral/projects/MCB25044/index_data/TRANSCRIPTOMIC_INV  # x86/corral variant
python3 -c "
import json
for k in json.load(open('$GI/index.json'))['index']:
    print(k)
" | while read -r s; do
  sd="$GI/$s"
  mkdir -p "$sd/matrices"
  for f in "$SRC/$s"/*; do
    base=$(basename "$f")
    [ "$base" = matrices ] && continue
    [ -e "$sd/$base" ] || ln -s "$f" "$sd/$base" 2>/dev/null || true
  done
  for m in "$SRC/$s/matrices"/matrix_*.cmbf; do
    base=$(basename "$m")
    [ -e "$sd/matrices/$base" ] || ln -s "$m" "$sd/matrices/$base" 2>/dev/null || true
  done
done
shard_dst="$GI/$SHARD"

# production-safety assertions — verified in kmindex v0.7.1 source:
# if <gi>/<shard> is a symlink, kmindex RESOLVES it and writes sum_X.vec into
# the target. Farm shard dirs must be real dirs we own; matrices/ likewise.
if [ -L "$shard_dst" ]; then
  echo "FATAL: $shard_dst is a symlink — writes would escape the farm" >&2; exit 1
fi
if [ -L "$shard_dst/matrices" ] || [ ! -w "$shard_dst/matrices" ]; then
  echo "FATAL: $shard_dst/matrices not a writable real dir" >&2; exit 1
fi
case "$(readlink -f "$shard_dst")" in
  /scratch/projects/BRC_analytics/*|/corral/projects/MCB25044/*)
    echo "FATAL: $shard_dst resolves inside production tree" >&2; exit 1 ;;
esac
echo "farm safety OK: $SHARD"

# skip only if FULLY built: with -t 32 partitions finish in arbitrary order,
# so a killed task can leave sum_0.vec present with other partitions missing.
# Idempotency must require all 256, else resubmission skips partial shards.
# NOTE: count with nullglob+array, NOT ls|wc — an unexpanded glob makes ls
# exit 2, and pipefail+set -e then kills the script silently (this exact bug
# killed every first-run task of array 1194054 before kmindex even started).
shopt -s nullglob
sums=("$GI/$SHARD/matrices"/sum_*.vec)
n_existing=${#sums[@]}
shopt -u nullglob
if [ "$n_existing" -eq 256 ]; then
  echo "$SHARD already complete (256/256), skipping"
  exit 0
fi
if [ "$n_existing" -gt 0 ]; then
  echo "$SHARD partial ($n_existing/256) — rebuilding (sum-index rewrites all)"
fi

# -t 32: threadpool is over partitions; build is I/O bound so this mostly
# saturates the parallel filesystem. NO -e/-c ever (lossy FP correction).
"$KMINDEX" sum-index -i "$GI" -n "$SHARD" -t 32

# sanity: all 256 sum partitions exist and are non-empty
shopt -s nullglob
sums=("$GI/$SHARD/matrices"/sum_*.vec)
n=${#sums[@]}
shopt -u nullglob
echo "sum partitions written: $n"
[ "$n" -eq 256 ] || { echo "ERROR: expected 256, got $n"; exit 1; }

echo "done: $(date)"
