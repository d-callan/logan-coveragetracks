#!/bin/bash
# sumquery_array.slurm — query all TRANSCRIPTOMIC_INV shards with a multi-record
# fasta (pf3d7 + controls) using sum-query. One array task per shard.
#
# PREREQUISITES:
#   1. sumindex_array.slurm completed for all shards (sum_<p>.vec exist)
#   2. queries.fa in $PWD — one fasta with ALL query records:
#        - pf3d7 chromosomes/contigs as separate records
#        - AT-matched random control sequences (same length/GC as chr chunks)
#        - yeast control (optional negative-control organism)
#      Shorter records are fine; records < 26 bp are silently skipped by
#      kmindex (smer_size+z+1 minimum).
#
# CRITICAL: -t 1 ALWAYS. sum-query v0.7.1 has a threading bug that randomly
# zeroes k-mers with >1 thread. Parallelism comes from the array, not threads.
#
# Submit from the same dir as setup_and_validate.sh:
#   N=$(python3 -c "import json; print(len(json.load(open('logan_sums_work/TRANSCRIPTOMIC_INV/index.json'))['index']))")
#   sbatch --array=0-$((N-1))%8 sumquery_array.slurm
# (%8 here is fine — queries read only the small sum vectors, not the TB
#  matrices, so per-task I/O is light.)
#
#SBATCH -J km_sq
#SBATCH -o km_sumquery.%A_%a.out
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 2:00:00
#SBATCH -p gg          # adjust if needed

set -euo pipefail

# INDEX override: name of the index dir. Resolution order:
#   1. $PWD/logan_sums_work/<INDEX>            (local copy w/ sum vectors)
#   2. /scratch/projects/BRC_analytics/logan_index_data/<INDEX>  (shared)
# The shared location works for querying ONLY if its shards already carry
# matrices/sum_<p>.vec — sumindex writes into the index tree itself, so an
# index lacking sums must be rsynced into logan_sums_work first (the shared
# project dir is not ours to mutate).
INDEX="${INDEX:?FATAL: INDEX unset — submit with --export=ALL,INDEX=<name> (no default: silent wrong-index queries are indistinguishable from real results)}"
if [ -d "$PWD/logan_sums_work/$INDEX" ]; then
  GI="$PWD/logan_sums_work/$INDEX"
else
  GI="/scratch/projects/BRC_analytics/logan_index_data/$INDEX"
fi
echo "index: $GI"
KMINDEX=$(find "$PWD/kmindex-install" -name kmindex -type f -executable | head -1)
QUERY_FA="${QUERY_FA:-$PWD/queries.fa}"   # env override for supplemental panels
# Per-shard output dir: kmindex REFUSES an existing -o directory
# (CheckFailedError: Directory already exists), and 34 parallel tasks sharing
# one dir would race — first task creates it, the rest fail. Per-shard dirs
# sidestep both problems. Sentinel lives inside the shard dir: if kmindex was
# killed mid-write the dir exists but the sentinel doesn't, and we rm -rf the
# partial dir before retrying so kmindex sees a clean path.
[ -f "$QUERY_FA" ] || { echo "FATAL: $QUERY_FA missing — build queries.fa first" >&2; exit 1; }

SHARD=$(python3 -c "
import json
keys = list(json.load(open('$GI/index.json'))['index'].keys())
print(keys[$SLURM_ARRAY_TASK_ID])
")
echo "task $SLURM_ARRAY_TASK_ID -> $SHARD"
echo "start: $(date)"

OUTROOT="${OUTROOT:-$PWD/track_query_out}"   # env override keeps rerun outputs separate
OUT="$OUTROOT/$SHARD"

# skip only if a previous task COMPLETED (sentinel written after validation).
# A non-empty jsonl alone proves nothing — a killed task can leave it
# truncated mid-line.
if [ -f "$OUT/query.done" ]; then
  echo "$SHARD already queried, skipping"
  exit 0
fi

# incomplete previous attempt (killed mid-write): remove so kmindex sees a
# clean output path — it refuses an existing -o directory
if [ -d "$OUT" ]; then
  echo "removing incomplete output dir $OUT (no sentinel)"
  rm -rf "$OUT"
fi

# verify sums exist for this shard before querying
if [ ! -f "$GI/$SHARD/matrices/sum_0.vec" ]; then
  echo "FATAL: $SHARD has no sum_0.vec — sum-index array not complete?" >&2
  exit 1
fi

"$KMINDEX" sum-query -i "$GI" -n "$SHARD" -q "$QUERY_FA" -o "$OUT" -t 1

# sanity: output exists and every record line has an abs array
python3 - "$OUT/$SHARD.jsonl" <<'EOF'
import json, sys
n = 0
for line in open(sys.argv[1]):
    rec = json.loads(line)
    assert 'abs' in rec and len(rec['abs']) > 0, f"record {rec.get('query')} has empty abs"
    n += 1
print(f"{sys.argv[1]}: {n} query records OK")
EOF

touch "$OUT/query.done"
echo "done: $(date)"
