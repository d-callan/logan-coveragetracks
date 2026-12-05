#!/usr/bin/env bash
# timing_test.sh — validation of the collaborator's cost model: is sum-query
# compute-linear or disk-dominated?
#
# The collaborator's estimate: computation grows linearly with query length
# (~0.18 s per Mbp per sub-index), but disk reads do NOT grow once the query
# is big enough to touch every page of every sum file. Test: time sum-query
# on one shard with a 4 Mbp query vs a 100 Mbp query. If 100 Mbp is not
# ~25x slower, disk reads dominate and genome-scale queries are nearly free
# per additional Mbp.
#
# Query content: random sequence, seed-fixed. Random is the right choice for
# a TIMING test — lookup cost doesn't depend on hit rate (bloom probes cost
# the same hit or miss), and random avoids any low-complexity caching quirks.
#
# Run from the logan-vista workdir:
#   bash $SCRATCH/logan-coveragetracks/bin/timing_test.sh [SHARD]  (default INV_20)
#
# Output: timing_test_<shard>/timing_report.txt — commit-worthy small file.
set -euo pipefail

SHARD="${1:-TRANSCRIPTOMIC_INV_20}"
GI="$PWD/logan_sums_work/TRANSCRIPTOMIC_INV"
KMINDEX=$(find "$PWD/kmindex-install" -name kmindex -type f 2>/dev/null | head -1)
[ -n "$KMINDEX" ] || { echo "kmindex binary not found"; exit 1; }

WORK="$PWD/timing_test_$SHARD"
mkdir -p "$WORK"
echo "shard: $SHARD workdir: $WORK"

# --- generate 4 Mbp and 100 Mbp random queries (seeded) --------------------
python3 - "$WORK" <<'EOF'
import random, sys
rng = random.Random(42)
for mbp in (4, 100):
    n = mbp * 1_000_000
    with open(f'{sys.argv[1]}/random{mbp}mbp.fa', 'w') as fh:
        fh.write(f'>random{mbp}mbp\n')
        seq = []
        remaining = n
        while remaining > 0:
            chunk = min(remaining, 1_000_000)
            seq.append(''.join(rng.choice('ACGT') for _ in range(chunk)))
            remaining -= chunk
        s = ''.join(seq)
        for i in range(0, len(s), 60):
            fh.write(s[i:i+60] + '\n')
    print(f'wrote random{mbp}mbp.fa ({n} bp)')
EOF

# --- timed runs -------------------------------------------------------------
REPORT="$WORK/timing_report.txt"
{
  echo "timing test shard=$SHARD date=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo
  for mbp in 4 100; do
    OUT="$WORK/out_$mbp"
    if [ -d "$OUT" ]; then rm -rf "$OUT"; fi
    echo "--- ${mbp} Mbp query ---"
    START=$(date +%s.%N)
    "$KMINDEX" sum-query -i "$GI" -n "$SHARD" -q "$WORK/random${mbp}mbp.fa" -o "$OUT" -t 1
    END=$(date +%s.%N)
    ELAPSED=$(echo "$END - $START" | bc)
    echo "wall_seconds $ELAPSED"
  done
  echo
  echo "interpretation guide:"
  echo "  ratio ~25x   -> compute-linear, disk not dominant"
  echo "  ratio <<25x  -> disk-dominated; extra query length nearly free"
} | tee "$REPORT"

echo "ratio check:"
python3 - "$REPORT" <<'EOF'
import sys, re
times = re.findall(r'wall_seconds ([\d.]+)', open(sys.argv[1]).read())
if len(times) == 2:
    r = float(times[1]) / float(times[0])
    print(f"4 Mbp: {times[0]}s   100 Mbp: {times[1]}s   ratio: {r:.1f}x")
EOF
