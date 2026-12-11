#!/usr/bin/env python3
"""aggregate_tracks.py — sum per-shard sum-query results into composite
whole-bin tracks after sumquery_array.slurm completes.

Input:  track_query_out/<shard>/<shard>.jsonl  (nested per-shard layout written
        by sumquery_array.slurm — kmindex refuses pre-existing output dirs,
        so each shard gets its own directory)
Output: tracks/<record>.npy      (uint32 per-position composite counts)
        tracks/<record>.meta.json (provenance: shards included, date, versions)

All shards MUST have the same per-record array length — positions are
query-relative so this holds by construction. Records missing in some shards
(e.g. skipped for length) are filled with zeros and logged.
"""
import json
import sys
import os
import glob
import numpy as np
from datetime import datetime, timezone

outdir = sys.argv[1] if len(sys.argv) > 1 else 'track_query_out'
dest = sys.argv[2] if len(sys.argv) > 2 else 'tracks'
os.makedirs(dest, exist_ok=True)

files = sorted(glob.glob(os.path.join(outdir, '*', '*.jsonl')))
if not files:
    sys.exit(f'no shard outputs in {outdir}')
print(f'{len(files)} shard files')

# Memory-conscious design, needed for genome-scale panels:
#   - do NOT json.loads whole lines: a 30 Mb chromosome record becomes ~30M
#     Python int objects (~1 GB) per line, per shard. Instead extract the
#     abs array substring and feed it straight to np.fromstring.
#   - accumulate running uint32 sums per record instead of storing every
#     shard's array: counts can never exceed total bin samples (277,844),
#     so uint32 cannot overflow. Peak memory ~= 4 bytes/position summed
#     across records (~580 MB for the 144 Mbp panel) plus one transient
#     line parse.
ABS_TAG = '"abs": ['


def parse_record_line(line):
    """extract (query, abs-array-as-numpy) without json-materializing the array"""
    # query name is short; find it cheaply. Format: {"index": ..., "query": "NAME", "abs": [...]}
    qi = line.find('"query"')
    if qi == -1:
        return None, None
    q0 = line.index('"', qi + 7) + 1
    q1 = line.index('"', q0)
    name = line[q0:q1]
    ai = line.find(ABS_TAG)
    if ai == -1:
        return name, None
    a0 = ai + len(ABS_TAG)
    a1 = line.index(']', a0)
    arr = np.fromstring(line[a0:a1], sep=',', dtype=np.uint32)
    return name, arr


# pass 1: accumulate running sums + provenance, one shard file at a time
sums = {}
lens = {}
shardsets = {}
nshards = len(files)
for fp in files:
    shard = os.path.basename(fp)[:-len('.jsonl')]
    for line in open(fp):
        qry, arr = parse_record_line(line)
        if qry is None or arr is None:
            continue
        if qry in sums:
            if len(arr) != lens[qry]:
                print(f'WARNING {qry}: length mismatch in {shard} '
                      f'({len(arr)} vs {lens[qry]}) — skipping shard for this record')
                continue
            sums[qry] += arr
        else:
            sums[qry] = arr.astype(np.uint32).copy()
            lens[qry] = len(arr)
        shardsets.setdefault(qry, []).append(shard)

def index_of(shard):
    """index name = shard name minus all trailing _NN groups (large shards
    can be sub-sharded, e.g. TRANSCRIPTOMIC_INV_24_0)"""
    s = shard
    while s.rsplit('_', 1)[-1].isdigit():
        s = s.rsplit('_', 1)[0]
    return s


for qry in sorted(sums):
    shardmap = shardsets[qry]
    # index name derived from shard names; warn if shards disagree
    idx_names = {index_of(s) for s in shardmap}
    index_label = idx_names.pop() if len(idx_names) == 1 else 'MIXED'
    if index_label == 'MIXED':
        print(f'WARNING {qry}: shards span multiple indexes: {sorted(idx_names)}')
    missing = nshards - len(shardmap)
    n = lens[qry]
    total = sums[qry]
    np.save(os.path.join(dest, f'{qry}.npy'), total)
    meta = {
        'query': qry,
        'length': n,
        'shards_included': sorted(shardmap),
        'n_shards': len(shardmap),
        'shards_missing_zero_filled': missing,
        'created': datetime.now(timezone.utc).isoformat(),
        'source': f'kmindex sum-query over {index_label}, k=25',
        'meaning': 'per-position count of samples whose bloom filter hits the k-mer; '
                   'breadth not expression; includes bloom-FP background',
    }
    with open(os.path.join(dest, f'{qry}.meta.json'), 'w') as fh:
        json.dump(meta, fh, indent=2)
    print(f'{qry}: len={n} shards={len(shardmap)}/{nshards} '
          f'max={int(total.max())} mean={total.mean():.1f}')
