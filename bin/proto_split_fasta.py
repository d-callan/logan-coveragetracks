#!/usr/bin/env python3
"""proto_split_fasta.py — split a proto query FASTA into fixed-size chunk
FASTAs so `kmindex query -r 0` stays under node memory.

Why: a single -r 0 query materializes every (query_record, positive_sample)
pair in RAM before writing JSON. On TRANSCRIPTOMIC_HUMAN (~131k samples,
17% Bloom FP occupancy + dense real Pf hits), the 51,268-record
chr5_grid25.fa query peaked at ~225 GB and was OOM-killed (job 1240519,
2026-12-16). Chunking bounds the result map per invocation; each chunk is
packed to its own npz and re-merged by proto_merge_chunks.py.

Chunk files are named <TAG>__c<NN>.fa where TAG is the input basename minus
.fa and NN is zero-padded — proto_query_pack.slurm derives its output tag
from the query basename, so per-chunk outputs self-describe
(<SHARD>_<TAG>__c<NN>.npz) and proto_merge_chunks.py glob-merges them back
to <SHARD>_<TAG>.npz. Record order is preserved (contiguous splits), so a
concatenation of chunk npz rows reproduces the original FASTA row order.

Usage:
  python3 bin/proto_split_fasta.py proto_queries/chr5_grid25.fa \
      --chunk-size 3000 --out-dir proto_queries_chunks
"""
import os
import sys
import argparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_target_control import load_fasta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fasta')
    ap.add_argument('--chunk-size', type=int, default=3000)
    ap.add_argument('--out-dir', required=True)
    args = ap.parse_args()

    seqs = load_fasta(args.fasta)  # dict preserves file order
    tag = os.path.splitext(os.path.basename(args.fasta))[0]
    os.makedirs(args.out_dir, exist_ok=True)

    ids = list(seqs)
    n_chunks = (len(ids) + args.chunk_size - 1) // args.chunk_size
    pad = max(2, len(str(n_chunks - 1)))
    for ci in range(n_chunks):
        part = ids[ci * args.chunk_size:(ci + 1) * args.chunk_size]
        path = os.path.join(args.out_dir, f'{tag}__c{ci:0{pad}d}.fa')
        with open(path, 'w') as fh:
            for rid in part:
                fh.write(f'>{rid}\n{seqs[rid]}\n')
    print(f'{len(ids)} records -> {n_chunks} chunks of <= {args.chunk_size} '
          f'in {args.out_dir}')


if __name__ == '__main__':
    main()
