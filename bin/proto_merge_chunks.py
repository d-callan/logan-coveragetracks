#!/usr/bin/env python3
"""proto_merge_chunks.py — merge per-chunk pack npzs into the single
<SHARD>_<TAG>.npz that proto_eval_cooccur.py loads.

Chunked queries (proto_split_fasta.py + proto_query_pack.slurm) produce
<SHARD>_<TAG>__c<NN>.npz files, each with its own sample column universe
(the union of samples positive in that chunk). Merging scatters each
chunk's bit columns into the union sample order — so the merged matrix is
identical to what a single-memory-unbounded query would have packed — then
concatenates rows in chunk order (= original FASTA record order, since
splitting was contiguous).

Usage:
  python3 bin/proto_merge_chunks.py --packed-dir proto_packed/<INDEX> \
      --shard TRANSCRIPTOMIC_HUMAN_23_0 --tag-prefix chr5_grid25
"""
import sys
import os
import glob
import argparse
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--packed-dir', required=True,
                    help='proto_packed/<INDEX> directory holding chunk npzs')
    ap.add_argument('--shard', required=True)
    ap.add_argument('--tag-prefix', required=True,
                    help='merged tag, e.g. chr5_grid25 (chunks are '
                         '<SHARD>_<tag>__c*.npz)')
    args = ap.parse_args()

    out_path = os.path.join(args.packed_dir,
                            f'{args.shard}_{args.tag_prefix}.npz')
    if os.path.isfile(out_path):
        print(f'{out_path} already exists — skipping')
        return

    chunks = sorted(glob.glob(os.path.join(
        args.packed_dir, f'{args.shard}_{args.tag_prefix}__c*.npz')))
    assert chunks, (f'no chunk npzs matching {args.shard}_'
                    f'{args.tag_prefix}__c*.npz in {args.packed_dir}')
    print(f'merging {len(chunks)} chunks -> {out_path}')

    zs = [np.load(p, allow_pickle=False) for p in chunks]
    for z, p in zip(zs, chunks):
        assert str(z['shard']) == args.shard, f'shard mismatch in {p}'

    samples = sorted({s for z in zs for s in z['samples'].tolist()})
    sidx = {s: i for i, s in enumerate(samples)}
    S = len(samples)
    n_total = sum(z['B'].shape[0] for z in zs)
    ncols = (S + 7) // 8
    print(f'{n_total} records x {S} union samples')

    B = np.zeros((n_total, ncols), dtype=np.uint8)
    pos = np.concatenate([z['pos'] for z in zs])
    tag = np.concatenate([z['tag'] for z in zs])

    off = 0
    for z, p in zip(zs, chunks):
        n, _ = z['B'].shape
        # unpack chunk rows to bools over its own sample columns
        bits = np.unpackbits(z['B'], axis=1,
                             count=len(z['samples'])).astype(bool)
        # scatter into union column order and repack
        ubits = np.zeros((n, S), dtype=bool)
        col_map = np.array([sidx[s] for s in z['samples'].tolist()])
        ubits[:, col_map] = bits
        B[off:off + n] = np.packbits(ubits, axis=1)
        off += n
        print(f'  {os.path.basename(p)}: {n} rows, '
              f'{len(z["samples"])} samples')

    np.savez_compressed(out_path, B=B, pos=pos.astype(np.int32), tag=tag,
                        samples=np.asarray(samples),
                        shard=np.asarray(args.shard))
    print(f'wrote {out_path} ({os.path.getsize(out_path) / 1e6:.1f} MB)')


if __name__ == '__main__':
    main()
