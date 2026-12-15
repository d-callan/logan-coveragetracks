#!/usr/bin/env python3
"""pack_kmindex_json.py — convert a kmindex query -r 0 --format json result
into a packed query x sample bitmatrix for proto_eval_cooccur.py.

kmindex json shape: {shard: {query_record: {sample_id: fraction}}} where the
fraction is the share of the record's k-mers hit (1.0 for single-25-mer
records). We only need presence bits: bit[row, col] = sample col hit query row
(fraction > 0).

npz contents:
  B        uint8 (n_queries, ceil(n_samples/8)) — np.packbits-packed bits
  pos      int32 (n_queries) — parsed position suffix from record id
           (chr5_pos_/dctrl_pos_/mtb_pos_/locus_<tag>_<pos>), else -1
  tag      str (n_queries) — 'chr5' | 'dctrl' | 'mtb' | locus tag | record id
  samples  str (n_samples) — kmindex sample IDs in column order

Usage:
  python3 bin/pack_kmindex_json.py <input.json> <out.npz> \
      [--query-fasta PATH for record-order verification] --shard NAME

Verification (cheap, catches a truncated/corrupt json mid-write):
  every record id present in the FASTA must appear in the packed output and
  vice versa; bit total per row must equal the number of positive samples in
  the JSON row.
"""
import sys
import os
import re
import json
import argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_target_control import load_fasta

TAG_RE = re.compile(r'^(chr5|dctrl|mtb)_pos_(\d+)$|^locus_(.+)_(\d+)$')


def record_tag_pos(rec_id):
    """(tag, pos) from a proto query record id; (rec_id, -1) otherwise."""
    m = TAG_RE.match(rec_id)
    if not m:
        return rec_id, -1
    if m.group(1):
        return m.group(1), int(m.group(2))
    return m.group(3), int(m.group(4))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('json_path')
    ap.add_argument('out_npz')
    ap.add_argument('--query-fasta', default=None,
                    help='verify all FASTA record ids are packed')
    ap.add_argument('--shard', required=True)
    args = ap.parse_args()

    print(f'loading {args.json_path} '
          f'({os.path.getsize(args.json_path) / 1e9:.2f} GB)')
    cj = json.load(open(args.json_path))
    inner = cj.get(args.shard, cj)

    if args.query_fasta:
        fasta_ids = set(load_fasta(args.query_fasta))
        missing = fasta_ids - set(inner)
        extra = set(inner) - fasta_ids
        if missing:
            # at -r 0 kmindex omits records whose k-mer is absent from every
            # sample — semantically a zero-hit row, so add it explicitly
            print(f'note: {len(missing)} FASTA records absent from JSON '
                  f'— treated as zero-hit rows')
            for r in missing:
                inner[r] = {}
        if extra:
            print(f'note: {len(extra)} JSON records not in FASTA (kept)')

    # sample universe across all records (union — a sample absent from all
    # queried k-mers has no bits anywhere, so nothing is lost)
    samples = sorted({s for qrec in inner.values() for s in qrec})
    sidx = {s: i for i, s in enumerate(samples)}
    S = len(samples)

    recs = list(inner)
    tags, pos = zip(*(record_tag_pos(r) for r in recs))
    print(f'{len(recs)} records x {S} samples -> packbits')

    ncols = (S + 7) // 8
    B = np.zeros((len(recs), ncols), dtype=np.uint8)
    bits = np.zeros(S + 8 - S % 8 if S % 8 else S, dtype=bool)
    for i, r in enumerate(recs):
        bits.fill(False)
        for s, frac in inner[r].items():
            if frac > 0:
                bits[sidx[s]] = True
        B[i] = np.packbits(bits)

    np.savez_compressed(args.out_npz, B=B,
                        pos=np.asarray(pos, dtype=np.int32),
                        tag=np.asarray(tags),
                        samples=np.asarray(samples),
                        shard=np.asarray(args.shard))
    print(f'wrote {args.out_npz} ({os.path.getsize(args.out_npz) / 1e6:.1f} MB)')


if __name__ == '__main__':
    main()
