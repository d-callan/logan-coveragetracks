#!/usr/bin/env python3
"""tracks_to_bedgraph.py — convert aggregated .npy tracks to bedGraph for UCSC.

Design decisions, documented per project convention:
- RAW counts, not floor-subtracted: the bloom-FP floor (~44k for this bin,
  measured) is quantified and stable, and subtracting it would hide the noise
  structure from end users. The floor belongs in track documentation, not
  baked into the data.
- One bedGraph per organism, all its chromosomes/scaffolds in one file —
  that's the unit a UCSC user actually loads. Record names in the .npy files
  are '<group>_<org>|<accession>'; the bedGraph chromosome column uses the
  bare accession (must match the assembly's sequence names for UCSC to
  accept it against that assembly).
- positions are 1-based in the fasta, bedGraph is 0-based half-open —
  position i in the array becomes interval [i, i+1).
- run-length compression: consecutive equal counts merge into one interval.
  Bloom noise makes long identical runs rare, but zero-runs in small records
  and ceiling plateaus compress well. Values are integers — exact merge.

Usage:
  python3 bin/tracks_to_bedgraph.py tracks_dir outdir [--group GROUP]

Emit one .bedgraph per group+organism plus a .sizes file per organism
(chromosome sizes, needed for bedGraphToBigWig). bigWig conversion itself
needs UCSC's bedGraphToBigWig binary — not bundled; command printed at end.
"""
import sys
import os
import glob
import json
import numpy as np


def write_compressed(fh, chrom, arr):
    """run-length compressed bedGraph rows for one chromosome array"""
    n = len(arr)
    if n == 0:
        return
    # indices where value changes — vectorized
    change = np.flatnonzero(arr[1:] != arr[:-1]) + 1
    starts = np.concatenate([[0], change])
    ends = np.concatenate([change, [n]])
    vals = arr[starts]
    for s, e, v in zip(starts, ends, vals):
        fh.write(f'{chrom}\t{s}\t{e}\t{int(v)}\n')


def main():
    tracks = sys.argv[1]
    outdir = sys.argv[2]
    group_filter = None
    if '--group' in sys.argv:
        group_filter = sys.argv[sys.argv.index('--group') + 1]
    os.makedirs(outdir, exist_ok=True)

    metas = sorted(glob.glob(os.path.join(tracks, '*.meta.json')))
    if not metas:
        sys.exit(f'no .meta.json in {tracks}')

    # group records by organism (everything before the '|')
    by_org = {}
    for mp in metas:
        meta = json.load(open(mp))
        qry = meta['query']
        if '|' not in qry:
            continue  # pre-panel records don't carry provenance prefix
        org_key, accession = qry.split('|', 1)
        if group_filter and not org_key.startswith(group_filter):
            continue
        arr = np.load(os.path.join(tracks, f'{qry}.npy'))
        if len(arr) != meta['length']:
            print(f'WARNING {qry}: npy/meta length mismatch, skipping')
            continue
        by_org.setdefault(org_key, []).append((accession, arr))

    for org_key, recs in sorted(by_org.items()):
        bg_path = os.path.join(outdir, f'{org_key}.bedgraph')
        sz_path = os.path.join(outdir, f'{org_key}.sizes')
        with open(bg_path, 'w') as fh, open(sz_path, 'w') as sz:
            fh.write(f'track type=bedGraph name="{org_key} logan-invrnaseq-breadth" '
                     f'description="per-position count of invertebrate-transcriptomic samples '
                     f'with k-mer hit (raw, includes bloom-FP floor ~44k)" visibility=full\n')
            for accession, arr in sorted(recs):
                sz.write(f'{accession}\t{len(arr)}\n')
                write_compressed(fh, accession, arr)
        total_rows_bp = sum(len(a) for _, a in recs)
        print(f'{org_key}: {len(recs)} sequences {total_rows_bp/1e6:.1f} Mb -> {bg_path}')

    print('\nto make bigWigs (needs UCSC bedGraphToBigWig binary):')
    print('  for f in OUTDIR/*.bedgraph; do')
    print('    bedGraphToBigWig "$f" "${f%.bedgraph}.sizes" "${f%.bedgraph}.bw"')
    print('  done')


if __name__ == '__main__':
    main()
