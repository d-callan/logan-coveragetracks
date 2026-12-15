#!/usr/bin/env python3
"""proto_select_shards.py — summarize proto_scout outputs, rank shards by
Pf-marker-positive samples, and export per-shard M_org sample-ID lists.

For each INDEX/<SHARD> under --scout-dir with a scout.done sentinel:
  - loads <SHARD>.json (kmindex query --format json output:
    {shard: {query_record: {sample: breadth}}})
  - counts samples hitting >=1, >=2, >=3 markers at breadth >= --thresh
    (scout was run at -r 0.30, so 0.30 is the natural cutoff; requiring
    >=2 markers is the leakage-safe M_org definition per the plan)
  - writes proto_morg/<INDEX>/<SHARD>.json:
    {index, shard, thresh, n_samples_with_data,
     ge1: [...], ge2: [...], ge3: [...]}
  - appends a row to scout_summary.tsv (one per index, sorted by ge2)

Usage:
  python3 bin/proto_select_shards.py --scout-dir proto_scout_out \
      --out-dir proto_morg [--thresh 0.30]
"""
import sys
import os
import json
import glob
import argparse


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--scout-dir', default='proto_scout_out')
    ap.add_argument('--out-dir', default='proto_morg')
    ap.add_argument('--thresh', type=float, default=0.30)
    args = ap.parse_args()

    for index_dir in sorted(glob.glob(os.path.join(args.scout_dir, '*'))):
        if not os.path.isdir(index_dir):
            continue
        index = os.path.basename(index_dir)
        rows = []
        for shard_dir in sorted(glob.glob(os.path.join(index_dir, '*'))):
            shard = os.path.basename(shard_dir)
            if not os.path.isfile(os.path.join(shard_dir, 'scout.done')):
                continue
            js = glob.glob(os.path.join(shard_dir, '*.json'))
            if not js:
                print(f'WARN: {shard} scout.done but no json — skipping')
                continue
            cj = json.load(open(js[0]))
            inner = cj.get(shard, cj)

            # per-sample marker count at breadth >= thresh
            marker_hits = {}
            for qrec, samples in inner.items():
                if not qrec.startswith('marker_'):
                    continue
                for s, frac in samples.items():
                    if frac >= args.thresh:
                        marker_hits.setdefault(s, set()).add(qrec)
            ge = {k: sorted(s for s, ms in marker_hits.items() if len(ms) >= k)
                  for k in (1, 2, 3)}

            od = os.path.join(args.out_dir, index)
            os.makedirs(od, exist_ok=True)
            with open(os.path.join(od, shard + '.json'), 'w') as fh:
                json.dump({'index': index, 'shard': shard,
                           'thresh': args.thresh,
                           'n_samples_with_marker_data': len(marker_hits),
                           'ge1': ge[1], 'ge2': ge[2], 'ge3': ge[3]},
                          fh, indent=2)
            rows.append((shard, len(marker_hits), len(ge[1]), len(ge[2]),
                         len(ge[3]),
                         ','.join(ge[2][:5])))
            print(f'{index} {shard}: ge1={len(ge[1])} ge2={len(ge[2])} '
                  f'ge3={len(ge[3])}')

        rows.sort(key=lambda r: -r[3])
        summ = os.path.join(index_dir, 'scout_summary.tsv')
        with open(summ, 'w') as fh:
            fh.write('shard\tn_samples_with_marker_data\tge1\tge2\tge3\t'
                     'ge2_preview\n')
            for r in rows:
                fh.write('\t'.join(map(str, r)) + '\n')
        print(f'wrote {summ} ({len(rows)} shards, ranked by ge2)')


if __name__ == '__main__':
    main()
