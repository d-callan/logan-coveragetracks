#!/usr/bin/env python3
"""shard_stats.py — per-shard validation: background levels + sample-count
normalization (validation items 2 and 3 of the track-index plan).

Run on Vista, in the working directory that contains the farm and query
outputs:

  python3 bin/shard_stats.py \\
      logan_sums_work/TRANSCRIPTOMIC_INV/index.json \\
      track_query_out shard_report.json

Inputs:
  1. the GLOBAL index.json kmindex uses (each entry carries the shard's
     sample count and/or sample list — field names are discovered, not
     assumed, and reported so results can be audited)
  2. track_query_out dir with per-shard <shard>/<shard>.jsonl sum-query
     outputs (as written by sumquery_array.slurm)
  3. output path for the JSON report (small — meant to be committed)

What it validates:
  A. per-shard bloom-FP background: distribution of per-position counts in
     the shuffled-control records, per shard. The aggregate track sums these,
     so if the spread across shards is wide, the noise floor of the composite
     track is uneven and a single global background number is misleading.
  B. background as a FRACTION of each shard's sample count — the per-cell FP
     rate, directly comparable to the ~8% measured on INV_10. Shards whose
     fraction deviates wildly are suspect (occupancy differences, build
     version differences).
  C. normalization constants: total samples across all shards, per-shard
     sample counts, and the implied fractional scale for the composite
     tracks (e.g. the k13 excess of ~3k samples becomes x% of the bin).

Output: JSON report at argv[3] + human-readable summary on stdout.
"""
import sys
import os
import json
import glob
import numpy as np
from datetime import datetime, timezone

CTRL_RECORDS = ['CTRL_pf_k13', 'CTRL_pf_var_cluster_chr7']


def load_jsonl(fp):
    recs = {}
    for line in open(fp):
        r = json.loads(line)
        recs[r['query']] = np.asarray(r['abs'], dtype=np.float64)
    return recs


def shard_sample_count(entry):
    """Discover sample count from whatever the index.json entry offers."""
    for key in ('nb_samples', 'n_samples', 'nsamples'):
        if key in entry:
            return int(entry[key]), key
    for key in ('samples', 'sample_list'):
        if key in entry and isinstance(entry[key], list):
            return len(entry[key]), key + ' (len)'
    return None, None


def main():
    index_json, query_out, dest = sys.argv[1], sys.argv[2], sys.argv[3]

    idx = json.load(open(index_json))
    # index.json top level: {'index': {shard: entry}, 'path': ...} in the
    # observed Logan layout; tolerate 'indexes' or a bare map as well.
    for key in ('index', 'indexes'):
        if key in idx and isinstance(idx[key], dict):
            idx = idx[key]
            break

    report = {'created': datetime.now(timezone.utc).isoformat(),
              'index_json': os.path.abspath(index_json),
              'shards': {}, 'totals': {}}

    files = sorted(glob.glob(os.path.join(query_out, '*', '*.jsonl')))
    if not files:
        sys.exit(f'no per-shard jsonl under {query_out}')

    print(f"{'shard':28s} {'n_samp':>7s} {'ctrl_med':>8s} {'ctrl_p90':>8s} {'fp_frac':>8s}")
    total_samples = 0
    for fp in files:
        shard = os.path.basename(fp)[:-len('.jsonl')]
        entry = idx.get(shard, {})
        n, nsrc = shard_sample_count(entry)
        recs = load_jsonl(fp)

        shard_rep = {'sample_count': n, 'sample_count_source': nsrc,
                     'records_present': sorted(recs)}
        # background: pool both CTRL records' per-position counts
        ctrl_vecs = [recs[c] for c in CTRL_RECORDS if c in recs]
        if ctrl_vecs:
            pooled = np.concatenate(ctrl_vecs)
            shard_rep['background'] = {
                'median': float(np.median(pooled)),
                'mean': float(pooled.mean()),
                'p90': float(np.percentile(pooled, 90)),
                'max': float(pooled.max()),
            }
            if n:
                total_samples += n
                for k in ('median', 'mean', 'p90'):
                    shard_rep['background'][k + '_frac'] = shard_rep['background'][k] / n
                bg = shard_rep['background']
                print(f"{shard:28s} {n:7d} {bg['median']:8.0f} {bg['p90']:8.0f} {bg['median_frac']:8.3f}")
            else:
                print(f"{shard:28s} {'?':>7s} {shard_rep['background']['median']:8.0f} "
                      f"{shard_rep['background']['p90']:8.0f} {'?':>8s}")
        else:
            print(f"{shard:28s} no CTRL records found")

        report['shards'][shard] = shard_rep

    ns = [s['sample_count'] for s in report['shards'].values() if s['sample_count']]
    report['totals'] = {
        'n_shards': len(report['shards']),
        'total_samples': int(sum(ns)),
        'min_shard_samples': int(min(ns)) if ns else None,
        'max_shard_samples': int(max(ns)) if ns else None,
    }
    fracs = [s['background']['median_frac'] for s in report['shards'].values()
             if 'background' in s and 'median_frac' in s['background']]
    if fracs:
        report['totals']['fp_frac_per_shard'] = {
            'min': float(min(fracs)), 'median': float(np.median(fracs)), 'max': float(max(fracs)),
        }

    print(f"\ntotal samples across {len(ns)} shards: {sum(ns)}")
    if fracs:
        print(f"per-shard FP fraction (ctrl median / n_samples): "
              f"min={min(fracs):.3f} med={np.median(fracs):.3f} max={max(fracs):.3f}")
        print(f"(the INV_10 two-way measurement was ~0.08 — wide deviation = investigate)")

    with open(dest, 'w') as fh:
        json.dump(report, fh, indent=2)
    print(f"\nwrote {dest}")


if __name__ == '__main__':
    main()
