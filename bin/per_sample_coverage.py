#!/usr/bin/env python3
"""per_sample_coverage.py — per-sample positional coverage from a classical
kmindex query, the metric that separates true-positive samples from
bloom-FP-only samples.

Why not the union of positive samples: with thousands of queried k-mers and
a per-position FP rate of ~8%, EVERY sample is a false positive somewhere,
so the union trivially saturates (observed: 118/118 samples in INV_10).
The discriminating metric is how many positions each sample is positive at:

  - true positive (sample really contains the target): positive at MOST
    positions, contiguously
  - FP-only: positive at ~fp_frac of positions, scattered

Usage:
  python3 bin/per_sample_coverage.py k13_positive_samples.json [out.json]

Input is the JSON written by validate_exactness.sh. Output: stdout histogram
+ JSON report with per-sample coverage fractions and a thresholded
true-positive candidate list for organism-metadata joining.
"""
import sys
import json
import numpy as np


def main():
    d = json.load(open(sys.argv[1]))
    dest = sys.argv[2] if len(sys.argv) > 2 else None
    per_pos = d['per_position_samples']
    n_positions = d['positions_checked']

    # invert: sample -> count of positions where positive
    sample_counts = {}
    for pos, samples in per_pos.items():
        for s in samples:
            sample_counts[s] = sample_counts.get(s, 0) + 1

    fracs = {s: c / n_positions for s, c in sample_counts.items()}
    vals = np.array(sorted(fracs.values()))

    print(f"positions queried: {n_positions}")
    print(f"samples positive somewhere: {len(fracs)}")
    print(f"\ncoverage-fraction distribution over samples:")
    print(f"  min={vals.min():.3f} p25={np.percentile(vals,25):.3f} med={np.median(vals):.3f} "
          f"p75={np.percentile(vals,75):.3f} max={vals.max():.3f}")

    # histogram in 5% bins — bimodality check
    hist, edges = np.histogram(vals, bins=np.arange(0, 1.05, 0.05))
    print("\n  coverage    n_samples")
    for h, e in zip(hist, edges):
        print(f"  {e:.2f}-{e+0.05:.2f}  {'#' * min(h, 60)} {h}")

    # threshold: true-positive candidates are samples positive at far more
    # positions than the FP ceiling. FP-only expectation is ~fp_frac of
    # positions (~0.07-0.15 measured per shard); 0.5 is a conservative cut
    # no FP-only sample should reach by chance at thousands of positions.
    THRESH = 0.5
    tp = sorted(s for s, f in fracs.items() if f >= THRESH)
    print(f"\nsamples with coverage >= {THRESH}: {len(tp)}")
    for s in tp:
        print(f"  {s}: {fracs[s]:.3f}")

    report = {
        'shard': d.get('shard'),
        'n_positions': n_positions,
        'n_samples_positive_anywhere': len(fracs),
        'coverage_fraction_per_sample': {s: round(f, 4) for s, f in sorted(fracs.items())},
        'true_positive_threshold': THRESH,
        'true_positive_candidates': tp,
        'note': 'threshold rationale in script docstring; FP-only samples scatter '
                'at ~fp_frac coverage, true positives cover most positions',
    }
    if dest:
        with open(dest, 'w') as fh:
            json.dump(report, fh, indent=2)
        print(f"\nwrote {dest}")


if __name__ == '__main__':
    main()
