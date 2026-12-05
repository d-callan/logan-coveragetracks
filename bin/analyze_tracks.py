#!/usr/bin/env python3
"""analyze_tracks.py — reproducible interpretation of aggregated breadth tracks.

Every number in docs/first-interpretation.md (and its successors) comes from
this script. If you don't trust a claim, run it yourself:

  python3 bin/analyze_tracks.py tracks-vista queries.fa refs/GCF_000002765.6_genomic.gff

Inputs:
  1. tracks dir: output of aggregate_tracks.py (<record>.npy per query)
  2. queries.fa: the exact query fasta used for sum-query (positions are
     query-relative; k-mer identity is needed for low-complexity masking)
  3. Pf3D7 GFF (optional, currently unused — overlay coordinates are
     hardcoded below; argument reserved for when the overlay generalizes)

Analyses:
  A. global stats per record
  B. ceiling-artifact characterization (>200k positions, low-complexity check)
  C. per-decile uniform-shift of each target vs its shuffled control
  D. k13 feature overlay: CDS vs UTR breadth, low-complexity positions masked

k13 facts (from GCF_000002765.6 GFF): single-exon gene on the minus strand,
exon = whole gene span 1724600-1727877, CDS = 1724817-1726997. The extracted
track is in transcription orientation (extract_targets.py reverse-complements
minus-strand genes), so track position 0 = the gene's transcription start.
For a minus-strand gene, transcription start = the HIGH genomic coordinate:
  track_pos 0            -> genomic 1727877   (5' UTR start)
  CDS occupies track positions (1727877-1726997) .. (1727877-1724817) = 880..3060
Output: text report on stdout + <tracks>/analysis_report.json for scripting.

No matplotlib dependency: any plots are downstream consumers' business; this
script produces numbers only.
"""
import sys
import os
import json
import numpy as np
from datetime import datetime, timezone

K = 25
CEILING = 200_000  # positions above this many samples are saturation candidates


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            if name:
                seqs[name] = ''.join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line)
    if name:
        seqs[name] = ''.join(buf)
    return seqs


def lowcomplexity_mask(seq, k=K, max_distinct=3):
    """Boolean array over k-mer positions: True = low complexity.

    Rationale for the <=3-distinct-bases threshold: measured empirically on
    this data — 100% of ceiling positions (>200k samples) in every real query
    are <=3 distinct bases per 25-mer (homopolymers, dinucleotide repeats),
    and shuffled controls (runs destroyed) have zero ceiling positions.
    """
    n = len(seq) - k + 1
    out = np.zeros(n, dtype=bool)
    for p in range(n):
        if len(set(seq[p:p + k])) <= max_distinct:
            out[p] = True
    return out


def decile_shifts(a, b):
    return {str(d * 10): float(np.percentile(a, d * 10) - np.percentile(b, d * 10))
            for d in range(1, 10)}


def stats(a):
    return {'len': int(len(a)), 'mean': float(a.mean()), 'median': float(np.median(a)),
            'p90': float(np.percentile(a, 90)), 'max': float(a.max()),
            'pct_zero': float((a == 0).mean() * 100)}


def main():
    tracks_dir, queries_fa = sys.argv[1], sys.argv[2]
    # argv[3] (Pf3D7 GFF) accepted for forward-compatibility but not yet
    # parsed — k13 feature coordinates are hardcoded per the docstring,
    # so the script works on a fresh clone where refs/ does not exist.
    seqs = read_fasta(queries_fa)
    records = sorted(f[:-4] for f in os.listdir(tracks_dir) if f.endswith('.npy'))
    tr = {r: np.load(os.path.join(tracks_dir, r + '.npy')).astype(np.float64) for r in records}
    report = {'created': datetime.now(timezone.utc).isoformat(), 'records': {}}

    print("== A. global stats ==")
    print(f"{'record':32s} {'mean':>9s} {'median':>9s} {'p90':>9s} {'max':>9s}")
    for r in records:
        s = stats(tr[r])
        report['records'][r] = {'global': s}
        print(f"{r:32s} {s['mean']:9.0f} {s['median']:9.0f} {s['p90']:9.0f} {s['max']:9.0f}")

    print("\n== B. ceiling artifacts: positions >200k, fraction low-complexity ==")
    for r in records:
        if r not in seqs:
            continue
        a = tr[r]
        lc = lowcomplexity_mask(seqs[r])
        pos = np.where(a > CEILING)[0]
        pos = pos[pos < len(lc)]  # array length can differ by k-1 edge effects
        frac = float(lc[pos].mean()) if len(pos) else float('nan')
        report['records'][r]['ceiling'] = {'n_positions': int(len(pos)),
                                           'frac_lowcomplexity': frac}
        print(f"{r:32s} n={len(pos):5d}  low-complexity frac={frac:.2f}")

    print("\n== C. per-decile uniform shift: target minus shuffled control ==")
    for tgt, ctl in [('pf_k13', 'CTRL_pf_k13'), ('pf_var_cluster_chr7', 'CTRL_pf_var_cluster_chr7')]:
        if tgt not in tr or ctl not in tr:
            continue
        sh = decile_shifts(tr[tgt], tr[ctl])
        med = float(np.median(list(sh.values())))
        report['records'][tgt]['decile_shifts_vs_ctrl'] = sh
        report['records'][tgt]['median_decile_shift'] = med
        print(f"{tgt}: " + ' '.join(f"{v:+5.0f}" for v in sh.values()) + f"  (median {med:+.0f})")

    print("\n== D. k13 feature overlay (low-complexity positions masked) ==")
    # CDS in track coordinates: gene is minus-strand, track = transcription
    # orientation, so 5' UTR = positions 0..879, CDS = 880..3060, 3' UTR = 3061..
    CDS_START, CDS_END = 880, 3060  # derived in docstring from GFF coords
    if 'pf_k13' in tr:
        a = tr['pf_k13']
        lc = lowcomplexity_mask(seqs['pf_k13'])
        n = min(len(a), len(lc))
        regions = {"5UTR": (0, CDS_START), 'CDS': (CDS_START, CDS_END), '3UTR': (CDS_END, n)}
        out = {}
        for reg, (s, e) in regions.items():
            sel = np.zeros(n, dtype=bool)
            sel[s:e] = True
            good = sel & ~lc[:n]
            vals = a[:n][good]
            out[reg] = {'n_positions': int(good.sum()), 'n_masked_lowc': int((sel & lc[:n]).sum()),
                        'mean': float(vals.mean()), 'median': float(np.median(vals)),
                        'p90': float(np.percentile(vals, 90))}
            print(f"{reg:5s}: n={out[reg]['n_positions']:5d} (masked {out[reg]['n_masked_lowc']}) "
                  f"mean={out[reg]['mean']:8.0f} med={out[reg]['median']:8.0f} p90={out[reg]['p90']:8.0f}")
        # same regions in the control for shift computation
        c = tr['CTRL_pf_k13'] if 'CTRL_pf_k13' in tr else None
        if c is not None:
            for reg, (s, e) in regions.items():
                sel = np.zeros(n, dtype=bool)
                sel[s:e] = True
                good = sel & ~lc[:n]
                shift = float(np.median(a[:n][good]) - np.median(c[:n][good]))
                out[reg]['median_shift_vs_ctrl'] = shift
                print(f"      median shift vs ctrl at {reg}: {shift:+.0f}")
        report['records']['pf_k13']['feature_overlay'] = out

    dest = os.path.join(tracks_dir, 'analysis_report.json')
    with open(dest, 'w') as fh:
        json.dump(report, fh, indent=2)
    print(f"\nwrote {dest}")


if __name__ == '__main__':
    main()
