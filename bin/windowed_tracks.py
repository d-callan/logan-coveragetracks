#!/usr/bin/env python3
"""windowed_tracks.py — 100bp window-mean bedGraph variants of the corrected
plasmodium tracks, for the windowed/ subdir used for UCSC browser inspection.

Semantics (matched byte-for-byte against the original ad-hoc INV/VRL files):
  - non-overlapping windows of W=100 tiled from position 0
  - window value = mean of the per-position array over the window, printed %.1f
  - trailing partial window (chrom_len % 100) is dropped
  - diff_masked windows average the masked array (masked positions contribute
    their zeroed value), NOT a mean over unmasked positions only

Usage:
  python3 bin/windowed_tracks.py [outdir] [IDX ...]
    outdir  default tracks-ucsc-plasmo/windowed
    IDX     subset of INV/VRL/MTH; default all
"""
import sys
import os
import glob
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_target_control import load_tracks, lc_mask, load_fasta

ORG = 'protist_plasmodium'
FASTA = 'panel_genomes/queries_panel.fa'
W = 100

INDEXES = {
    'INV': ('tracks-panel-vista', 'tracks-panelwdinuc-vista'),
    'VRL': ('tracks-panel-vrl-vista', 'tracks-panelwdinuc-vrl-vista'),
    'MTH': ('tracks-panel-mth', 'tracks-panelwdinuc-s2-mth'),
}


def write_w100(fh, chrom, arr):
    n_win = len(arr) // W
    if n_win == 0:
        return
    means = arr[:n_win * W].reshape(n_win, W).mean(axis=1)
    for i, m in enumerate(means):
        fh.write(f'{chrom}\t{i * W}\t{(i + 1) * W}\t{m:.1f}\n')


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else 'tracks-ucsc-plasmo/windowed'
    wanted = sys.argv[2:] or list(INDEXES)
    os.makedirs(outdir, exist_ok=True)
    seqs = load_fasta(FASTA)

    first_target = INDEXES['INV'][0]
    accs = []
    for npy in sorted(glob.glob(os.path.join(first_target, f'{ORG}*.npy'))):
        accs.append(os.path.basename(npy)[:-4].split('|', 1)[1])

    for idx in wanted:
        td, cd = INDEXES[idx]
        target = load_tracks(td)
        control = load_tracks(cd, strip_prefix='DCTRL_')
        outs = {
            'raw': open(os.path.join(outdir, f'plasmo_{idx}_raw_w100.bedgraph'), 'w'),
            'diff': open(os.path.join(outdir, f'plasmo_{idx}_diff_w100.bedgraph'), 'w'),
            'diff_masked': open(os.path.join(outdir, f'plasmo_{idx}_diff_masked_w100.bedgraph'), 'w'),
        }
        hdr = {
            'raw': f'track type=bedGraph name="plasmo {idx} raw w100" description="mean raw count per 100bp window"',
            'diff': f'track type=bedGraph name="plasmo {idx} diff w100" description="mean target-control per 100bp window"',
            'diff_masked': f'track type=bedGraph name="plasmo {idx} diff masked w100" description="mean diff, lowcomplex zeroed, per 100bp"',
        }
        for k, fh in outs.items():
            fh.write(hdr[k] + '\n')

        n_missing = 0
        for acc in accs:
            if acc not in target or acc not in control:
                n_missing += 1
                continue
            t = target[acc].astype(np.float64)
            c = control[acc].astype(np.float64)
            if len(t) != len(c):
                print(f'skip {acc}: length mismatch', file=sys.stderr)
                continue
            seqkey = next((k for k in seqs if k.endswith('|' + acc)), None)
            mask = lc_mask(seqs[seqkey]) if seqkey else None
            diff = t - c
            dm = diff.copy()
            if mask is not None:
                full_mask = np.zeros(len(diff), dtype=bool)
                full_mask[:len(mask)] = mask
                dm[full_mask] = 0
            write_w100(outs['raw'], acc, t)
            write_w100(outs['diff'], acc, diff)
            write_w100(outs['diff_masked'], acc, dm)
        for fh in outs.values():
            fh.close()
        print(f'{idx}: {len(accs) - n_missing} records written', file=sys.stderr)


if __name__ == '__main__':
    main()
