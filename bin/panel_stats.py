#!/usr/bin/env python3
"""panel_stats.py — masked panel yardstick for one index; reproducible source
of the per-organism tables in docs/early-status.

For each organism record set (target vs dinuc control):
  - mask 25-mer-start positions that are N-run-containing, low-complexity
    (lc_mask: >80% single base), or 100% A/T — same stack as the doc tables
  - all stats computed over UNMASKED positions only
  - 250 bp windows: mean over unmasked positions, windows with <25 unmasked
    positions skipped; CV = std/mean of diff windows;
    SNR = mean(diff windows) / std(control windows)
  - clean_gene / clean_intergenic: mean diff over unmasked positions inside /
    outside GFF 'gene' spans

Usage:
  python3 bin/panel_stats.py TARGET_DIR CONTROL_DIR [--tsv OUT.tsv]
  FASTA and GFFs are fixed repo paths (panel_genomes/queries_panel.fa,
  annotations/*.{gff,gff.gz}); override with --fasta / --gff-dir.
"""
import sys
import os
import glob
import argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_target_control import load_fasta, lc_mask, read_gff_genes

ORG_ORDER = ['protist_plasmodium', 'helminth_brugia', 'fungi_aspergillus',
             'bacteria_mycobacterium', 'virus_sars-cov-2']
ORG_GFF = {
    'protist_plasmodium': 'pf3d7.gff.gz',
    'helminth_brugia': 'brugia.gff.gz',
    'fungi_aspergillus': 'aspergillus.gff.gz',
    'bacteria_mycobacterium': 'mycobacterium.gff.gz',
    'virus_sars-cov-2': 'sarscov2.gff',
}
ORG_LABEL = {
    'protist_plasmodium': 'P. falciparum',
    'helminth_brugia': 'B. malayi',
    'fungi_aspergillus': 'A. fumigatus',
    'bacteria_mycobacterium': 'M. tuberculosis',
    'virus_sars-cov-2': 'SARS-CoV-2',
}
K = 25
WIN = 250
MIN_UNMASKED_PER_WIN = 25  # windows below this carry too little usable signal


def kmer_mask(seq):
    """bool mask over 25-mer-start positions (= track positions): True = mask.
    Stacks: lc_mask (>80% single base) + 100%-AT + any-N windows."""
    a = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
    w = np.ones(K, np.int16)
    at = np.convolve(((a == 65) | (a == 84)).astype(np.int16), w, 'valid') == K
    nn = np.convolve((a == 78).astype(np.int16), w, 'valid') > 0
    return lc_mask(seq) | at | nn


def window_means(arr, unmasked):
    """per-250bp-window mean over unmasked positions; skips sparse windows."""
    n = len(arr) // WIN
    if n == 0:
        return np.array([])
    d = arr[:n * WIN].reshape(n, WIN)
    u = unmasked[:n * WIN].reshape(n, WIN)
    cnt = u.sum(axis=1)
    keep = cnt >= MIN_UNMASKED_PER_WIN
    sums = (d * u).sum(axis=1)
    return sums[keep] / cnt[keep]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('target_dir')
    ap.add_argument('control_dir')
    ap.add_argument('--fasta', default='panel_genomes/queries_panel.fa')
    ap.add_argument('--gff-dir', default='annotations')
    ap.add_argument('--tsv', default=None, help='also write rows to this TSV')
    args = ap.parse_args()

    seqs = load_fasta(args.fasta)
    gffs = {o: read_gff_genes(os.path.join(args.gff_dir, f))
            for o, f in ORG_GFF.items()}

    hdr = ('organism\tn_pos\tmasked%\tgc%\traw_mean\tctrl_mean\tdiff_mean\t'
           'diff_std\tcv250\tsnr250\tclean_gene\tclean_intergenic')
    print(hdr)
    out = open(args.tsv, 'w') if args.tsv else None
    if out:
        out.write(hdr + '\n')

    for org in ORG_ORDER:
        tg = sorted(glob.glob(os.path.join(args.target_dir, f'{org}*.npy')))
        if not tg:
            continue
        genes = gffs[org]
        R, C, D, DW, CW, DG, DI = [], [], [], [], [], [], []
        n_pos = n_masked = gc_num = 0
        for f in tg:
            acc = os.path.basename(f)[:-4].split('|', 1)[1]
            cf = os.path.join(args.control_dir, f'DCTRL_{org}|{acc}.npy')
            key = next((k for k in seqs if k.endswith('|' + acc)), None)
            t = np.load(f).astype(np.float64)
            c = np.load(cf).astype(np.float64)
            if len(t) != len(c):
                print(f'skip {acc}: length mismatch', file=sys.stderr)
                continue
            seq = seqs[key] if key else ''
            m = kmer_mask(seq) if seq else np.zeros(len(t), bool)
            if len(m) != len(t):
                print(f'skip {acc}: mask/track length mismatch '
                      f'({len(m)} vs {len(t)})', file=sys.stderr)
                continue
            u = ~m
            n_pos += len(t)
            n_masked += int(m.sum())
            a = np.frombuffer(seq.encode(), dtype=np.uint8)
            gc_num += int(((a == 71) | (a == 67)).sum())
            d = t - c
            R.append(t[u])
            C.append(c[u])
            D.append(d[u])
            DW.append(window_means(d, u))
            CW.append(window_means(c, u))
            # gene spans on k-mer coordinates (positions are 25-mer starts)
            base = acc.split('.')[0]
            gm = np.zeros(len(t), bool)
            for chrom, s, e, *_ in genes:
                if chrom == base:
                    gm[max(0, s):min(len(t), e)] = True
            DG.append(d[gm & u])
            DI.append(d[~gm & u])
        R = np.concatenate(R)
        C = np.concatenate(C)
        D = np.concatenate(D)
        DW = np.concatenate(DW)
        CW = np.concatenate(CW)
        DG = np.concatenate(DG)
        DI = np.concatenate(DI)
        row = (ORG_LABEL[org], n_pos, 100 * n_masked / n_pos,
               100 * gc_num / n_pos, R.mean(), C.mean(), D.mean(), D.std(),
               DW.std() / DW.mean() if DW.mean() > 0 else float('nan'),
               DW.mean() / CW.std(), DG.mean() if len(DG) else float('nan'),
               DI.mean() if len(DI) else float('nan'))
        line = ('%s\t%d\t%.1f\t%.0f\t%.1f\t%.1f\t%+.1f\t%.1f\t%.2f\t%+.2f\t%+.1f\t%+.1f'
                % row)
        print(line)
        if out:
            out.write(line + '\n')
    if out:
        out.close()


if __name__ == '__main__':
    main()
