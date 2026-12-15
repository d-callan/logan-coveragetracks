#!/usr/bin/env python3
"""chr5_check.py — does kmindex masked diff track gene-model structure?

On one chromosome (default P. falciparum chr5 = NC_004325.2), compares
target-minus-dinuc-control breadth against two independent references:

  1. CDS density (fraction of each 200 bp window inside CDS features)
  2. LexicMap HSP density (chr5_annot.bedGraph, bitscore>=300, 200 bp windows)

Reports Spearman rhos and CDS-vs-intergenic mean enrichment, each with and
without windows/genes overlapping rRNA features (rRNAs are conserved loci
that punch through any index — they can fake gene-model agreement).

Usage:
  python3 bin/chr5_check.py TARGET_DIR CONTROL_DIR \
      --gff annotations/pf3d7.gff.gz --organism protist_plasmodium \
      --acc NC_004325.2 --fasta panel_genomes/queries_panel.fa \
      --lexic lexicmap-plasmo/lexicmap_pf8_chr5/chr5_annot.bedGraph

Mask stack is the same as panel_stats.py (low-complexity + 100%-AT + N).
Windows require >= MIN_UNMASKED unmasked positions. GFF seqids match on
base accession (version stripped) — panel FASTA is .2, GFF is .1.
"""
import sys
import os
import gzip
import argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_target_control import load_fasta, read_gff_genes
from panel_stats import kmer_mask
from scipy.stats import spearmanr

WIN = 200
MIN_UNMASKED = 25


def read_gff_features(gff_path, chrbase, feattype):
    """[(start0, end)] rows of feattype on chromosome base accession."""
    out = []
    op = gzip.open if gff_path.endswith('.gz') else open
    with op(gff_path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip().split('\t')
            if len(f) < 9 or f[0].split('.')[0] != chrbase or f[2] != feattype:
                continue
            out.append((int(f[3]) - 1, int(f[4])))
    return out


def span_mask(spans, n):
    m = np.zeros(n, bool)
    for s, e in spans:
        m[max(0, s):min(n, e)] = True
    return m


def read_bedgraph(path, n):
    """window (start,end) -> mean value, returned as aligned arrays"""
    ws, vals = [], []
    for line in open(path):
        f = line.split()
        if len(f) < 4:
            continue
        ws.append((int(f[1]), int(f[2])))
        vals.append(float(f[3]))
    return np.array(ws), np.array(vals)


def frac_inside(spanmask, s, e):
    return spanmask[s:e].mean() if e > s else 0.0


def window_stat(d, unmasked, s, e):
    """mean diff over unmasked positions in [s,e); nan if too sparse"""
    u = unmasked[s:e]
    if u.sum() < MIN_UNMASKED:
        return np.nan
    return d[s:e][u].mean()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('target_dir')
    ap.add_argument('control_dir')
    ap.add_argument('--gff', required=True)
    ap.add_argument('--organism', required=True)
    ap.add_argument('--acc', required=True)
    ap.add_argument('--fasta', required=True)
    ap.add_argument('--lexic', required=True)
    args = ap.parse_args()

    chrbase = args.acc.split('.')[0]
    t = np.load(os.path.join(args.target_dir, f'{args.organism}|{args.acc}.npy'))
    c = np.load(os.path.join(args.control_dir,
                             f'DCTRL_{args.organism}|{args.acc}.npy'))
    key = next(k for k in load_fasta(args.fasta) if k.endswith('|' + args.acc))
    seq = load_fasta(args.fasta)[key]
    m = kmer_mask(seq)
    if len(m) != len(t):
        sys.exit(f'mask/track length mismatch ({len(m)} vs {len(t)})')
    u = ~m
    d = t.astype(np.int32) - c.astype(np.int32)
    n = len(t)

    cds = span_mask(read_gff_features(args.gff, chrbase, 'CDS'), n)
    # rRNA: dedicated rRNA rows + gene rows whose Name mentions rRNA
    rrna_spans = read_gff_features(args.gff, chrbase, 'rRNA')
    for cb, s, e, gid, gname in read_gff_genes(args.gff):
        if cb == chrbase and 'rrna' in gname.lower().replace(' ', ''):
            rrna_spans.append((s, e))
    rrna = span_mask(rrna_spans, n)
    genes = [(s, e, gname) for cb, s, e, gid, gname in read_gff_genes(args.gff)
             if cb == chrbase and e - s >= WIN]
    gene_rrna = [rrna[max(0, s):min(n, e)].any() for s, e, _ in genes]

    # --- window level, on the LexicMap bedGraph tiling ---
    ws, lex = read_bedgraph(args.lexic, n)
    dw = np.array([window_stat(d, u, s, min(e, n)) for s, e in ws])
    cf = np.array([frac_inside(cds, s, min(e, n)) for s, e in ws])
    rw = np.array([rrna[s:min(e, n)].any() for s, e in ws])
    ok = ~np.isnan(dw)

    for tag, keep in [('all windows', ok), ('excluding rRNA', ok & ~rw)]:
        rho_cds = spearmanr(dw[keep], cf[keep]).statistic
        rho_lex = spearmanr(dw[keep], lex[keep]).statistic
        print(f'{tag} (n={keep.sum()}): '
              f'rho(diff, CDSdensity)={rho_cds:+.3f}  '
              f'rho(diff, LexicMap)={rho_lex:+.3f}')
        cds_w = keep & (cf >= 0.5)
        inter_w = keep & (cf == 0)
        print(f'   mean diff  CDS>=50% {np.nanmean(dw[cds_w]):+9.1f}  '
              f'vs intergenic {np.nanmean(dw[inter_w]):+9.1f}  '
              f'({np.nanmean(dw[cds_w]) / np.nanmean(dw[inter_w]):.2f}x)')
        print(f'   mean lexic CDS>=50% {lex[cds_w].mean():9.1f}  '
              f'vs intergenic {lex[inter_w].mean():9.1f}  '
              f'({lex[cds_w].mean() / lex[inter_w].mean():.2f}x)')

    # --- gene level ---
    gd, gl, gk, gn = [], [], [], []
    for (s, e, gname), isr in zip(genes, gene_rrna):
        gm = u[s:e]
        if gm.sum() < MIN_UNMASKED:
            continue
        gd.append(d[s:e][gm].mean())
        w_overlap = (ws[:, 0] < e) & (ws[:, 1] > s)
        gl.append(lex[w_overlap].sum() if w_overlap.any() else 0.0)
        gk.append(not isr)
        gn.append(gname)
    gd = np.array(gd)
    gl = np.array(gl)
    gk = np.array(gk)
    print(f'gene level (n={len(gd)}, excluding rRNA n={gk.sum()}): '
          f'rho={spearmanr(gd, gl).statistic:+.3f} all, '
          f'{spearmanr(gd[gk], gl[gk]).statistic:+.3f} excl-rRNA')
    order = np.argsort(-gd)
    print('top kmindex genes:')
    for i in order[:8]:
        print(f'   {gd[i]:+9.0f}  lexic={gl[i]:5.0f}  {gn[i]}')


if __name__ == '__main__':
    main()
