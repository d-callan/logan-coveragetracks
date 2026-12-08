#!/usr/bin/env python3
"""compare_target_control.py — per-position dinuc-control subtraction and
gene-level evidence scoring.

Scientific design, documented per project convention:

WHY SUBTRACTION WORKS HERE: the dinuc control shuffles within fixed
windows (default W=100 in dinuc_shuffle.c), so LOCAL dinucleotide composition
is preserved exactly per window and N-positions are held fixed. The
composition-driven FP rate therefore affects target and control nearly
identically and cancels in target-minus-control. Caveat: the residual
genomewide offset is NOT zero (~+6.7k median gene null in plasmodium,
2026-12-07) — most of it is real genomewide low-level k-mer presence
(pervasive transcription / real sequences matching reads), not artifact.
The empirical null below absorbs that offset by centering, so what matters
for ranking is per-gene deviation from the chromosomal baseline.

LOW-COMPLEXITY MASKING (--fasta): transcriptomic indexes contain poly-A
tails and low-complexity noise, so any genomic position whose 25-mer is
dominated by one base matches those reads — correct data, wrong biological
source, and NOT gene-specific evidence. With --fasta, positions whose
25-mer has >80% single-base content are excluded from gene means AND null
windows alike. Threshold rationale: poly-A-derived k-mers are pure-A; 0.8
catches runs with a couple mismatches while masking a median 0.9% of
plasmodium gene positions (p95 5%) — surgical, not destructive. Effect on
plasmodium: rRNA (28S/18S) take ranks 2-4, convergent candidates PFI1155w
(z=6.5) and PFC0605w (z=3.8) stay top-10, homopolymer-burdened artifacts
drop out of the top ranks.

WHY GENE-LEVEL: per-position FP noise std is ~sqrt(n p (1-p)) across 277k
samples, thousands of counts wide; real signal is +1 per positive sample.
Detection is only sensitivity-sound after aggregating over hundreds to
thousands of positions, which divides noise by ~sqrt(L). The gene (or any
few-kb window) is the natural unit — and it is what omniphyl consumes.

SCORE: for each gene, mean(target - control) over its span, reported with
an empirical null: the distribution of the SAME statistic over
non-overlapping windows of identical length tiled across the same
chromosome. Genes are ranked by z-score against their own length-matched
null. This avoids any distributional assumption about the noise.

Usage:
  python3 bin/compare_target_control.py tracks_panel tracks_paneldinuc \
      --gff pf3d7.gff.gz --organism protist_plasmodium --out report.tsv

Inputs are the two aggregated track dirs (target + dinuc control). The
control records are expected with the DCTRL_ prefix as emitted by
dinuc_shuffle.c. GFF seqids are matched on base accession (strip .version).
"""
import sys
import os
import glob
import json
import gzip
import argparse
import numpy as np


def load_tracks(dirpath, strip_prefix=''):
    """{accession: array} keyed by the part after '|', DCTRL_ stripped"""
    out = {}
    for npy in sorted(glob.glob(os.path.join(dirpath, '*.npy'))):
        name = os.path.basename(npy)[:-len('.npy')]
        if strip_prefix and name.startswith(strip_prefix):
            name = name[len(strip_prefix):]
        if '|' not in name:
            continue
        acc = name.split('|', 1)[1]
        out[acc] = np.load(npy)
    return out


def read_gff_genes(gff_path):
    """[(chrbase, start0, end, geneid, name)] from gene rows"""
    genes = []
    op = gzip.open if gff_path.endswith('.gz') else open
    with op(gff_path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip().split('\t')
            if len(f) < 9 or f[2] != 'gene':
                continue
            gid, gname = '', ''
            for a in f[8].split(';'):
                if a.startswith('ID='):
                    gid = a[3:].split(',')[0]
                elif a.startswith('Name='):
                    gname = a[5:]
            genes.append((f[0].split('.')[0], int(f[3]) - 1, int(f[4]), gid, gname))
    return genes


def load_fasta(path):
    """{record_name: sequence}"""
    seqs, cur = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            cur = line[1:].split()[0]
            seqs[cur] = []
        elif cur is not None:
            seqs[cur].append(line)
    return {k: ''.join(v) for k, v in seqs.items()}


def lc_mask(seq, k=25, frac=0.8):
    """boolean array over k-mer-start positions: True = low complexity (mask).
    See module docstring for rationale."""
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    n = len(a) - k + 1
    if n <= 0:
        return np.zeros(0, dtype=bool)
    worst = np.zeros(n)
    for base in (65, 67, 71, 84):  # A C G T
        b = (a == base).astype(np.int32)
        cs = np.concatenate([[0], np.cumsum(b)])
        cnt = cs[k:] - cs[:-k]
        worst = np.maximum(worst, cnt / k)
    return worst > frac


def masked_mean(arr, mask, s, e):
    """mean of arr[s:e] over positions not masked; falls back to unmasked
    mean if too few unmasked positions remain."""
    seg = arr[s:e]
    if mask is None:
        return seg.mean()
    sm = mask[s:e]
    if len(sm) < len(seg):
        sm = np.concatenate([sm, np.zeros(len(seg) - len(sm), dtype=bool)])
    v = seg[~sm[:len(seg)]]
    if len(v) <= 30:
        v = seg
    return v.mean()


def length_matched_null(diff, winlen, rng, mask=None, max_wins=2000):
    """mean(diff) over non-overlapping windows of winlen tiled across the
    chromosome. With mask, each window mean is taken over unmasked positions
    only, exactly as genes are scored — null and statistic must be computed
    identically or the z-score is biased."""
    n = len(diff)
    starts = np.arange(0, n - winlen, winlen)
    if len(starts) == 0:
        return np.array([])
    if len(starts) > max_wins:
        starts = rng.choice(starts, max_wins, replace=False)
    means = np.empty(len(starts))
    for i, s in enumerate(starts):
        means[i] = masked_mean(diff, mask, s, s + winlen)
    return means


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('target_dir')
    ap.add_argument('control_dir')
    ap.add_argument('--gff', required=True)
    ap.add_argument('--organism', required=True,
                    help='record prefix filter, e.g. protist_plasmodium')
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-len', type=int, default=200)
    ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--fasta', default=None,
                    help='panel FASTA for low-complexity masking (recommended)')
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    seqs = load_fasta(args.fasta) if args.fasta else {}

    target = {a: v for a, v in load_tracks(args.target_dir).items()}
    control = load_tracks(args.control_dir, strip_prefix='DCTRL_')

    # restrict to the requested organism by checking target meta names
    org_accs = set()
    for mp in glob.glob(os.path.join(args.target_dir, f'{args.organism}*.meta.json')):
        meta = json.load(open(mp))
        org_accs.add(meta['query'].split('|', 1)[1])
    target = {a: v for a, v in target.items() if a in org_accs}
    control = {a: v for a, v in control.items() if a in org_accs}

    common = sorted(set(target) & set(control))
    if not common:
        sys.exit('no shared accessions between target and control — check DCTRL_ prefix handling')
    print(f'{len(common)} shared records for {args.organism}', file=sys.stderr)

    genes = read_gff_genes(args.gff)
    rows = []
    for acc in common:
        t, c = target[acc], control[acc]
        if len(t) != len(c):
            print(f'WARNING {acc}: target/control length mismatch, skipping', file=sys.stderr)
            continue
        diff = t.astype(np.float64) - c.astype(np.float64)
        chrbase = acc.split('.')[0]
        # fasta record names carry the organism prefix: organism|accession
        seqkey = next((k for k in seqs if k.endswith('|' + acc)), None)
        mask = lc_mask(seqs[seqkey]) if seqkey else None
        if args.fasta and mask is None:
            print(f'WARNING {acc}: no fasta record found, scoring unmasked', file=sys.stderr)
        base_mean = diff.mean()
        base_std = diff.std()
        print(f'{acc}: diff mean={base_mean:+,.0f} std={base_std:,.0f}', file=sys.stderr)

        for chrom, s, e, gid, gname in genes:
            if chrom != chrbase or s >= len(diff):
                continue
            e = min(e, len(diff))
            if e - s < args.min_len:
                continue
            stat = masked_mean(diff, mask, s, e)
            null = length_matched_null(diff, e - s, rng, mask=mask)
            if len(null) < 20:
                continue
            z = (stat - null.mean()) / null.std() if null.std() > 0 else 0.0
            rows.append({
                'chr': acc, 'start': s, 'end': e, 'len': e - s,
                'gene': gid, 'name': gname, 'diff_mean': stat,
                'null_mean': null.mean(), 'null_std': null.std(),
                'z': z,
            })

    rows.sort(key=lambda r: -r['z'])
    with open(args.out, 'w') as fh:
        fh.write('gene\tname\tchr\tstart\tend\tlen\tdiff_mean\tnull_mean\tnull_std\tz\n')
        for r in rows:
            fh.write(f"{r['gene']}\t{r['name']}\t{r['chr']}\t{r['start']}\t{r['end']}\t"
                     f"{r['len']}\t{r['diff_mean']:.1f}\t{r['null_mean']:.1f}\t"
                     f"{r['null_std']:.1f}\t{r['z']:.2f}\n")
    print(f'\nwrote {len(rows)} gene rows to {args.out}', file=sys.stderr)
    print('top 10 by z:', file=sys.stderr)
    for r in rows[:10]:
        print(f"  z={r['z']:>7.2f}  diff={r['diff_mean']:>+9,.0f}  {r['name'] or r['gene']}", file=sys.stderr)


if __name__ == '__main__':
    main()
