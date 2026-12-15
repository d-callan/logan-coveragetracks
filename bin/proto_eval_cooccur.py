#!/usr/bin/env python3
"""proto_eval_cooccur.py — offline evaluation of the two candidate kmindex
query semantics on packed per-sample bitmatrices
(docs/cooccur-mask-prototype-plan.md section 4, step 4).

Scoring modes computed per shard:
  baseline_sum   popcount per position (chr5), plus chr5 - dctrl window diff
                 — reproduces the sum-query statistic we are trying to beat
  window_and     count(samples hitting >= m of the <=8 unmasked 25-mers in a
                 200 bp window), fixed m in {4..8} and fractional thresholds
                 {0.75, 0.875, 1.0} of the unmasked count
  masked_sum     popcount restricted to a sample column mask: M_org (ge1/ge2/
                 ge3 marker sets from proto_select_shards.py) and no_ubiq
                 (samples hitting <=40% of dctrl grid positions)
  combined       window_and restricted to M_org (ge2) columns; also reported
                 on the complement to check for signal outside M_org
  exon_linkage   on chr5_loci_1bp.npz: count(samples covering >=50% of an
                 exon's 25-bp-spaced k-mers) intersected across exons /
                 exon-vs-intron / exon-vs-intergenic

Metrics (per docs/cooccur-mask-prototype-plan.md section 5): Spearman rho vs
CDS density and LexicMap HSP density, CDS>=50% vs intergenic means + ratio,
Mann-Whitney AUC for CDS>=80% vs intergenic, dctrl null (mean/p99/max), and
the Go/No-Go verdict block.

Usage (run from the repo dir holding proto_packed/, proto_morg/,
proto_queries/, annotations/, panel_genomes/, lexicmap-plasmo/):
  python3 bin/proto_eval_cooccur.py [--index TRANSCRIPTOMIC_HUMAN] \
      [--packed-dir proto_packed] [--morg-dir proto_morg] \
      [--out-md proto_eval_report.md]
"""
import sys
import os
import json
import glob
import argparse
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_target_control import load_fasta, read_gff_genes
from panel_stats import kmer_mask
from chr5_check import read_gff_features, span_mask, read_bedgraph
from scipy.stats import spearmanr, mannwhitneyu

WIN = 200
MIN_UCNT = 4          # min unmasked 25-mers for window_and scoring
UBIQ_FRAC = 0.40      # samples hitting >40% of dctrl grid are "ubiquitous"
M_FIXED = (4, 5, 6, 7, 8)
M_FRAC = (0.75, 0.875, 1.0)


def unpack_rows(B, rows):
    """bool matrix (len(rows), n_samples) for packed bit rows."""
    n = B.shape[1] * 8
    return np.unpackbits(B[rows], axis=1)[:, :n]


def window_stats_table(U_chr5, U_dctrl, cpos2row, dpos2row, umask, ws,
                       morg_masks, nchr5):
    """Per-window scores for all modes. Returns dict score_name -> float
    array aligned to ws (nan where unscorable), plus dctrl null vectors.

    U_* rows are packed-record order (sorted positions, stride 25), so
    genomic positions must be mapped through *_pos2row before indexing."""
    out = {}
    P = np.empty(len(ws))
    Pd = np.empty(len(ws))
    wand = {m: np.full(len(ws), np.nan) for m in M_FIXED}
    wandf = {f: np.full(len(ws), np.nan) for f in M_FRAC}
    wandD = {m: np.full(len(ws), np.nan) for m in M_FIXED}   # dctrl null
    msum = {k: np.empty(len(ws)) for k in morg_masks}
    comb = {m: np.full(len(ws), np.nan) for m in M_FIXED}
    comb_out = {m: np.full(len(ws), np.nan) for m in M_FIXED}

    for i, (s, e) in enumerate(ws):
        gp = [p for p in range(s, e, 25)
              if p < nchr5 and umask[p] and cpos2row[p] >= 0]
        if not gp:
            P[i] = Pd[i] = np.nan
            continue
        cr = cpos2row[gp]
        dr = dpos2row[gp]
        P[i] = U_chr5[cr].sum(1).mean()
        Pd[i] = U_dctrl[dr].sum(1).mean()
        for k, cols in morg_masks.items():
            msum[k][i] = U_chr5[np.ix_(cr, cols)].sum() / len(gp)
        # keep only window positions packed for BOTH strands
        both = dr >= 0
        if not both.all():
            gp = [p for p, b in zip(gp, both) if b]
            cr = cpos2row[gp]
            dr = dr[both]
        if len(gp) < MIN_UCNT:
            continue
        h = U_chr5[cr].sum(0)
        hd = U_dctrl[dr].sum(0)
        for m in M_FIXED:
            wand[m][i] = (h >= m).sum()
            wandD[m][i] = (hd >= m).sum()
        for f in M_FRAC:
            wandf[f][i] = (h >= int(np.ceil(f * len(gp)))).sum()
        if 'ge2' in morg_masks:
            g = morg_masks['ge2']
            hm = U_chr5[np.ix_(cr, g)].sum(0)
            ho = U_chr5[np.ix_(cr, ~g)].sum(0)
            for m in M_FIXED:
                comb[m][i] = (hm >= m).sum()
                comb_out[m][i] = (ho >= m).sum()

    out['baseline_sum'] = P
    out['baseline_diff'] = P - Pd
    out['baseline_dctrl'] = Pd
    for m in M_FIXED:
        out[f'wand_m{m}'] = wand[m]
        out[f'wandD_m{m}'] = wandD[m]
        out[f'comb_m{m}'] = comb[m]
        out[f'combOUT_m{m}'] = comb_out[m]
    for f in M_FRAC:
        out[f'wand_f{f}'] = wandf[f]
    for k in morg_masks:
        out[f'msum_{k}'] = msum[k]
    return out


def metrics_block(name, score, cds_frac, rrna_w, lex):
    """(rho_cds_all, rho_cds_exr, rho_lex_all, rho_lex_exr,
        cds50_mean, inter_mean, auc) — nan-safe."""
    ok = ~np.isnan(score)
    res = {}
    for tag, keep in [('all', ok), ('exr', ok & ~rrna_w)]:
        # flat score vectors (e.g. all-zero combOUT rows) make rho
        # undefined — skip rather than emit ConstantInputWarning
        if keep.sum() < 10 or score[keep].std() == 0:
            res[tag] = (np.nan, np.nan)
            continue
        res[tag] = (spearmanr(score[keep], cds_frac[keep]).statistic,
                    spearmanr(score[keep], lex[keep]).statistic)
    c = ok & (cds_frac >= 0.5)
    g = ok & (cds_frac == 0)
    c80 = ok & (cds_frac >= 0.8)
    auc = (mannwhitneyu(score[c80], score[g]).statistic
           / (c80.sum() * g.sum())) if c80.sum() and g.sum() else np.nan
    return {'name': name,
            'rho_cds': res['all'][0], 'rho_cds_x': res['exr'][0],
            'rho_lex': res['all'][1], 'rho_lex_x': res['exr'][1],
            'cds50_mean': np.nanmean(score[c]) if c.sum() else np.nan,
            'inter_mean': np.nanmean(score[g]) if g.sum() else np.nan,
            'auc': auc, 'n': int(ok.sum())}


def locus_eval(Ul, lpos_loci, samples, morg_sets, manifest_loci):
    """Per-locus masked-sum (1 bp) + exon/intron/flank contrast + linkage."""
    lines = []
    ge2 = np.array([s in morg_sets.get('ge2', set()) for s in samples])
    ge1 = np.array([s in morg_sets.get('ge1', set()) for s in samples])
    for loc in manifest_loci:
        tag = loc['tag']
        if tag not in lpos_loci or len(lpos_loci[tag]['rows']) == 0:
            continue
        sel = lpos_loci[tag]['rows']
        U = Ul[sel]                     # (n_pos, S) bool, same order as pos
        pos = np.array(lpos_loci[tag]['pos_list'])
        base = U.sum(1)
        mg = U[:, ge2].sum(1) if ge2.any() else np.zeros(len(sel))
        m1 = U[:, ge1].sum(1) if ge1.any() else np.zeros(len(sel))
        lines.append(f'\n### {tag} ({loc["category"]}) '
                     f'[span {loc["query_span"][0]}-{loc["query_span"][1]}, '
                     f'n={len(sel)}]')
        lines.append(f'  overall: baseline mean {base.mean():.1f} | '
                     f'msum_ge1 {m1.mean():.2f} | msum_ge2 {mg.mean():.2f}')
        if 'cds' not in loc or not loc['cds']:
            continue
        # class per position: exon / intron / flank
        cls = np.array(['flank'] * len(sel))
        cds, introns = loc['cds'], loc.get('introns', [])
        for j, p in enumerate(pos):
            for s, e in introns:
                if s <= p < e:
                    cls[j] = 'intron'
                    break
            for s, e in cds:
                if s <= p < e:
                    cls[j] = 'exon'
                    break
        for c in ('exon', 'intron', 'flank'):
            k = cls == c
            if k.sum():
                lines.append(f'  {c:8s} n={k.sum():4d}: baseline '
                             f'{base[k].mean():8.1f} | msum_ge1 '
                             f'{m1[k].mean():6.2f} | msum_ge2 {mg[k].mean():6.2f}')
        ek, ik = cls == 'exon', cls == 'intron'
        if ek.sum() and ik.sum():
            r1 = m1[ek].mean() / max(m1[ik].mean(), 1e-9)
            r2 = mg[ek].mean() / max(mg[ik].mean(), 1e-9)
            lines.append(f'  exon/intron ratio: ge1 {r1:.2f}x ge2 {r2:.2f}x')
        # boundary drop: [-50,0) vs [0,+50) around each intron edge
        for (s, e) in introns:
            l = (pos >= s - 50) & (pos < s)
            r = (pos >= s) & (pos < s + 50)
            l2 = (pos >= e - 50) & (pos < e)
            r2 = (pos >= e) & (pos < e + 50)
            for lab, msk in [(f'{s}:exon', l), (f'{s}:intron', r),
                             (f'{e}:intron', l2), (f'{e}:exon', r2)]:
                if msk.sum():
                    lines.append(f'    {lab:14s} msum_ge2 {mg[msk].mean():6.2f} '
                                 f'(n={msk.sum()})')
        # exon linkage at 25-bp spacing, >=50% exon coverage per sample
        if len(cds) >= 2:
            ex_bits = []
            for (s, e) in cds:
                ep = [p for p in pos if s <= p and p + 25 <= e][::25]
                if len(ep) >= 2:
                    idx = [np.where(pos == p)[0][0] for p in ep]
                    ex_bits.append(U[idx].sum(0) >= 0.5 * len(idx))
            if len(ex_bits) >= 2:
                lines.append('  linkage (>=50% exon coverage, all samples):')
                for a in range(len(ex_bits)):
                    for b in range(a + 1, len(ex_bits)):
                        n_and = (ex_bits[a] & ex_bits[b]).sum()
                        lines.append(f'    exon{a + 1}&exon{b + 1}: {n_and}')
                # exon1 vs intron blocks and the intergenic_1 control block
                for k, (s, e) in enumerate(introns):
                    ip = [p for p in pos if s <= p and p + 25 <= e][::25]
                    if len(ip) >= 2:
                        idx = [np.where(pos == p)[0][0] for p in ip]
                        ib = U[idx].sum(0) >= 0.5 * len(idx)
                        lines.append(f'    exon1&intron{k + 1}: '
                                     f'{(ex_bits[0] & ib).sum()}')
                if 'intergenic_1' in lpos_loci:
                    si = lpos_loci['intergenic_1']['rows']
                    pi = np.array(lpos_loci['intergenic_1']['pos_list'])
                    ip = pi[::25]
                    Ui = Ul[si]
                    idx = [np.where(pi == p)[0][0] for p in ip]
                    ib = Ui[idx].sum(0) >= 0.5 * len(idx)
                    lines.append(f'    exon1&intergenic_1: '
                                 f'{(ex_bits[0] & ib).sum()}')
                lines.append(f'    (|M_org ge2|={ge2.sum()}, '
                             f'ge1={ge1.sum()})')
    return lines


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--index', default=None,
                    help='restrict to one index subdir under --packed-dir')
    ap.add_argument('--packed-dir', default='proto_packed')
    ap.add_argument('--morg-dir', default='proto_morg')
    ap.add_argument('--manifest', default='proto_queries/proto_manifest.json')
    ap.add_argument('--pf-fasta', default='panel_genomes/protist_plasmodium.fa')
    ap.add_argument('--gff', default='annotations/pf3d7.gff.gz')
    ap.add_argument('--lexic',
                    default='lexicmap-plasmo/lexicmap_pf8_chr5/chr5_annot.bedGraph')
    ap.add_argument('--out-md', default=None)
    args = ap.parse_args()

    manifest = json.load(open(args.manifest))
    chr5 = load_fasta(args.pf_fasta)[manifest['chrom']]
    n = manifest['chrom_len']
    k = manifest['k']
    umask = ~kmer_mask(chr5)              # len n-24, indexed by k-mer start
    cb = manifest['chrom'].split('.')[0]
    cds = span_mask(read_gff_features(args.gff, cb, 'CDS'), n)
    rrna_spans = read_gff_features(args.gff, cb, 'rRNA')
    for c2, s, e, gid, gname in read_gff_genes(args.gff):
        if c2 == cb and 'rrna' in gname.lower().replace(' ', ''):
            rrna_spans.append((s, e))
    rrna = span_mask(rrna_spans, n)
    ws, lex = read_bedgraph(args.lexic, n)
    cds_frac = np.array([cds[s:min(e, n)].mean() for s, e in ws])
    rrna_w = np.array([rrna[s:min(e, n)].any() for s, e in ws])

    report = ['# Prototype evaluation: window-and / masked-sum / combined\n']

    grid_glob = os.path.join(args.packed_dir,
                             args.index or '*', '*_chr5_grid25.npz')
    loci_glob = os.path.join(args.packed_dir,
                             args.index or '*', '*_chr5_loci_1bp.npz')
    grids = sorted(glob.glob(grid_glob))
    if not grids:
        sys.exit(f'no packed grid files at {grid_glob} — run '
                 'proto_query_pack.slurm first')

    all_rows = []
    for gpath in grids:
        index = gpath.split(os.sep)[-2]
        shard = os.path.basename(gpath).split('_chr5_grid25')[0]
        z = np.load(gpath, allow_pickle=False)
        B, pos, tag = z['B'], z['pos'], z['tag'].astype(str)
        samples = [str(s) for s in z['samples']]
        c_rows = np.where(tag == 'chr5')[0]
        d_rows = np.where(tag == 'dctrl')[0]
        c_pos = pos[c_rows]
        d_pos = pos[d_rows]
        c_order = c_rows[np.argsort(c_pos)]
        d_order = d_rows[np.argsort(d_pos)]
        U_chr5 = unpack_rows(B, c_order)[:, :len(samples)]
        U_dctrl = unpack_rows(B, d_order)[:, :len(samples)]
        nchr5 = int(c_pos.max()) + 1 if len(c_pos) else 0
        # position -> row maps (rows sorted by position above)
        cpos2row = np.full(n, -1, dtype=np.int64)
        cpos2row[np.sort(c_pos)] = np.arange(len(c_pos))
        dpos2row = np.full(n, -1, dtype=np.int64)
        dpos2row[np.sort(d_pos)] = np.arange(len(d_pos))

        # sample masks
        morg_path = os.path.join(args.morg_dir, index, shard + '.json')
        morg_sets = {}
        if os.path.isfile(morg_path):
            morg = json.load(open(morg_path))
            for k in ('ge1', 'ge2', 'ge3'):
                morg_sets[k] = set(morg.get(k, []))
        else:
            print(f'WARN: no M_org file {morg_path} — masked modes skipped')
        morg_masks = {}
        sset = samples
        for k, sids in morg_sets.items():
            morg_masks[k] = np.array([s in sids for s in sset])
        ubiq = U_dctrl.sum(0) > UBIQ_FRAC * U_dctrl.shape[0]
        morg_masks['no_ubiq'] = ~ubiq
        if 'ge2' in morg_masks:
            morg_masks['ge2_no_ubiq'] = morg_masks['ge2'] & ~ubiq

        report.append(f'\n## Shard {shard} ({index}) — '
                      f'{len(samples)} samples, |M_org ge2|='
                      f'{int(morg_masks.get("ge2", np.zeros(1)).sum())}, '
                      f'ubiq(>{UBIQ_FRAC:.0%} dctrl)={int(ubiq.sum())}\n')

        table = window_stats_table(U_chr5, U_dctrl, cpos2row, dpos2row,
                                   umask, ws, morg_masks, nchr5)
        report.append('| mode | rho(CDS) | rho(CDS) exr | rho(lex) exr | '
                      'CDS>=50 mean | inter mean | ratio | AUC(CDS80) |')
        report.append('|---|---:|---:|---:|---:|---:|---:|---:|')
        best = None
        for name, sc in table.items():
            if name.startswith('wandD_'):
                continue      # null vectors: reported separately below
            mb = metrics_block(name, sc, cds_frac, rrna_w, lex)
            all_rows.append((shard, index, mb))
            ratio_s = ('inf' if not np.isnan(mb['cds50_mean']) and
                       mb['cds50_mean'] > 0 and mb['inter_mean'] == 0 else
                       f"{mb['cds50_mean'] / mb['inter_mean']:.2f}x"
                       if mb['inter_mean'] else 'nan')
            report.append(
                f"| {name} | {mb['rho_cds']:+.3f} | {mb['rho_cds_x']:+.3f} | "
                f"{mb['rho_lex_x']:+.3f} | {mb['cds50_mean']:9.1f} | "
                f"{mb['inter_mean']:9.1f} | {ratio_s:>7s} | {mb['auc']:.3f} |")
            if name.startswith(('wand', 'msum', 'comb')):
                key = (0 if np.isnan(mb['rho_cds_x']) else mb['rho_cds_x'])
                if best is None or key > best[0]:
                    best = (key, name, mb)
        # dctrl null summary
        for name, sc in table.items():
            if name.startswith('wandD_'):
                ok = ~np.isnan(sc)
                report.append(f'\n_dctrl null {name}: mean '
                              f'{np.nanmean(sc):.1f} p99 '
                              f'{np.nanpercentile(sc, 99):.0f} max '
                              f'{np.nanmax(sc):.0f}_')
        if best:
            denom = max(best[2]['inter_mean'], 1e-9)
            report.append(f'\n**best non-baseline mode:** `{best[1]}` '
                          f'rho(CDS exr)={best[2]["rho_cds_x"]:+.3f}, '
                          f'ratio={best[2]["cds50_mean"] / denom:.2f}x, '
                          f'AUC={best[2]["auc"]:.3f}')

        # loci npz for the same shard, if packed
        lpath = os.path.join(os.path.dirname(gpath),
                             f'{shard}_chr5_loci_1bp.npz')
        if os.path.isfile(lpath):
            zl = np.load(lpath, allow_pickle=False)
            Bl, pl, tl = zl['B'], zl['pos'], zl['tag'].astype(str)
            lsamples = [str(s) for s in zl['samples']]
            lpos_loci = {}
            for t in np.unique(tl):
                sel = np.where(tl == t)[0]
                lpos_loci[t] = {'rows': sel, 'pos_list': list(pl[sel])}
            Ul = unpack_rows(Bl, np.arange(len(tl)))[:, :len(lsamples)]
            report += locus_eval(Ul, lpos_loci, lsamples, morg_sets,
                                 manifest['loci'])

    # ---- Go/No-Go verdict ----------------------------------------------------
    report.append('\n## Go/No-Go (plan §5)\n')
    go = False
    for shard, index, mb in all_rows:
        if not mb['name'].startswith(('wand', 'msum', 'comb')):
            continue
        denom = max(mb['inter_mean'], 1e-9)
        if (mb['rho_cds_x'] >= 0.20 and
                mb['cds50_mean'] / denom >= 1.5 and
                mb['auc'] >= 0.65):
            go = True
            report.append(f'- **GO candidate** {shard}/{index} `{mb["name"]}`: '
                          f'rho={mb["rho_cds_x"]:+.3f} '
                          f'ratio={mb["cds50_mean"] / denom:.2f}x '
                          f'AUC={mb["auc"]:.3f}')
    report.append(f'\n**Verdict: {"GO — implement in kmindex C++" if go else "NO-GO on tested shards — kmindex stays organism screening"}**')

    text = '\n'.join(report)
    print(text)
    if args.out_md:
        with open(args.out_md, 'w') as fh:
            fh.write(text + '\n')
        print(f'\nwrote {args.out_md}')


if __name__ == '__main__':
    main()
