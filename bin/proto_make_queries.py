#!/usr/bin/env python3
"""proto_make_queries.py — build the four query FASTAs + proto_manifest.json
for the cooccurrence/masked-sum prototype (docs/cooccur-mask-prototype-plan.md
section 3).

Outputs (--out-dir, default proto_queries/):
  test_preflight.fa   10 individual 25-mers of pf_k13 (kmindex acceptance gate)
  scout_markers.fa    7 strictly non-chr5 Pf marker genes (M_org definition)
  chr5_grid25.fa      25,634 non-overlapping 25-mers (25 bp stride) over
                      NC_004325.2 + 25,634 matched dinuc-control positions
                      (+ optional 25,634 Mtb positions with --with-mtb)
  chr5_loci_1bp.fa    ~26.1k 1-bp-step 25-mers across 8 flagged loci +-500 bp
  proto_manifest.json coordinates / gene structure for the evaluator

Marker coordinates and locus structure are looked up dynamically in
annotations/pf3d7.gff.gz (matched to FASTA accessions on base accession —
GFF seqids carry older .1/.2 versions than panel_genomes/protist_plasmodium.fa)
with expected-length assertions, so an annotation swap fails loudly instead of
silently emitting wrong sequences.
"""
import sys
import os
import json
import gzip
import argparse
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_target_control import load_fasta, read_gff_genes

K = 25
STRIDE = 25
CHR5 = 'NC_004325.2'

# (record_id, gff_gene_name, expected_len) — scout markers; pf_k13 sourced
# from queries.fa rather than the GFF. Expected lens asserted after lookup.
MARKER_GENES = [
    ('marker_DHFR_TS',  'DHFR-TS',  1827),
    ('marker_PfCRT',    'PfCRT',    3096),
    ('marker_MSP1',     'MSP1',     5163),
    ('marker_MSP10',    'MSP10',    1578),
    ('marker_PFI1155w', 'PFI1155w', 1231),
    ('marker_PFC0605w', 'PFC0605w',  744),
]

# (tag, category, gff_gene_name or None, query_start0, query_end, partial)
LOCI = [
    ('PFA_0310c',    'positive_multiexon', 'PFA_0310c', 264946, 269912, False),
    ('RESA',         'positive_multiexon', 'RESA',       98551, 103015, False),
    ('PFA_0665w_5p', 'positive_multiexon', 'PFA_0665w', 531200, 535600, True),
    ('PFA_0615w',    'artifact_outlier',   'PFA_0615w', 487148, 488835, False),
    ('PFA_0660w',    'artifact_outlier',   'PFA_0660w', 522028, 524801, False),
    ('28S_rRNA',     'conserved_rrna',     '28S rRNA',  478427, 480427, True),
    ('intergenic_1', 'intergenic',          None,       514000, 517000, False),
    ('intergenic_2', 'intergenic',          None,       459000, 462000, False),
]


def wrap(s, w=60):
    return '\n'.join(s[i:i + w] for i in range(0, len(s), w))


def cds_intervals_in_span(gff_path, chrbase, gs, ge):
    """Unique CDS [start0, end) inside the gene span, sorted (single-
    transcript assumption asserted by the caller via count)."""
    spans = set()
    op = gzip.open if gff_path.endswith('.gz') else open
    with op(gff_path, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.rstrip().split('\t')
            if len(f) < 9 or f[0].split('.')[0] != chrbase or f[2] != 'CDS':
                continue
            s, e = int(f[3]) - 1, int(f[4])
            if s >= gs and e <= ge:
                spans.add((s, e))
    return sorted(spans)


def find_gene(genes, name):
    hits = [g for g in genes if g[4] == name]
    assert len(hits) == 1, f'gene name {name!r}: {len(hits)} matches (want 1)'
    return hits[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out-dir', default='proto_queries')
    ap.add_argument('--queries', default='queries.fa')
    ap.add_argument('--pf-fasta', default='panel_genomes/protist_plasmodium.fa')
    ap.add_argument('--wdinuc-fasta',
                    default='panel_genomes/queries_panel_wdinuc.fa')
    ap.add_argument('--mtb-fasta', default='panel_genomes/bacteria_mycobacterium.fa')
    ap.add_argument('--gff', default='annotations/pf3d7.gff.gz')
    ap.add_argument('--with-mtb', action='store_true',
                    help='append 25,634 Mtb (NC_000962.3) grid records to '
                         'chr5_grid25.fa (3x query cost — see plan §3C)')
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    pf = load_fasta(args.pf_fasta)
    chr5 = pf[CHR5]
    n = len(chr5)
    base2acc = {k.split('.')[0]: k for k in pf}
    genes = read_gff_genes(args.gff)
    manifest = {'chrom': CHR5, 'chrom_len': n, 'k': K, 'stride': STRIDE,
                'files': {}, 'markers': [], 'loci': []}

    # --- test_preflight.fa ---------------------------------------------------
    qseqs = load_fasta(args.queries)
    k13 = qseqs['pf_k13']
    assert len(k13) == 3278, f'pf_k13 len {len(k13)} != 3278'
    pf_path = os.path.join(args.out_dir, 'test_preflight.fa')
    with open(pf_path, 'w') as fh:
        for p in range(10):
            fh.write(f'>k13pos{p}\n{k13[p:p + K]}\n')
    manifest['files']['test_preflight.fa'] = {'n_records': 10}
    print(f'wrote {pf_path} (10 records)')

    # --- scout_markers.fa -----------------------------------------------------
    sm_path = os.path.join(args.out_dir, 'scout_markers.fa')
    with open(sm_path, 'w') as fh:
        fh.write(f'>marker_pf_k13\n{wrap(k13)}\n')
        manifest['markers'].append({'record_id': 'marker_pf_k13',
                                    'source': 'queries.fa:pf_k13',
                                    'len': len(k13)})
        for rid, gname, exp_len in MARKER_GENES:
            cb, s, e, gid, _ = find_gene(genes, gname)
            assert e - s == exp_len, (f'{gname}: GFF len {e - s} != {exp_len}')
            acc = base2acc[cb]
            fh.write(f'>{rid}\n{wrap(pf[acc][s:e])}\n')
            manifest['markers'].append({'record_id': rid, 'gff_name': gname,
                                        'gene_id': gid, 'chrbase': cb,
                                        'accession': acc,
                                        'start0': s, 'end': e, 'len': e - s})
    manifest['files']['scout_markers.fa'] = {'n_records': 7}
    print(f'wrote {sm_path} (7 records, all non-chr5)')

    # --- chr5_grid25.fa -------------------------------------------------------
    g_path = os.path.join(args.out_dir, 'chr5_grid25.fa')
    positions = list(range(0, n - K + 1, STRIDE))
    nrec = 0
    with open(g_path, 'w') as fh:
        for p in positions:
            fh.write(f'>chr5_pos_{p}\n{chr5[p:p + K]}\n')
        nrec = len(positions)
        dseqs = load_fasta(args.wdinuc_fasta)
        dkey = 'DCTRL_protist_plasmodium|' + CHR5
        dseq = dseqs[dkey]
        assert len(dseq) == n, f'dctrl len {len(dseq)} != chr5 {n}'
        for p in positions:
            fh.write(f'>dctrl_pos_{p}\n{dseq[p:p + K]}\n')
        nrec += len(positions)
        if args.with_mtb:
            mtb = load_fasta(args.mtb_fasta)['NC_000962.3'][:n]
            for p in positions:
                fh.write(f'>mtb_pos_{p}\n{mtb[p:p + K]}\n')
            nrec += len(positions)
    manifest['grid'] = {'positions': len(positions), 'groups': ['chr5', 'dctrl'] +
                        (['mtb'] if args.with_mtb else []),
                        'n_records': nrec}
    manifest['files']['chr5_grid25.fa'] = {'n_records': nrec}
    print(f'wrote {g_path} ({nrec} records)')

    # --- chr5_loci_1bp.fa -----------------------------------------------------
    l_path = os.path.join(args.out_dir, 'chr5_loci_1bp.fa')
    total = 0
    with open(l_path, 'w') as fh:
        for tag, cat, gname, qs, qe, partial in LOCI:
            entry = {'tag': tag, 'category': cat, 'query_span': [qs, qe],
                     'partial': partial}
            if gname is not None:
                cb, s, e, gid, _ = find_gene(genes, gname)
                assert cb == 'NC_004325', f'{gname} on {cb}, expected NC_004325'
                cds = cds_intervals_in_span(args.gff, cb, s, e)
                introns = [(cds[i][1], cds[i + 1][0])
                           for i in range(len(cds) - 1)
                           if cds[i + 1][0] - cds[i][1] > 0]
                if not partial:
                    assert qs <= s and qe >= e, \
                        f'{tag}: query span {qs}-{qe} misses gene {s}-{e}'
                entry.update({'gene_name': gname, 'gene_id': gid,
                              'gene_span': [s, e], 'cds': cds,
                              'introns': introns})
            cnt = 0
            for p in range(qs, qe - K + 1):
                fh.write(f'>locus_{tag}_{p}\n{chr5[p:p + K]}\n')
                cnt += 1
            entry['n_records'] = cnt
            manifest['loci'].append(entry)
            total += cnt
            print(f'  {tag:14s} {cat:20s} span={qs}-{qe} kmers={cnt}')
    manifest['files']['chr5_loci_1bp.fa'] = {'n_records': total}
    print(f'wrote {l_path} ({total} records)')

    m_path = os.path.join(args.out_dir, 'proto_manifest.json')
    with open(m_path, 'w') as fh:
        json.dump(manifest, fh, indent=2)
    print(f'wrote {m_path}')


if __name__ == '__main__':
    main()
