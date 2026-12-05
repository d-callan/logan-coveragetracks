#!/usr/bin/env python3
"""fetch_panel.py — download the pathogen-panel reference genomes from NCBI.

One representative per group, chosen for (a) scientific relevance to the
collaborating group, (b) compact genome size so FULL-POSITIONAL-RESOLUTION
sum-query output stays manageable (the 4 bytes/position constraint is the
binding one at genome scale, per timing_report measurements):

  virus     SARS-CoV-2               NC_045512.2       ~30 kb
  bacteria  Mycobacterium tuberculosis H37Rv           ~4.4 Mb
  protist   Plasmodium falciparum 3D7                  ~23 Mb
  helminth  Brugia malayi                              ~90 Mb
  fungi     Aspergillus fumigatus Af293                ~29 Mb

Downloads via NCBI eutils: esearch assembly -> esummary -> genomic FASTA
over HTTPS. Per-chromosome/scaffold records are KEPT SEPARATE in the output
fasta — one fasta record per chromosome — because downstream tracks are
meant for UCSC/annotation evidence where coordinate identity matters.

Usage: python3 bin/fetch_panel.py OUTDIR
Writes OUTDIR/<group>_<organism>.fa per genome + OUTDIR/panel_manifest.json
(recording exact accessions/versions — reproducibility requirement).
"""
import sys
import os
import json
import gzip
import time
import urllib.request
import urllib.parse

PANEL = {
    'virus':     ('SARS-CoV-2', 'NC_045512.2'),
    'bacteria':  ('Mycobacterium tuberculosis H37Rv', 'GCF_000195955.2'),
    'protist':   ('Plasmodium falciparum 3D7', 'GCF_000002765.6'),
    'helminth':  ('Brugia malayi', 'GCF_000002995.4'),  # canonical ref; no chromosome-level assembly has ftp path
    'fungi':     ('Aspergillus fumigatus Af293', 'GCF_000002655.1'),
}


def eutils(endpoint, **params):
    qs = urllib.parse.urlencode(params)
    url = f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}?{qs}'
    for attempt in range(6):
        try:
            return urllib.request.urlopen(url, timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code == 429 and attempt < 5:
                wait = 2 ** attempt + 1
                print(f'  rate-limited (429), retrying in {wait}s...')
                time.sleep(wait)
            else:
                raise
    raise RuntimeError('unreachable')


def resolve_ftp(accession):
    """assembly accession -> ftp path of genomic fasta (refseq or genbank)."""
    s = eutils('esearch.fcgi', db='assembly', term=accession, retmode='json')
    ids = json.loads(s)['esearchresult']['idlist']
    if not ids:
        raise RuntimeError(f'assembly not found: {accession}')
    d = eutils('esummary.fcgi', db='assembly', id=ids[0], retmode='json')
    doc = json.loads(d)['result'][ids[0]]
    ftp = doc.get('ftppath_refseq') or doc.get('ftppath_genbank')
    if not ftp:
        raise RuntimeError(f'no ftp path for {accession}')
    base = ftp.rsplit('/', 1)[-1]
    return ftp.replace('ftp://', 'https://') + f'/{base}_genomic.fna.gz', doc


def resolve_latest_refseq(organism):
    """organism name -> best available assembly accession.

    NOTE: not every pathogen has a RefSeq assembly (Brugia malayi doesn't —
    only GenBank). Resolution order: chromosome-level preferred, then most
    recent. Returns the accession; resolve_ftp already tolerates either
    ftppath_refseq or ftppath_genbank.
    """
    s = eutils('esearch.fcgi', db='assembly',
               term=f'"{organism}"[Organism]',
               retmode='json', retmax='20')
    ids = json.loads(s)['esearchresult']['idlist']
    if not ids:
        raise RuntimeError(f'no assembly for {organism}')
    d = eutils('esummary.fcgi', db='assembly', id=','.join(ids), retmode='json')
    docs = [json.loads(d)['result'][i] for i in ids]
    rank = {'Complete Genome': 0, 'Chromosome': 1, 'Scaffold': 2, 'Contig': 3}
    docs.sort(key=lambda x: (rank.get(x.get('assemblystatus', ''), 4),
                             x.get('seqreleasedate', '')))
    best = docs[0]
    print(f'  resolved {organism} -> {best["assemblyaccession"]} '
          f'({best.get("assemblystatus")}, {best.get("organism")})')
    return best['assemblyaccession']


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else 'panel_genomes'
    os.makedirs(outdir, exist_ok=True)
    manifest = {}
    for group, (name, acc) in PANEL.items():
        if acc is None:
            acc = resolve_latest_refseq(name)
            print(f'{group}: resolved latest refseq accession {acc}')
        url, doc = resolve_ftp(acc)
        acc_ver = doc.get('assemblyaccession', acc)
        dest = os.path.join(outdir, f'{group}_{name.split()[0].lower()}.fa')
        print(f'{group}: {name} ({acc_ver}) -> {url}')
        raw = urllib.request.urlopen(url, timeout=600).read()
        seqs = []
        with gzip.open(__import__('io').BytesIO(raw), 'rt') as fh:
            cur, buf = None, []
            for line in fh:
                line = line.strip()
                if line.startswith('>'):
                    if cur:
                        seqs.append((cur, ''.join(buf)))
                    cur, buf = line[1:].split()[0], []
                else:
                    buf.append(line.upper())
            if cur:
                seqs.append((cur, ''.join(buf)))
        # drop unplaced/alt scaffolds? NO — keep everything, record provenance.
        # UCSC tracks need correct chromosome names either way; dropping is a
        # downstream decision.
        total_bp = sum(len(s) for _, s in seqs)
        with open(dest, 'w') as fh:
            for hdr, s in seqs:
                fh.write(f'>{hdr}\n')
                for i in range(0, len(s), 60):
                    fh.write(s[i:i + 60] + '\n')
        manifest[group] = {
            'organism': name, 'accession': acc_ver, 'url': url,
            'fasta': dest, 'n_records': len(seqs), 'total_bp': total_bp,
            'record_names': [h for h, _ in seqs],
        }
        print(f'  {len(seqs)} records, {total_bp:,} bp -> {dest}')
        time.sleep(0.5)  # courtesy: stay well under NCBI rate limits
    with open(os.path.join(outdir, 'panel_manifest.json'), 'w') as fh:
        json.dump(manifest, fh, indent=2)
    total = sum(m['total_bp'] for m in manifest.values())
    print(f'\npanel total: {total/1e6:.1f} Mbp — aggregated output estimate '
          f'~{4*total/1e9:.2f} GB across all records')


if __name__ == '__main__':
    main()
