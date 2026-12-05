#!/usr/bin/env python3
"""organism_lookup.py — resolve SRA run accessions to organism + study via
NCBI eutils (esearch -> efetch runinfo). Written for the validation join
(item 4): are per-sample-coverage true-positive candidates plasmodium-tagged?

Usage:
  python3 bin/organism_lookup.py ERR7222783 ERR7222796 ... > organism_report.tsv

Stdout columns: run, scientific_name, bioproject. Reproduces the decisive
check behind the INV_20 validation claim in docs/first-interpretation.md.

Rate limits: NCBI allows 3 req/s without an API key; this script makes
exactly 2 requests total regardless of accession count (one batched esearch,
one batched efetch), well inside limits.
"""
import sys
import json
import urllib.request
import urllib.parse


def main():
    accs = sys.argv[1:]
    if not accs:
        sys.exit('usage: organism_lookup.py ACC [ACC ...]')
    term = urllib.parse.quote(' OR '.join(accs))
    url = (f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi'
           f'?db=sra&term={term}&retmode=json&retmax={len(accs) + 5}')
    ids = json.load(urllib.request.urlopen(url, timeout=30))['esearchresult']['idlist']
    if not ids:
        sys.exit('no SRA records resolved')
    url2 = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
            f'?db=sra&id={",".join(ids)}&rettype=runinfo&retmode=text')
    txt = urllib.request.urlopen(url2, timeout=60).read().decode()
    lines = txt.strip().split('\n')
    hdr = lines[0].split(',')
    ri, si, bi = hdr.index('Run'), hdr.index('ScientificName'), hdr.index('BioProject')
    print('run\tscientific_name\tbioproject')
    for line in lines[1:]:
        f = line.split(',')
        print(f'{f[ri]}\t{f[si]}\t{f[bi]}')


if __name__ == '__main__':
    main()
