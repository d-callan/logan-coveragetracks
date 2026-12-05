#!/usr/bin/env python3
"""merge_panel.py — merge panel_genomes/*.fa into a single query fasta.

Record headers become '<group>_<organism-first-word>|<original-accession>'
so aggregated tracks carry unambiguous provenance (chromosome identity is
preserved in the accession component — required for UCSC track use).
Duplicate detection is a hard error: colliding names would corrupt track
identity silently otherwise.

Usage: python3 bin/merge_panel.py panel_genomes
Writes panel_genomes/queries_panel.fa
"""
import sys
import os
import json


def main():
    pdir = sys.argv[1] if len(sys.argv) > 1 else 'panel_genomes'
    manifest = json.load(open(os.path.join(pdir, 'panel_manifest.json')))
    dest = os.path.join(pdir, 'queries_panel.fa')
    n_recs = total = 0
    seen = set()
    with open(dest, 'w') as out:
        for group, m in manifest.items():
            org = m['organism'].split()[0].lower()
            for line in open(m['fasta']):
                line = line.rstrip()
                if line.startswith('>'):
                    hdr = f'{group}_{org}|{line[1:]}'
                    if hdr in seen:
                        raise SystemExit(
                            f'duplicate record name {hdr} — would corrupt track identity')
                    seen.add(hdr)
                    out.write(f'>{hdr}\n')
                    n_recs += 1
                else:
                    out.write(line + '\n')
                    total += len(line)
    print(f'{dest}: {n_recs} records, {total/1e6:.1f} Mbp')


if __name__ == '__main__':
    main()
