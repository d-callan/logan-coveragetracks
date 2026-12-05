#!/usr/bin/env python3
"""fetch_reference.py — download a reference genome FASTA from NCBI RefSeq.

Resolves a GCF/GCA accession through NCBI's assembly_summary_refseq.txt
(the authoritative accession -> FTP-path mapping; the FTP directory layout
embeds the assembly NAME, which cannot be derived from the accession alone,
so guessing URLs is brittle) and downloads the *_genomic.fna.gz file.

Data provenance: source = NCBI RefSeq FTP (ftp.ncbi.nlm.nih.gov/genomes),
format = gzipped FASTA, transformation = gunzip only, no sequence edits.
The exact accession (including version) is recorded in the output filename
and a small provenance json written alongside.

Usage:
  python3 fetch_reference.py GCF_000002765.6 outdir/
"""
import sys
import os
import gzip
import json
import shutil
import urllib.request
import datetime

SUMMARY_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/refseq/assembly_summary_refseq.txt"


def find_ftp_path(accession):
    """Look up the FTP directory for an accession in the refseq summary."""
    with urllib.request.urlopen(SUMMARY_URL) as fh:
        for raw in fh:
            line = raw.decode("utf-8", "replace")
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            # col 0 = assembly_accession, col 19 = ftp_path
            if fields[0] == accession:
                return fields[19]
    return None


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    accession, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)

    print(f"resolving {accession} in assembly_summary_refseq.txt ...", file=sys.stderr)
    ftp_dir = find_ftp_path(accession)
    if not ftp_dir:
        sys.exit(f"FATAL: {accession} not found in refseq assembly summary")

    base = os.path.basename(ftp_dir.rstrip("/"))
    url = f"{ftp_dir}/{base}_genomic.fna.gz".replace("ftp://", "https://")
    out_fa = os.path.join(outdir, f"{base}.fna")
    print(f"downloading {url}", file=sys.stderr)

    with urllib.request.urlopen(url) as src, gzip.open(src) as gz, open(out_fa, "wb") as dst:
        shutil.copyfileobj(gz, dst)

    prov = {
        "accession": accession,
        "assembly": base,
        "source_url": url,
        "downloaded": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "transformations": "gunzip only; no sequence edits",
    }
    with open(out_fa + ".provenance.json", "w") as fh:
        json.dump(prov, fh, indent=2)
    print(f"wrote {out_fa}", file=sys.stderr)


if __name__ == "__main__":
    main()
