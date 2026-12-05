#!/usr/bin/env python3
"""extract_targets.py — extract query target sequences from a reference FASTA.

Two kinds of targets:
  1. gene targets: resolved from a GFF by locus_tag (e.g. PF3D7_1343700 = k13).
     Extracted as the exact gene span, reverse-complemented into transcription
     orientation when on the minus strand.
  2. region targets: explicit seqid:start-end genomic spans (e.g. a var-rich
     subtelomeric cluster), extracted in plus-strand orientation as-is.

Output FASTA headers are clean alphanumeric/underscore tokens (kmindex embeds
them raw into jsonl with no escaping) with full provenance in an accompanying
json file: source assembly, seqid, coordinates, strand, extraction date.

Data provenance: source = the input FASTA/GFF (see fetch_reference.py
provenance), transformation = substring extraction + optional reverse-complement,
no other sequence edits.

Usage:
  python3 extract_targets.py genome.fna genomic.gff out_prefix \
      --gene k13=PF3D7_1343700 \
      --region var_cluster_chr7=NC_004328.3:511950-597733
"""
import sys
import json
import re
import datetime


def read_fasta(path):
    seqs = {}
    name = None
    chunks = []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(chunks)
            name = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line.upper())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def find_gene(gff_path, locus_tag):
    for line in open(gff_path):
        if line.startswith("#"):
            continue
        f = line.rstrip().split("\t")
        if len(f) < 9 or f[2] != "gene":
            continue
        m = re.search(r"locus_tag=([^;]+)", f[8])
        if m and m.group(1) == locus_tag:
            return f[0], int(f[3]), int(f[4]), f[6]
    return None


def parse_kv(arg):
    name, _, value = arg.partition("=")
    if not re.fullmatch(r"[A-Za-z0-9_]+", name):
        sys.exit(f"FATAL: target name '{name}' is not alphanumeric/underscore — would break kmindex jsonl")
    return name, value


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    fna_path, gff_path, out_prefix = sys.argv[1], sys.argv[2], sys.argv[3]
    genes = []
    regions = []
    args = sys.argv[4:]
    i = 0
    while i < len(args):
        if args[i] == "--gene":
            genes.append(parse_kv(args[i + 1])); i += 2
        elif args[i] == "--region":
            regions.append(parse_kv(args[i + 1])); i += 2
        else:
            sys.exit(f"FATAL: unrecognised argument '{args[i]}'")

    seqs = read_fasta(fna_path)
    prov = {"source_fasta": fna_path, "source_gff": gff_path,
            "extracted": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "targets": {}}
    out_records = []

    for name, locus_tag in genes:
        hit = find_gene(gff_path, locus_tag)
        if not hit:
            sys.exit(f"FATAL: locus_tag {locus_tag} not found in {gff_path}")
        seqid, start, end, strand = hit
        if seqid not in seqs:
            sys.exit(f"FATAL: seqid {seqid} not in fasta")
        seq = seqs[seqid][start - 1:end]
        if strand == "-":
            seq = revcomp(seq)
        out_records.append((name, seq))
        prov["targets"][name] = {"kind": "gene", "locus_tag": locus_tag, "seqid": seqid,
                                 "start": start, "end": end, "strand": strand,
                                 "orientation": "transcription", "length": len(seq)}
        print(f"{name}: {locus_tag} {seqid}:{start}-{end}({strand}) -> {len(seq)} bp", file=sys.stderr)

    for name, spec in regions:
        m = re.fullmatch(r"([^:]+):(\d+)-(\d+)", spec)
        if not m:
            sys.exit(f"FATAL: bad region spec '{spec}', expected seqid:start-end")
        seqid, start, end = m.group(1), int(m.group(2)), int(m.group(3))
        if seqid not in seqs:
            sys.exit(f"FATAL: seqid {seqid} not in fasta")
        seq = seqs[seqid][start - 1:end]
        out_records.append((name, seq))
        prov["targets"][name] = {"kind": "region", "seqid": seqid, "start": start, "end": end,
                                 "strand": "+", "orientation": "genomic", "length": len(seq)}
        print(f"{name}: region {seqid}:{start}-{end} -> {len(seq)} bp", file=sys.stderr)

    with open(out_prefix + ".fa", "w") as fh:
        for name, seq in out_records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    with open(out_prefix + ".provenance.json", "w") as fh:
        json.dump(prov, fh, indent=2)
    print(f"wrote {out_prefix}.fa ({len(out_records)} records)", file=sys.stderr)


if __name__ == "__main__":
    main()
