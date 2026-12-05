#!/usr/bin/env python3
"""make_queries.py — build queries.fa for sumquery_array.slurm.

Panel design:
  --target NAME=fasta   Biological targets (e.g. k13, var_cluster_chr7).
                        Emitted full-length, plus one mononucleotide-shuffled
                        control per record (CTRL_<NAME>_<record>). The shuffle
                        preserves exact base composition but destroys all k-mer
                        structure — it measures the bloom-FP + low-complexity
                        background at the target's own AT content. Without it
                        tracks are uninterpretable: random sequence hits ~8%
                        of cells on INV_10 at k=25 (measured 2026-12-04).
  --control NAME=fasta  Negative-control organisms (yeast, E. coli, phiX).
                        Each record truncated to CONTROL_LEN bp: for a
                        background estimate we need positions, not whole-genome
                        breadth, and full genomes would bloat the per-position
                        jsonl output by orders of magnitude for no information
                        gain. Records < 1000 bp are skipped as uninformative;
                        phiX (5.4kb) passes through untruncated.

Non-ACGT bases are converted to N. All output record names are forced to
alphanumeric/underscore — kmindex embeds query names raw into jsonl output
with no escaping, so punctuation would corrupt the format.

Data provenance: inputs are the fetch_reference.py / extract_targets.py
outputs (see their provenance jsons); transformations applied HERE are:
N-masking, truncation of control records, mononucleotide shuffling (seed 42,
reproducible). Written to stdout; redirect to queries.fa.

Usage:
  python3 make_queries.py \
    --target pf=refs/pf3d7_targets.fa \
    --control yeast=refs/GCF_000146045.2_R64.fna \
    --control ecoli=refs/GCF_000005845.2_ASM584v2.fna \
    --control phix=refs/GCF_000819615.1_ViralProj14015.fna \
    > queries.fa
"""
import sys
import random
import re

CONTROL_LEN = 100_000  # per-record truncation budget for control genomes


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                if name:
                    yield name, ''.join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.upper())
    if name:
        yield name, ''.join(seq)


def mask(seq):
    return ''.join(b if b in 'ACGT' else 'N' for b in seq)


def shuffle(seq, rng):
    bases = list(seq)
    rng.shuffle(bases)
    return ''.join(bases)


def wrap(seq, width=60):
    return '\n'.join(seq[i:i + width] for i in range(0, len(seq), width))


def clean(name):
    return re.sub(r'[^A-Za-z0-9_]', '_', name)


def parse_kv(arg):
    name, _, path = arg.partition('=')
    if not re.fullmatch(r'[A-Za-z0-9_]+', name):
        sys.exit(f"FATAL: tag '{name}' not alphanumeric/underscore")
    return name, path


def main():
    targets, controls = [], []
    args = sys.argv[1:]
    i = 0
    while i < len(args):
        if args[i] == '--target':
            targets.append(parse_kv(args[i + 1])); i += 2
        elif args[i] == '--control':
            controls.append(parse_kv(args[i + 1])); i += 2
        else:
            sys.exit(__doc__)
    if not targets and not controls:
        sys.exit(__doc__)

    rng = random.Random(42)
    n_out = 0

    for tag, path in targets:
        for rec, seq in read_fasta(path):
            rec = clean(rec)
            acgt = mask(seq)
            print(f'>{tag}_{rec}\n{wrap(acgt)}')
            print(f'>CTRL_{tag}_{rec}\n{wrap(shuffle(acgt, rng))}')
            n_out += 2
            print(f"target {tag}_{rec}: {len(acgt)} bp (+shuffled control)", file=sys.stderr)

    for tag, path in controls:
        # Cap control records per organism: background estimation needs only a
        # sample of positions, and jsonl output size scales linearly with total
        # query positions. 2x100kb per organism is far more positions than the
        # ~8% FP background estimate requires.
        kept = 0
        for rec, seq in read_fasta(path):
            if kept >= 2:
                break
            rec = clean(rec)
            acgt = mask(seq)
            if len(acgt) > CONTROL_LEN:
                acgt = acgt[:CONTROL_LEN]
                note = f"truncated to {CONTROL_LEN}"
            else:
                note = "full length"
            if len(acgt) < 1000:
                # tiny contigs contribute ~nothing to a background estimate
                print(f"control {tag}_{rec}: skipped ({len(acgt)} bp < 1000)", file=sys.stderr)
                continue
            print(f'>{tag}_{rec}\n{wrap(acgt)}')
            n_out += 1
            kept += 1
            print(f"control {tag}_{rec}: {len(acgt)} bp ({note})", file=sys.stderr)

    print(f"wrote {n_out} records", file=sys.stderr)


if __name__ == '__main__':
    main()
