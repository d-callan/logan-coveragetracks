#!/usr/bin/env python3
"""make_queries.py — build queries.fa for sumquery_array.slurm.

Contents:
  - pf3d7 chromosomes (from a user-supplied 3D7 fasta)
  - AT-matched random controls: for each chromosome, one shuffled-random
    sequence of the same length and the same dinucleotide-ish AT content
    (first-order: mono-nucleotide frequencies — documented approximation).
    These measure the bloom-FP + low-complexity background at k=25. Without
    them the track is uninterpretable: random sequence already hits ~8% of
    cells on INV_10 (measured 2026-12-04).
  - optional yeast control if provided (negative-control organism).

Usage:
  python3 make_queries.py pf3d7.fasta [yeast.fasta] > queries.fa
"""
import sys
import random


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


def at_matched_random(seq, rng):
    """Random sequence with identical mono-nucleotide composition (shuffled).

    Shuffling preserves exact base composition but destroys all k-mer
    structure for k>=2 — exactly what a background control should do.
    NOTE: does not preserve dinucleotide composition; a stricter control
    would use a 1st-order Markov sample. Documented approximation: for
    bloom-FP background estimation, composition is the dominant factor.
    """
    bases = list(seq)
    rng.shuffle(bases)
    return ''.join(bases)


def wrap(seq, width=60):
    return '\n'.join(seq[i:i+width] for i in range(0, len(seq), width))


def main():
    pf_path = sys.argv[1]
    yeast_path = sys.argv[2] if len(sys.argv) > 2 else None
    rng = random.Random(42)

    for name, seq in read_fasta(pf_path):
        acgt = ''.join(b if b in 'ACGT' else 'N' for b in seq)
        print(f'>{name}\n{wrap(acgt)}')
        ctrl = at_matched_random(acgt, rng)
        print(f'>CTRL_AT_{name}\n{wrap(ctrl)}')

    if yeast_path:
        for name, seq in read_fasta(yeast_path):
            acgt = ''.join(b if b in 'ACGT' else 'N' for b in seq)
            print(f'>YEAST_{name}\n{wrap(acgt)}')


if __name__ == '__main__':
    main()
