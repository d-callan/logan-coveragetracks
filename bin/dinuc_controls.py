#!/usr/bin/env python3
"""dinuc_controls.py — dinucleotide-preserving shuffled controls.

Motivation (measured, not theoretical): the mononucleotide shuffles in the
original panel can mislead at the ~1k-samples scale — E. coli showed a +1.1k
phantom shift against CTRL_pf_var while yeast showed +0.1k (see
docs/first-interpretation.md). Mononucleotide shuffling destroys dinucleotide
composition, which for AT-rich Plasmodium sequence means the control's k-mer
ensemble is compositionally wrong. This script generates controls preserving
EXACT dinucleotide counts.

Algorithm: greedy Eulerian-ish walk with restart rejection sampling.
Build the dinucleotide multiset of the original sequence as a directed
multigraph over {A,C,G,T}, then walk random unused edges from the original
start base. If the walk dead-ends before consuming all edges, restart with
a fresh random state. This preserves dinucleotide counts exactly by
construction (every edge used exactly once); it is the standard practical
approximation to Altschul-Erickson — NOT a uniform sample over all
dinucleotide-preserving strings, but composition control is what matters
here, not uniformity proofs. Documented honestly; do not overclaim.

Usage:
  python3 bin/dinuc_controls.py queries.fa > queries_dinuc.fa

Emits DCTRL_<name> records for the two pf targets (k13, var cluster).
Seed 42 throughout for reproducibility.
"""
import sys
import random
from collections import defaultdict

K_SEED = 42
TARGETS = ['pf_k13', 'pf_var_cluster_chr7']


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            if name:
                seqs[name] = ''.join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line)
    if name:
        seqs[name] = ''.join(buf)
    return seqs


def dinuc_shuffle(seq, rng, max_restarts=200):
    edges = defaultdict(list)
    for a, b in zip(seq, seq[1:]):
        edges[a].append(b)
    total = len(seq) - 1
    start = seq[0]
    for _ in range(max_restarts):
        pool = {v: sorted(e) for v, e in edges.items()}
        for v in pool:
            rng.shuffle(pool[v])
        out = [start]
        cur = start
        ok = True
        for _ in range(total):
            if not pool.get(cur):
                ok = False
                break
            nxt = pool[cur].pop()
            out.append(nxt)
            cur = nxt
        if ok:
            return ''.join(out)
    raise RuntimeError(f'no Eulerian walk found in {max_restarts} restarts — '
                       'sequence likely has fragmented dinucleotide graph')


def main():
    seqs = read_fasta(sys.argv[1])
    rng = random.Random(K_SEED)
    w = 60
    for t in TARGETS:
        if t not in seqs:
            print(f'warning: {t} not in input fasta', file=sys.stderr)
            continue
        sh = dinuc_shuffle(seqs[t], rng)
        print(f'>DCTRL_{t}')
        for i in range(0, len(sh), w):
            print(sh[i:i + w])


if __name__ == '__main__':
    main()
