#!/usr/bin/env python3
"""plasmo_corrected_tracks.py — build UCSC tracks for plasmodium, several
correction variants side by side, for visual assessment.

Variants emitted per index (INV, VRL):
  raw         — target counts as-is (FP floor visible, ~44k in INV)
  diff        — target - control, floats, negatives KEPT. Negatives are real
                output of the correction (control noise exceeding target) and
                hiding them would misrepresent what the pipeline produces.
  diff_masked — diff with low-complexity positions zeroed (same mask as
                compare_target_control.py: 25-mers >80% single-base), so the
                viewer can distinguish residual structure from known artifacts.

Rationale for floats + no floor-subtraction beyond the control: we are trying
to SEE what the correction produces, warts included. Do not pre-digest.

Compression: values rounded to integer for raw/diff (count-scale values,
sub-integer noise is meaningless at FP-floor magnitudes); run-length merge.

Usage:
  python3 bin/plasmo_corrected_tracks.py outdir

Writes one bedGraph per variant+index, a .sizes file, and bigWigs via
bin/ucsc/bedGraphToBigWig if present.
"""
import sys
import os
import glob
import subprocess
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_target_control import load_tracks, lc_mask, load_fasta

ORG = 'protist_plasmodium'
FASTA = 'panel_genomes/queries_panel.fa'

INDEXES = {
    'INV': ('tracks-panel-vista', 'tracks-panelwdinuc-vista'),
    'VRL': ('tracks-panel-vrl-vista', 'tracks-panelwdinuc-vrl-vista'),
    'MTH': ('tracks-panel-mth', 'tracks-panelwdinuc-s2-mth'),
}


def write_compressed(fh, chrom, arr):
    arr = np.asarray(arr)
    change = np.flatnonzero(arr[1:] != arr[:-1]) + 1
    starts = np.concatenate([[0], change])
    ends = np.concatenate([change, [len(arr)]])
    vals = arr[starts]
    for s, e, v in zip(starts, ends, vals):
        fh.write(f'{chrom}\t{s}\t{e}\t{int(v)}\n')


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else 'tracks-ucsc-plasmo'
    os.makedirs(outdir, exist_ok=True)
    seqs = load_fasta(FASTA)

    # accession list from INV target meta names
    first_target = INDEXES['INV'][0]
    accs = []
    for npy in sorted(glob.glob(os.path.join(first_target, f'{ORG}*.npy'))):
        acc = os.path.basename(npy)[:-4].split('|', 1)[1]
        accs.append(acc)

    sizes = {}
    for idx, (td, cd) in INDEXES.items():
        target = load_tracks(td)
        control = load_tracks(cd, strip_prefix='DCTRL_')
        outs = {
            'raw': open(os.path.join(outdir, f'plasmo_{idx}_raw.bedgraph'), 'w'),
            'diff': open(os.path.join(outdir, f'plasmo_{idx}_diff.bedgraph'), 'w'),
            'diff_masked': open(os.path.join(outdir, f'plasmo_{idx}_diff_masked.bedgraph'), 'w'),
        }
        hdr = {
            'raw': f'track type=bedGraph name="plasmo {idx} raw" description="raw sample-hit counts, uncorrected (FP floor visible)" visibility=full',
            'diff': f'track type=bedGraph name="plasmo {idx} diff" description="target minus W100 dinuc control; negatives kept" visibility=full',
            'diff_masked': f'track type=bedGraph name="plasmo {idx} diff masked" description="diff with low-complexity 25mers zeroed" visibility=full',
        }
        for k, fh in outs.items():
            fh.write(hdr[k] + '\n')

        n_missing = 0
        for acc in accs:
            if acc not in target or acc not in control:
                n_missing += 1
                continue
            t = target[acc].astype(np.float64)
            c = control[acc].astype(np.float64)
            if len(t) != len(c):
                print(f'skip {acc}: length mismatch', file=sys.stderr)
                continue
            seqkey = next((k for k in seqs if k.endswith('|' + acc)), None)
            mask = lc_mask(seqs[seqkey]) if seqkey else None
            diff = t - c
            dm = diff.copy()
            if mask is not None:
                # lc_mask spans k-mer start positions: len(seq)-k+1, pad tail as unmasked
                full_mask = np.zeros(len(diff), dtype=bool)
                full_mask[:len(mask)] = mask
                dm[full_mask] = 0
            sizes[acc] = len(t)
            write_compressed(outs['raw'], acc, np.rint(t))
            write_compressed(outs['diff'], acc, np.rint(diff))
            write_compressed(outs['diff_masked'], acc, np.rint(dm))
        for fh in outs.values():
            fh.close()
        print(f'{idx}: {len(accs) - n_missing} records written', file=sys.stderr)

    with open(os.path.join(outdir, 'plasmo.sizes'), 'w') as fh:
        for acc in sorted(sizes):
            fh.write(f'{acc}\t{sizes[acc]}\n')

    b2bw = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ucsc', 'bedGraphToBigWig')
    if os.path.exists(b2bw):
        sizes_path = os.path.join(outdir, 'plasmo.sizes')
        for bg in sorted(glob.glob(os.path.join(outdir, '*.bedgraph'))):
            bw = bg[:-len('.bedgraph')] + '.bw'
            # bedGraphToBigWig requires sorted input AND a regular file —
            # it mmap's the input, so /dev/stdin pipes are rejected
            sorted_bg = bg + '.sorted'
            r = subprocess.run(
                f'grep -v ^track "{bg}" | sort -k1,1 -k2,2n > "{sorted_bg}" && '
                f'"{b2bw}" "{sorted_bg}" "{sizes_path}" "{bw}"',
                shell=True, capture_output=True, text=True)
            if r.returncode != 0:
                print(f'bigwig failed {bg}: {r.stderr[:300]}', file=sys.stderr)
            else:
                os.remove(sorted_bg)
                print(f'{bw}', file=sys.stderr)
    else:
        print('bedGraphToBigWig not found; convert manually', file=sys.stderr)


if __name__ == '__main__':
    main()
