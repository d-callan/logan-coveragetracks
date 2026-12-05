# Query panel

`queries.fa` at the repo root is generated — do not hand-edit. Regenerate with:

```bash
python3 bin/make_queries.py \
  --target pf=refs/pf3d7_targets.fa \
  --control yeast=refs/GCF_000146045.2_R64.fna \
  --control ecoli=refs/GCF_000005845.2_ASM584v2.fna \
  --control phix=refs/GCF_000819615.1_ViralProj14015.fna \
  > queries.fa
```

## Records

| record | what | length | role |
|---|---|---|---|
| `pf_k13` | PF3D7_1343700 (Kelch13), NC_004331.3:1724600-1727877, minus strand, transcription orientation | 3,278 | easy target — well-studied single-copy gene |
| `pf_var_cluster_chr7` | NC_004328.3:511950-597733, 7 var/PfEMP1 genes | 85,784 | hard target — repetitive subtelomeric var cluster |
| `CTRL_pf_k13` | mononucleotide shuffle of pf_k13 | 3,278 | AT-matched background |
| `CTRL_pf_var_cluster_chr7` | mononucleotide shuffle of var cluster | 85,784 | AT-matched background |
| `yeast_NC_001133_9`, `yeast_NC_001134_8` | S. cerevisiae S288C chr I + II, truncated to 100kb | 100,000 x2 | organismal negative control |
| `ecoli_NC_000913_3` | E. coli K-12 MG1655, first 100kb | 100,000 | organismal negative control |
| `phix_NC_001422_1` | phiX174 complete genome | 5,386 | negative control AND contamination probe — phiX is the standard Illumina spike-in, so nonzero signal measures real contamination, not just noise |

Total: 8 records, 483,510 bp.

## Target selection provenance

k13 coordinates resolved from the GFF of GCF_000002765.6 (Pf3D7) by locus tag.
The var region was chosen by scanning all 65 PfEMP1-annotated genes (product
annotation lives on mRNA lines, not gene lines — a scan of gene lines alone
finds only VAR2CSA) for the densest 150kb window: 7 var genes over 86kb in the
chr7 subtelomere. Extraction details in `refs/pf3d7_targets.provenance.json`.

## Controls rationale

- Shuffled controls preserve exact mononucleotide composition but destroy all
  k-mer structure for k>=2. Pf3D7 is ~80% AT, so AT-matched controls are
  mandatory: random sequence already hits ~8% of bloom cells on INV_10 at
  k=25 (measured 2026-12-04), and the AT-rich background may differ.
- Control organism records are capped at 2 per fasta and truncated to 100kb.
  Background estimation needs positions, not breadth; output size scales
  linearly with total query positions.
- Shuffle seed fixed at 42 — panel is exactly reproducible.

## Known limitations

- Shuffles do not preserve dinucleotide composition (documented approximation;
  composition dominates bloom-FP background).
- Control truncation takes the FIRST 100kb of each record, not a random slice.
  For background estimation any slice is equally valid, but edge effects near
  contig starts (e.g. low-complexity subtelomeric sequence in yeast chr I)
  are possible. If the yeast background looks anomalous, this is the first
  thing to check.
