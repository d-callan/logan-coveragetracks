# Query panel design — pf3d7 first pass

The track for a query sequence is only interpretable against a background
measurement: at k=25 a random 10kb sequence hits ~8% of position-sample
cells against INV_10 (measured 2026-12-04, two-way validated). Every target
sequence therefore ships with matched negative controls in the same FASTA.

## Targets

| name | rationale | source |
|---|---|---|
| `k13` | EASY target: single-copy, well-studied, unambiguous (PF3D7_1343700, kelch13). Expect clean signal — present in essentially all P. falciparum samples, absent elsewhere. | extracted from Pf3D7 reference |
| `var_region` / chromosome | HARD target: repetitive, multi-copy var gene cluster (or whole chromosome). Stress-tests interpretation where k-mers are shared across paralogs and copy number varies. | extracted from Pf3D7 reference |

## Negative controls (organismal)

| organism | accession | rationale |
|---|---|---|
| *S. cerevisiae* S288C | GCF_000146045.2 | eukaryote, moderate GC, common lab contaminant |
| *E. coli* K-12 MG1655 | GCF_000005845.2 | bacterial contaminant class |
| phiX174 | GCF_000819615.1 | viral + the standard Illumina spike-in — measures both FP noise and real contamination of INV samples |

## Matched random controls

`make_queries.py` emits one mononucleotide-shuffled control per target
sequence (exact same base composition, all k-mer structure for k>=2
destroyed). AT-matching matters: Pf3D7 is ~80% AT and a naive uniform-random
control would misestimate the bloom FP background for AT-rich sequence.

## Open design questions

- How many shuffled replicates per target? (one now; variance of the
  background estimate is itself a question)
- Extraction of k13 / var region coordinates: document exact coordinates
  and source release in the generated FASTA headers + provenance json.
