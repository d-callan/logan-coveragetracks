# lexicmap-plasmo — provenance

Copied 2026-12-09 from `brc-tools/data/lexicmap_pf8_chr5/` (experiment run Aug 2026)
for side-by-side comparison with kmindex breadth tracks in this repo.

## What this is

LexicMap alignment results for *P. falciparum* 3D7 chromosome 5 (NC_004325.2)
searched against a LexicMap sequence index. Outputs were converted to UCSC
track formats with the `lexicmap-to-ucsc` library (in brc-tools repo).

## Index composition (important — NOT the same samples as our kmindex indexes)

Per the original experiment, the LexicMap index was built from these Logan
sample sets, via Galaxy history https://usegalaxy.org/u/d-callan/h/lexic-pfal-annot:

- OtherTranscriptomic
- SinglecellRNA
- OtherMetatranscriptomic
- HumanTranscriptomic
- HumanMetatranscriptomic

Note: no invertebrate-specific transcriptomic bin. Overlap with the kmindex
TRANSCRIPTOMIC_INV / TRANSCRIPTOMIC_VRL sample populations is unknown —
cross-method comparisons must treat index-content differences as a confound,
not assume shared samples.

## Files

- `rs_full.bed` (472MB) — 7,274,659 HSP rows, BED6; name field is
  `SRR_accession|contig|hspN`, score is capped bitscore. 1,767,451 unique SRRs.
  HSP lengths: median 182bp, max 6,011bp (long HSPs imply assembled-length
  subject sequences in the index, not raw reads).
- `rs_full_top50k.bed` — top 50k HSPs by score, tractable subset for quick looks.
- `rs_full.bedGraph` / `.track.txt` — HSP density per 1kb window.
- `chr5_annot.bed` / `.bedGraph` — annotation-filtered hits (exact filter
  criteria not yet documented; check brc-tools history before interpreting).
- `chr5_maxbits.bed` / `.bedGraph` — max-bitscore-filtered hits.
- `chr5_first_10k_bases.fasta`, `chr5_75k-81k_bases.fasta` — small query
  subsequences used in early smoke tests.

## Transformations applied

LexicMap TSV output → BED6 + bedGraph via `lexicmap-to-ucsc` (bitscore capped
at 1000 for BED score field per UCSC spec). No other filtering applied to
`rs_full` files. Query sequence: chr5 of the same RefSeq assembly used in this
repo's breadth tracks (NC_004325.2) — coordinates are directly comparable.
