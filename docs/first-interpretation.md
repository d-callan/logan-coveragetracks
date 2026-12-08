# First interpretation: TRANSCRIPTOMIC_INV breadth tracks, 2026-12-05

Data: `tracks-vista/` (not committed — regenerate on Vista with
`aggregate_tracks.py`; this doc records the first analysis of that output).
8 query records x 34 shards, k=25, counts = per-position number of samples
whose bloom filter hits that k-mer, summed across all INV shards.

## Headline numbers

| record | mean | median | interpretation |
|---|---|---|---|
| CTRL_pf_k13 / CTRL_pf_var | ~46k / ~44k | ~42.5k | bloom-FP + composition background |
| ecoli / yeast | ~44k | ~43.5k / ~42.6k | at background — clean negatives |
| **pf_k13** | 55.0k | 45.7k | uniform excess ~+3k over ctrl at EVERY decile |
| **pf_var_cluster** | 47.9k | 43.7k | smaller uniform excess ~+1.3k, heavier tail |
| **phix** | 89.6k | 90.1k | ~+47k over background — massive uniform signal |

## Findings

1. **The background is composition-dominated and uniform.** Shuffled controls,
   yeast, and E. coli all sit at mean ~44k. If the INV bin has ~550k samples,
   that is consistent with the ~8%/cell FP rate measured on INV_10. Nothing
   biological is readable below ~44k per position.

2. **phiX is real, widespread contamination.** Uniform ~90k across the whole
   genome (tight distribution, p90 96k), ~47k samples above background. phiX is
   the Illumina spike-in — this is not noise, it is a direct measurement of how
   many transcriptomic samples carry visible phiX. It is also the pipeline's
   positive control: the end-to-end system detects biology.

3. **k13 has the exact signature of a true-positive population.** The
   per-decile shift vs its shuffled control is +2.7k to +3.1k across the 10th
   through 70th percentiles — a *uniform vertical shift*, which is what a
   constant population of true-positive samples does to every position at
   once. FP background varies per-position (it is k-mer-specific); true
   presence does not. Point estimate: **~3k samples in the INV bin carry
   detectable k13**. The 90th-percentile shift inflates (+12.7k) because the
   count distribution has a heavy right tail — a subset of positions is much
   broader, plausibly expression-driven coverage or copy-number-ish effects.
   Needs positional mapping onto the k13 exon structure next.

4. **The var cluster is elevated but ambiguous.** Uniform shift ~+1.3k — but
   E. coli, a true negative, shows a +1.1k "shift" against the same control
   (yeast is +0.1k). Composition mismatch between a sequence and its shuffle
   control costs order ~1k in these units. The var excess is therefore NOT
   yet distinguishable from compositional artifact. The dinucleotide-preserving
   shuffle limitation noted in queries/README.md is now a measured effect,
   not a theoretical one.

5. **Ceiling positions are 100% low-complexity artifacts.** Every position
   >200k in every real query (53 in k13, 325 in the var cluster, ~100 in
   yeast) is a homopolymer or dinucleotide-repeat k-mer ((AT)n, poly-T).
   Shuffled controls — same composition, runs destroyed — have ZERO such
   positions. These k-mers hit hundreds of thousands of samples because
   low-complexity sequence is ubiquitous in transcriptomic data (poly-A tails,
   AT-rich UTRs, simple repeats). They are uninformative for breadth and must
   be masked in any downstream analysis. Exact max coincidences across
   unrelated queries (270,783 in both pf_k13 and yeast chrII) are the same
   (AT)n k-mers hitting the same saturated sample set.

## Methodological consequences

- **Mask low-complexity k-mers** (<=3 distinct bases per 25-mer, or stricter)
  before any positional analysis. In AT-rich Plasmodium sequence this removes
  a large fraction of positions (k13: 944/3254), which is itself a caveat for
  AT-rich organisms at k=25.
- **Uniform-shift is the right first statistic**, not mean excess: mean is
  dominated by ceiling artifacts and tail positions.
- **The shuffle control needs upgrading to dinucleotide-preserving** for
  AT-rich targets before claims about var-family breadth. The E. coli offset
  shows the current control can mislead at the ~1k-samples scale.

## Open questions

- Positional structure of the k13 excess: exons vs introns, UTRs — does
  breadth track expression? Needs the GFF exon map overlaid on the track.
- Heavy tail at top positions: expression-level effect (high-expression
  samples?) or contamination of the bin with non-target species?
- Absolute sample counts: what fraction of the bin is ~3k samples? Needs the
  total sample count across the 34 shards (derivable from index metadata).
- phiX as a quantitative spike-in yardstick: since input phiX quantity is
  roughly controlled per library, its ~47k breadth may calibrate what
  "present at usable copy number" means in these units.

## Update: reproducible analysis script + k13 feature overlay

`bin/analyze_tracks.py` reproduces every number in this doc from raw tracks:
`python3 bin/analyze_tracks.py <tracks_dir> queries.fa <pf3d7_gff>` — writes
`analysis_report.json` into the tracks dir. Committed so collaborators can
verify rather than trust.

k13 feature overlay (single-exon gene; CDS = track positions 880-3060,
flanked by 5' and 3' UTRs; low-complexity positions masked):

| region | n unmasked | median shift vs ctrl |
|---|---|---|
| 5' UTR | 308 (572 masked!) | +2,696 |
| CDS | 1,939 (241 masked) | +2,740 |
| 3' UTR | 63 (131 masked!) | +1,240 |

**The CDS does not stand out from the UTRs.** The +2.7k-sample shift is
uniform across the whole locus — no exon/CDS enrichment. For a transcriptomic
bin, spliced-mRNA-driven signal should concentrate in the CDS (or at least the
exon, which here is the whole span) relative to UTRs only if UTRs were absent
from mature transcripts — they are not; UTRs are part of the mRNA. So uniform
coverage across UTR+CDS is still consistent with genuine full-length k13
transcripts. What it rules OUT is intronic/ncRNA contamination explaining the
shift — there is no intron here. It does NOT distinguish expression-driven
breadth from presence-absence: the shift magnitude is roughly constant per
position, suggesting the ~3k positive samples mostly cover the whole gene
(i.e. well-covered samples), rather than shallow partial coverage. The UTR
masking asymmetry is itself a finding: AT-rich UTRs are mostly invisible at
k=25 (5' UTR 65% masked, 3' UTR 68% masked vs CDS 11%).

## Validation update: per-shard backgrounds + normalization (shard_report.json)

`bin/shard_stats.py` run on Vista against the real index.json; report
committed at `shard_report.json` (reproduce:
`python3 bin/shard_stats.py logan_sums_work/TRANSCRIPTOMIC_INV/index.json track_query_out shard_report.json`).

**Total bin size: 277,844 samples across 34 shards.** Normalized headline numbers:

- k13 excess ~3k samples ≈ **1.1% of the bin** carries detectable k13
- phiX excess ~47k ≈ **17% of the bin** carries visible Illumina spike-in
- saturation ceiling 270,783 = **97.5% of all samples** — (AT)n k-mers are
  universal in transcriptomic data, final confirmation of the masking rule

**FP structure is regular and predictable.** Per-shard FP fraction
(control median / shard sample count):

- small shards (n < ~1k): 0.06–0.09
- large shards (n > ~10k): tight plateau 0.13–0.15
- scaling follows bloom saturation (big shards pack more k-mers per bloom
  bit); no shard deviates anomalously from the size-dependent pattern
- INV_34's 0.500 is small-number noise (n=2 samples, one hit)
- pooled control medians sum to ~37k vs measured composite mean ~44k —
  internally consistent (median vs mean of heavy-tailed distribution)

Consequence: the noise floor is heterogeneous across shards but in a
predictable, size-dependent way. Small shards (INV_2–9, totaling ~150
samples) are nearly noise-free — several have literally zero background —
but contribute negligibly to the composite. The k13 uniform decile shift
cannot be FP structure: FP noise is per-position heavy-tailed, not a
constant offset.

## Validation complete: exactness + per-sample truth (2026-12-05 pm)

`bin/validate_exactness.sh` on two shards, real k13 sequence, 3254 positions each:

- **EXACTNESS PASS 3254/3254 on both INV_10 (118 samples) and INV_20 (12,008
  samples)** — sum-query counts identical to classical query sample counts at
  every position, including high-count positions. The sum machinery is
  bit-exact end to end; the earlier random10k test was only the trivial case.
- Timing data point: classical query of 12,008 samples / 3,254 k-mers = 16s.

`bin/per_sample_coverage.py` (union is useless — saturates trivially; per-sample
positional coverage is the discriminating metric):

- **INV_10**: unimodal FP-like distribution (median 0.089 ≈ shard FP fraction),
  zero samples above 0.5, max 0.187. Consistent with zero true positives —
  unremarkable at 118 samples × ~1% prevalence.
- **INV_20**: FP hump centered ~0.18 with occupancy-driven tail to ~0.35, then
  a GAP, then **7 samples at coverage 0.52–0.63, all in one accession series
  ERR7222xxx**. `bin/organism_lookup.py` resolves all 7 to **Plasmodium
  falciparum, single study PRJEB48349** (committed: organism_report_INV20.tsv).
  Bloom noise cannot produce organism-and-study-coherent clustering —
  the pipeline detects real biology, full stop.

**Quantitative reinterpretation required.** 7/12,008 strong positives in INV_20
is ~0.06%, NOT the ~1.1% a naive reading of the track-level +3k uniform shift
predicted. Resolution: the track integrates over ALL samples, including
low-breadth positives — a sample carrying plasmodium at low transcript coverage
elevates every position slightly and consistently but can never be called at
per-sample level against the FP hump. The +3k shift is therefore best read as
**aggregate plasmodium presence including weak/low-coverage samples**, while
per-sample validation can only confirm the strong tail. The two measurements
are consistent but answer different questions; both are now documented.

Also: true-positive coverage is 0.52–0.63, not ~1.0 — RNA-seq breadth is
depth-limited even in genuinely positive samples. Any future thresholding
must not assume full coverage.

## Dinucleotide-control verdict + timing cost model (2026-12-05 eve)

**Composition control (bin/dinuc_controls.py, exact dinucleotide preservation
verified; tracks in tracks-dinuc-vista/, array job 1195493):**

| comparison | mono-ctrl median shift | dinuc-ctrl median shift |
|---|---|---|
| pf_k13 − ctrl | +3174 | +3400 |
| pf_var − ctrl | +1310 | +1292 |

Both shifts SURVIVE dinucleotide-composition control almost unchanged.
The dinucleotide artifact hypothesis is rejected for these targets — the
elevated breadth is not a compositional artifact of mononucleotide shuffling.
Caveat retained: positional heterogeneity is huge (deciles span negative to
large positive in all comparisons; frac_positive ~0.56-0.61) — the median
shift is a real but aggregate-level statement, and per-position sign flips
mean large regions of the var cluster are at/below background. The E. coli
phantom remains explained differently: that was target/control composition
MISMATCH (GC-rich target vs AT-rich control), a distinct failure mode from
shuffle-method artifacts.

**Timing scaling (timing_report.txt, INV_20, seed-fixed random queries):**
4 Mbp = 2.0s, 100 Mbp = 21.0s, ratio 10.4x (not the 25x of pure compute-linear).
Decomposition: fixed disk floor ~1-2s + linear compute ~0.20 s/Mbp/shard —
matches the collaborator's 0.18 s/Mbp estimate almost exactly. Implications:
- long queries amortize the disk pass; per-Mbp cost drops with length
- genome-scale cost is predictable: ~10 min/shard for a 3 Gbp query,
  ~5-6 core-hours across all 34 shards — cheap
- the REAL constraint at genome scale is output size: 4 bytes/position means
  ~12 GB per 3 Gbp record. Aggregation and storage, not compute, bound
  study design. Downsampled or windowed output schemas worth considering
  before scaling up.

## CRITICAL interpretive context: the bin is TRANSCRIPTOMIC_INV (invertebrate)

Added after the panel run aggregated (2026-12-06). All panel results must be
read through this lens:

- invertebrate transcriptomes are exactly where vector-stage parasite RNA
  belongs: plasmodium elevation is biologically PREDICTED for this bin
  (mosquito transmission stage), not merely validation-consistent
- Brugia ditto (mosquito vector); bimodal scaffold means now have multiple
  candidate explanations incl. Wolbachia endosymbiont contigs in the assembly
- M. tuberculosis at the FP floor = correct negative (vertebrate-specific,
  no invertebrate stage) — an accidental but useful in-panel negative control
- SARS-CoV-2 at floor is UNINFORMATIVE from this bin — wrong sample universe
  regardless of poly-A status; dedicated viral or vertebrate bins are where
  viral queries belong. Do not cite it as either a positive or negative result
- bacteria generically: poly-A selection in most RNA-seq biases against
  non-polyadenylated transcripts even where bacteria ARE present

## PANEL POSITIONAL ANALYSIS (2026-12-07) — three artifact classes + one negative result

Analysis of the synced tracks-panel-vista (220/220 records, byte-verified vs
Vista aggregation stats). Raw counts, FP floor ~44k.

### ARTIFACT 1: N-run plateaus (assembly gaps)
Positions inside N-runs report CONSTANT near-ceiling values (e.g. 265,283
identical at every position across a 258kb N-run in aspergillus chr7
NC_007197 446k-705k). N-containing k-mers cannot match anything real, so
this is a kmindex positional-reporting artifact, not signal. Mean at N
positions: 265k; mean at real sequence: 43k. The chr7 "elevation" noted in
the aggregate stats is ENTIRELY this artifact — no biology. Any consumer
(UCSC viewer, omniphyl) must treat N-run plateaus as missing data. The
flanks ramp up over ~25bp before the run start, consistent with k-mer
overlap of the boundary, which IS mechanistically expected — positions
within k of an N produce no valid k-mer and the handling of those positions
is what manufactures the plateau.

### ARTIFACT 2: low-complexity spikes
Brugia small-scaffold elevation (71/196 scaffolds >50k mean) is driven by
AT-rich simple-repeat k-mers (e.g. TTATTTATTTATTTATTTATTTACT, 0-8% GC),
NOT by Wolbachia or biology. Hot positions are spiky (median stays ~46k
while p90 hits 130k). These are the same low-complexity ceiling positions
identified in validation. Cross-scaffold 25-mer sharing is mostly absent
(0 shared between top two scaffolds) — not mobile-element driven.

### NEGATIVE RESULT: plasmodium elevation is NOT exon-structure
The headline test for the omniphyl use case: CDS vs intergenic means
(NCBI GFF, 13,773 CDS). Genome-wide CDS/intergenic ratio = 0.90 — the
elevation is slightly INTERGENIC-biased. Several chromosomes show ratios
0.77-0.79. Plasmodium intergenic sequence is extremely AT-rich, and AT-rich
k-mers hit the bloom filter more often compositionally. Therefore the
genome-wide ~20% elevation is (at least mostly) COMPOSITIONAL FP BIAS,
not transcriptional evidence. The k13 validation remains valid because it
compared target vs dinucleotide-matched controls at the SAME loci;
raw per-position track values cannot be interpreted across positions
with different composition without a matched-control correction.

### implications for consumers
- raw tracks are honest measurements but NOT position-comparable evidence:
  a high value at an AT-rich intergenic position means less than the same
  value in a balanced-composition CDS
- for omniphyl evidence use, the correction path is per-position
  dinucleotide-matched control subtraction (machinery exists:
  bin/dinuc_controls.py) or explicit composition-stratified calibration
- N-runs must be masked before any downstream consumption

## COMPOSITION-CALIBRATION FEASIBILITY (experiment 2 pilot, 2026-12-07)

Tested whether bloom-FP counts are predictable from kmer composition,
mtb (correct-negative, pure FP) vs plasmodium chr NC_004331.3.

mtb: no composition dependence (GC bins 0.2-1.0 all mean ~43k,
dinuc-entropy bins all ~43k, correlations ~0). BUT mtb is compositionally
narrow (GC-rich, few extreme-AT kmers) so the extreme regime is unsampled.

plasmodium (wide composition range, kmer-AT p10..p90 = 0.68..0.96):
count is STRONGLY AT-dependent — mean rises 46k (AT 0.5-0.8) to 56k
(AT 0.9-0.95) to 94k (AT 0.95+), Pearson r = 0.344. The bloom FP rate is
composition-dependent exactly as hypothesized, in the AT-extreme regime.

KEY: CDS/intergenic ratio WITHIN composition bins collapses to ~1.0
(1.01/1.00/0.99/0.95 across AT bins 0.6-1.0). The apparent intergenic
"elevation" from the raw ratio 0.90 is fully explained by intergenic DNA
being more AT-extreme, not by absence of transcription evidence in CDS.
Implication either way: raw counts measure composition-driven FP rate;
any transcription signal must be detected as excess over a
composition-matched expectation — EITHER dinuc-shuffle controls (exp 1)
OR a composition calibration model (exp 2). Both experiments now justified.
Caveat for exp 2: the calibration curve must be estimated organism-agnostic
(same kmer -> same FP rate regardless of source genome), testable by
comparing cross-organism counts for identical/similar kmers.

## GENE-LEVEL RESIDUALS: proof of concept + a sensitivity boundary (2026-12-07)

Correct detection unit is the gene, not the position. Per-position FP-noise
std ~190 counts (binomial across 277k samples) vs real signal of +1 count per
positive sample — invisible per-position unless hundreds of samples positive.
Gene-mean over ~1kb divides noise by sqrt(L), making gene-level aggregation
the sensitivity-sound unit — and it is what omniphyl consumes anyway.

AT-bin calibrated residuals aggregated over 2,916 plasmodium genes >=200bp:
distribution p5=-4,248 / p50=+217 / p95=+6,297, std 3,422 — roughly symmetric
heavy tails, mostly noise + calibration error at this stage.

TOP of tail is biologically correct: 3 of top 4 genes are ribosomal RNA
(MAL5_18S +18.4k, MAL5_28S +18.4k, 28S rRNA +13.5k; gene526/PFC0605w +26.6k).
rRNA dominates transcriptomes even in poly-A-selected libraries (it's the
classic contamination species) — exactly what invertebrate samples carrying
plasmodium should show. Method validated at gene resolution.

SENSITIVITY BOUNDARY: non-rRNA top genes sit at +13k..+18k residual, which
under the binomial noise model implies ~13k-18k positive samples per position
(~5-6% of the entire bin). That is implausibly high for plasmodium-specific
transcription and suggests residual compositional inflation even after AT
calibration (AT-fraction is a coarse descriptor; dinucleotide identity matters
beyond AT sum) OR cross-reactive conserved sequence. The dinuc-matched control
experiment (exp 1) is the arbiter: it captures ALL composition effects exactly,
not just AT fraction. Until then, quantitative residual values are upper bounds.

## EXPERIMENT 1 vs 2: dinuc subtraction lands, rRNA confirmed by convergent evidence (2026-12-07)

Panel-scale exact-dinucleotide control tracks queried/aggregated on Vista
(220/220 records, 34/34 shards; array wall time ~4 min — 0.2s/Mbp/shard timing
model confirmed). Per-position subtraction + gene-level z-scoring implemented in
bin/compare_target_control.py (validated on synthetic injection: planted genes
z~32 vs noise z<0.2).

CRITICAL CONFOUND FOUND: diff = target - control is positive chromosome-wide
(null_mean +7.3k in plasmodium). Cause: the dinuc shuffle preserves dinucleotide
counts globally but HOMOGENIZES composition locally — destroying the real
genome's AT-rich tracts. Since bloom FP rate is super-linear in local AT content
(46k at moderate AT vs 94k at extreme AT), concentrating AT in tracts raises the
genome-wide mean count. Target > control genome-wide even with zero biology.
Consequence: RAW diff values and z-scores are compositionally confounded per
gene — genes more AT-rich than their chromosome inherit positive artifactual
diff; genes LESS AT-rich (like rRNA, AT 0.63-0.72 vs chr ~0.80) are artifactually
SUPPRESSED.

Composition-adjusted frame (regress diff on gene-vs-chromosome AT deviation,
slope +72.7k counts/unit AT, R2=0.311 — the homogenization artifact is real and
large): residuals are the meaningful evidence metric.

RESULT — convergent evidence for real plasmodium transcription signal:
1. rRNA genes overcome their compositional headwind: MAL5_28S resid_z +5.09,
   MAL5_18S +4.45, 28S rRNA +3.43 — the strongest cluster of positive residuals,
   exactly the a-priori expected biology (rRNA dominates transcriptomes even in
   poly-A libraries). MAL7 copies weaker/mixed — AT-context differs.
2. Top non-rRNA candidates persist after composition adjustment: PFC0605w
   (+30.7k resid, top in BOTH experiments), PFI1155w, MAL8P1.52, PFD0485w.
3. R2=0.311 means 31% of gene-level diff variance is composition alone;
   residuals after linear AT correction are upper bounds — local homopolymer
   structure is not captured by AT deviation, so non-rRNA outliers remain
   candidates, not confirmations. The rRNA result is stronger because the
   compositional artifact works AGAINST it.

Brugia control reproduction: small-scaffold controls regenerate the elevation
(control means ~44-52k matching target) — small scaffolds are compositionally
uniform, shuffle preserves their oddity, elevation confirmed compositional.

Bottom line for omniphyl: gene-level composition-adjusted residuals from
target-minus-dinuc-control are the evidence metric. rRNA validates the method.
The candidate list (PFC0605w et al.) is the deliverable for biological follow-up.

## 2026-12-07 — Windowed dinuc controls + low-complexity masking: the correction pipeline converges

### Windowed shuffle (W=100) replaces whole-contig shuffle

The whole-contig dinuc shuffle homogenized local composition (exp1 confound).
`bin/dinuc_shuffle.c` now shuffles within non-overlapping fixed windows; W=100
was chosen empirically, not arbitrarily:

- estimated within-window FP bias drops monotonically with smaller windows
  (+3.3k contig → +2.1k W=500 → +1.4k W=100 → +0.9k W=50, plasmodium chr13,
  using the empirical FP-vs-AT curve)
- exact 25-mer positional retention must be ~zero or the control reproduces
  (and thus cancels) real biological signal: W=50 showed retention 4e-4 —
  rejected. W=100 is the smallest tested window with retention exactly 0.
- per-window dinuc preservation verified exact (29,252/29,252 windows on chr13).

### What the Vista run showed (panelwdinuc, 34/34 shards)

1. **The genomewide offset barely moved**: median gene null_mean +6,660
   windowed vs +7,300 whole-contig. The homogenization confound is real but
   small; most of the offset is NOT artifact — the leading interpretation is
   real genomewide low-level k-mer presence (pervasive transcription / real
   sequences matching reads at low levels everywhere, while shuffled k-mers
   match nothing). Because the empirical null centers by construction, this
   offset does not bias the ranking — but it means target-minus-control is
   NOT a zero-centered quantity and should never be interpreted as absolute
   transcription levels.
2. **Ranking improved in the right direction even before masking**: 28S rRNA
   and MAL5_28S entered the top 10 in raw subtraction (previously they only
   surfaced after ad-hoc AT regression).

### Low-complexity masking — the artifact class no shuffle can fix

Most early top hits carried 24–57bp homopolymer runs. Mechanism identified:
transcriptomic indexes are full of poly-A tails, so any genomic position whose
25-mer is dominated by one base matches tail-derived reads — correct data,
wrong biological source, not gene-specific evidence. No dinuc-preserving
shuffle can control this because the control itself doesn't reproduce poly-A
matching (its k-mers are artificial).

Fix implemented in compare_target_control.py (--fasta): mask positions whose
25-mer has >80% single-base content, in genes AND null windows identically.
Threshold rationale: pure-A tail k-mers are the extreme; 0.8 catches runs with
a couple mismatches while masking a median 0.9% of gene positions (p95 5%) —
surgical. Documented per project convention as a deliberate, arbitrary-but-
justified threshold.

### Result: biologically coherent ranking with zero organism-specific correction

- ranks 2,3,4 = MAL5_28S (z=5.4), 28S rRNA (z=4.2), MAL5_18S (z=4.1) — the
  most abundant transcripts in any cell, exactly what should dominate a
  transcription-evidence metric
- convergent candidates strengthen: PFI1155w z=6.5 rank 1, PFC0605w z=3.8
  rank 6 — both with masked fraction ≤5%, so their signal is not
  low-complexity-driven
- homopolymer-burdened artifacts properly demoted: PF07_0039 → rank 407,
  PFD0300w → 150, MAL8P1.52 → 56

### Status of the correction stack (all organism-agnostic, all index-agnostic)

1. dinuc-preserving windowed shuffle control (W=100)
2. low-complexity k-mer masking before aggregation
3. gene-level mean diff vs length-matched tiled-window empirical null

Remaining caveats before this is a product:
- single shuffle realization — no estimate of shuffle-to-shuffle variance
- empirical null tiles from coordinate zero; a gene can overlap its own null
  window; positional autocorrelation unmodeled
- z-scores are not calibrated p-values
- everything validated on ONE index (TRANSCRIPTOMIC_INV) and mostly ONE
  organism — cross-index and GC-rich-organism tests still required

## 2026-12-07 (cont.) — Cross-organism validation within the panel

Same pipeline, zero parameter changes, four organisms of wildly different
base composition (all in TRANSCRIPTOMIC_INV):

| organism | composition | median null_mean | median z | positive control |
|---|---|---|---|---|
| plasmodium | very AT-rich | +4,577 | -0.24 | 28S/18S rRNA at ranks 2-4 (z 4-5) |
| brugia | AT-rich | +693 | -0.13 | rRNA ABSENT (see below) |
| aspergillus | balanced | +39 | -0.07 | rRNA 15x enriched (18% at z>2 vs 1.2% bg, top z=26); act1 (actin) z=13 |
| mycobacterium | GC-rich | +47 | -0.04 | rrs/rrl = ranks 1-2 at z=41/24, next gene z=2.5 — total separation |

Reads:
1. **The offset is composition-driven and the empirical null absorbs it
   without tuning**: null_mean spans +4.5k → +39 across organisms while
   median z stays near zero everywhere. The statistic is self-calibrating
   per organism — exactly what a generalizable method requires.
2. **GC-rich organisms are the easy case**: near-zero offset, tiny false-
   positive inflation, and rRNA dominates by an order of magnitude.
3. **The AT-rich confound is mostly an AT problem**, not a uniform bloom
   artifact — consistent with the FP-vs-AT curve measured in exp1.
4. **rRNA is not a universal positive control**: brugia shows strong gene-
   level sensitivity (top z=24 across real genes) yet near-zero rRNA signal
   (median z +0.08). Likely library-prep reality — most RNA-seq in the index
   is poly-A-selected or rRNA-depleted, and whether rRNA fragments appear
   varies by organism/sample. Validation metrics must therefore use
   organism-appropriate positive controls, not assume rRNA everywhere.
5. Caveat: these are different organisms in ONE index. Cross-index
   transfer is still untested.
