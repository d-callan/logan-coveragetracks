# Proposal: `window` query mode for kmindex — implementation plan

**Status:** draft for group discussion — 2026-12-17
**Companion docs:** `cooccur-mask-prototype-plan.md` (design), `proto_eval_all4.md` (results)

## 1. What the prototype showed

We emulated two proposed `kmindex` query semantics in Python over packed
per-k-mer presence matrices (TRANSCRIPTOMIC_HUMAN, 4 shards × ~131k samples,
*P. falciparum* 3D7 chr5 queries), then scored candidate tracks against
CDS/intergenic density, LexicMap coverage, and a decoy-control null.

**Verdict: GO** (all §5 criteria met on all 3 positive shards; flat on control):

| shard | best mode | rho(CDS excl-rRNA) | CDS/intergenic ratio | AUC |
|---|---|---:|---:|---:|
| `HUMAN_23_0` | `comb_m8` | +0.341 | 3.98× | 0.680 |
| `HUMAN_25_0` | `comb_m8` | +0.313 | 1.65× | 0.687 |
| `HUMAN_28_2` | `wand_m8` | +0.303 | 3.27× | 0.665 |
| `HUMAN_12` (control) | — | no GO candidates | flat | — |

Key empirical findings that shape the implementation:

- **`window_and` (`wand`) alone clears the bar** → the plan's preferred branch
  applies: implement **window min-count only**, fully reference-free, no
  marker-scout dependency for *detection* (see §3 for where scouting still
  matters — it becomes an efficiency tool, not a biological requirement).
- **Raw hit counts are noise**: `baseline_sum`, `msum_ge*` all show rho ≈ 0,
  ratio ≈ 1.0× — scattered single-k-mer Bloom false positives hit ~17% of
  sample cells per k-mer. Sustained coverage (`m` of `w` k-mers in a 200 bp
  window) collapses the FP floor (8 co-occurring FPs ≈ 0.17⁸ ≈ 10⁻⁶).
- **`m = 8` of 8 window k-mers (2/3 coverage) is the sweet spot**; `f1.0`
  (100% coverage) is too strict (misses diverged/low-depth real samples);
  `m ≤ 5` is too loose.
- **Enrichment is CDS-window-localized**: `combOUT` (out-of-CDS windows)
  goes to null at m8 — the discriminator is gene-model signal, not a generic
  "this sample is Pf-ish" bleed.
- Hit accessions are biologically real: verified malaria studies
  (PRJDB2573 dual host/parasite RNA-seq labeled *Homo sapiens* — cryptic Pf
  signal; PRJEB9611/22277/33557 *P. falciparum* studies). ~40-sample
  deep-coverage cohort with multi-locus support.

## 2. Proposed feature: `window` scoring mode

### Semantics

For a query FASTA of consecutive k-mers (`k = 25` today) grouped into
non-overlapping windows of `w` k-mers (default `w = 8`, i.e. a 200 bp window
at 25 bp stride): for each window `W` and sample `s`, emit

    covered(W, s) = 1  iff  |{ j ∈ W : k-mer j hits s }| ≥ m   (default m = 6..8)

The per-sample score for a record becomes **fraction of covered windows**
instead of fraction of hit k-mers. Optionally emit a sparse per-window record
`(window_id, sample bitset/count)` for track-building.

### Where it lives in the code

kmindex today computes per-k-mer hit bitvectors per sample and scores
`shared_kmers / total_query_kmers ≥ -r`. Window mode is a **post-aggregation
over the same query results** — the Bloom intersection machinery is untouched:

- **`app/kmindex/query2.cpp` is the natural host.** `query2` was built for
  batch querying across many sub-indexes, has byte-budgeted worker scheduling
  (`sem_guard`), a formatter layer (`make_formatter`), and a `--merge` branch
  already in flight. A `--window W --min-count M` option set plugs into the
  aggregator the same way `-r` does (`agg.output(..., o->sk_threshold)` call
  sites at `query.cpp:184/415`, `query2.cpp:418/445`).
- **Streaming aggregation, never materialize** the k-mer×sample matrix.
  Our `-r 0` prototype runs peaked ~225 GB because the current path
  materializes per-k-mer results before output. Window mode should accumulate
  `w` consecutive per-sample counts in a sliding buffer — O(w × n_samples)
  bytes (~8 × 131k ≈ 1 MB per shard), orders of magnitude smaller than the
  JSON path, and removes the FASTA-chunking workaround entirely.
- **Output**: a new formatter emitting `(query_window, sample_id, hit_count)`
  or a per-sample coverage fraction; roughly `n_windows × 1/8` the bytes of
  the current per-k-mer output. Sparse bitset form is enough to build UCSC
  tracks and the packed `.npz` bitmatrices downstream.

### CLI sketch

    kmindex query2 -i <index> -n <shard1,shard2,...|all> -q genome_grid25.fa \
        --window 8 --min-count 6 --format sparse -o out/

`--min-count` sweeps (m5–m8) stay a runtime knob — the prototype showed the
optimum sits near 2/3 coverage but is organism/index dependent.

## 3. Two-tier pipeline — scout is mandatory, and it's organism-agnostic

### The problem

Measured throughput: ~35–70 s per 1,000 k-mers per shard (raw kmindex work).
Whole-Pfal (~1.9 M query k-mers) ≈ **12–20 h per shard serial** → ~1.5–2.5 h
at ~10 parallel procs on one gg node → **~10–16 shard-passes/day/node**.
Extrapolating:

- Whole-Pfal × TRANSCRIPTOMIC_HUMAN (48 shards): ~3–4 days. Over budget.
- Whole-Pfal × all ~110 Logan indices: ~8–10k node-hours. Fleet job, not node job.
- Larger genomes (e.g. human, ~130× Pfal): hopeless without pruning.

**To deliver a <1 day answer per genome on one node, two tiers are required.**

### The generalized scout

The Pf prototype's marker scout (7 hand-picked marker loci at `-r 0.30`) was a
convenience — the general version needs **no organism-specific knowledge**:

    scout(reference, index) = window-query on a stride-thinned subsample
    of the reference's windows (~2–5% of k-mers)

Same code path, same parameters; the subsample either ranks shards by
covered-window density (count of samples exceeding a window-coverage
threshold) or simply returns per-shard pass counts. Cost ≈ 1–6 min/shard →
**the entire Logan shard fleet ranked in a few hours on one node**.

Full window query then runs on the top ~10–20% of shards → **fits in the
remaining ~day**. For organisms where a curated marker set is desired,
BUSCO-style single-copy orthologs are auto-derivable per clade — a recipe,
not bespoke biology. But the subsample scout requires none of that.

### Scout confidence & validation plan

The scout trades sensitivity for speed — honest accounting of where it loses
data:

- **Strong for cohort-scale signal.** Verified Pf samples are positive across
  many windows/loci (3–7-locus coverage, thousands of hits). Stride-thinned
  subsampling keeps every genomic region represented, so shards with
  hundreds–thousands of positive samples (our ge3 cohorts were ~1.4–3k) still
  rank clearly at 2–5% density.
- **Weak for tiny cohorts.** A shard holding only a handful of true positives
  may fall under ranking noise. The marker scout is more sensitive here
  (concentrates mass on diagnostic loci); for known targets, run both and take
  the union — both are minutes/shard.
- **Validation, in order of increasing cost:**
  1. *Offline power study on existing packed matrices* (near-free): subsample
     the chr5 grid rows of `_23_0/_25_0/_28_2/_12` at 1–20% densities, verify
     positive-shard recall and rank stability vs. cohort size — calibrates the
     default density before C++ ships.
  2. *Live agreement*: run scout mode on the 4 shards with known full-run
     results; rankings must match.
  3. *Guard-band promotion*: promote top-K plus everything within Nσ of the
     cutoff; borderline shards get a denser rescan, not a verdict.
  4. *Holdout audit (production)*: randomly send ~5–10% of scout-negative
     shards to full query forever — measures the true false-negative rate and
     drives adaptive density tuning.

### What "run" produces

Per (index, reference-genome) pair: a stored coverage artifact —
per-window × per-sample bitmatrix (our `.npz` format or equivalent) — from
which gene-model tracks, co-occurrence scores, and per-sample call sets are
derived downstream. **Batch-built once, reused; not re-scanned per question.**

## 4. Cost model (measured, TRANSCRIPTOMIC_HUMAN)

| workload | serial | 1 node (~10 procs) |
|---|---:|---:|
| scout (5% subsample), per shard | ~30–60 min | ~3–6 min |
| full window query, per shard (Pfal-scale) | ~12–20 h | ~1.5–2.5 h |
| chr5 probe × all ~110 indices | — | ~10–15 h total |
| whole-Pfal × top ~15% of shards | — | **~1 day** |
| whole-Pfal × all indices | — | weeks (fleet job) |

## 5. Rollout

1. **M1 — implement `--window/--min-count` in `query2`** + streaming window
   aggregator + sparse formatter. Acceptance: on chr5 grid25 query vs.
   `TRANSCRIPTOMIC_HUMAN_23_0`, per-sample covered-window counts agree with
   the prototype `.npz` analysis within FP tolerance.
2. **M2 — chr5 probe × all shards of TRANSCRIPTOMIC_HUMAN** on one node
   (~half day): global shard ranking, reproduces scout ordering, and recovers
   the verified malaria cohort.
3. **M3 — whole-Pfal, scout → selected shards** on one node: end-to-end
   <1 day demonstration.
4. **M4 — fleet scout across ~110 indices** → per-index positive list;
   productionize track-building for OmniPhyl/BRC evidence layers.

## 6. Open questions for the group

- **Window parameterization**: fixed `w = 8` (200 bp @ 25 bp stride) vs.
  configurable; how to handle `-z` findere s-mer queries inside windows.
- **Output contract**: sparse `(window, sample, count)` records vs. per-sample
  coverage fraction vs. both; what downstream track builder consumes.
  Biological stakes (target was originally *coverage tracks* as gene-model
  evidence):
  - *Aggregate coverage track* (count of covering samples per position):
    browser-native (bedGraph/bigWig), trivially mergeable across shards, and
    directly answers "is this exon ever transcribed?" — sufficient for
    annotation *existence* support. But it cannot express *transcript
    structure*: exon1+exon2 covered by the same sample (splice evidence) is
    indistinguishable from two different samples covering one each, and the
    cohort is unrecoverable (no cryptic-signal audits like the `Homo
    sapiens`-labeled malaria samples; no per-BioProject/label stratification;
    no per-sample FP nulls).
  - *Full window×sample matrix*: enables same-sample exon linkage (stronger
    gene-*model* evidence), cohort extraction, and FP auditing — at ~50 MB per
    shard (3,204 windows × 131k bits) it is cheap to store. Aggregate tracks
    are a trivial derivative (column sums); the matrix is not recoverable from
    tracks. Recommendation: emit sparse per-sample records, derive tracks
    downstream — note though our chr5 eval found exon-linkage signal weak at
    single-chromosome scale (2–22 samples at true-positive loci), so the
    linkage payoff should be re-checked at whole-genome scale before weighting
    it heavily.
- **`--sample-mask` kept in reserve**: `comb` (masked) marginally beat `wand`
  but wasn't required to pass; implement only if contaminants swamp `wand` on
  other organisms/index types.
- **Fleet parallelism boundary**: Slurm array over shards (today's model) vs.
  `kmindex-server` multi-tenant; orthogonal to the mode itself.
- **Memory model**: confirm streaming aggregator actually avoids the
  `query_result` materialization noted in `query2.cpp` comments (phase-2 peak
  = response data + positions + ratios + counts).

## 7. Rationale recap (for reviewers)

- **Why a new mode, not post-processing**: the FP-collapse math only works if
  min-count is applied *before* per-sample fraction scoring; replicating it
  outside kmindex means shipping 90× more data (per-k-mer fractions) — the
  225 GB OOM that forced FASTA chunking in the prototype.
- **Why `query2` not `query`**: multi-shard batch semantics + memory-aware
  scheduling already exist there; `query` stays for single-record
  interactive use.
- **Why reference-free matters**: no marker curation per organism → the same
  binary answers "which samples carry sequence from *any* submitted genome"
  for all 110 indices with zero per-organism config.
- **Why scout-first is non-negotiable**: it's the difference between a 1-day
  and a multi-week single-node answer; and the generalized (subsample) scout
  adds no organism-specific moving parts.
