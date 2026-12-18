# Status Update: Gene-Model Evidence Layer — LexicMap vs. Proposed kmindex Window Mode (2026-12-17)

> **Status: Second weekly update.** Builds on `early-status-2026-12-11.md` (last week's report, including its 2026-12-14 `TRANSCRIPTOMIC_HUMAN` addendum). This week we (a) built and evaluated the proposed `kmindex` window min-count semantics in Python against real packed query data, and (b) obtained observed `LexicMap` runtimes from a Galaxy history searching Logan contig indexes. The recommendation has shifted: **we now favor `LexicMap` on Logan contig indexes as the gene-model evidence and transcription-coverage product**, with the `kmindex` window proposal kept as a separate fallback (`kmindex-window-query-proposal.md`). All evaluation tables are generated artifacts (`proto_eval_all4.md`), not hand-computed.

---

## Executive summary

1. **The proposed `kmindex` window mode was prototyped and cleared its own go/no-go bar** — sustained window coverage (`m = 8` of 8 k-mers per 200 bp window) collapses the Bloom false-positive floor and produces genuine CDS enrichment on all three Pf-positive shards tested (rho +0.30..+0.34, AUC 0.66..0.69, CDS/intergenic 1.65–3.98×), with a flat control shard. That is real signal, not an artifact — but it is *modest* signal relative to what `LexicMap` already showed on the same chromosome (rho +0.446, ~2× enrichment, exon-resolved HSPs).
2. **`LexicMap` is directly usable as the gene-model/coverage product today** — it exists, it runs in Galaxy, and its output (per-sample HSPs with coordinates and bitscores) is exactly the kind of evidence gene-model support wants; coverage tracks are a trivial derivative. The `kmindex` window mode requires an upstream C++ feature, a scout→target pruning pipeline to be affordable at fleet scale, and is currently extrapolated — not measured — end to end.
3. **Observed `LexicMap` runtime is modest and bounded.** A Galaxy history (`usegalaxy.org/u/d-callan/h/lexic-pfal-annot`) searching a Pfal-scale genome against 10 Logan contig index groups *serially* completed the index passes in roughly 1–7 h total (tool elapsed; see §4 for the wall-clock caveat) on one 96-thread node. That compares favorably with the window mode's own measured prototype cost (~12–20 h *per kmindex shard* at Pfal scale before pruning) — though the index universes are different and this is **not** a controlled benchmark.
4. **Recommendation:** `LexicMap` over Logan contig indexes = the gene-model evidence / transcription-coverage layer; `kmindex` sum-query breadth = organism/depth screening (its demonstrated strength); `kmindex` window mode = documented fallback if the group prefers to stay in unitig k-mer space.

---

## 1. What changed since the last update (2026-12-11/14)

Two things ran on `TRANSCRIPTOMIC_HUMAN` this cycle, at different stages:

- **The full breadth run completed 2026-12-14** — all 48 shards, ~1,333,805 samples, ~87 TB, 5-organism panel + dinucleotide controls. It landed as a dated addendum in last week's doc (`early-status-2026-12-11.md` §6) rather than a standalone update, so for completeness: real organism-level presence is detected (Pf/Brugia `diff` ~10× the bacteria/fungi band), but there is **no CDS localization at any depth** (`rho(CDS) = −0.04`, CDS/intergenic `0.64×`) because the background is *structured* (AT-confounded + pervasive non-CDS k-mer sharing) — signal and noise scaled ~4× together. That result closed the "is it just a depth problem?" question.
- **The 48-shard marker scout completed 2026-12-16** — 7 Pf marker loci queried at `-r 0.30` across every `TRANSCRIPTOMIC_HUMAN` shard, ranking shards by samples hitting ≥3 markers (ge3). This is the this-week result that made the window-mode eval possible: it selected `_23_0` (ge3 = 2,971), `_25_0` (2,707), `_28_2` (1,397) as positive shards and `_12` (355 ge1, **zero** ge2) as control. Scout cost was minutes per shard — the same tier that becomes the mandatory pruning stage in the proposal's cost model.

Last week's update also left three open threads, all of which moved:

- **The last "rescuing idea" for kmindex breadth was tested properly.** The 2026-12-14 addendum ended by noting per-position breadth cannot separate "real but not gene-model" from gene-model signal — but suggested co-occurrence (sustained coverage in windows) as a fundamentally different discriminator. That idea was formalized in `cooccur-mask-prototype-plan.md` and evaluated end-to-end (`proto_eval_all4.md`); results in §2.
- **A second candidate evidence layer was costed for real.** `LexicMap` jobs against Logan contig indexes were run through Galaxy, giving observed (not extrapolated) runtimes for a whole-genome query; §3–§4.
- **The decision question narrowed.** It's no longer "can k-mer counting produce *any* locus signal" — it can, per §2 — it's "which layer gives gene-model-grade evidence per unit effort". §5 lays out the comparison.

---

## 2. Window-mode prototype results (`proto_eval_all4.md`)

**Setup.** Proposed semantics: for consecutive query k-mers grouped into 200 bp windows (8 k-mers at 25 bp stride), a sample "covers" a window iff ≥ `m` of its k-mers hit (`m` swept 4–8 + fraction variants). Emulated in Python over packed per-k-mer presence matrices from real `kmindex -r 0` queries of the Pfal chr5 grid/loci probes. Shards: three scout-selected Pf-positive `TRANSCRIPTOMIC_HUMAN` shards (`_23_0` 131k samples, `_25_0` 131k, `_28_2` 33k) plus control `_12` (1,001 samples, 355 ge1 marker hits, **zero** ge2).

**Scoreboard — best modes (full table in `proto_eval_all4.md`):**

| shard | best mode | rho(CDS, excl-rRNA) | CDS/intergenic | AUC(CDS80) |
|---|---|---:|---:|---:|
| `HUMAN_23_0` | `comb_m8` | +0.341 | 3.98× | 0.680 |
| `HUMAN_25_0` | `comb_m8` | +0.313 | 1.65× | 0.687 |
| `HUMAN_28_2` | `wand_m8` | +0.303 | 3.27× | 0.665 |
| `HUMAN_12` (control) | — | no GO candidates | flat | — |

**What it established:**

- **The signal is real Pf biology**, not a discriminator artifact: the control shard `_12` (no deep Pf cohort) produced zero GO candidates on every mode, and the hit accessions on positive shards are verified malaria studies (PRJDB2573 — dual RNA-seq of malaria patients *labeled Homo sapiens*, i.e. cryptic Pf signal; PRJEB9611/22277/33557), with a ~40-sample deep-coverage cohort showing multi-locus support.
- **FP collapse works as designed — and is confirmed by a query-level null:** dinucleotide-shuffled versions of the same queries run through the same shards (`_dctrl null` rows in `proto_eval_all4.md`) produce mean ≤0.4 covered windows per shard at `m8` — scattered single-k-mer Bloom hits (~17% per-cell FP rate) never co-occur 8-of-8 by chance. `m ≤ 5` too loose, `f1.0` (100%) too strict, `m = 7–8` is the sweet spot.
- **Enrichment is CDS-localized:** `combOUT` (out-of-CDS windows only) goes to null at m8.

**Honest limits (why this isn't a slam dunk):**

- Signal quality is **moderate**: rho ~0.30–0.34 and AUC ~0.66–0.69 are enrichment statistics, not gene-model-grade separations — compare `LexicMap`'s +0.446 / ~2× on the same chromosome *with* exon-level structure. The 3.98×/3.27× CDS:intergenic ratios are also inflated by near-zero intergenic means.
- **Exon-linkage (same-sample splice) signal is weak at chr5 scale** — 2–22 samples at true-positive loci; the per-sample matrix's headline biological advantage is unproven at whole-genome scale.
- **The artifact loci persist**: `PFA_0615w`/`PFA_0660w` (61% AT, flagged in last week's report as residual Bloom artifacts) still produce linkage counts indistinguishable from real genes on `HUMAN_25_0`/`_28_2` — window co-occurrence suppresses but does not eliminate the artifact class.

---

## 3. `LexicMap` on Logan contig indexes — evidence and observed runtime

**Evidence quality (carried from last week's chr5 comparison, still the reference):** `LexicMap` HSP density on chr5 correlates with CDS density at **rho +0.446**, ~2× CDS/intergenic enrichment, with sample-provenanced, bitscore-filterable alignments that surface canonical blood-stage genes (RESA, eba-181, lytB). Unlike window coverage, HSPs carry contiguity — they can place splice structure and distinguish a real transcript from a scattered k-mer co-occurrence.

**Observed runtime** (Galaxy history `bbd44e69cb8906b5b318e98cfc87528f`, LexicMap 0.9.0, whole-Pfal query, 96 threads per job log):

- 10 sequential searches over Logan contig index groups (Human/Other transcriptomic + metatranscriptomic, single-cell RNA — **different sample populations than the kmindex bins**) completed in roughly **1–7 h total** logged tool elapsed, with substantial per-index variance.
- **Caveat on the numbers:** these are per-index tool-elapsed times summed across a serial sequence of Galaxy jobs; job create-to-update wall-clock additionally includes queue and dispatch overhead and should not be quoted as pure compute. No matched kmindex run exists on the same index universe — this is a practical availability datapoint, not a benchmark.

---

## 4. Cost comparison — measured vs. extrapolated

| | `LexicMap` (observed) | `kmindex` window mode (extrapolated) |
|---|---|---|
| Implementation | exists, runs in Galaxy | **requires new C++ mode** (`query2 --window/--min-count` + streaming aggregator) |
| Pfal-scale query | ~1–7 h logged for 10 index passes | ~12–20 h **per shard** measured in prototype emulation; ~3–4 days for 48 HUMAN shards; ~8–10k node-hours fleet-wide |
| Pruning required | pick target index groups | **mandatory** scout pass over every shard before any full query |
| Output | per-sample HSPs + coords + bitscore → tracks trivially | window×sample coverage matrix → tracks by aggregation |
| Provenance | sample-level, chainable | sample-level, no contiguity |

**Reading the table honestly:** the window-mode costs are scale-math extrapolations from chunked prototype runs (the packed-matrix path, not a streaming C++ implementation — a real implementation would be faster and cheaper per byte, but the per-shard query work itself is measured). The `LexicMap` costs are observed but on a different index universe (assembled contigs vs. per-sample unitigs). The fair conclusion isn't "X is cheaper" — it's that **one option is a working product with bounded observed cost, and the other is an engineering program with extrapolated cost.**

---

## 5. Rationale for favoring `LexicMap` now

1. **Output fitness for the product.** Gene-model evidence wants alignments: per-sample HSPs with coordinates resolve exons, splice support, and transcript contiguity; a coverage track falls out by counting HSPs per position. Window coverage produces "some samples co-hit this 200 bp span" — real, useful *supporting* signal, but structurally weaker evidence, and its unique advantage (same-sample exon linkage) measured weak at chr5 scale.
2. **Signal quality on matched data.** On the same chr5 tiling, `LexicMap` (rho +0.446, ~2×) exceeds the window mode's best (rho ~0.31–0.34, 1.6–4.0× on noisy denominators) while also eliminating — not just suppressing — the AT-artifact loci class.
3. **Effort asymmetry.** `LexicMap` requires choosing index groups and running an existing tool. Window mode requires upstream kmindex changes, a mandatory two-tier scout→target pipeline to afford ~110 indexes, and carries unmeasured implementation risk (streaming aggregation, output contract, scout sensitivity calibration).
4. **Runtime evidence exists for one side.** `LexicMap` whole-genome × 10 index passes ≈ single-digit hours observed on one node; the window prototype's own measured per-shard cost is already hours before any fleet math.
5. **kmindex retains a demonstrated role:** sum-query breadth remains the cheap organism/depth screening layer (~10× Pf-vs-bacteria separation in `TRANSCRIPTOMIC_HUMAN`). 

---

## 6. Recommendation & fallback

- **Primary:** use `LexicMap` against Logan contig indexes for gene-model evidence and transcription-coverage tracks; derive UCSC-style coverage tracks from per-sample HSPs. Next concrete step: scale the Pfal run across the remaining contig index groups and produce a track-build prototype from the HSP output.
- **Screening layer:** keep `kmindex` sum-query breadth for organism/depth screening (does a target organism's signal exist in a given Logan sample population at all). Cross-tool pruning of the `LexicMap` index-group list is *not* available — the index partitions don't correspond (see §7); only a sample-level join of scout hits to index-group membership would work.
- **Fallback (kept separate):** `docs/kmindex-window-query-proposal.md` stands as the implementation plan if the group prefers the unitig-level approach — its prototype verdict was GO, the design is sound, and it would deliver a genuinely new capability (fleet-scale windowed presence queries). The argument against isn't feasibility; it's that it builds a weaker version of evidence we can already produce.

---

## 7. Caveats for reviewers

- **Index universes differ in both content and partition.** Cross-method rho comparisons control for locus composition (same chr5 tiling) but not for index content or partition — population-matched checks remain ideal.
- **Not a controlled runtime benchmark.** `LexicMap` numbers are observed Galaxy job elapsed times on one 96-thread node run serially; kmindex window costs are extrapolations from a Python-emulated packed-matrix path. Neither should be quoted as "the" cost of the method.
- **Assembly-depth dependence.** `LexicMap` evidence exists only where Logan contigs assembled to useful length — low-depth or fragmented samples yield shorter/assembled-poorer material than their unitigs carry; the unitig-level window approach could, in principle, see more of those samples. This is the strongest argument for the fallback.

---

## Appendix. Engineering notes this round (Vista prototype)

- **Chunking for `-r 0` full queries:** `kmindex -r 0` on a 51k-record FASTA peaked ~225 GB (OOM); `bin/proto_split_fasta.py` chunks to ~3k records (~15 GB/proc) and `bin/proto_merge_chunks.py` unions sample IDs / concatenates rows into the evaluator's expected NPZ.
- **kmindex `-o` semantics:** the output dir must *not* exist but its parent must — a missing parent logs "Done" and writes nothing. All proto scripts mkdir the parent only.
- **`sbatch --export` comma pitfall:** comma-separated values inside `--export` split as assignments — pass shard lists as files or pre-export + `--export=ALL`.
- **Environment:** `omniphyl-arm64` python3 broken (libpython); use `PATH=/usr/local/bin:/usr/bin:/bin` + `pip --user` numpy/scipy (system numpy 1.23 too old). Eval ran as `sbatch --wrap` — login node OOMs on the 408 MB NPZ unpack.
- **Provenance:** window-prototype data (`proto_packed/TRANSCRIPTOMIC_HUMAN/` merged NPZs, eval inputs, `proto_eval_all4.md`) lives on Vista (`/scratch/10409/dcallan/logan-vista`); report + scripts committed to this repo.
