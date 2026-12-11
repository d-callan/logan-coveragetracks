# Early Experimental Status Update: k-mer Breadth Tracks vs. Alignment Evidence (2026-12-09)

> **Status: Early exploratory experiments.** These results come from prototype scripts and a small 5-organism pilot panel across two Logan `kmindex` bins (`TRANSCRIPTOMIC_INV` and `TRANSCRIPTOMIC_VRL`) plus one prior `LexicMap` chromosome run. The goal of this note is to lay out what worked, what broke, and why — so we can decide together which direction makes sense next.

---

## Executive summary

1. **Raw and dinucleotide-corrected `kmindex` breadth tracks do not produce compelling exon/gene-model signal at typical transcriptomic depth.** In visual UCSC inspection of *P. falciparum* and quantitative checks across all 5 pilot organisms, per-position `target - control` breadth shows near-zero correlation with coding sequence (`CDS`) density (`rho = -0.007` to `+0.064` on *Pf* chr5) and frequently scores lower inside CDS than in intergenic sequence.
2. **Why — signal-to-noise vs. sample depth:** At 25-mer resolution over Bloom-filter indexes, single-position `target - control` noise has `std ~ 8,600–23,300` counts in `TRANSCRIPTOMIC_INV` (`~780–1,170` in `TRANSCRIPTOMIC_VRL`), plus severe k-mer-specific bias in low-complexity and AT-rich sequence (`100%-AT` 25-mers missed by single-base homopolymer masking). Only **extreme sample depth** — like SARS-CoV-2 in `TRANSCRIPTOMIC_VRL` (`+5,862` positive samples across the whole genome, `1.59x` the FP floor, 250 bp-window `CV = 0.03`) or multi-organism conserved rRNA loci (`+16k` to `+34k`) — cleanly clears this floor.
3. **Side-by-side on *P. falciparum* chr5 (`NC_004325.2`), `LexicMap` behaves like gene-model evidence while `kmindex` breadth mostly does not.** Even though the prior `LexicMap` run searched a *different* sample set (human/other/single-cell/meta transcriptomic bins rather than invertebrate), `LexicMap` HSP density (`bitscore >= 300`) correlates strongly with CDS density (`rho = +0.446` at 200 bp windows, `2.06x` CDS/intergenic enrichment) and surfaces canonical *Pf* blood-stage genes (`RESA`, `eba-181`, `lytB`). On the same chromosome, `kmindex` breadth correlates only weakly with `LexicMap` (`rho = +0.10` at 200 bp windows; `+0.096` at gene level, rising to `+0.379` once 2-letter A/T-only 25-mers are masked, driven largely by rRNAs).
4. **Key question for collaborators:** Should we treat `kmindex` breadth strictly as a **coarse organism/depth screening layer** (or extreme-depth viral/conserved-locus tool) and lean on `LexicMap` / alignment for **gene-model and locus-level evidence**, or invest further in `kmindex` noise reduction?

---

## 1. What was tested (prototype scope)

- **Breadth indexes:**
  - `TRANSCRIPTOMIC_INV` (34 shards, 277,844 samples; Bloom FP floor ~43–44k per 25-mer)
  - `TRANSCRIPTOMIC_VRL` (33 shards locally; Bloom FP floor ~3.7k per 25-mer)
- **Pilot genome panel:** 5 organisms spanning 21%–65% GC (`protist_plasmodium` *P. falciparum* 3D7, `helminth_brugia` *B. malayi*, `virus_sars-cov-2`, `fungi_aspergillus` *A. fumigatus*, `bacteria_mycobacterium` *M. tuberculosis*).
- **Controls & masking:** Exact `W=100` bp windowed dinucleotide-preserving shuffle (`bin/dinuc_shuffle.c`, two independent seeds in INV, one in VRL) + low-complexity masking (`lc_mask`: 25-mers with >80% single base) + additional diagnostic masking tested here for assembly `N`-runs and 2-letter `100%-AT` 25-mers (`A+T == 25`).
- **UCSC test tracks:** Built 100 bp windowed `raw`, `diff`, and `diff_masked` bigWig/bedGraph tracks for *P. falciparum* (`tracks-ucsc-plasmo/windowed/`) for direct browser inspection.
- **Alignment comparison:** Copied prior *P. falciparum* chr5 (`NC_004325.2`, 640,827 bp) `LexicMap` experiment (`lexicmap-plasmo/lexicmap_pf8_chr5/`, 7.27M HSPs across 1.77M SRRs; `chr5_annot` subset = 1.69M HSPs with `bitscore >= 300`; median HSP length 182 bp, max 6,011 bp). Index composition: `OtherTranscriptomic`, `SinglecellRNA`, `OtherMetatranscriptomic`, `HumanTranscriptomic`, `HumanMetatranscriptomic` (note: **not** the same sample population as `TRANSCRIPTOMIC_INV`/`VRL`).

---

## 2. Finding 1: Why the UCSC breadth tracks do not track gene models

Visual inspection of the *P. falciparum* UCSC tracks showed little alignment with annotated genes and suggested possible co-occurrence with repeats/low-complexity sequence. Quantitative checks confirm this and reveal two specific mechanisms beyond what `docs/first-interpretation.md` documented:

### A. Extreme-AT (2-letter A/T) k-mers escaped the single-base low-complexity mask

`compare_target_control.py` masked 25-mers with `>80%` of a single nucleotide (1.9% of *Pf*). However, a 50/50 alternating `(AT)n` or mixed A+T 25-mer has at most 50% of any single base — so it passes `lc_mask` completely.

In *P. falciparum*, **5.2% of the genome consists of 100% A/T 25-mers**, and those positions carry massive excess counts in **both** indexes:

| *P. falciparum* genome subset | fraction | INV `diff` mean | VRL `diff` mean |
|---|---:|---:|---:|
| `100%-AT` 25-mers | 5.2% | **+73,806** | **+4,135** |
| Remaining non-`lc_mask`, non-`100%-AT` | ~92.9% | **+1,901** | **+29** |

This explains an earlier puzzle: *P. falciparum* had an apparent `+309` genome-wide residual in `TRANSCRIPTOMIC_VRL` (where *Plasmodium* should be absent or trace) that correlated strongly (`rho ~ 0.95` at gene level) with `TRANSCRIPTOMIC_INV`. Once `100%-AT` 25-mers are masked, the *Pf* VRL residual drops from `+309` to `+29` (250 bp-window SNR `-0.04`), and the gene-level AT-fraction correlation on chr5 collapses from `+0.30` (INV) / `+0.35` (VRL) to `-0.07` / `+0.05`.

### B. Single-realization shuffle variance + k-mer-specific Bloom/transcriptome bias

Even after masking `N`-runs, `>80%` homopolymers, and `100%-AT` 25-mers:
- On chr5 200 bp windows (`n = 3,164`, excluding rRNA), `INV diff` correlates with `VRL diff` at `rho = +0.839`, even though `VRL` has near-zero net *Pf* signal (`+29`) and `diff` no longer correlates with window `AT%` (`rho = +0.027`).
- Comparing two independent `W=100` dinucleotide shuffles in `INV` (`ctrl1` vs `ctrl2`) gives `INV diff1 vs INV diff2` `rho = +0.571` at 200 bp windows, whereas `INV ctrl1 vs VRL ctrl1` (the **same** shuffled sequence queried in two different indexes) gives `rho = +0.859`.
- Interpretation: a single shuffle realization injects substantial k-mer-specific variance into `target - control`, and specific 25-mers (including `>=88%-AT` tracts with 1–3 G/Cs) still hit real sequences or high-occupancy Bloom partitions consistently across transcriptomic indexes.

---

## 3. Finding 2: Depth & SNR across the 5-organism panel

Masking `N`-runs + `lc_mask` + `100%-AT` across all 5 panel organisms highlights how strongly position-level usability depends on **signal depth relative to the Bloom FP floor and its positional variance**:

### `TRANSCRIPTOMIC_INV` (34 shards, 277,844 samples; N / lc / 100%-AT masked)

| organism | GC% | raw mean | ctrl mean | diff mean | pos. diff std | 250bp CV | 250bp SNR* | clean CDS | clean intergenic |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| *P. falciparum* | 21% | 48,238 | 46,337 | +1,901 | 23,265 | 2.17 | +0.67 | +1,862 | +1,823 |
| *B. malayi* | 28% | 45,895 | 45,289 | +606 | 19,957 | 8.25 | +0.19 | +10 | +642 |
| *A. fumigatus* | 49% | 43,147 | 43,094 | +53 | 9,370 | 30.63 | +0.09 | +19 | +63 |
| *M. tuberculosis* (neg ctrl) | 65% | 43,027 | 42,980 | +47 | 8,602 | 22.49 | +0.11 | +22 | +32 |
| SARS-CoV-2 (absent ctrl) | 38% | 43,491 | 43,418 | +73 | 11,149 | 16.80 | +0.08 | +63 | +570 |

### `TRANSCRIPTOMIC_VRL` (33 shards; N / lc / 100%-AT masked)

| organism | raw mean | ctrl mean | diff mean | pos. diff std | 250bp CV | 250bp SNR* | clean CDS | clean intergenic |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| *P. falciparum* | 3,818 | 3,789 | +29 | 1,173 | 38.39 | -0.04 | +15 | +40 |
| *B. malayi* | 3,773 | 3,749 | +25 | 1,062 | 11.82 | +0.15 | -6 | +31 |
| *A. fumigatus* | 3,670 | 3,666 | +3 | 805 | 32.42 | +0.07 | +1 | +4 |
| *M. tuberculosis* | 3,663 | 3,659 | +4 | 789 | 19.71 | +0.11 | +2 | +2 |
| **SARS-CoV-2** | **9,545** | **3,688** | **+5,857** | **780** | **0.03** | **+125.24** | **+5,870** | **+5,222** |

*\*`250bp SNR` = mean of 250 bp `diff` windows divided by std of 250 bp `control` windows (a measure of excess signal relative to spatial fluctuation in the control floor).*

### What this validates about depth

- **SARS-CoV-2 in VRL works cleanly because of extreme SRA depth.** Every annotated gene from `ORF1ab` (`+5,885`) through `N` (`+6,016`) and `ORF10` (`+6,110`) sits in a tight `+5,700` to `+6,110` plateau (100% of positions positive, 250 bp `CV = 0.03`). The signal (`+5,857`) is `1.59x` the entire VRL FP floor (`3,688`) and `7.5x` the single-position `diff_std` (`780`). (Note: because breadth is presence/absence per sample and thousands of samples cover the full genome, no 3' subgenomic transcription gradient is visible in the breadth curve.)
- **Typical eukaryotic/bacterial CDS in INV sits well below the positional noise floor.** Even though *P. falciparum* is genuinely present in `INV` (previously confirmed via `k13` per-sample coverage: 7/12,008 samples in `INV_20` from study `PRJEB48349` at 0.52–0.63 breadth), its clean genome-wide `diff` (`+1,901`) is only `0.04x` the 46k INV FP floor and `0.08x` the single-position `diff_std` (`23,265`). Thus `clean_CDS` (`+1,862`) and `clean_intergenic` (`+1,823`) are indistinguishable overall.
- **High-copy conserved genes still punch through at gene level, but carry a cross-reactivity caveat.** Outliers like *M. tuberculosis* `rrs`/`rrl` (`+34,492` / `+16,439` in INV, `+2,431` in VRL) and *A. fumigatus* `AFUA_4G02100` (`+55,148` INV, `+3,552` VRL) clear the floor because they occur across tens of thousands of samples — including in `VRL` — meaning strong gene-level `kmindex` hits are heavily weighted toward conserved/shared k-mers across unrelated taxa rather than organism-specific transcription.

---

## 4. Finding 3: Side-by-side comparison with `LexicMap` on *P. falciparum* chr5 (`NC_004325.2`)

Using the copied `lexicmap_pf8_chr5` data (`NC_004325.2`, 640,827 bp) alongside our `INV` and `VRL` breadth tracks:

### Windowed spatial agreement with gene models (200 bp windows, excluding rRNA, `n = 3,164`)

| metric | Spearman `rho` vs CDS density | CDS vs intergenic mean |
|---|---:|---:|
| `LexicMap` HSP density (`chr5_annot`, `bitscore >= 300`) | **+0.446** | **195.3 vs 95.0 (2.06x)** |
| `LexicMap` max bitscore (`chr5_maxbits`, `bitscore >= 300`) | **+0.390** | — |
| `kmindex` INV `diff` (unmasked) | -0.034 | — |
| `kmindex` INV `diff` (`lc_mask` + `100%-AT` masked) | +0.064 | +2,058 vs +1,487 (1.38x) |

Cross-method window correlation (`kmindex` INV masked `diff` vs `LexicMap` `chr5_annot`): **`rho = +0.100`**.

### Gene-level agreement (`n = 139` chr5 genes >= 200 bp)

- **Before masking `100%-AT` 25-mers:** `kmindex` INV `diff` vs `LexicMap` `rs_full` correlates at **`rho = +0.096`** (`chr5_annot`: `-0.008`). Genes with 13–19% `100%-AT` k-mers (`PFA0355w:exon:1`, `PFA_0365c`, `PFA_0670c`) rank in the `kmindex` top 10 (`+10k` to `+16k` INV, `+450` to `+815` VRL) despite having **0–9** `LexicMap` HSPs.
- **After masking `100%-AT` 25-mers:** `kmindex` INV vs `LexicMap` `rs_full` improves to **`rho = +0.379`**, and all 4 annotated chr5 rRNAs (`28S rRNA`, `PFA_0594r`, `18S rRNA`, `PFA_0592r`) move into the `kmindex` top 6 (`+6.9k` to `+16.6k` INV).
- **Where `LexicMap` still separates cleanly:** `LexicMap` surfaces expected blood-stage protein-coding genes (`RESA` 920 HSPs, `eba-181` 875, `PFA_0210c` 1019, `PFA_0375c` 909, `lytB` 524), whereas `kmindex` non-rRNA top hits remain enriched for residual `>=88%-AT` genes with little or no `LexicMap` support (`PFA_0660w`: 61% `>=88%-AT`, `INV +6,543`, `LexicMap 14`; `PFA_0720w`: 47% `>=88%-AT`, `INV +6,425`, `LexicMap 0`).

### Important caveats on this comparison

1. **Different sample universes:** The `LexicMap` index contains human, other, single-cell, and metatranscriptomic assemblies (where human blood-stage *P. falciparum* genes like `RESA` and `eba-181` are expected), whereas `TRANSCRIPTOMIC_INV` contains invertebrate transcriptomes (mosquito vector stage). Some divergence on individual blood-stage genes reflects index composition, not purely method sensitivity.
2. **Contigs vs. raw reads / Bloom filters:** `LexicMap` indexes assembled Logan contigs (enabling chaining, bitscore filtering, and sample provenance), while `kmindex` queries raw read Bloom filters (which carry Bloom false positives and cannot distinguish contiguous transcripts from scattered/low-complexity k-mer hits).

---

## 5. Questions for collaborators / candidate directions

These early experiments suggest two distinct regimes rather than a single universal track product:

1. **Split roles by evidence strength?**
   - Use **`kmindex` sum-queries** where its strengths hold: rapid genome/panel-scale **presence screening** and **extreme-depth tracks** (e.g., high-prevalence viruses in `VRL` where `diff_mean >> diff_std`).
   - Use **`LexicMap`** (aligned contigs with bitscore/chain filtering) for **locus-level and gene-model evidence** where avoiding Bloom/composition artifacts and resolving exon/CDS boundaries matter.
2. **If we keep pushing `kmindex` breadth tracks at locus resolution:**
   - Is it worth testing `100%-AT` / entropy masking + **multi-seed control averaging** (to cut the single-shuffle variance) or exact/low-FP indexes, or does the fundamental `diff_mean << pos_diff_std` gap in typical organisms mean raw/corrected breadth tracks won't be visually persuasive in UCSC outside high-depth targets?
3. **Should we run a matched-bin `LexicMap` vs. `kmindex` check** (e.g., querying the same *Pf* or *Aspergillus* chromosome against the same Logan bin in both tools) to cleanly separate index-composition effects from method differences?

---

## 6. Update 2026-12-11: `METATRANSCRIPTOMIC_HUMAN` (MTH) run — third index, smallest bin

New index completes the transcriptomic trio: `METATRANSCRIPTOMIC_HUMAN`, **22 shards, ~2.7k samples**
(bin size inferred from the saturation ceiling: max count = 2,646 on poly-AT positions; compare INV's
270,783 = 97.5% of 277,844). Sum-index (array 1209228) verified complete — 22 shards x 256 sum vectors;
sum-query target + dinuc-s2 control arrays complete; aggregated and rsynced (`tracks-panel-mth/`,
`tracks-panelwdinuc-s2-mth/`).

### Plasmodium on MTH vs the annotation-free trust yardstick (§2/Finding 2)

Masked values (N-runs + `lc_mask` + 100%-AT, unmasked positions only) for consistency with §3:

| metric | MTH | Pf-INV (fails) | SARS-CoV-2-VRL (passes) |
|---|---|---|---|
| FP floor (ctrl mean/25-mer) | 451 | ~46k | 3,688 |
| genome-wide diff mean | +9.0 | +1,901 | +5,857 |
| excess / FP floor | **0.020** | 0.04 | 1.59 |
| excess / pos. diff_std | **0.043** | 0.08 | 7.5 |
| 250 bp SNR | 0.31 | 0.67 | 125 |
| 250 bp diff-window CV | 4.73 | 2.17 | 0.03 |

**Verdict: does not clear the noise floor.** On unmasked positions MTH plasmodium (+9.0) sits within
the negative-control band (+1 to +6); the much larger *unmasked* excess (+61 mean, 250 bp SNR 1.76)
was artifact — it lived in masked AT/low-complexity positions (see masked panel table below).
Unmasked 250 bp windows still carry residual positives, but per the §3 masking results these cannot
be trusted position-by-position.

### Full MTH panel under the §3 masking stack (N-runs + `lc_mask` + 100%-AT)

| organism | raw mean | ctrl mean | diff mean | pos. diff std | 250bp CV | 250bp SNR | masked% |
|---|---:|---:|---:|---:|---:|---:|---:|
| *P. falciparum* | 459.5 | 450.5 | +9.0 | 210 | 4.73 | 0.31 | 6.4 |
| *B. malayi* | 448.9 | 442.8 | +6.1 | 182 | 8.76 | 0.21 | 1.1 |
| *A. fumigatus* | 428.4 | 427.5 | +0.8 | 123 | 24.91 | 0.13 | 2.0 |
| *M. tuberculosis* | 429.3 | 426.5 | +2.8 | 120 | 7.56 | 0.51 | 0.0 |
| **SARS-CoV-2** | 530.8 | 431.1 | **+99.7** | 124 | **0.12** | **12.29** | 0.1 |

**The masking stack resolves the ambiguity both ways:**

- *P. falciparum*'s apparent +61 unmasked excess collapses to **+9.0** — the excess lived almost
  entirely in masked AT/low-complexity positions. On unmasked positions MTH plasmodium is
  indistinguishable from the negative controls (+1 to +6).
- **SARS-CoV-2 is a second clean genome-wide pass**, and the only one besides its VRL run:
  excess +99.7 with uniform coverage (CV 0.12) and SNR 12.3. Biologically sensible — human
  metatranscriptomes contain covid+ samples — and serves as an MTH bin sanity check.
- The 250 bp SNR 1.76 "bright spot" was unmasked-window artifact; under the mask stack SNR is 0.31.

### Products built

- Per-position + **windowed w100** `raw` / `diff` / `diff_masked` bedGraph + bigWig for all three indexes
  in `tracks-ucsc-plasmo/` (gitignored, 7.6 GB) — `bin/windowed_tracks.py` reproduces the w100 variants
  byte-identically (previously ad hoc).
- `bin/plasmo_corrected_tracks.py` now covers MTH (INDEXES map) and converts via a real temp file —
  `bedGraphToBigWig` rejects `/dev/stdin`.

### Pipeline fixes this round

- `sumindex_array.slurm` / `sumquery_array.slurm`: `INDEX` is now required (`:?` guard, commit `076d7aa`)
  — silent wrong-index runs are indistinguishable from real results.
- `aggregate_tracks.py`: `source` label is derived from shard names (strips all trailing `_NN` groups —
  INV_24/27 are sub-sharded) instead of the hardcoded `TRANSCRIPTOMIC_INV` that mislabeled every
  VRL/MTH meta file; all 1,540 meta.json corrected.

### Still open

- chr5 CDS-vs-LexicMap quantitative comparison for MTH; per-sample validation (INV precedent: 7 samples
  at 0.52–0.63 breadth, study PRJEB48349) not yet run for MTH.
- `TRANSCRIPTOMIC_HUMAN` (48 shards, ~105 TB) queued; `GENOMIC_INV` deferred.
