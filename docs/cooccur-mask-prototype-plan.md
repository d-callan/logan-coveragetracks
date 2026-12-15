# Implementation Plan: Python Prototype for `window-and-query` and `masked-sum-query`

> **Scope:** Python-only prototype + `kmindex query` (`v0.7.1`) runs on Vista to test whether two new `kmindex` query semantics recover gene-model localization on *Plasmodium falciparum* chr5 (`NC_004325.2`) **before touching `kmindex` C++ source**.
> **Do NOT:** edit `kmindex` C++ source, rebuild any `kmindex` index, or write into `/scratch/projects/BRC_analytics/logan_index_data/`. All cluster runs use the read-only symlink-farm layout in `logan_sums_work/`.

---

## 0. Background & Motivation (Self-Contained Summary)

Across four Logan `kmindex` bins (`TRANSCRIPTOMIC_INV`, `TRANSCRIPTOMIC_VRL`, `METATRANSCRIPTOMIC_HUMAN`, `TRANSCRIPTOMIC_HUMAN`), `sum-query` breadth detects organism presence (~10× `diff` separation for *P. falciparum* over bacterial/fungal controls in `HUMAN`), **but fails to localize to gene models**:

- On `NC_004325.2` (chr5) in `TRANSCRIPTOMIC_HUMAN` (~1.33M samples, 48 shards), `rho(diff, CDS density) = -0.035` (excl-rRNA), `CDS/intergenic = 0.82×`, `AUC(CDS>=80% vs intergenic) = 0.475`.
- On the same chromosome, `LexicMap` (`lexicmap-plasmo/lexicmap_pf8_chr5/chr5_annot.bedGraph`) gives `rho(HSP density, CDS density) = +0.446` and `1.97×` CDS/intergenic enrichment.
- Four post-hoc per-position fixes (dinucleotide control + `lc_mask` + `100%-AT` mask, cubic AT regression, binarization, top-decile masking, and within-gene flank contrast) all failed.

**Root cause:** `sum-index` collapses the sample axis (`sum_s B[k, s]`) *before* looking at neighboring k-mers. Each position therefore carries `~230k ± 100k` Bloom false-positive variance (`p ≈ 0.17` per cell in `HUMAN`) plus isolated shared noncoding 25-mers scattered across unrelated samples.

**Two untested `kmindex` query modes** operate on the per-shard sample bitvectors `B[k, s]` in RAM *before* popcounting (no index rebuild required; output remains 1 integer/position):

1. **`window-and-query` (`m`-of-`w` in-sample co-occurrence):** For `w` non-overlapping 25-mers spanning a 200 bp exon-sized window (`w = 8` at 25 bp stride), count how many samples contain **at least `m`** (`m ∈ {5, 6, 7, 8}`) of those k-mers simultaneously. Independent Bloom FPs drop from `~230,000` (`0.17`) to `< 1` sample (`0.17^8 ≈ 7×10⁻⁷`) for `8/8` or `~36 ± 6` for `7/8`, and scattered single-k-mer hotspots (like `PFA_0615w`) fail to co-occur in the same sample.
2. **`masked-sum-query` (sample-bitmask conditioned popcount):** First identify the subset of samples `M_org` in each shard that actually contain *P. falciparum* (via `kmindex query -r` on **non-chr5** marker genes, to prevent circularity), then compute per-position `popcount(B[k, M_org])` at **1 bp resolution** — removing ~99.9% of off-target samples before summing.
3. **Combined (`m`-of-`w` restricted to `M_org`):** Tests whether combining both kills both Bloom variance and contiguous off-target repeats (`≥ 200 bp` contaminants/homologs).

This prototype simulates all three in Python by dumping per-sample hits via `kmindex query -r 0 --format json` on selected test shards and packing them into bitmatrices.

---

## 1. Environment & Safety Constraints

### Repository & Existing Helpers (on workstation and/or `$SCRATCH/logan-coveragetracks`)
- `bin/compare_target_control.py`: `load_fasta(path)`, `read_gff_genes(gff_path)`, `lc_mask(seq)`
- `bin/panel_stats.py`: `kmer_mask(seq)` (masks `N`-runs, `lc_mask` >80% single base, and `100%-AT` 25-mers)
- `bin/chr5_check.py`: `read_gff_features`, `span_mask`, `read_bedgraph`
- `bin/validate_exactness.sh`: working reference for `kmindex query -i <GI> -n <SHARD> -q <FASTA> -r 0 --format json -o <OUT> -t 1`
- `bin/organism_lookup.py`: NCBI SRA RunInfo lookup for optional provenance check on discovered `M_org` SRRs
- References & annotations already in repo:
  - `panel_genomes/protist_plasmodium.fa` (contains `NC_004325.2` = chr5, 640,851 bp, plus the other 13 *Pf* 3D7 chromosomes)
  - `panel_genomes/queries_panel_wdinuc.fa` (contains `DCTRL_protist_plasmodium|NC_004325.2`)
  - `panel_genomes/bacteria_mycobacterium.fa` (contains `NC_000962.3`, 4,411,532 bp)
  - `queries.fa` (contains `pf_k13`, 3,278 bp)
  - `annotations/pf3d7.gff.gz` (note: GFF uses `.1` accessions for chr5 `NC_004325.1` while FASTA uses `.2`; match by `acc.split('.')[0]`)
  - `lexicmap-plasmo/lexicmap_pf8_chr5/chr5_annot.bedGraph` (200 bp windows across `NC_004325.2`, `bitscore >= 300`)

### Vista Cluster Rules (Critical — learned from prior runs)
1. **Production safety:** Never symlink shard *directories*; only symlink files inside real `<farm>/<SHARD>/matrices/` dirs. Never run `kmindex` directly against `/scratch/projects/BRC_analytics/logan_index_data/`. Always use the existing `logan_sums_work/<INDEX>` farm (or verify with the `assert_farm_safe` checks from `bin/setup_and_validate.sh`).
2. **Thread flag:** Always pass `-t 1` to `kmindex` (`v0.7.1` threading bug).
3. **Output directory:** `kmindex` aborts if `-o <dir>` already exists. Use per-shard/per-step clean output directories and `.done` sentinels.
4. **Vista Python environment:** The `omniphyl-arm64` conda env has a broken `libpython3.11.so.1.0`. In Slurm jobs or shell scripts on Vista, export `PATH=/usr/local/bin:/usr/bin:/bin` (or activate a working venv with `numpy` + `scipy` only). Use pure Python + `numpy`/`scipy` only.
5. **All shards in `index.json` must be linked** in the farm (even when querying 1 shard with `-n <SHARD>`), because `kmindex`'s constructor loads metadata for every shard listed in `index.json`.

---

## 2. Indices & Shards to Test

Do **not** run `kmindex query -r 0` on all 48 shards for 25k–50k k-mers (each `HUMAN` shard JSON is ~2.4 GB for 25k k-mers). Use a **two-stage shard selection**:

| Stage | Index | Shards | Purpose |
|---|---|---|---|
| **Preflight** | `TRANSCRIPTOMIC_INV` | `TRANSCRIPTOMIC_INV_10` (118 samples) | Verify 25-bp single-k-mer FASTA records are accepted by `kmindex query -r 0` (~2 sec). |
| **Scout (Pass 1)** | `TRANSCRIPTOMIC_INV` | `TRANSCRIPTOMIC_INV_20` (12,008 samples) | Sanity check: confirm `scout_markers.fa` recovers the 7 known `PRJEB48349` *Pf* samples (`pf_k13` breadth 0.52–0.63). |
| **Scout (Pass 1)** | `TRANSCRIPTOMIC_HUMAN` | All **48** shards (`%8` Slurm array) | Run `scout_markers.fa` (~7 non-chr5 genes, `query -r 0.30`). Output is tiny (KB/shard). Rank shards by count of samples hitting `>= 2` markers at `>= 0.30` breadth. |
| **Full Prototype (Pass 2)** | `TRANSCRIPTOMIC_INV` | `TRANSCRIPTOMIC_INV_20` | Controlled invertebrate-bin test (known 7 *Pf* samples, ~490 MB JSON per 25k k-mers). |
| **Full Prototype (Pass 2)** | `TRANSCRIPTOMIC_HUMAN` | **Top 2–3 *Pf*-rich shards** from Pass 1 + **1 *Pf*-zero negative shard** | Decisive test on the 87 TB bin where blood-stage *Pf* (`RESA`, `eba-181`, `PFA_0310c`, `PFA_0665w`) is expected and `sum-query` scored `rho = -0.035`. Keeping to 3–4 shards caps raw JSON at ~15–20 GB total (deleted after `.npz` packing). |

*Optional provenance check:* Run `python3 bin/organism_lookup.py <SRR_LIST>` on the top `M_org` sample IDs discovered in the chosen `TRANSCRIPTOMIC_HUMAN` shards to verify whether they are actually *Plasmodium* / malaria-study human blood RNA-seq runs.

---

## 3. Queries to Build (3 FASTAs + Preflight)

Implement `bin/proto_make_queries.py` to generate all query FASTAs deterministically from repo files, plus a `proto_manifest.json` storing coordinates and metadata.

### A. `test_preflight.fa` (10 records)
- First 10 consecutive 25-mers (`pos = 0..9`) of `pf_k13` from `queries.fa` (`len == 25` each).
- **Gate check:** Run `kmindex query -i logan_sums_work/TRANSCRIPTOMIC_INV -n TRANSCRIPTOMIC_INV_10 -q test_preflight.fa -r 0 --format json -o <tmp> -t 1`. Confirm all 10 keys appear in the output JSON and their hit counts match `sum-query` on `pf_k13[0:10]` (same check as `bin/validate_exactness.sh`).
- **Fallback if 25-bp records are ever skipped:** Pad? **No** — padding changes k-mer identity. Wait: `validate_exactness.sh` already passed `3254/3254` with 25-bp records in `kmindex v0.7.1`, so `len == 25` works in `query`; this gate verifies the exact Vista binary behaves identically on the target index before submitting larger jobs.

### B. `scout_markers.fa` (7 records — strictly non-chr5 *P. falciparum* markers)
Must be **disjoint from chr5 (`NC_004325.2`)** so `M_org` sample selection never leaks chr5 evaluation signal:

| Record ID | Source FASTA & SeqID | 0-based `[start, end)` | Length (bp) | Notes |
|---|---|---|---:|---|
| `marker_pf_k13` | `queries.fa` (`pf_k13`) | full | 3,278 | Validated in `INV_20`; chr13 (`NC_037282` in newer RefSeq) |
| `marker_DHFR_TS` | `panel_genomes/protist_plasmodium.fa` (`NC_004318.2`) | `755068:756895` | 1,827 | Single-copy chr4 |
| `marker_PfCRT` | `panel_genomes/protist_plasmodium.fa` (`NC_004328.3`) | `458599:461695` | 3,096 | Single-copy chr7 |
| `marker_MSP1` | `panel_genomes/protist_plasmodium.fa` (`NC_004330.2`) | `1201801:1206964` | 5,163 | Blood-stage surface antigen, chr9 |
| `marker_MSP10` | `panel_genomes/protist_plasmodium.fa` (`NC_004327.3`) | `851374:852952` | 1,578 | Blood-stage, chr6 |
| `marker_PFI1155w` | `panel_genomes/protist_plasmodium.fa` (`NC_004330.2`) | `956594:957825` | 1,231 | Convergent top outlier in `INV` & `HUMAN`, chr9 |
| `marker_PFC0605w` | `panel_genomes/protist_plasmodium.fa` (`NC_000521.4`) | `583233:583977` | 744 | Convergent top outlier in `INV` & `HUMAN`, chr3 |

*(Note: verify `NC_004318`, `NC_004328`, `NC_004330`, `NC_004327`, `NC_000521` coordinates match `annotations/pf3d7.gff.gz` gene rows dynamically in `proto_make_queries.py` rather than hardcoding blindly, asserting the expected lengths above.)*

### C. `chr5_grid25.fa` (51,268 records — 25 bp non-overlapping grid across chr5 + controls)
For `p = 0, 25, 50, ..., 640825` (while `p + 25 <= 640851` → **25,634** positions per sequence):
1. **`chr5` target (`25,634` records):** `>chr5_pos_<p>` = `NC_004325.2[p:p+25]` from `panel_genomes/protist_plasmodium.fa`.
   - Every 200 bp window `[200*i, 200*(i+1))` aligned to `chr5_annot.bedGraph` (`3,204` windows) contains exactly **8 disjoint 25-mers** (`p = 200*i + 25*j`, `j = 0..7`).
2. **`dctrl` AT-matched negative control (`25,634` records):** `>dctrl_pos_<p>` = `DCTRL_protist_plasmodium|NC_004325.2[p:p+25]` from `panel_genomes/queries_panel_wdinuc.fa`.
   - Tests Bloom FP collapse under `m`-of-`w` and serves as the empirical null for `M_org` sample leakage.
3. *(Optional, +25,634 records if runtime permits — or run as separate 25k batch):* `>mtb_pos_<p>` = first 640,850 bp of `NC_000962.3` (`panel_genomes/bacteria_mycobacterium.fa`), which showed `0.04×` CDS/intergenic in `sum-query`.

### D. `chr5_loci_1bp.fa` (~26,700 records — 1 bp sliding k-mers across multi-exon, artifact, and intergenic loci)
Purpose: test **1 bp exon-intron boundary sharpness** and **intron drop-off** for `masked-sum-query` and sliding `window-and-query` (`25 bp` grid is too coarse for `100–200 bp` *Pf* introns). Extract every 1-bp-step 25-mer (`s - 500` to `e + 500`, clipped to `[0, 640851)`) for these verified `NC_004325.2` loci (deduplicating overlapping spans if any; record ID `>locus_<tag>_<pos>`):

| Tag | Category | `NC_004325.2` Gene `[start, end)` | Query Span (`±500 bp`) | Why Included |
|---|---|---|---|---|
| `PFA_0310c` | High-LexicMap multi-exon | `265446:269412` | `264946:269912` (4,966 bp) | 3 CDS exons `[330, 299, 3058]`, introns `[136, 143]`; 16,997 LexicMap HSP score |
| `RESA` | High-LexicMap multi-exon | `99051:102515` | `98551:103015` (4,464 bp) | 2 CDS exons `[195, 3063]`, intron `[206]`; canonical blood-stage marker |
| `PFA_0665w_5p` | High-LexicMap multi-exon | `528828:538073` | `531200:535600` (4,400 bp) | Covers end of exon 1 + intron 1 (`109 bp`) + exon 2 (`1,319 bp`) + intron 2 (`158 bp`) + start of exon 3 |
| `PFA_0615w` | `kmindex` artifact outlier | `487648:488335` | `487148:488835` (1,687 bp) | `+61.4k` in HUMAN `sum-query`, only 286 LexicMap HSPs; raw counts bounce `115k–800k` |
| `PFA_0660w` | AT-rich artifact outlier | `522528:524301` | `522028:524801` (2,773 bp) | `61% >=88%-AT`, `+23.3k` in HUMAN `sum-query`, low LexicMap |
| `28S_rRNA` | Conserved rRNA control | `478427:482531` | `478427:480427` (2,000 bp) | Pan-eukaryotic conserved sequence (`+55.6k`, 2.36M LexicMap) — tests `M_org` behavior on conserved genes |
| `intergenic_1` | Clean intergenic | `511955:522528` gap | `514000:517000` (3,000 bp) | Pure intergenic baseline |
| `intergenic_2` | Clean intergenic | `456488:465875` gap | `459000:462000` (3,000 bp) | Pure intergenic baseline |

Total 1-bp k-mers across all 8 spans: `~26,100` records (same scale as `chr5_grid25.fa` target!).

---

## 4. Implementation Components (4 Scripts)

### Step 1 — `bin/proto_make_queries.py`
- Inputs: `--out-dir proto_queries` (default).
- Reads `queries.fa`, `panel_genomes/protist_plasmodium.fa`, `panel_genomes/queries_panel_wdinuc.fa`, `annotations/pf3d7.gff.gz`.
- Verifies marker gene names and spans against GFF (`assert` lengths match table in §3B).
- Writes:
  - `proto_queries/test_preflight.fa`
  - `proto_queries/scout_markers.fa`
  - `proto_queries/chr5_grid25.fa`
  - `proto_queries/chr5_loci_1bp.fa`
  - `proto_queries/proto_manifest.json` (records per-locus CDS/intron intervals, positions, masked flags via `panel_stats.kmer_mask`).

### Step 2 — `bin/proto_scout.slurm` (Slurm array over all shards of `INDEX`)
- Requires `INDEX` env var (`TRANSCRIPTOMIC_HUMAN` or `TRANSCRIPTOMIC_INV`), uses farm at `logan_sums_work/$INDEX`, `-t 1`, clean `PATH=/usr/local/bin:/usr/bin:/bin`.
- Runs:
  ```bash
  "$KMINDEX" query -i "$GI" -n "$SHARD" -q "$SCOUT_FA" -r 0.30 --format json -o "$OUT" -t 1
  ```
- Writes `$OUT/scout.done` after validating `$OUT/$SHARD.json` parses cleanly.
- Helper `bin/proto_select_shards.py`: summarizes all shard scout JSONs into `scout_summary.tsv` with columns:
  `shard, n_samples_any_marker, n_samples_ge2_markers, n_samples_ge3_markers, top_samples_preview`
  and writes `M_org` sample lists per shard (`proto_morg/<SHARD>.json` containing both `ge1` and `ge2` sample ID sets).

### Step 3 — `bin/proto_query_pack.slurm` + `bin/pack_kmindex_json.py`
Run only on the selected shards (`TRANSCRIPTOMIC_INV_20` + top 2–3 *Pf*-rich `HUMAN` shards + 1 zero-*Pf* `HUMAN` shard).
- Runs `kmindex query -i "$GI" -n "$SHARD" -q "$QUERY_FA" -r 0 --format json -o "$OUT" -t 1` for `chr5_grid25.fa` and `chr5_loci_1bp.fa` (separate output dirs with `.done` sentinels).
- **Immediate bit-packing (critical for disk & RAM):** `pack_kmindex_json.py` streams/parses `$OUT/$SHARD.json`:
  - Collects sorted unique `sample_id` list across all query records (`S` samples, `~12k–28k`).
  - Builds dense packed bitmatrix `B` of shape `(n_queries, ceil(S / 8))` (`uint8` via `np.packbits` — **~89 MB** for `25,634 × 28,000` bits!).
  - Stores `pos` / `seq_group` index arrays + `sample_ids` + `B` into `proto_packed/<INDEX>/<SHARD>_<tag>.npz` (compressed).
  - Verify `popcount` of `B` row-by-row matches `sum-query` counts on `chr5_grid25` (exactness sanity check against `tracks-panel-human/` or `track_query_out/` if available for that shard, or non-zero check on `chr5_loci_1bp`).
  - Only delete the raw multi-GB `.json` once `.npz` loads and passes row-count verification (`--delete-json`).
- Packed `.npz` files are small enough (~50–100 MB each) to `rsync` locally for fast iteration in Step 4.

### Step 4 — `bin/proto_eval_cooccur.py` (Offline Evaluation Engine)
Loads `proto_packed/<INDEX>/<SHARD>_grid25.npz`, `_loci1bp.npz`, `proto_morg/<SHARD>.json`, `proto_manifest.json`, `annotations/pf3d7.gff.gz`, and `lexicmap-plasmo/lexicmap_pf8_chr5/chr5_annot.bedGraph`.

Must implement and compare **5 scoring modes** using vectorized bitwise NumPy (`np.unpackbits` on 8-row window slices or `np.bitwise_and` + byte-popcount lookup table `POPCNT = np.array([bin(i).count('1') for i in range(256)], dtype=np.uint8)`):

1. **`baseline_sum`:** `popcount(B[pos])` (plus `chr5 - dctrl` difference, matching `sum-query`).
2. **`window_and` (Idea 1 — unmasked samples):**
   - For each 200 bp `chr5_annot.bedGraph` window (`[s, s+200)` containing up to 8 grid-25 positions):
     - Exclude k-mers masked by `panel_stats.kmer_mask(NC_004325.2)`. Require `u_cnt >= 4` unmasked 25-mers in the window (also report `u_cnt >= 6` sensitivity check).
     - Across samples `s`, count `h[s] = sum_{j in unmasked_window} B[j, s]`.
     - Score = `count(h >= m)` for fixed `m ∈ {4, 5, 6, 7, 8}` AND proportional threshold `count(h >= ceil(frac * u_cnt))` for `frac ∈ {0.75, 0.875, 1.0}`.
   - Compute identical metric on `dctrl` windows (using the same unmasked mask indices or `dctrl` own `kmer_mask`) to verify null collapse.
3. **`masked_sum` (Idea 2 — `M_org` sample bitmask at 1 bp & 200 bp):**
   - Build boolean column mask `col_morg` (`|S|`) from `proto_morg/<SHARD>.json` (`ge1` and `ge2` marker variants; also test a *contamination/ubiquity exclusion mask* `col_no_ubiq` dropping samples that hit `> 40%` of `dctrl` grid positions, to test an unsupervised control-based mask that needs no marker list!).
   - Score at every unmasked position `p`: `popcount(B[p, col_morg])`.
   - On `chr5_grid25`: aggregate unmasked mean per 200 bp window.
   - On `chr5_loci_1bp`: keep **1 bp resolution** directly!
4. **`combined` (Idea 1 + Idea 2):**
   - Run `window_and` (`m`-of-`w`) restricted to columns in `col_morg` (and also inspect `~col_morg` separately to quantify how much signal lives outside `M_org`).
5. **`exon_linkage` (bonus splice/gene-structure check on `chr5_loci_1bp`):**
   - For `PFA_0310c` and `PFA_0665w`, define `exon_k_present[s]` = sample hits `>= 50%` of unmasked 25-bp-spaced k-mers in exon `k`, and `intron_k_present[s]` similarly in intron `k`.
   - Report `count(exon1 & exon2)` vs `count(exon1 & intron1)` vs `count(exon1 & intergenic_1)`.

---

## 5. Metrics & Go / No-Go Decision Gate

`proto_eval_cooccur.py` must emit a single summary TSV/markdown report comparing all 5 modes side-by-side against the existing `HUMAN` `sum-query` baseline (`rho(CDS) = -0.035`, `CDS/intergenic = 0.82×`, `AUC = 0.475`) and `LexicMap` (`rho(CDS) = +0.446`, `CDS/intergenic = 1.97×`):

### Required Metrics
1. **Chr5 200 bp windows (`all` and `excl-rRNA`):**
   - `rho(score, CDS density)` and `rho(score, LexicMap HSP density)`
   - `mean` and `median` in `CDS >= 50%` vs `intergenic == 0%` (and ratio)
   - `AUC(CDS >= 80% vs intergenic == 0%)` via Mann-Whitney U
   - **Null check:** mean, p99, and max score across `dctrl` 200 bp windows (confirm `dctrl` collapses to `~0` under `m`-of-`w`)
2. **Chr5 flagged-gene separation (`chr5_loci_1bp` + `chr5_grid25`):**
   - Rank and absolute score of positive blood-stage genes (`PFA_0310c`, `RESA`, `PFA_0665w`) vs artifact outliers (`PFA_0615w`, `PFA_0660w`) vs `28S_rRNA` vs `intergenic_{1,2}`
3. **1-bp Exon vs Intron Contrast (`chr5_loci_1bp`, for `PFA_0310c`, `RESA`, `PFA_0665w`):**
   - `mean` / `median` score inside CDS exons vs inside introns vs `±500 bp` flanks
   - Exon/intron ratio and boundary drop profile (`[-50, 0)` exon vs `[0, +50)` intron across junctions)

### Decision Criteria (Before Modifying `kmindex` C++)
- **GO — Implement `window-and-query` and/or `--sample-mask` in `kmindex` C++:**
  - `rho(score, CDS density) >= +0.20` (excl-rRNA) **AND** `CDS/intergenic >= 1.5×` **AND** `AUC(CDS >= 80% vs intergenic) >= 0.65` **AND** `dctrl` 200 bp mean `< 0.1 × CDS mean` **AND** on `chr5_loci_1bp`, multi-exon genes show `exon > intron` enrichment and `PFA_0310c`/`RESA`/`PFA_0665w` exceed `PFA_0615w`/`PFA_0660w`.
  - If `window_and` alone clears this bar → implement **`window-and-query` only** (zero marker dependency, fully reference-free!).
  - If only `masked_sum` or `combined` clears this bar (because contiguous `≥ 200 bp` non-*Pf* repeats/contaminants still swamp `window_and`) → implement **`--sample-mask` (+ optional `window-and`)** and pair with a cheap marker-scout pass.
- **NO-GO — Do NOT modify `kmindex`:**
  - If across all 3–4 tested shards *every* mode stays at `rho(CDS) < +0.10` or `AUC < 0.58` or `exon <= intron` (e.g., too few *Pf* samples per shard even after `M_org` isolation, or transcriptomic reads/contigs in those samples don't resolve exons cleanly). Keep `kmindex` as organism/marker presence screening and rely on `LexicMap`/alignment for gene models.

---

## 6. Execution Sequence Checklist

1. Run `bin/proto_make_queries.py` locally (or on Vista); verify FASTA counts (`10`, `7`, `51,268`, `~26,100`) and `proto_manifest.json`.
2. On Vista workdir (containing `logan_sums_work/` + `kmindex-install/`): run **Preflight Gate** (`test_preflight.fa` on `TRANSCRIPTOMIC_INV_10`). Stop and diagnose if `< 10` records return or counts disagree with `sum-query`.
3. Submit `bin/proto_scout.slurm` on `TRANSCRIPTOMIC_HUMAN` (48 shards, `%8` throttle) and `TRANSCRIPTOMIC_INV_20`. Run `bin/proto_select_shards.py` to pick the top 2–3 *Pf*-rich `HUMAN` shards + 1 zero-*Pf* shard and export `proto_morg/<SHARD>.json`.
4. Submit `bin/proto_query_pack.slurm` on those 4–5 shards (`INV_20` + selected `HUMAN` shards) for `chr5_grid25.fa` and `chr5_loci_1bp.fa`, packing immediately to `.npz` and verifying row popcounts before deleting raw JSONs.
5. `rsync` `proto_packed/` and `proto_morg/` back (or run on compute node with clean `PATH`), execute `bin/proto_eval_cooccur.py`, and evaluate against the §5 Go/No-Go gate.
