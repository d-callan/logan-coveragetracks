# logan-coveragetracks

Per-k-mer breadth tracks from Logan production k-mer indexes, built without
modifying production data. Evidence layer for OmniPhyl.

## What this is

Logan's TRANSCRIPTOMIC_INV bin (34 shards, ~8k samples) is indexed with
kmtricks bloom-filter matrices. `kmindex sum-index` reduces each matrix
partition to a per-position *sample-breadth* count vector; `sum-query` then
queries those lightweight vectors instead of the full matrices. For a query
sequence of length L, each k-mer position gets a count in [0, n_samples]:
in how many samples of the bin does this k-mer appear. Summed across shards
= a planetary-scale breadth track per position.

Full design, safety analysis and incident log: see `queries/README.md` for
the query panel, and the working doc `logan-track-index.md` (brc-analytics
repo) for the project narrative.

## Production safety (read before running anything)

- Production indexes are NEVER written to. The compute farm is real
  directories containing file-level symlinks to production matrices
  (read-only mmap inputs) plus real writable `matrices/` output dirs.
  Do not symlink shard *directories* — kmindex resolves directory symlinks
  and writes into their targets (verified in v0.7.1 source, escape is real).
- Never pass `-e` or `-c` to sum-index/sum-query: those apply lossy FP
  corrections that alter counts.
- `sum-query` always with `-t 1` — threading bug in v0.7.1.
- Array submissions are throttled (`%4`) because reads stream from the same
  production scratch filesystem live services use.

## Layout

```
bin/
  fetch_reference.py    NCBI RefSeq accession -> genome fasta (+ provenance json)
  make_queries.py       target fasta -> queries.fa with shuffled AT-matched controls
  setup_and_validate.sh one-time Vista setup: ARM build, farm, INV_10 validation gate
  sumindex_array.slurm  array: build sum vectors per shard (DONE 2026-12-05, 34/34)
  sumquery_array.slurm  array: sum-query per shard against queries.fa
  aggregate_tracks.py   sum per-shard results into composite tracks + provenance
  analyze_tracks.py     reproducible interpretation: stats, ceiling-artifact
                        characterization, decile shifts, k13 feature overlay
  extract_targets.py    pull gene/region sequences out of reference fasta+gff
docs/
  first-interpretation.md  first analysis writeup — every number reproducible
tracks-vista/           COMMITTED raw aggregated tracks + analysis_report.json
                        (small; lets anyone rerun the analysis offline)
queries/
  README.md             query panel design (targets + controls)
```

## Vista workflow

```bash
git clone <this repo> $SCRATCH/logan-coveragetracks && cd $SCRATCH/logan-coveragetracks
# all slurm scripts are $PWD-dependent: submit from the dir containing
# logan_sums_work/ (created by setup_and_validate.sh)

# 1. one-time: build kmindex (ARM), construct farm, validate on INV_10
bash bin/setup_and_validate.sh     # must print VALIDATION PASS

# 2. build all sum vectors (~26 min wall at %4 throttle)
sbatch --array=0-33%4 bin/sumindex_array.slurm

# 3. references + query panel
python3 bin/fetch_reference.py GCF_000002765.6 refs/   # Pf3D7
python3 bin/fetch_reference.py GCF_000146045.2 refs/   # yeast
python3 bin/fetch_reference.py GCF_000005845.2 refs/   # E. coli
python3 bin/fetch_reference.py GCF_000819615.1 refs/   # phiX174
# extract k13 + var region, build panel (see queries/README.md for exact cmds);
# the generated queries.fa is committed, so this step is only needed to
# regenerate or extend the panel

# 4. query array + aggregation
sbatch --array=0-33%4 bin/sumquery_array.slurm
python3 bin/aggregate_tracks.py track_query_out tracks   # run from the workdir

# 5. interpretation (also runnable offline on committed tracks-vista/)
python3 bin/analyze_tracks.py tracks queries.fa refs/GCF_000002765.6_genomic.gff
```

## Reproducing the analysis without cluster access

The aggregated tracks are committed (`tracks-vista/`, ~2M) so collaborators
can verify every number rather than trust this README:

```bash
git clone <this repo> && cd logan-coveragetracks
python3 bin/analyze_tracks.py tracks-vista queries.fa
```

That is the whole thing — the k13 CDS/UTR coordinates are hardcoded in the
script (documented in its docstring, derived from the GCF_000002765.6 GFF),
so nothing outside the repo is needed. The optional third argument reserves
a path to the Pf3D7 GFF for when the overlay generalizes beyond k13.

## Known sharp edges (all hit in production once)

- `set -o pipefail` + `ls ... | head` display pipes abort scripts via
  SIGPIPE — display pipes carry `|| true`.
- NEVER count glob matches with `ls glob | wc -l` under pipefail+set -e:
  an unexpanded glob exits ls=2 and the script dies silently inside the
  command substitution. Use `shopt -s nullglob` + array count.
- kmindex loads EVERY shard in index.json at construction regardless of
  `-n` — the farm must link all shards.
- kmindex error messages are swallowed to a bare `std::exception`;
  diagnose with `strace -f -e trace=openat`.
