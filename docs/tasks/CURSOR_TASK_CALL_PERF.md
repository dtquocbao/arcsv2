# Cursor task: remove the single-threaded stages in `arcsv2 call` (identical output)

**Do not commit.** Leave all changes uncommitted for Bao to review.

## Why

Labeling-workflow performance on Grace is the current priority. Call is 95% of the workflow's SU.
The stage log of `arcsv2 call --engine rust` on HG03195 chr1 (55M alignments, 27M pairs, from
`scripts/hpc/bench_call_threads.sh`):

| Stage | 1 core | 8 cores | Scales? |
|---|---|---|---|
| load_bam (rust) | 1,222 s | 813 s | 1.5× (BGZF threads already on, `bam_load.rs` `set_threads`) |
| fit_libs | 115 s | 111 s | no |
| discover + blocks + build_graph | 100 s | 88 s | no |
| **insertions** (`place_novel_insertions`) | **610 s** | **571 s** | **no** |
| genotype | 3,358 s | 232 s | yes (14×) |
| total | 5,416 s | 1,825 s | 3.0× |

At 8 cores, 86% of the time is in single-threaded stages. In the perf1 benchmark (2 cores), chr2
and chr3 only got 1.28× and 1.04× faster, and a genome's wall time is set by them (100–150 min).

Two insertion sites are pathological: in the 1-core log, sites 3280→3608 took 205 s and
3608→3936 took 177 s, while every other block of 328 sites took 9–15 s.

**Splitting chromosomes was tried and rejected for now.** chr1 called in two halves was 2.2×
faster, but only 790 of 853 calls kept their coordinates (63 lost, 17 new). Each half fits its own
library model and RNG stream. The output must stay identical.

## What to do

### 1. Parallel insertion test (biggest, mostly Python)
- `python/arcsv2/engine/caller.py::place_novel_insertions` scores each candidate site:
  - ref path vs test paths for 5 sizes
  - `score_path`, `log_haploid`, `log_diploid`
- Check whether a kept insertion changes the graph that later sites see. Watch for:
  - appended insertion blocks in `graph.blocks`
  - edits to `by_block`, `sorted_edges` or `_blocks_near`
- **If sites are independent:**
  - score them in parallel with the same worker pattern genotype uses (`_geno_worker_init` / `_bind_geno_context`, process pool, `cfg.threads`);
  - then apply the winners in the original candidate order.
- **If they depend on earlier sites:**
  - score in parallel against the pre-loop graph;
  - apply sequentially in order, and re-score only the sites affected by an earlier placement.
  - The result must equal the sequential loop exactly.
- Keep the progress lines, and add a log line for any single site that takes more than 10 s (position, read count, sizes) so the pathological sites can be identified.

### 2. load_bam record loop (Rust, `native/arcsv2-native/src/bam_load.rs`)
- BGZF decompression is already threaded. The remaining cost is the per-record loop that builds pairs, breakpoints and splits.
- Profile it (`perf` or timers around the parse / pair-matching / breakpoint phases), and parallelise or optimise the hot part, for example:
  - rayon over decoded record chunks with a deterministic merge;
  - avoiding per-record allocations.
- The output order and contents of pairs / extras / splits / softclips must be unchanged.
- This needs a native rebuild (see "Image" below).

### 3. fit_libs (Python, `_fit_libs` / `engine/library.py`)
- 115 s for 27M pairs, single-threaded. Vectorise with numpy:
  - the insert filtering;
  - the per-library grouping;
  - the KDE / quantile steps in `fit_library`.
- Same floats out: compare `LibraryModel` fields to ≤1e-12, or exactly where possible.

### 4. Stage timings for the metrics tooling
- At the end of `call_sam`, write a `stage_times.json` next to `arcsv_out.tab` with seconds per stage: load_bam, fit_libs, discover, build_graph, insertions, genotype, total, plus threads.
- `scripts/hpc/run_metrics.py` can then report per-stage time across a whole run without needing the SLURM logs.

## Acceptance
- **Identical output:**
  - `arcsv_out.tab` md5 identical to the current code at threads 1, 2 and 4 on the chr20 test fixture used by the golden check;
  - a unit-test fixture for the insertion stage that compares the parallel and sequential paths.
- `pytest -q` passes, and so does the existing golden/sentinel check (`check_golden` fast mode).
- **Report** before/after stage times on whatever local BAM is available.
- **On Grace, Bao reruns:**
  - `scripts/hpc/bench_call_threads.sh`, with outputs that must match the current md5s `32c7967f3bbf` (chr20) and `08083814ec74` (chr1, HG03195);
  - `scripts/hpc/perf_bench_pilot.sh` with `PERF_TAG=perf2`.

## Image
- The call rule runs the `arcsv2` installed in the SIF (`ghcr.io/dtquocbao/arcsv2:1.6.1`), not the repo.
- Python-only changes can be benchmarked on Grace with `PYTHONPATH=$SCRATCH/arcsv2/repo/python` (the native module from the image stays compatible).
- Changes to `native/` need a new image: build, push as `1.7.0` with `scripts/publish_ghcr.ps1`, and pull the SIF on Grace (`scripts/hpc/pull_sif.sbatch`).
- Say which parts need the rebuild.
