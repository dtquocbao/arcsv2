# Cursor task: Dr. Bo's region partition and one core per task by default (1.10.0)

**Branch:** `feat/regions-parallel` from `master`. No AI attribution in commits. Don't merge; leave the branch for review.

## Why
Yuqiao (Dr. Bo's lab) ran the 1.9.0 caller image with the lab's region list, and it reproduced their earlier records exactly. Their list splits chr1–8 into several regions, keeps chr9–22 whole, and leaves out chrX and chrY.

`arcsv2 run` was not faster than their original pipeline: 7.56 vs 7.27 CPU-hours, with no gain in wall time. The cause is `resolve_jobs` in `python/arcsv2/run.py`:
- it caps parallel jobs at 4;
- it sizes memory for the largest chromosome (about 9 GB for chr1);
- it gives each job `threads // jobs` threads, and most of a call doesn't use them.

They used 30 concurrent single-core tasks before. They asked for:
1. their partition as the default;
2. more concurrent tasks by default, with one core each.

## Inputs
- **The file:** Yuqiao's list is already at `python/arcsv2/data/regions_grch38_drbo.txt` (untracked; commit it unchanged). Ship it with the package and with both images (check `pyproject.toml` package data and `Dockerfile.caller`). It has 30 lines, one region string per line, in exactly the form he passed to `arcsv2 call --region`:
  - chr1–chr8 are split in two at the centromere, e.g. `chr1:0-122503247` and `chr1:124785432-248956423`;
  - `chr9` … `chr22` are bare chromosome names.
- **Parse each line with `parse_region` in `pipeline.py`, and change nothing.** His run reproduced the lab's records only through this exact path. Two quirks have to stay as they are:
  - a `0` start becomes `start = -1` after the 1-based → 0-based conversion;
  - the right-hand regions end one past the chromosome length (`248956423` for chr1, which has 248,956,422 bp).
  
  Trace what `call_sam` / `load_region` do with each quirk (clamp? ignore?), write it down in the results doc, and add a test that pins it. Don't "fix" either quirk here.
- **Other region files** (for `--regions FILE`): the same one-region-per-line format, plus 3-column BED lines (0-based, half-open), detected per line. Lines starting with `#` and blank lines are skipped.
- **Errors:** stop with a clear error if regions on one chromosome overlap or are unsorted.

## Changes

### 1. Regions in `run` and `batch`
- **New option `--regions FILE|default|whole`, default `default`:**
  - `default` means the bundled lab list.
  - `whole` means one region per chromosome, the 1.9.0 behaviour.
  - `--chroms` still works: with `whole` it picks the chromosomes; with a region file it keeps only regions on those chromosomes.
  - `--chroms chrX` together with `--regions default` adds chrX as one whole region. Document this.
- **Default chromosome set:**
  - With the bundled list, the default chromosomes are those in the list (chr1–22, no chrX/chrY).
  - Do not change `PRIMARY_CHROMS` itself. Grep every use, including the Snakemake workflow, `batch`, the studio/dashboard and the tests, and list them in the results doc.
  - The Grace label workflow (`workflows/`, `scripts/hpc/`) stays whole-chromosome, because the ML training data were built that way.
- **Extraction and calling:**
  - Extract each chromosome's BAM once (`extract_chrom_bam`), as now.
  - Call each region from that BAM with `call_sam(..., start=, end=)`, using exactly the code path of `arcsv2 call --region chrom:start-end`, which is what Yuqiao ran. Region results must be byte-identical to that command on the same BAM, with the same gaps and config.
  - Delete a chromosome's BAM only when all of its regions are done.
- **Output:**
  - One tab per region: `sample/<chrom>/<start>-<end>/arcsv_out.tab`, or `sample/<chrom>/arcsv_out.tab` for a whole chromosome.
  - Concatenate them in genome order, then run merge-filter as now.
  - Resume: a region whose tab exists and is not empty is skipped, as chromosomes are today.
- **Boundaries:** handle calls at region boundaries the way the lab's original pipeline did, which means none. Concatenate and merge-filter, nothing else. Report how many merged calls lie within 10 kb of a split point.

### 2. One core per task, more tasks
- **`--threads-per-job` defaults to 1** for `run` and `batch`, and the value is passed to `CallConfig.threads`.
- **`--jobs` 0 (auto) chooses `min(cores, regions, floor(free_mem / mem_per_task))`:**
  - `cores` is the `--threads` value, where `auto` now means `os.cpu_count()`;
  - remove the cap of 16 in `resolve_threads` and the cap of 4 in `resolve_jobs`.
- **`mem_per_task`:**
  - use the existing formula on each region's length, not the largest chromosome's;
  - plan with the largest region in the list;
  - keep the 4,000 MB floor until it is re-measured (below).
- **Scheduling:** start the longest regions first and use one `ProcessPoolExecutor`. The extraction of a chromosome must finish before its regions are called. Simplest acceptable approach: an extract stage with `jobs` workers, then a call stage with `jobs` workers.
- **Logging:** print one line at the start, `regions=N jobs=J threads_per_job=T mem_per_task≈X GB`, and write the same values to the run's metadata JSON.
- **Peak memory:** record each region's peak RSS and wall time in `stage_times.json` (or the run metadata), so the memory formula can be recalibrated from real runs.

### 3. Docs and version
- **Version:** 1.10.0. Release notes go in `docs/RELEASE_1.10.0.md`.
- **README:** the caller-image section and the `run` example get the new defaults, `--regions whole` for the 1.9.0 behaviour, and a note that chrX/chrY are off by default (`--chroms` adds chrX).
- **Credit:** say the partition comes from Dr. Bo's lab pipeline.

### 4. Tests
- **Parsing:** both line formats, comments, unsorted or overlapping input giving an error.
- **`--regions whole`:** reproduces the 1.9.0 per-chromosome tables byte-for-byte on the test fixtures.
- **Region path:** on a fixture BAM split into two regions, `run`'s region tabs are byte-identical to two `arcsv2 call --region` runs.
- **Job resolution:** unit tests for the job choice with mocked `cpu_count` and `MemAvailable`. For example, 30 cores and 128 GB give `jobs` limited by memory.
- `pytest -q` passes.

## Acceptance (Bao runs after review)
1. **Laptop:** full pytest in the dev image; build `arcsv2-caller:1.10.0-rc1` with `scripts/test_caller_rc.ps1`; run `smoke_caller_image.ps1`.
2. **Grace, HG00733** with the rc1 SIF, on one node with `-n 1 --cpus-per-task=30` and about 180 GB memory. Give an sbatch for this, using `/usr/bin/sbatch`, `-N 1`, account 132702112504, Singularity. Compare:
   - (a) the region tabs against `arcsv2 call --region` for 3 regions of chr1, chr2 and chr8 (must be identical);
   - (b) merged calls against 1.9.0 whole-chromosome: shared fraction overall and near split points, plus the chrX calls lost;
   - (c) wall time, CPU-hours and peak RSS per region, against 1.9.0 (46 min, 3.5 CPU-hours on 8 cores).
3. **Clinical ML:** score the region-split HG00733 calls with `ml-predict` and report the pass rate per class against the 1.9.0 calls. The models are not retrained.

## Report
Write results to `docs/tasks/REGIONS_PARALLEL_RESULTS.md`:
- the region file summary;
- every `PRIMARY_CHROMS` use and what you did with it;
- the test list;
- what is left for Bao to run.
