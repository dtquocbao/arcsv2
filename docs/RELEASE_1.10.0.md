# ARC-SV2 1.10.0

`arcsv2 run` and `arcsv2 batch` call Dr. Bo's lab region list by default, with one core per task. The partition is the one Yuqiao used when the 1.9.0 caller image reproduced the lab's earlier records. The caller code version is 1.10.0. The published images are still 1.9.0 until `arcsv2-caller:1.10.0-rc1` is built and reviewed.

## What changed

- The default region list is `python/arcsv2/data/regions_grch38_drbo.txt` (30 regions). chr1–chr8 are split at the centromere. chr9–chr22 are whole chromosomes. chrX and chrY are not in the list.
- `--regions whole` is the 1.9.0 behaviour: one region per chromosome, chr1–22 and chrX, unless `--chroms` says otherwise.
- `--chroms` keeps regions on the named chromosomes. A chromosome the file does not list, such as chrX, is added as one whole chromosome. `--chroms chrX` alone calls only chrX. To keep the lab list and add chrX, name chr1–chr22 and chrX.
- `--threads auto` is the machine's CPU count, with no cap of 16. `--threads-per-job` defaults to 1 and is what `CallConfig.threads` receives. `--jobs 0` chooses `min(cores, regions, floor(free memory / mem_per_task))`. The old caps of 16 threads and 4 jobs are gone.
- `mem_per_task` uses the existing formula on the longest region, not the longest chromosome, and keeps the 4,000 MB floor until a real run remeasures it.
- Each chromosome BAM is extracted once. Its regions are called with `call_sam(..., start=, end=)`, the same path as `arcsv2 call --region`. The BAM is deleted when every region of that chromosome has finished.
- A split region is written to `sample/<chrom>/<start>-<end>/arcsv_out.tab`, using the coordinates as written in the region file. A whole chromosome stays at `sample/<chrom>/arcsv_out.tab`. The tables are concatenated in genome order and merge-filtered as before. Nothing special is done at the cut.
- Each region table counts as its own table in merge-filter, so `af_cohort` uses 30 tables for the lab list rather than one table per chromosome. `af` is still the call's own allele fraction.
- The start line is `regions=N jobs=J threads_per_job=T mem_per_task≈X GB`. The same values, each region's wall time and peak RSS, and the count of merged calls within 10 kb of a split are in `run_summary.json` and `stage_times.json`.

## What did not change

- `parse_region` is unchanged. A written start of 0 is still passed on as `start = -1`, and a right-hand end is still kept when it is one past the chromosome length.
- `PRIMARY_CHROMS` is unchanged. The Grace label workflow stays whole-chromosome, because the ML training data were built that way.
- The ML models are not retrained.

## What is left to measure

Build `arcsv2-caller:1.10.0-rc1` and run `scripts/hpc/regions_parallel_hg00733.sbatch` on Grace (one node, 30 cores, 180 GB). Compare the three region tabs, the merged calls against the 1.9.0 whole-chromosome table, and the runtime. Then score both merged tables with `ml-predict` on the full image. Commands are in [REGIONS_PARALLEL_RESULTS.md](tasks/REGIONS_PARALLEL_RESULTS.md).
