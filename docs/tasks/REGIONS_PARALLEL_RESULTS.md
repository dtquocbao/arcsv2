# Region partition results (1.10.0)

Code is on `feat/regions-parallel`. It is not merged. Host `pytest -q` is the check recorded below. The dev-image pytest, the `1.10.0-rc1` caller image, and the Grace HG00733 run are still for Bao.

## Region file

`python/arcsv2/data/regions_grch38_drbo.txt` is committed unchanged (30 lines, SHA256 `d40cdd2bf84684dce19e93ca605290937a2d00e93ddda2b791c1a76faf51d0fd`).

| Chromosomes | Regions |
|:--|:--|
| chr1–chr8 | two each, split at the centromere, for example `chr1:0-122503247` and `chr1:124785432-248956423` |
| chr9–chr22 | one whole chromosome each |
| chrX, chrY | absent |

`parse_region` is unchanged.

- A written start of `0` becomes `start = -1` after the 1-based to 0-based conversion. `iter_bam` calls `pysam.fetch(chrom, start or 0, end)`. `-1` is truthy, so the negative start is passed through and is not rewritten to 0 in this code. The Rust loader builds the samtools region string `chrom:(start+1)-end` (`native/arcsv2-native/src/bam_load.rs`), so a parsed start of -1 becomes the text `chrom:0-end`. The half-open window filter (`_in_window` / Rust `in_window`) drops a read only when its aligned end is `<= start`. Nothing that ends at 0 or later is dropped by `start = -1`.
- The right-hand chr1 region ends at `248956423`. chr1 in GRCh38 has `248956422` bp (`GRCH38_CHR1_BP`). That end is passed through to the fetch and to the window filter. A read is dropped only when `read.start >= end`, so an alignment that starts at the one-past-the-end coordinate `248956422` is kept, and every alignment that starts on a real base of chr1 is kept as well. The test that pins both quirks is `test_zero_start_and_past_the_end_are_not_rewritten`.

BED lines (0-based, half-open, three columns) are accepted as an extra file format. They are not passed through `parse_region`, so a BED start of 0 stays 0. The lab file is not BED.

## `PRIMARY_CHROMS`

The tuple is still chr1–22 and chrX. It was not edited.

| Use | What this change does |
|:--|:--|
| `python/arcsv2/run.py` `PRIMARY_CHROMS` | Unchanged. `parse_chroms(None)` still returns it. `--regions whole` with no `--chroms` uses it, which is the 1.9.0 chromosome set. |
| `python/arcsv2/run.py` `resolve_run_regions` | `--regions default` (the new default) uses the chromosomes in the lab file instead, chr1–22, no chrX. |
| `tests/test_run.py` `test_parse_chroms_default` | Still asserts `parse_chroms(None) == PRIMARY_CHROMS`. |
| `workflows/label.smk` and `scripts/hpc/` | They do not import `PRIMARY_CHROMS`. Chromosomes come from the Snakemake config. Left whole-chromosome so the ML training tables stay as they were built. |
| `python/arcsv2/batch.py` | Passes `--regions` through to `run_sample`. No chromosome list of its own. |
| Studio and dashboard | No use of `PRIMARY_CHROMS`. |
| `python/arcsv2/fetch.py` `REQUIRED_CONTIGS`, `scripts/ml0_progress.py`, `scripts/select_ml2_samples.py` | Separate chr1–22+chrX lists. Not `PRIMARY_CHROMS`. Not changed. |

## Tests

- `tests/test_regions.py`: lab-file hash, both line formats, comments, unsorted and overlapping input, `--chroms chrX` adding one whole region, job choice (30 cores and 128 GB are limited by memory on the lab lengths), no 16-thread cap, calls within 10 kb of a split, and byte identity of region tabs with `call_sam` on a SAM fixture (the host has no pysam). `--regions whole` matches one whole-chromosome `call_sam`.
- `tests/test_run.py`: explicit `--jobs` still gives one core per task when `--threads-per-job` is 1.
- `tests/test_compare_region_calls.py`: the Grace comparison helper.

Host `pytest -q` (2026-12-15): **265 passed, 25 skipped** in 166.66s. The host has no pysam and no `arcsv2_native`, so the byte-identity check uses a SAM fixture through the same `call_sam` path. The dev-image pytest is still open.

## Left for Bao

1. Full pytest in the dev image. Build `arcsv2-caller:1.10.0-rc1` with `scripts/test_caller_rc.ps1` (or `.sh`) and the tag override, then `scripts/smoke_caller_image.ps1`. The rc scripts still default to the 1.9.0 tag so a plain run does not overwrite it:

   ```bash
   CALLER_RC_TAG=arcsv2-caller:1.10.0-rc1 CALLER_RC_VERSION=1.10.0-rc1 \
     CALLER_RC_TAR=arcsv2-caller_1.10.0-rc1.tar bash scripts/test_caller_rc.sh
   ```

   On PowerShell, set `CALLER_RC_TAG`, `CALLER_RC_VERSION`, and `CALLER_RC_TAR` the same way before `scripts/test_caller_rc.ps1`.

2. Copy the tar to Grace, build the SIF, and submit `scripts/hpc/regions_parallel_hg00733.sbatch` with `/usr/bin/sbatch`. One node, `-N 1`, `-n 1`, `--cpus-per-task=30`, `--mem=180G`, account `132702112504`, Singularity. The script compares three regions of chr1, chr2, and chr8 with `arcsv2 call --region`, then compares `merged.tab` with the 1.9.0 table at `$SCRATCH/arcsv2/data/caller_HG00733_rc3/HG00733/merged.tab` (override with `ARCSV2_BASELINE`). Per-region wall time and peak RSS are in `run_summary.json`. 1.9.0 on 8 cores was 46 min and about 3.5 CPU-hours.

3. Clinical ML, on the full image, models not retrained. `ml-predict` is not in the caller image.

   ```bash
   SIF=$SCRATCH/arcsv2/sif/arcsv2_1.9.0.sif
   MODEL=$SCRATCH/arcsv2/repo/export/ml2/test/final
   singularity exec -B /scratch "$SIF" arcsv2 ml-predict \
     --model "$MODEL" \
     --calls $SCRATCH/arcsv2/data/caller_HG00733_regions_110/HG00733/merged.tab \
     -o $SCRATCH/arcsv2/data/caller_HG00733_regions_110/HG00733.ml.tsv
   singularity exec -B /scratch "$SIF" arcsv2 ml-predict \
     --model "$MODEL" \
     --calls $SCRATCH/arcsv2/data/caller_HG00733_rc3/HG00733/merged.tab \
     -o $SCRATCH/arcsv2/data/caller_HG00733_rc3/HG00733.ml.tsv
   ```

   Pass rate is the fraction of rows with `ml_pass` true, per `sv_class`. `af_cohort` now divides by 30 region tables instead of one table per chromosome, so a score shift can come from that column as well as from the split calls. Insertions stay unlabelled.
