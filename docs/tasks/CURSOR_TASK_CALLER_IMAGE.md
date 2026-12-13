# Cursor task: caller-only image for BCM (`arcsv2-caller`)

**Goal:** give Baylor (BCM) the upgraded ARC-SV, with the same scope as the original ARC-SV: BAM/CRAM in, SV calls out as `.tab` and VCF. No labelling, no haplotypes, no ML filter. It should be faster than the original and ship as a small Docker image (and SIF). The full image is about 10 GB, mostly build toolchains and ML/dashboard packages that a caller doesn't need.

**Hard rules:**
1. **Calls are unchanged.** For the same input, the caller image must give byte-identical per-chromosome `arcsv_out.tab` and `merged.tab` to the validated Snakemake path (`fetch_region → call → merge`, image 1.7.5, clinical/ML2 merge-filter config). No algorithm changes in this task.
2. **The full image, the Snakemake workflow, clinical mode and labelling keep working unchanged.** All existing tests pass.
3. **No ML or label dependencies in the caller image:** no scikit-learn, xgboost, lightgbm, skops, mappy, minimap2, snakemake, streamlit, pandas, altair, pyarrow, rust, maturin, compilers, clang.

## What exists today (checked in the repo at `ee3cbe7`)
- **`arcsv2 run`** (`python/arcsv2/run.py`) is already a single-machine whole-sample command: extract chromosomes → `call` → merge-filter → summary. `arcsv2 batch` loops it over a manifest with failure isolation. This is the right entry point for BCM, but it is behind the Grace path in four ways:
  1. **Extraction:** `extract_chrom_bam` always runs `samtools view -u | samtools sort`. The Grace path (`workflows/fetch_region.py`, perf7) writes a direct `samtools view -1` slice when the CRAM header says `SO:coordinate`.
  2. **Ordering and disk:** all chromosomes are extracted serially into `_work/` before any call starts, and the BAMs are never deleted, so peak disk is about one whole extra BAM per sample.
  3. **Merge-filter:** `merge_chrom_tables` passes only `gaps`. The Grace/clinical path also uses `simple_repeats` and `segdups` (blacklist off), so `run`'s `merged.tab` differs from the validated one.
  4. **No sample-level VCF.** Only the per-chromosome `arcsv_out.vcf.gz` written by `call_sam` exists.
- **The merge loop is duplicated:** `cli.merge_filter_cmd` and `run.merge_chrom_tables`. There's also a quirk: the CLI calls `merge_calls(records, n_samples=len(tables))` with `sample = table.parent.name`. The Snakemake `merge` rule passes the 24 per-chromosome tables, so `af = ac / 48`, and `n_samples_called` counts chromosomes. `run` uses `n_samples=1`. **The validated `merged.tab` has the CLI behaviour.** To keep rule 1, the shared function must reproduce it exactly. Do NOT fix the quirk here; note it in the docs as a known issue (separate decision).
- **Runtime imports on the call path:** numpy, pydantic, typer, pysam, `arcsv2_native` (Rust wheel built with `OPENSSL_NO_VENDOR=1`, so it links the conda `libssl`), and the `samtools` binary. ML/label modules are imported lazily inside their commands.
- **`vcf.vcf_header`** always declares `MLPROB`, `MLCLASS` and `FILTER=MLFAIL`, even without a model.
- **`resolve_jobs`** already splits threads into chromosome jobs with at least 2 threads each (the measured 2-core sweet spot) and a memory check.

## Changes

### 1. One shared fetch helper
- Move the logic of `header_sort_order`, `fetch_uses_direct_slice`, `build_fetch_shell`, `sq_lengths`, `fai_lengths` and `reference_mismatch` into `python/arcsv2/fetch.py`.
- Keep `workflows/fetch_region.py` as a thin re-export, so `label.smk` and `tests/test_fetch_region.py` still work unchanged.
- `run.extract_chrom_bam` uses it:
  - read the header once per sample (`samtools view -H`);
  - write `samtools view -1 -T ref -o out src chrom` when the header has `SO:coordinate`, otherwise view | sort;
  - then index.
  - Add a `--fetch-sort auto|always|never` option to `run` / `batch` (default `auto`, same meaning as the `fetch_sort` config key).
- Keep the reference check: when the CRAM `@SQ` lengths disagree with the `.fai`, fail before calling (reuse `reference_mismatch`).

### 2. `run`: extract and call per chromosome
- Each chromosome job does extract → call → delete its `_work/{chrom}.bam` (+ `.bai`). Jobs run largest chromosome first.
- `--keep-work` keeps the BAMs.
- Peak disk becomes about `jobs ×` the largest chromosome BAM.
- Keep resume: a chromosome with a non-empty `arcsv_out.tab` is skipped.
- Add `--jobs N` to override `resolve_jobs`. Threads per job = `threads // jobs`, at least 1.
- Write `run_summary.json` beside `merged.tab` with what `print_run_summary` prints, plus image version, wall time per chromosome, and the BED files used with their sha256.

### 3. One merge-filter function
- Add `merge_filter.filter_and_merge(tables, *, simple_repeats, segdups, blacklist, gaps, min_size, sample_mode)` returning the merged rows.
- `cli.merge_filter_cmd` and `run` both use it. Delete `run.merge_chrom_tables`, or keep it as a wrapper for its tests.
- `sample_mode="per_table"` reproduces today's CLI exactly (`sample = table.parent.name`, `n_samples = len(tables)`). `run` must use this mode so its `merged.tab` equals the Snakemake one.
- Add a test that the CLI's output on the existing fixtures is byte-identical before and after the refactor.
- `run` / `batch` get `--simple-repeats`, `--segdups`, `--blacklist` (and keep `--gaps`).
  - Defaults: the bundled GRCh38 BEDs (see 4) when the reference is GRCh38 (chr1 length 248,956,422 in the `.fai`).
  - Otherwise gaps only, with a warning that the paper filter is off.
  - `--no-paper-filter` turns it off explicitly.

### 4. Bundled GRCh38 filter BEDs
- Ship `gaps.bed`, `segdups.bed` and `simple_repeats.bed` (bgzipped is fine if read support is added) under `/opt/arcsv2/ref_beds/GRCh38/` in the caller image, with a `SHA256SUMS`.
- **They must be byte-identical to the BEDs the validated runs used** (Grace: `$SCRATCH/arcsv2/ref/{gaps,segdups,simple_repeats}.bed`).
  - Bao copies them into `export/ref_beds/GRCh38/`.
  - Commit them if each is under 25 MB gzipped. Otherwise add a build step that runs `scripts/fetch_filter_beds.py` and checks the result against the committed `SHA256SUMS`; the build fails on a mismatch.
- Blacklist stays off by default (matches ML2/clinical).

### 5. Sample-level VCF without ML
- `run` writes `{sample}/{sample}.arcsv2.vcf.gz` (+ `.tbi`) from `merged.tab` with `vcf.write_vcf_gz(..., model=None)`: all records PASS, sorted, contigs from the `.fai`. Per-chromosome `arcsv_out.vcf.gz` stays as it is.
- `vcf_header`: emit the `MLPROB`, `MLCLASS` and `MLFAIL` lines **only when `model` is set**.
  - The clinical `ml-vcf` always passes `--model-name`, so its header is unchanged. Confirm `tests/test_clinical_vcf.py` still passes and add an assertion that a clinical header still has these lines.
  - Add a test that a no-model header has none of them.
- Note in `docs/OUTPUT.md` that, as in the original ARC-SV, the `.tab` is the full-detail record and the VCF is the standard exchange format.

### 6. Slim image: `Dockerfile.caller` (multi-stage)
- **Stage `build`:** the current base, plus `environment.build.yml` with only python 3.11, rust, maturin, compilers, binutils, pkg-config, openssl, clangdev, libclang, patchelf, pip.
  - Build two wheels: `pip wheel --no-deps /src -w /wheels` (arcsv2) and `maturin build --release` (arcsv2-native).
- **Stage `runtime`:** `mambaorg/micromamba:2.0.5` plus `environment.caller.yml`: python=3.11, numpy, pydantic>=2, typer>=0.12, pysam>=0.22, samtools>=1.20, openssl. Pin versions to what is in the 1.7.5 image (check `micromamba list` there), so numpy/pysam don't drift.
  - `pip install --no-deps /wheels/*.whl`, then `micromamba clean --all --yes`, remove `pip` caches, `*.a`, `include/`, `share/doc`, `__pycache__`.
  - Copy in the BEDs from step 4. Set `ARCSV2_EDITION=caller` and the `LABEL` version. `ENTRYPOINT ["arcsv2"]`, `WORKDIR /work`, non-root user like today.
- **Build-time checks in the runtime stage** (the build fails if any fails):
  - `ldd` on the `arcsv2_native` `.so`: no "not found";
  - `arcsv2 --version`;
  - `python -c "import arcsv2_native, pysam"`;
  - `python -c "import sklearn"` must FAIL.
- **Size target:** at most 1.5 GB uncompressed (`docker image ls`). Report the real number. If it's well above, list the biggest layers (`docker history`) before trimming further.
- **Caller edition guard:** when `ARCSV2_EDITION=caller`, the `ml-*`, `dashboard`, `mmi-validate` and label commands exit with code 2 and `"<command> is not included in the arcsv2-caller image; use ghcr.io/dtquocbao/arcsv2"`, instead of an ImportError traceback. `--help` can list them, or hide them; pick the simpler option.
- `apptainer.caller.def` / docs: `apptainer build arcsv2-caller.sif docker-daemon://arcsv2-caller:<ver>`.
- **Publish:** `publish_ghcr.ps1` / `.sh` take `IMAGE_NAME` (default `arcsv2`, so today's calls are unchanged). With `IMAGE_NAME=arcsv2-caller`, push `ghcr.io/dtquocbao/arcsv2-caller:$VERSION_TAG` and `:latest`. Don't push `:ml0`.
- `.dockerignore` already excludes data. Also exclude `export/` except `export/ref_beds/**`, plus `bench/`, `archive/`, `tests/` and `docs/` from the caller build context.

### 7. Tests and smoke checks
- **Unit tests (run in the full dev image as today):**
  - fetch helper reuse;
  - `filter_and_merge` per_table equals the old CLI output byte for byte;
  - `run` with BEDs on the `test_run.py` fixtures;
  - VCF no-model header;
  - caller-edition guard message.
- **`scripts/smoke_caller_image.sh` (and `.ps1`):**
  - image size;
  - `--version`;
  - the import checks above;
  - `arcsv2 run` on the bundled demo BAM (`python/arcsv2/dashboard/demo/example_bam/`) → `merged.tab` + VCF exist and `bgzip -t` / pysam open passes;
  - **parity:** the same `arcsv2 call` on the golden fixtures in both images (`arcsv2:ml0` and `arcsv2-caller`) gives md5-identical `arcsv_out.tab`.
- **Timing line:** the smoke script prints the wall time of the demo run.

### 8. Docs
- **`docs/BCM_QUICKSTART.md`:**
  - what the caller does and doesn't do;
  - inputs: indexed BAM/CRAM; for CRAM, **the reference the CRAM was written with** (`run` checks the `@SQ` lengths);
  - the docker and singularity commands, for example:
    `docker run --rm -v $PWD:/work ghcr.io/dtquocbao/arcsv2-caller:<ver> run -i sample.cram -R ref.fa -o out --threads 8`;
  - a **PBS job script example** (BCM uses PBS), with `#PBS -l nodes=1:ppn=8,mem=32gb,walltime=...`. Fill in from the Grace acceptance run below;
  - output files (link `docs/OUTPUT.md`);
  - expected resources per 30x genome;
  - the `af` known issue from section 3.
- **README:** a short "Caller-only image (for other labs)" section that links the quickstart.

## Acceptance on Grace (Bao runs this after the code review)
Sample **HG00733** (Dr. Bo's request, 2026-12-07), GRCh38 full analysis set.
1. **Reference result:** the Snakemake path with the 1.7.5 full image (`fetch_region → call → merge`) gives the per-chromosome `arcsv_out.tab` and `merged.tab`. Also run the 1.6.1 baseline with the old 1-CPU allocation (Dr. Bo's "installed as is" question).
2. **Caller result:** in the caller SIF, one job with `-N 1 -n 1 --cpus-per-task 8 --mem 32G`:
   `arcsv2 run -i HG00733.final.cram -R $REF -o out --threads 8` (default bundled BEDs).
3. **Compare:**
   - md5 of all 24 `arcsv_out.tab` files and of `merged.tab`: caller = 1.7.5 = 1.6.1;
   - VCF body (`zcat | grep -v '^##'`) of `{sample}.arcsv2.vcf.gz` from the caller vs the same `merged.tab` written with the full image's `vcf.write_vcf_gz(model=None)`.
4. **Report:**
   - image size (full vs caller);
   - SIF size;
   - wall time;
   - peak RSS (`sacct MaxRSS`);
   - CPU-hours;
   - peak `_work` disk.

## Out of scope
ML, labels, Snakemake profiles, a PBS Snakemake profile, any change to calls, and fixing the `af` quirk.

## Paste-in prompt for Cursor
> Implement `docs/tasks/CURSOR_TASK_CALLER_IMAGE.md` in this repo. Rule 1 is absolute: `arcsv_out.tab` and `merged.tab` must stay byte-identical to the current Snakemake path, so reproduce the merge-filter CLI's per-table sample/n_samples behaviour exactly (don't fix the `af` quirk). Work in this order: (1) `arcsv2/fetch.py` refactor with `fetch_region.py` as a re-export, (2) `filter_and_merge` shared by the CLI and `run`, plus a byte-identity test against the old CLI output, (3) `run` per-chromosome extract→call→cleanup, `--jobs`, `--fetch-sort`, `--keep-work`, BED options, sample VCF, `run_summary.json`, (4) no-model VCF header, keeping the clinical header unchanged, (5) `Dockerfile.caller` multi-stage with `environment.build.yml` / `environment.caller.yml`, build-time checks and the edition guard, (6) publish scripts `IMAGE_NAME`, (7) `smoke_caller_image.sh`/`.ps1`, (8) `docs/BCM_QUICKSTART.md` + README section. Run the full test suite in the dev image and the smoke script on the caller image. Report the image size, test results, and anything in the doc that didn't match the code. Don't commit; leave the diff for review.
