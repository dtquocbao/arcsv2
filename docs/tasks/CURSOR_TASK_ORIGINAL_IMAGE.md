# Cursor task: Docker image of the original ARC-SV (`arcsv-original`)

**Goal:** Dr. Bo wants a Docker image of the **original ARC-SV** (SUwonglab/arcsv, Zhou, Arthur, Guo et al., *Cell* 2024) first, before the ARC-SV2 caller image, so his lab and BCM can run the published tool exactly as released. It is a third image, separate from `arcsv2` (full) and `arcsv2-caller`.

**Hard rules:**
1. **No change to the original code.** Install upstream as released, at a pinned commit, with its own lock file. No patches and no sed edits.
2. Anything we add (the whole-genome wrapper, the smoke script) lives outside the original package and is clearly ours.
3. **No AI attribution** in commits (`.cursor/rules/commits.mdc`).

## What upstream looks like (checked 2026-12-10)
- **Repo:** https://github.com/SUwonglab/arcsv. Latest release is tag `v0.9.7` = commit `afdd9e52952d8a23c559f6faadab3efe11c9b4eb` (2026-10-06). Master is one commit ahead (`f605f7c`, lock-file security bumps for dev tools only).
- **Packaging:**
  - `pyproject.toml` (hatchling) plus `uv.lock`; `requires-python >= 3.9`;
  - deps: igraph, matplotlib, numpy, pyinter, pysam, scikit-learn;
  - console script `arcsv`.
- **Commands:**
  - `arcsv call -i reads.bam -r chrom[:start-end] -R reference.fasta -G gaps.bed -o outdir` runs **one chromosome at a time** and is single-threaded;
  - `arcsv filter-merge [opts] arcsv_chr*`. The README's recommended setting is `--min_size 50 --no_insertions`.
- **Data in the repo:**
  - `resources/hg38_gap.bed` (+ hg19, GRCh37);
  - `example/` (input.bam, reference.fa, gaps.bed, `expected_output.tab`) for the install check: `arcsv call -i example/input.bam -r 20:0-250000 -R example/reference.fa -G example/gaps.bed -o out`, then `diff out/arcsv_out.tab example/expected_output.tab`.
- **CRAM:** the original opens reads with `pysam.AlignmentFile(path)` and no reference. A CRAM would make htslib fetch reference sequences by MD5 from the internet, which fails on clusters. So our wrapper turns CRAM into per-chromosome BAMs first (below); the original only ever sees BAM.
- **Note:** our earlier head-to-head (`docs/ORIGINAL_COMPARISON.md`) used the older `dd6f795`. v0.9.7 adds a modernised codebase, `-t highsplit`, and a fix to `-t vhigh` (non-default). Default calling should match; the smoke test confirms the example still matches `expected_output.tab`.

## Changes

### 1. `docker/original/Dockerfile` → `ghcr.io/dtquocbao/arcsv-original:0.9.7`
- **Build stage:**
  - `git clone https://github.com/SUwonglab/arcsv.git` and `git checkout afdd9e52952d8a23c559f6faadab3efe11c9b4eb`;
  - **fail if `git rev-parse HEAD` differs**;
  - install with **uv from the upstream lock**: `uv sync --frozen --no-dev` into `/opt/arcsv/.venv`, Python 3.12, so dependency versions are exactly upstream's;
  - keep `resources/` and `example/`.
- **Runtime stage:**
  - small base (e.g. `mambaorg/micromamba:2.0.5` with `samtools` from bioconda, or `python:3.12-slim` plus Debian `samtools` / `tabix`; pick one and say why);
  - copy the venv and the upstream source tree to `/opt/arcsv`, non-root user, `WORKDIR /work`, `ENTRYPOINT ["arcsv"]`;
  - `ENV ARCSV_GAPS_HG38=/opt/arcsv/resources/hg38_gap.bed`;
  - labels: `org.opencontainers.image.source=https://github.com/SUwonglab/arcsv`, `revision=afdd9e5…`, `version=0.9.7`.
- **Build-time checks:**
  - `arcsv --version` prints 0.9.7;
  - `python -c "import arcsv, pysam, igraph, sklearn"`;
  - `samtools --version`.
- Add a `.dockerignore` for this build context (build from `docker/original/`, so the arcsv2 repo isn't sent).
- **Size:** report it. A few hundred MB is expected.

### 2. Whole-genome wrapper (ours): `docker/original/arcsv-genome`, installed in the image on PATH
- A bash script; the original stays untouched. Usage:
  `arcsv-genome -i sample.{bam,cram} -R ref.fa -o out [-G gaps.bed] [-j JOBS] [--chroms chr1,...] [--keep-work] [--filter "--min_size 50 --no_insertions"]`
- **Default chromosomes:** chr1–chr22 and chrX, matched to the input's naming (`chr1` or `1`) from the header.
- **Default gaps:** `$ARCSV_GAPS_HG38` when the names are `chr*`; otherwise require `-G`.
- **Per chromosome, in parallel with `-j` jobs** (default 4; each `arcsv call` is single-threaded):
  1. **BAM input:** pass it straight to `arcsv call -r chrN`. **CRAM input:** `samtools view -b -T ref -o work/chrN.bam in.cram chrN && samtools index`, then call on that BAM.
  2. `arcsv call -i <bam> -r chrN -R ref -G gaps -o out/arcsv_chrN`.
  3. Delete `work/chrN.bam` unless `--keep-work`.
  4. Log per chromosome to `out/logs/chrN.log`, with wall time.
- **Resume:** skip a chromosome whose `out/arcsv_chrN/arcsv_out.tab` exists and is non-empty.
- **Fail clearly** if any chromosome fails (list them), and still leave the others' results.
- **Then:** `arcsv filter-merge <--filter args, default "--min_size 50 --no_insertions" per the upstream README> out/arcsv_chr*`, output in `out/`. Check what file name filter-merge writes and document it.
- **CRAM reference check:** before starting, compare the CRAM `@SQ` chr1 length (or `1`) with the `.fai`, and stop on a mismatch.
- **Write `out/run_info.txt`:** image version and commit, command, chromosomes, jobs, filter args, start/end time.

### 3. Smoke script: `scripts/smoke_original_image.{sh,ps1}`
- Image size; `arcsv --version`.
- **The upstream example inside the image:** run `arcsv call` on `/opt/arcsv/example`, then `diff` against `expected_output.tab`. It must be identical; print `EXAMPLE OK`.
- `arcsv-genome --help` works.

### 4. Publish
- `scripts/publish_ghcr.{sh,ps1}`: support `IMAGE_NAME=arcsv-original`. Push `$VERSION_TAG` and `latest` only, like `arcsv2-caller`. Today any name other than `arcsv2-caller` falls into the `arcsv2` branch (`latest-dev`, `ml0`); fix it so only `arcsv2` gets those tags.
- Default `SRC_IMAGE` = `arcsv-original:$VERSION_TAG`.

### 5. Docs
- **`docs/ORIGINAL_IMAGE.md`:**
  - what the image is (unmodified upstream v0.9.7, commit, licence MIT, citation);
  - Docker and Singularity commands (`--user "$(id -u):$(id -g)"` for Docker);
  - `arcsv call` for one chromosome and `arcsv-genome` for a whole sample;
  - the CRAM note;
  - the filter-merge defaults;
  - a PBS example (BCM) and a Slurm example (Grace), with resources filled in from the Grace acceptance run;
  - outputs, linking upstream's "Description of output".
- **README:** add the third image to the "Docker images" table (`arcsv-original`, original ARC-SV unmodified, for Dr. Bo's lab / BCM, 0.9.7), plus a short section linking `docs/ORIGINAL_IMAGE.md`.

## Acceptance (Bao runs after review)
1. Laptop:
   ```
   docker build -t arcsv-original:0.9.7 docker/original
   smoke_original_image.ps1   # → EXAMPLE OK
   ```
   Publish with `IMAGE_NAME=arcsv-original VERSION_TAG=0.9.7` and make the package public.
2. Grace, HG00733, using the CRAM at `$SCRATCH/arcsv2/data/samples/HG00733/`: `singularity pull`, then one job with `-c 8 --mem 64G -t 24:00:00`:
   ```
   arcsv-genome -i HG00733.final.cram -R ref/GRCh38_full_analysis_set_plus_decoy_hla.fa -o data/orig_HG00733 -j 8
   ```
   The original is single-threaded and slower (chr20 took 24 min in October), so allow time.
3. Report wall time, MaxRSS, per-chromosome times, and the number of calls before and after filter-merge.
4. Those outputs also become the reference for Yuqiao's column comparison (af, bp_uncertainty, sv_bp_uncertainty, pe_support vs ARC-SV2).

## Paste-in prompt
> Implement `docs/tasks/CURSOR_TASK_ORIGINAL_IMAGE.md`. Build an image of the unmodified original ARC-SV: clone SUwonglab/arcsv at commit afdd9e52952d8a23c559f6faadab3efe11c9b4eb (tag v0.9.7), fail if HEAD differs, install with `uv sync --frozen --no-dev`, and never patch its source. Add our own `arcsv-genome` wrapper (per-chromosome calls in parallel, CRAM to per-chromosome BAM with samtools, resume, cleanup, then `arcsv filter-merge`), a smoke script that runs the upstream example and diffs `expected_output.tab`, publish-script support for `IMAGE_NAME=arcsv-original` (tags: version + latest only), `docs/ORIGINAL_IMAGE.md`, and the README images table. Report the image size and the smoke output. Don't commit, and never add AI co-author lines.
