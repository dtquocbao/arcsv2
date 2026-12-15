# ARC-SV2

ARC-SV2 is a clean-room reimplementation of ARC-SV (Zhou, Arthur, Guo et al., *Cell* 2024), a caller for complex structural variants (SVs), together with a machine-learning filter that scores its calls. The method spec is `../ARC-SV2 - From-Scratch Implementation Roadmap.md`.

**Status (December 2026)**

- **Release 1.9.0:** insertion calling follows the original ARC-SV leftover-read and hanging-read rules. Per-chromosome tables are no longer byte-identical to 1.6.1. See [docs/RELEASE_1.9.0.md](docs/RELEASE_1.9.0.md).
- **Agreement with the original ARC-SV (HG00733, 1.9.0):** 93% of the original's insertions and 91% of all calls are shared (1.8.1: 45% / 67%). Matched insertion scores have Spearman 0.994, and genotypes agree 99.4% of the time. Non-insertion precision against the HG00733 assemblies is 83.1% (original 81.3%). See [docs/RELEASE_1.9.0.md](docs/RELEASE_1.9.0.md).
- **Caller:** on the chr20 benchmark, 59.0% of ARC-SV2 calls validate, against 54.1% for the original ARC-SV. That difference alone is not significant (*p* ≈ 0.16). After Dr. Bo's XGBoost filter it is 89.8% vs 82.1% (*p* ≈ 0.033). See [Benchmarks](#benchmarks).
- **Label workflow on Grace:** about 6 SU per genome, down from 53, on the 1.7.5 byte-identical caller. The slowest chromosome finishes in under 10 minutes, down from 161. See [Performance on Grace](#performance-on-grace).
- **Caller-only image for other labs:** `ghcr.io/dtquocbao/arcsv2-caller:1.9.0` (589 MB; the full image is 16.6 GB). From 1.8.1, `merged.tab` `af` matches the original ARC-SV. The 1.8.0 HG00733 run took 44 min on 8 cores (3.4 CPU-hours); 1.9.0 is a different call set. See [Caller-only image](#caller-only-image-for-other-labs).
- **Caller 1.10.0:** `arcsv2 run` defaults to Dr. Bo's lab region list (chr1–22; chr1–8 split at the centromere) and one core per task. chrX and chrY are off. `--chroms` adds a chromosome the list does not contain, as one whole region. `--regions whole` is the 1.9.0 per-chromosome run, including chrX. The published image tag is still 1.9.0. See [docs/RELEASE_1.10.0.md](docs/RELEASE_1.10.0.md).
- **ML filter:** on the frozen 20-genome test set, average precision is 0.998 (deletion), 0.996 (duplication), 0.993 (inversion) and 0.972 (complex). See [ML filter](#ml-filter).

## Contents

- [Layout](#layout)
- [Docker images](#docker-images)
- [Install](#install)
- [Quick start](#quick-start)
- [Pipeline commands](#pipeline-commands)
- [Caller-only image (for other labs)](#caller-only-image-for-other-labs)
- [Original ARC-SV image](#original-arc-sv-image)
- [Running on Grace (SLURM)](#running-on-grace-slurm)
- [Performance on Grace](#performance-on-grace)
- [Labels](#labels)
- [ML filter](#ml-filter)
- [Benchmarks](#benchmarks)
- [Tests](#tests)
- [Dashboard](#dashboard)
- [Housekeeping](#housekeeping)
- [Citation](#citation)

## Layout

| Path | Contents |
|:--|:--|
| `python/arcsv2/` | CLI, configuration, caller, features, labels, training, VCF, results dashboard |
| `core/arcsv-core/` | Rust kernels used by the default `engine=rust` path |
| `native/arcsv2-native/` | The `arcsv2_native` Python extension: BAM loading, mate pairing, split and soft-clip discovery |
| `workflows/` | Snakemake label workflow (`label.smk`), call-only `Snakefile`, SLURM profiles (`slurm`, `slurm-grace`, `slurm-faster`) |
| `scripts/hpc/` | Grace image pull, controller install, launch, SU reports, performance tools |
| `scripts/` | Simulators (`simulate.py`, `simulate_haplotypes.py`), data fetch, golden checks, ML dataset and scoring |
| `tests/`, `tests/oracle/` | pytest; install and run the original ARC-SV as the parity oracle |
| `docs/` | Method, parity, cluster runbooks, ML results. Task specs and finished-task notes are in `docs/tasks/` |

Paper mode is the default. Every numeric default in `python/arcsv2/config.py` comes from roadmap §4.12. The §8 extensions, and the optional smoove-style noise filters (`--filter-high-nm`, `--filter-both-mates-clipped`), stay off unless a flag turns them on, so golden scores stay identical.

The Python engine is the reference implementation of §4. `arcsv2 call` defaults to `engine=rust`, through `arcsv2_native`. The Rust crate implements the same kernels and is checked by `cargo test`. SAM input, features and training run as pure Python, including on Windows. BAM/CRAM input (`pysam`) and haplotype labelling (`mappy`) need the Linux container (`docs/CROSS_PLATFORM.md`).

## Docker images

There are three images. The first two are built from this repository and released separately. The third is the unmodified upstream ARC-SV.

| Image | Contents | Size | For | Current |
|:--|:--|--:|:--|:--|
| `ghcr.io/dtquocbao/arcsv2` | caller, labelling, ML filter, dashboard | 16.6 GB | our own work on Grace (labels, ML training, clinical mode) | 1.9.0 |
| `ghcr.io/dtquocbao/arcsv2-caller` | caller only: BAM/CRAM in, `.tab` and VCF out, the original ARC-SV's scope | 589 MB | other labs (Dr. Bo's lab, BCM) | 1.9.0 |
| `ghcr.io/dtquocbao/arcsv-original` | unmodified original ARC-SV, plus `arcsv-genome` | 1.64 GB (0.9.6), 530 MB (0.9.7) | Dr. Bo's lab / BCM, head-to-head with the original | 0.9.6 and 0.9.7 |

- Version numbers: full image and caller image are both 1.9.0. The original image is the upstream tags 0.9.6 (2018 stack) and 0.9.7. Publish one without the others when only one has changed. `latest-dev` and `ml0` are pushed only for `arcsv2`. Publishing the caller moves `latest`. Publishing the full image moves `latest-dev` and `ml0`, and leaves `latest` where it is. `arcsv-original:latest` stays on 0.9.7; publish 0.9.6 with `PUSH_LATEST=0`.
- `af` in `merged.tab`: from caller 1.8.1, and in the full image from 1.9.0, it is each call's own allele fraction (0.5 / 1.0), as in the original ARC-SV. The earlier cohort value is the last column, `af_cohort`. The ML filter reads both formats the same way.
- Build files: `Dockerfile` (full), `Dockerfile.caller` (caller), `docker/original/` (original). Details: [Caller-only image](#caller-only-image-for-other-labs), [Original ARC-SV image](#original-arc-sv-image), and [Running on Grace](#running-on-grace-slurm).

## Original ARC-SV image

`ghcr.io/dtquocbao/arcsv-original` is unmodified SUwonglab/arcsv. `0.9.7` (`afdd9e52952d8a23c559f6faadab3efe11c9b4eb`) is installed from that commit's lock file. `0.9.6` (`3f4583b1a922bb535600747d8d7343ab27763c99`) is the 2018 release on a Python 3.6 stack. `arcsv call` is still one chromosome. `arcsv-genome` runs the chromosomes in parallel, converts a CRAM to a per-chromosome BAM first, and finishes with `arcsv filter-merge` (`out/arcsv_out_filtered.tab`, default `--min_size 50 --no_insertions`). Commands, the CRAM note, and PBS/Slurm examples: [docs/ORIGINAL_IMAGE.md](docs/ORIGINAL_IMAGE.md).

## Install

```bash
pip install -e ".[dev]"
cargo test --manifest-path core/arcsv-core/Cargo.toml
pytest -m "not io and not label"
arcsv2 --version
```

Put the dashboard in its own environment, not Anaconda `base`. Pip can pull NumPy 2.x into `base` while conda's `pyarrow` is still built for NumPy 1.x, and then Streamlit fails to import.

```powershell
conda create -n arcsv2 python=3.11 -y
conda activate arcsv2
pip install -e ".[dashboard]"
```

**Docker (Windows, macOS, Linux).** Build with `docker compose -f compose.yaml build cli` (or `.\scripts\arcsv2.ps1 build`), then run the pipeline through `scripts/arcsv2.ps1` or `scripts/arcsv2.sh`. The Compose project is `arcsv2`, and data lives in the `arcsv2-data` volume at `/data`. Two haplotype indexes need well over 16 GB of RAM.

## Quick start

### (a) ARC-SV Studio app (no git needed)

1. Install [Docker Desktop](https://docs.docker.com/desktop/) and start it.
2. Download the **Studio release zip**. It has the launchers at the top level, so no source checkout is needed.
   - Maintainers build it with `.\scripts\package_studio_release.ps1 -IncludeImage` (Windows) or `INCLUDE_IMAGE=1 bash scripts/package_studio_release.sh` (macOS/Linux).
   - That also writes a Docker image `.tar` to send with the zip when GHCR is not available.
3. Unzip. If you received an image `.tar`, load it once: **Windows** `Load Studio Image.bat` · **macOS** `Load Studio Image.command` · **Ubuntu** `./Load Studio Image.sh`.
4. Start: **Windows** `Start ARC-SV.bat` · **macOS** `Start ARC-SV.command` · **Ubuntu** `./Start ARC-SV.sh`. On Ubuntu, after unzipping a copy made on Windows, run `chmod +x "Start ARC-SV.sh" "Load Studio Image.sh" scripts/*.sh` first.
5. Accept the default data folder (**Documents/ARC-SV**) or pick another in the folder dialog.
6. When the browser opens, click **Try example** (a real call, about 2–5 min), then **Results**.

The launcher looks for the image in this order:
1. a local `arcsv2:studio` image;
2. the `.tar` next to it;
3. otherwise it pulls `ghcr.io/arcsv2/arcsv2:studio` (override with `ARCSV2_STUDIO_IMAGE`).

On Apple Silicon it runs the `linux/amd64` image under emulation. Developers with a checkout can use `Start ARC-SV.bat --build` or `./scripts/start-arcsv.sh --build`.

### (b) Command line

```bash
# inside the arcsv2 container or environment
# 1.10.0 default is Dr. Bo's lab list. --chroms chr20 still selects that chromosome.
arcsv2 run --input sample.cram --reference GRCh38 --out results/run1 --chroms chr20 --threads auto
arcsv2 batch --manifest samples.tsv --out results/batch1 --chroms chr20
```

### (c) Label workflow on a laptop (Docker)

**Windows (PowerShell)**

```powershell
./scripts/arcsv2.ps1 build
./scripts/arcsv2.ps1 fetch --dry-run --n-samples 2 --chroms chr20
./scripts/arcsv2.ps1 fetch --n-samples 2 --chroms chr20 --yes
./scripts/arcsv2.ps1 --entrypoint snakemake `
  -s workflows/label.smk `
  --configfile workflows/config/label.auto.yaml -j 2
./scripts/arcsv2.ps1 dashboard   # defaults to /data (Snakemake outputs)
```

**macOS / Linux (bash).** Run `chmod +x scripts/arcsv2.sh` once first.

```bash
./scripts/arcsv2.sh build
./scripts/arcsv2.sh fetch --dry-run --n-samples 2 --chroms chr20
./scripts/arcsv2.sh fetch --n-samples 2 --chroms chr20 --yes
./scripts/arcsv2.sh --entrypoint snakemake \
  -s workflows/label.smk \
  --configfile workflows/config/label.auto.yaml -j 2
./scripts/arcsv2.sh dashboard
```

- **Data:** the steps go from public catalogs, to a config, to a download into `/data`. CRAMs are streamed one chromosome at a time unless you pass `--fetch-cram`. The generated `workflows/config/samples.tsv` and `label.auto.yaml` are gitignored; keep `samples.tsv.example` as the committed template.
- **Apple Silicon:** if a dependency lacks arm64, build with `docker compose build --platform linux/amd64 cli`.
- **More help:** details are in `docs/CROSS_PLATFORM.md`, and the dashboard's **Guide** tab has the same steps.

### (d) Cluster

See [Running on Grace (SLURM)](#running-on-grace-slurm). The copy-paste runbook is `docs/CLUSTER_TAMU.md`, general SLURM notes are in `docs/CLUSTER.md`, and fixes are in `docs/TROUBLESHOOTING.md`.

## Pipeline commands

```bash
# 1.10.0 default: Dr. Bo's lab partition (chr1–22; chr1–8 split at the centromere)
# and one core per task. chrX and chrY are off. --chroms chrX adds chrX alone;
# name chr1–chr22 as well to keep the lab list. --regions whole is the 1.9.0
# behaviour (one region per chromosome, chr1–22 and chrX). --threads is the core
# budget. Each task uses --threads-per-job (default 1).
# Extract each chromosome once, call each region, delete the BAM when its regions
# finish. On GRCh38 the paper merge-filter BEDs are used by default.
# Writes merged.tab, <sample>.arcsv2.vcf.gz and run_summary.json.
arcsv2 run --input sample.cram --reference GRCh38 --out results/run1 --threads auto
arcsv2 run --input sample.cram --reference GRCh38 --out results/whole --regions whole --threads auto
# Many samples (isolated failures, batch_status.tsv, per-sample qc/ and FAILED.txt):
arcsv2 batch --manifest workflows/config/batch_run.tsv --out results/batch1 --chroms chr20

# One chromosome, step by step:
arcsv2 call -i sample.bam -R ref.fa -G gaps.bed -o out/ --region chr20 --seed 204178949
# Caller-v1 gaps and unreliable BEDs are in export/ref_beds/. Other paper BEDs, once:
#   python scripts/fetch_filter_beds.py --dest /data/ref
arcsv2 merge-filter out/*/arcsv_out.tab \
  --simple-repeats /data/ref/simple_repeats.bed \
  --segdups /data/ref/segdups.bed \
  --blacklist /data/ref/blacklist.bed \
  --gaps /data/ref/gaps.bed \
  -o merged.tab
arcsv2 ml-coverage --calls out/arcsv_out.tab --reads sample.bam -o coverage.tsv
arcsv2 ml-label --calls merged.tab -R ref.fa --hap1 hap1.fa --hap2 hap2.fa --sample SAMPLE -o labeled.tsv
# On a laptop, add --sequential so only one haplotype index is in RAM.
arcsv2 ml-annotate --calls merged.tab --segdups segdups.bed -o annot.tsv
arcsv2 ml-train --labels labels.tsv -o model_v1/
arcsv2 ml-predict --model model_v1 --calls merged.tab -o final.tab
```

**`call`**
- `--mode paper` sets the §4.12 defaults, including a path cap of 1,000. `-R` supplies chromosome lengths and `-G` marks assembly gaps.
- Besides `arcsv_out.tab`, it writes `graph_log.txt` and `stage_times.json` (seconds per stage: `load_bam` split into `load_native` / `load_convert`, `fit_libs`, `discover`, `build_graph`, `insertions`, `genotype`, `total`). Progress goes to stderr.
- The table appends three columns:
  - `blocks`: locus intervals, with breakpoint gaps left uncovered;
  - `blocks_point`: the same blocks closed at the soft-clip base, or at the interval midpoint when there is no clip;
  - `bp_point_source`: `clip` or `mid` for each internal junction.
- Output is identical for any `--threads` value.

**`ml-coverage`**
- It writes mean depth inside each call, on its flanks, and the chromosome median, from a BAM or a CRAM URL, without rewriting the call table.
- `bedcov` sends regions in chunks of 500 and retries a failed chunk.
- If the 10x blacklist URL fails, `fetch_filter_beds.py` falls back to the pinned ENCODE v2 list and records which file it used.

## Caller-only image (for other labs)

`arcsv2-caller` is the first part of the pipeline only, the same scope as the original ARC-SV: BAM or CRAM in, `.tab` and VCF out. It has no labelling, no haplotypes and no ML filter. It is built from `Dockerfile.caller` (multi-stage: the Rust/compiler toolchain stays in the build stage), and it ships the GRCh38 gap, segmental-duplication and simple-repeat BEDs used for the validated Grace runs (`export/ref_beds/GRCh38/`, checked against `SHA256SUMS` at build time).

| | |
|:--|:--|
| Image | `ghcr.io/dtquocbao/arcsv2-caller:1.9.0` (public) |
| Size | 589 MB (`docker image inspect` Size 588,500,870). The 1.8.1 SIF was 196 MB; the 1.9.0 SIF size is measured on pull. The full image is 16.6 GB. |
| Command | `arcsv2 run` (also `call`, `merge-filter`). `ml-*`, `dashboard` and `mmi-validate` exit 2 and point to the full image. |

```bash
# Docker
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/work" ghcr.io/dtquocbao/arcsv2-caller:1.9.0 \
  run -i sample.cram -R ref.fa -o out --threads 8
# Singularity / Apptainer
singularity pull arcsv2-caller_1.9.0.sif docker://ghcr.io/dtquocbao/arcsv2-caller:1.9.0
singularity exec arcsv2-caller_1.9.0.sif arcsv2 run -i sample.cram -R ref.fa -o out --threads 8
```

The commands above are the published 1.9.0 image. Code 1.10.0 (image `arcsv2-caller:1.10.0-rc1`, not published yet) changes the defaults. The partition comes from Dr. Bo's lab pipeline. `--threads` is how many single-core tasks to run. chrX and chrY are off unless `--chroms` adds them.

```bash
arcsv2 run -i sample.cram -R ref.fa -o out --threads 30
arcsv2 run -i sample.cram -R ref.fa -o out --threads 30 --regions whole
```

From 1.8.1, `merged.tab` `af` is each call's allele fraction, as in the original ARC-SV. The cohort value the ML filter was trained on is the last column, `af_cohort`. On 1.10.0 each region table counts in that cohort, so the lab list uses 30 tables rather than one per chromosome. Outputs and the PBS example are in [docs/BCM_QUICKSTART.md](docs/BCM_QUICKSTART.md). See [docs/RELEASE_1.10.0.md](docs/RELEASE_1.10.0.md).

**Validation on HG00733** (Grace, 2026-12-08; 1000 Genomes CRAM ERR3988823 from the AWS copy). `merged.tab` and all 23 per-chromosome `arcsv_out.tab` files were compared by md5:

| Run | Setup | Result |
|:--|:--|:--|
| 1.6.1 | Snakemake, as installed, 1 core per chromosome job | reference |
| 1.7.5 | Snakemake, new CPU allocation (`call_threads: 2`) | identical to 1.6.1 |
| caller 1.8.0 | `arcsv2 run --threads 8`, one job | identical to 1.7.5 |

The caller run took 44 min 17 s wall, 3.4 CPU-hours, peak memory 16.5 GB (8 cores, 32 GB requested), and wrote 12,476 VCF records. 1.6.1 writes no sample VCF; the 1.8.0 VCF is written from the identical `merged.tab`. Caller 1.8.1 keeps those per-chromosome tables and writes `af` as the call's own allele fraction. 1.9.0 changes insertion calls, so that table does not describe 1.9.0. See [docs/RELEASE_1.9.0.md](docs/RELEASE_1.9.0.md). Build and smoke check: `docker build -f Dockerfile.caller --build-arg ARCSV2_VERSION=<ver> -t arcsv2-caller:<ver> .`, then `scripts/smoke_caller_image.ps1` (or `.sh`). Publish with `IMAGE_NAME=arcsv2-caller VERSION_TAG=<ver>` and `scripts/publish_ghcr.*`.

## Running on Grace (SLURM)

**The image.** Images are built on a laptop and pulled on Grace, never built there.
- **Tags:** `ghcr.io/dtquocbao/arcsv2:<tag>`. `pull_sif.sh` and `run_label.sh` default to 1.9.0. 1.6.1 is the frozen caller-v1 baseline, and 1.7.0–1.7.5 give byte-identical output to it. 1.7.6 keeps per-chromosome `arcsv_out.tab` identical and writes `merged.tab` `af` as the call's own allele fraction, with the previous cohort value in `af_cohort`. 1.9.0 changes insertion calls.
- **Private package:** pull with a token on a compute node.
  ```bash
  cd $SCRATCH/arcsv2/repo
  read -s T   # GitHub token with read:packages
  /usr/bin/sbatch --export=ALL,ARCSV2_GHCR=ghcr.io/dtquocbao/arcsv2:1.9.0,ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2_1.9.0.sif,SINGULARITY_DOCKER_USERNAME=dtquocbao,SINGULARITY_DOCKER_PASSWORD=$T scripts/hpc/pull_sif.sbatch
  unset T
  ```
- **Publishing a new image** (laptop): full image `docker build -t arcsv2:1.9.0 .`, then `SRC_IMAGE=arcsv2:1.9.0 IMAGE_NAME=arcsv2 VERSION_TAG=1.9.0` with `scripts/publish_ghcr.*` (the script's default source for this name is `arcsv2:ml0`). Caller image: `IMAGE_NAME=arcsv2-caller VERSION_TAG=1.9.0`. The publish scripts refuse to run without `VERSION_TAG`, so the 1.6.1 baseline cannot be overwritten by accident.

**Running the label workflow.**

```bash
bash scripts/hpc/run_label.sh workflows/config/<your-label.yaml> [snakemake target or args]
```

Clinical mode skips haplotypes and writes an ML-filtered VCF. `run_label.sh` already moves a target given after the config:

```bash
bash scripts/hpc/run_label.sh workflows/config/<clinical.yaml> clinical_all
```

Start from `workflows/config/label.clinical.example.yaml`. `cram:` is a remote CRAM URL or a local BAM/CRAM path. Set `simple_repeats` and `segdups` as in the ML2 configs (the full paper merge-filter, with `blacklist` empty) so the calls match what the model was trained on. `context_gaps`, `context_segdups`, and `context_simple_repeats` are the BEDs for the model's features; in this setup they are the same files, and only the context rule reads them.

Start a config from `workflows/config/label.grace.example.yaml`:

| Key | Grace value | Why |
|:--|:--|:--|
| `call_threads` / `call_mem_mb` | 2 / 15000 | 2 real cores, billed as 2 (chr1 peaks near 6 GB) |
| `call_min_per_mb` | 2.0 | walltime limit per Mb |
| `label_threads` / `label_mem_mb` | 4 / 30000 | memory never costs more than the cores |
| `fetch_sort` | `auto` | Slice coordinate-sorted CRAMs directly, without `samtools sort`. `always` restores the old pipeline. |

- **Cores:** `label.smk` passes the thread counts to SLURM as `cpus_per_task`. Snakemake 8.30's SLURM plugin does not do this for `threads`, which is why every ML2 call ran on 1 CPU.
- **Billing:** Grace bills elapsed hours × max(cores, memory / 7.5 GB).
- **Scratch:** jobs that free a region BAM run first (`coverage` priority 20, `call` 10, `fetch_region` 0). With a jobs cap of about 120–200, region BAMs on disk stay at roughly 200–360 GB for any number of genomes.

| Profile | Use |
|:--|:--|
| `workflows/profiles/slurm` | Generic SLURM executor. No account, no partition. |
| `workflows/profiles/slurm-grace` | Account `132702112504`, partition `medium` (1 day); `merge`, `dataset`, and the clinical rules (`context`, `predict`, `vcf`) use `short` (2 h). Jobs cap 200. |
| `workflows/profiles/slurm-faster` | Account `142702113847`, partition `cpu` (confirm with `sinfo` first). |

**What `run_label.sh` does for you.**
- It puts `/usr/bin/sbatch` ahead of Grace's `/sw/local/bin/sbatch` wrapper. That wrapper exits 0 on a rejected submission and breaks the plugin's `--wrap`.
- It moves a Snakemake target given after the config file to before `--configfile`.
- It refuses to start with under 150 GB of scratch free.
- It writes `$SCRATCH/arcsv2/logs/run_manifest.<timestamp>.txt`, with the commit, `git describe --dirty`, the SIF sha256, the Snakemake version, the config and the `sbatch` used.
- With `ARCSV2_SIF` set, `label.smk` clears each rule's `conda:` directive: the image has micromamba, and Snakemake 8 would run `conda info` inside it.

**Retries, walltime and haplotype indexes.**
- `runtime` is in minutes. A retry multiplies runtime and memory by `attempt`, and `_cap` keeps the request inside the partition: `short` 120, `medium` 1440, `long` 10080.
- `index_haps` builds the minimap2 index, then runs `arcsv2 mmi-validate`. The check fails if `mappy` or `pysam` is missing, if chr1 or chr20 is absent, or if the reference can't be read. `ml-label` repeats it before mapping.

**Grace gotchas.**
- **Paths:** keep them absolute under `/scratch`; do not remap to `/data`.
- **`-B /scratch`:** interactive `singularity exec` needs it; Snakemake jobs do not.
- **Long work** goes in `sbatch`: a portal or SSH drop kills `srun --pty`, and a tmux session stays on the login node you opened it on.
- **An interrupted run** needs `snakemake --unlock`, then `--rerun-incomplete`.
- **More:** the full runbook, controller install and current setup are in `docs/CLUSTER_TAMU.md`. VISION is not a target (`docs/CLUSTER_VISION.md`).

## Performance on Grace

Measured on the 3 pilot genomes (HG01192, HG03195, NA18960) with `scripts/hpc/perf_bench_pilot.sh`. **Every run's `merged.tab` and `labeled.tsv` are byte-identical to the ML2 pilot.**

| Run | Image | Change | SU per genome | Call SU per genome | Slowest call |
|:--|:--|:--|--:|--:|--:|
| ML2 pilot | 1.6.1 | 1 CPU, 27 GB per call | 53.0 | 49.9 | 161.5 min |
| perf1 | 1.6.1 | 2 real cores, 15 GB per call | 21.6 | 18.6 | 151.5 min |
| perf3 | 1.7.1 | O(1) mate map, O(m) DRP clustering, numpy `fit_libs` | 12.7 | 9.7 | 39.5 min |
| perf4 | 1.7.2 | split and soft-clip discovery in Rust | 10.7 | | |
| perf5 | 1.7.3 | windowed `merge_microhomology` | 9.9 | 6.8 | 23.9 min |
| perf6 | 1.7.4 | genotype: read rows per locus, one HapBlock list, locus-only edge sort | 7.4 | 3.9 | 12.5 min |
| perf7 | 1.7.4 | `fetch_region` slices the CRAM directly, level-1 BAM, no sort | 6.0 | 4.05 | 12.3 min |
| **perf9** | **1.7.5** | insertion stage: bisect boundary, cached remap and edge key | **6.1** | **3.54** | **9.8 min** |

Per rule in perf9 (SU per genome):

| call | fetch_region | label | coverage | index_haps | merge, dataset |
|--:|--:|--:|--:|--:|--:|
| 3.54 | 1.32 | 0.59 | 0.52 | 0.09 | 0.01 |

**Call benchmark.** `arcsv2 call` on HG03195 (`bench_call_threads.sh`). Every output is md5-identical to image 1.6.1. Wall seconds:

| | chr1, 1 core | chr1, 2 cores | chr1, 8 cores | chr20, 2 cores |
|:--|--:|--:|--:|--:|
| 1.6.1 | 5,423 | 2,956 | 1,829 | 597 |
| 1.7.3 | 3,790 | 1,631 | 508 | 363 |
| 1.7.5 code | 1,156 | **570** | **281** | **197** |

**Throughput and worst cases** (`perf_throughput.sh`, image 1.7.5; every output byte-identical to ML2):

| Run | Genomes | Wall, first job to last | SU per genome | Slowest call | Failed / retried |
|:--|--:|--:|--:|--:|--:|
| thru3: the 20 frozen test genomes in one controller | 20 | 1 h 35 min | 5.4 | 12 min | 0 / 0 |
| outl1: the two most expensive ML2 genomes (NA21106, HG03270) | 2 | 41 min | 9.8 | 24 min | 0 / 0 |

During ML2 a batch of 10 genomes took 4.3–7.5 h, and NA21106 and HG03270 cost 141 and 169 SU, with chr2 calls of 310 and 423 min. thru3 peaked at 120 running jobs, the cap, and 223 cores; queue waits were at most 28 s.

**Cost per 30x clinical sample.** A clinical sample skips labelling and the haplotype index (about 0.7 SU), so it costs about 5.4 CPU-hours: call 3.54, region download 1.32, coverage 0.52, merge 0.01. That is about $0.27–0.54 at $0.05–0.10 per CPU-hour.

**Cost at scale.**

| | SU or CPU-hours per genome | 10,000 genomes |
|:--|--:|--:|
| ML2 (start) | 53–64 | about 640k SU |
| Now, training sample (with labelling) | about 6 | about 60k SU |
| Now, clinical sample (no labelling) | about 5.4 | about 54k SU |

On Grace's billing SU and CPU-hours are about the same now, because jobs ask for no more memory than their cores come with. Counting only cores actually used, the saving is about 2.5×, not 9×: much of the original cost was memory billed as extra cores.

**Rejected:** splitting a chromosome into halves made chr1 2.2× faster but lost 63 of 853 calls and added 17 (`bench_call_split.sh`), so calls stay whole-chromosome.

**Tools.**

| Command | What it does |
|:--|:--|
| `python3 scripts/hpc/run_metrics.py LOG... --out DIR` | `report.md` + `jobs.tsv` from Snakemake logs and sacct: SU, per-rule and per-chromosome time and memory, per-genome wall, queue wait, stage times. Runs on the login node's python3.6. |
| `PERF_TAG=<tag> ARCSV2_SIF=<sif> bash scripts/hpc/perf_bench_pilot.sh submit\|report` | The 3-genome pilot, compared with the ML2 pilot for speed, SU and output. Use a new tag each time: existing outputs are reused. |
| `THRU_TAG=<tag> THRU_N=20 bash scripts/hpc/perf_throughput.sh submit\|report` | The first N test genomes in one controller (jobs cap 120), checked against ML2. |
| `BENCH_TAG=<tag> [BENCH_PYTHONPATH=$PWD/python] bash scripts/hpc/bench_call_threads.sh`, then `--summary` | chr20 and chr1 at 1, 2, 4 and 8 cores, md5 against the baseline. `BENCH_PYTHONPATH` tests Python changes without a new image. |
| `bash scripts/hpc/profile_call.sh chr1`, then `--report chr1` | cProfile of one chromosome at 1 core. |
| `bash scripts/hpc/su_report.sh LOG` | Quick per-rule SU from sacct. |

The report scripts pick each run's Snakemake log by the start time in its file name, so overlapping runs do not mix. The full history is in `docs/tasks/CURSOR_TASK_CALL_PERF*.md`, `docs/tasks/CURSOR_TASK_GENOTYPE_PERF.md` and `docs/tasks/CURSOR_TASK_FETCH_PERF.md`.

## Labels

**How a call is labelled.**
1. `ml-label` builds the alt and reference sequences from `blocks_point`, keeping 150 bp of each outer block next to the event.
2. A single soft clip inside an uncovered interval refines the point estimate. For `mid` junctions, labelling tries positions inside the interval and records `label_bp_shift` when a shift validates the call.
3. Both sequences are aligned to the two haplotype assemblies with minimap2.
4. A call is **1** when the alt passes on at least one haplotype and the alt and reference do not both pass on the same haplotype. So a heterozygote whose other haplotype is reference is 1.
5. Insertions (`_` or `=`) are NA.

Details are in `docs/LABELS_PLAN.md` and `docs/METHOD.md`.

**Running it.** Labelling needs the Linux container. Inside it, tools are on `PATH`, so omit `--use-conda`; the wrappers set `PYTHONPATH=/work/python`.

**Checks.**
- **CI:** a 200 kb, 5-event simulation runs through `workflows/label.smk` and `scripts/check_label_pilot.py`. Every called non-insertion event must be label 1, and at least 3 of the 4 non-insertion events must be called.
- **Dress rehearsal:** 40 events on 2 Mb, with `make pilot-large` (or `python scripts/pilot_large.py`) inside the container. Then `arcsv2 dashboard --results .` fills the ML tab.

## ML filter

**Training.**
- `ml-train` fits one model per class (deletion, duplication, inversion, complex); insertions are left out.
- `--features f1+context` adds repeat, segdup, gap, GC, coverage and a lower-bound length flag (schema `arcsv2-f2`).
- `--model` is `logistic` (default), `xgboost`, `rf` or `auto`.
- Missing coverage: logistic fills a missing coverage ratio with the training-fold median and adds a missing indicator; XGBoost keeps NaN.
- `arcsv2 ml-eval` compares models on sample-grouped outer folds; `--outer-group chrom` uses chromosome folds, and `--exclude-split` drops rows before any fold is built.
- `python scripts/compare_manifest.py old.json new.json` checks that two manifests match: thresholds identical, other floats within 1e-9.

**ML2 dataset** (`scripts/build_ml2_dataset_v1.py`, summary in `export/ml2/dataset_v1.summary.json`):
- **Size:** 851,379 rows from 160 genomes: 40 ML-0, 100 `train_add`, and 20 frozen `test`, four per superpopulation.
- **Sample selection:** `scripts/select_ml2_samples.py`, with family exclusion and superpopulation balance (seed 204178949).
- **Coverage:** every row has it (backfilled for ML-0, computed for ML2). NA labels are kept, and coverage is not imputed.

**Results.**

| Class | Model | Sample holdout AP | Chromosome holdout AP | **Test set AP** | Test precision at recall ≥ 0.90 |
|:--|:--|--:|--:|--:|--:|
| deletion | xgboost f1+context | 0.998 | 0.981 | **0.998** | 0.997 |
| duplication | xgboost f1+context | 0.995 | 0.975 | **0.996** | 0.994 |
| inversion | logistic f1+context | 0.998¹ | 0.846 | **0.993** | 0.973 |
| complex | xgboost f1+context | 0.971 | 0.917 | **0.972** | 0.932 |

¹ xgboost on the sample holdout. Logistic is chosen for inversion because it holds up better on chromosome folds (0.846, against 0.690 for xgboost).

- **Holdouts:** `scripts/hpc/ml2_eval.sbatch`, with the test split excluded; results in `export/ml2/eval/{sample,chrom}`.
- **Test set:** `scripts/ml2_test_score.py` fits on the 140 non-test genomes and scores the 20 test genomes once; results in `export/ml2/test/report.md`.
- **1.9.0 calls:** on the same 20 frozen test genomes the ML2 models give the same AP, precision and recall as on the 1.7.5 calls (deletion 0.998, duplication 0.996, complex 0.973, inversion 0.994). No retraining. Insertions are up 59% and still unlabelled. Report: `export/ml2test_190/report.md`.
- **Earlier work:** the ML-0 comparison is in `docs/ML1_RESULTS.md`, and the dataset layout in `docs/ML_DATASET.md`.

## Benchmarks

**Chr20, original vs ARC-SV2:**

| Caller | Validated / labelled | Precision |
|:--|--:|--:|
| Original ARC-SV | 243 / 449 | 54.1% |
| ARC-SV2 (`caller-v1.6.1` / `v2fix11`) | 222 / 376 | 59.0% |

Overall Fisher *p* ≈ 0.16. After Dr. Bo's XGBoost the precision is 89.8% vs 82.1% (*p* ≈ 0.033). Details are in `docs/ORIGINAL_COMPARISON.md`, the [report artifact](https://claude.ai/artifact/9tCLAfkKAsnH4ShswQpuZW) and `scripts/analysis/`; large tables are in `docs/DATA.md`.

**Remaining differences from the original.** These are by design. The original writes extra weak duplications, of which about 21% validate. Where several SVs sit at one locus, the original writes MULTI and ARC-SV2 writes one complex call. Insertions are not labelled yet, because the call has no inserted sequence.

**Golden check** against the frozen baseline (`export/v2fix11/`, tag `caller-v1`), reusing BAMs and haplotypes under `/data`:

```bash
snakemake -s workflows/label.smk --configfile workflows/config/label.caller-v1.yaml -j 1
python scripts/check_golden.py --results /data/results_caller_v1 --labels /data/labels_caller_v1
python scripts/check_golden.py --fast   # minutes
```

- On Grace, use absolute `/scratch` paths and `run_label.sh`. The H3 run on 2026-11-22 passed both checks (HG01884 280 rows, NA19700 271, dataset 376, precision 0.5904).
- Inside an interactive `singularity exec`, `check_golden.py` needs `-B /scratch`.
- Method notes are in `docs/METHOD.md`, deviations in `docs/PARITY.md`, and history in `docs/HISTORY.md`.

## Tests

The suite covers:
- **Caller:** library KDE and robustness π, discordant-pair cliques and FDR, split-read types, soft-clip order invariance, uniform breakpoint intervals, affected length, the complex-type table, a constructed deletion call, `blocks_point`.
- **Labels and features:** 150 bp label flanks, label criteria, feature rows, merge-filter allele frequency, VCF records.
- **Tools:** a deterministic simulator checksum, and dashboard truth-matching.
- **Equivalence tests for the speed work:** each optimised function is compared with a verbatim copy of the old one (`test_merge_microhomology_fast.py`, `test_genotype_perf_equivalence.py`, `test_insertion_perf_equivalence.py`, `test_train_perf.py`).
- **Cluster:** the SLURM profiles (dry-run when Snakemake 8.30 and the plugin are installed), the Grace runtime cap, the per-genome SU line, `fetch_region` branch choice, and that `mmi-validate` fails closed.
- **ML2:** `test_ml2_scale.py` and `test_ml2_dataset.py` cover sample selection, coverage chunks, `dataset_v1` splits and `--exclude-split`.

The container job also runs the mappy and pysam tests and the 200 kb label workflow. Oracle parity against `example/expected_output.tab` needs the original install and the example BAM (`docs/PARITY.md`).

## Dashboard

`arcsv2 dashboard` opens a local web app at <http://localhost:8501>. It only reads result files, so it runs anywhere, without `pysam` or `mappy`.

```powershell
./scripts/arcsv2.ps1 dashboard
# or: docker compose --profile dashboard up dashboard
```

- **Where it looks:** the Compose wrappers default to `--results /data`. With no `--results`, it shows the bundled 2 Mb demo.
- **What counts as a run:** any directory with `arcsv_out.tab` or `merged.tab`. Optional `truth.tsv` and `run.json` beside the table score accuracy. `dataset.tsv`, `dataset.summary.json` and `manifest.json` fill the ML tab.
- **Tabs:** Guide, Overview, How it works, Call explorer, ML & labels, Project status. Layout notes are in `archive/docs/DASHBOARD.md`.

## Housekeeping

**Local scratch you can delete.** These gitignored directories are safe to remove from a checkout (about 175 MB in total): `pilot/`, `pilot-large/`, `work/`, `results/`, `labels/`, `haps/`, `target/`, `.snakemake/`.

**Never delete** the `arcsv2-data` Compose volume, and never run `docker volume prune` or `docker compose down --volumes`: that destroys `/data`.

**ML-0 S4 run.** The pause, resume and unstick steps for the finished 40-genome Docker run are in `docs/ML0_S4_RUNBOOK.md`.

## Citation

Zhou et al., *Cell* 2024 (ARC-SV). Please cite the original ARC-SV paper when using this software. Cluster work used Texas A&M High Performance Research Computing (HPRC); cite HPRC as required: <https://hprc.tamu.edu/research/citations.html>.
