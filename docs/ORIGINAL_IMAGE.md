# Original ARC-SV image

Two tags of the unmodified [SUwonglab/arcsv](https://github.com/SUwonglab/arcsv) caller. Nothing in the upstream source is patched. Pick the tag in the pull command.

| Tag | Commit | Released | Stack |
|:--|:--|:--|:--|
| `0.9.7` | `afdd9e52952d8a23c559f6faadab3efe11c9b4eb` | 2026-10-06 | Python 3.12 from that commit's `uv.lock` (`uv sync --frozen --no-dev`) |
| `0.9.6` | `3f4583b1a922bb535600747d8d7343ab27763c99` | 2018-07-09 | Python 3.6.11, pysam 0.11.2.2, numpy 1.14.6, scipy 1.1.0, scikit-learn 0.19.2, matplotlib 2.2.4, python-igraph 0.7.1.post7, pyinter 0.1.8 |

`0.9.6` is 18 commits older than `dd6f795`. It does not have the later fixes for `pmf_kernel_smooth` on newer NumPy, the switch from python-graph to igraph's later API, the removal of the pysam pin, the minimum KDE bandwidth of 1, read-through discordant pairs, or `-t highsplit`. `0.9.7` is that modernised tree, including the fix to `-t vhigh` (still not the default). The full `micromamba list` is in the image at `/opt/arcsv/ENVIRONMENT.txt`. pyinter 0.1.9 was current in July 2018 but PyPI has no files for it; 0.1.8 is the last installable release from before the tag (0.2.0 is May 2019).

Three libraries are pinned past what an unpinned solve would pick, because the 2018 extension modules were linked against older sonames:

- htslib 1.8 (`libhts.so.2`). htslib 1.10 and later is `libhts.so.3`, which pysam 0.11.2.2 cannot load.
- ICU 58.2 (`libicui18n.so.58`). python-igraph 0.7.1.post7 does not load ICU 64.
- libgfortran 3.0.0 (`libgfortran.so.3`). numpy 1.14, scipy 1.1, and scikit-learn 0.19 need that soname. conda-forge reused the `libgfortran` name for a GCC 16 metapackage, so the 2018 build is selected by version. `libgfortran4` is installed beside it.

`latest` stays on 0.9.7. Publishing 0.9.6 uses `PUSH_LATEST=0`.

Licence: MIT (upstream `LICENSE`). Citation: Zhou, Arthur, Guo et al., *Cell* 2024, [doi:10.1016/j.cell.2024.09.014](https://doi.org/10.1016/j.cell.2024.09.014).

This image is for a head-to-head with Dr. Bo's lab and for BCM. It is not ARC-SV2. It has no ML filter, and its merged table is `arcsv_out_filtered.tab`, not `merged.tab`.

The only pieces we add sit outside the package:

- `/usr/local/bin/arcsv` forwards a bare `--version` to `arcsv call --version`, because upstream defines `--version` only on the `call` subcommand. Every other argument is the upstream console script.
- `arcsv-genome` runs one `arcsv call` per chromosome, then `arcsv filter-merge`.

## Build

```bash
docker build -t arcsv-original:0.9.7 docker/original
docker build -f docker/original/Dockerfile.0.9.6 -t arcsv-original:0.9.6 docker/original
```

Each build clones its pinned commit and fails if `HEAD` is anything else. The 0.9.6 image is 1.64 GB (1,643,937,779 bytes); 0.9.7 is 530 MB. 0.9.7 installs Python 3.12 from the lock file; Debian `samtools` is only there to turn a CRAM into a per-chromosome BAM. 0.9.6 installs the 2018 stack with `pip install --no-deps .` and keeps samtools 1.25 (htslib 1.25) in a second micromamba env. That env's libraries are not on `LD_LIBRARY_PATH`; the arcsv env's `lib` is registered with `ldconfig`, and samtools' own RUNPATH is searched first, so a CRAM 3 slice uses htslib 1.25. htslib 1.8 also pulls samtools 1.6 into the arcsv env. `PATH` lists `/usr/local/bin` first, which is the 1.25 binary.

## One chromosome

`arcsv call` is one chromosome and single-threaded. Positions in `arcsv_out.tab` are 0-indexed; the VCF is 1-indexed. `af` is the call's allele fraction (0.5 or 1.0 unless `--allele_fraction_list` is set). The breakpoint-uncertainty column is named `sv_bp_uncertainties`.

```bash
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD":/work \
  ghcr.io/dtquocbao/arcsv-original:0.9.7 \
  call -i /work/sample.bam -r chr20 \
  -R /work/ref.fa \
  -G /opt/arcsv/resources/hg38_gap.bed \
  -o /work/out_chr20
```

Singularity runs as the invoking user, so it does not need `--user`:

```bash
singularity exec --bind "$PWD":/work arcsv-original_0.9.7.sif \
  arcsv call -i /work/sample.bam -r chr20 \
  -R /work/ref.fa \
  -G /opt/arcsv/resources/hg38_gap.bed \
  -o /work/out_chr20
```

## Whole sample

```bash
docker run --rm --user "$(id -u):$(id -g)" --entrypoint arcsv-genome \
  -v "$PWD":/work \
  ghcr.io/dtquocbao/arcsv-original:0.9.7 \
  -i /work/sample.cram -R /work/ref.fa -o /work/out -j 4
```

```bash
singularity exec --bind "$PWD":/work arcsv-original_0.9.7.sif \
  arcsv-genome -i /work/sample.cram -R /work/ref.fa -o /work/out -j 4
```

| Flag | Meaning |
|:--|:--|
| `-i` | BAM is passed straight to `arcsv call`. CRAM is sliced first (see below). |
| `-R` | Reference FASTA. A `.fai` must exist. |
| `-o` | Output directory. |
| `-G` | Gap BED. Default is `/opt/arcsv/resources/hg38_gap.bed` when the reads use `chr*` names. Bare names (`1`, `2`, …) require `-G`. |
| `-j` | Chromosomes in parallel. Default 4. Each call is still one thread. |
| `--chroms` | Comma-separated list. Default is chr1–chr22 and chrX, rewritten to the naming in the reads header. |
| `--keep-work` | Keep the BAMs sliced from a CRAM. |
| `--filter` | Arguments for `arcsv filter-merge`. Default: `--min_size 50 --no_insertions`. |

A chromosome whose `out/arcsv_<chrom>/arcsv_out.tab` already exists and is non-empty is skipped, so a failed job can be resubmitted. If any chromosome fails, the others are left in place and the command exits non-zero with the failed names. `out/run_info.txt` records the image version, commit, command, chromosomes, jobs, filter arguments, and start and end time. Per-chromosome logs, including wall time, are `out/logs/<chrom>.log`.

`arcsv filter-merge` then writes **`out/arcsv_out_filtered.tab`**. The wrapper passes `--overwrite` so a resumed run replaces that file. Upstream exits 1 when the filter leaves no calls; the chromosome tables are still on disk.

Column definitions: [Description of output](https://github.com/SUwonglab/arcsv/blob/afdd9e52952d8a23c559f6faadab3efe11c9b4eb/README.md#description-of-output) in the upstream README at this commit.

## CRAM

The original opens reads with `pysam.AlignmentFile(path)` and no reference, so htslib tries to fetch the reference by MD5 and fails on a cluster. `arcsv-genome` converts each chromosome first:

```bash
samtools view -b -T ref.fa -o work/<chrom>.bam in.cram <chrom>
samtools index work/<chrom>.bam
```

`arcsv call` only ever sees that BAM. The BAM is deleted after the call unless `--keep-work` is set.

Before any call, the wrapper compares the CRAM `@SQ` length of `chr1` (or `1`) with the same contig in the `.fai` and stops on a mismatch.

## Grace (Slurm)

HG00733, whole genome (chr1–22 and chrX), 8 cores on Grace. No chromosome failed. chr21 alone took about 15 minutes.

| | wall | CPU-h | MaxRSS | calls after filter-merge |
|:--|:--|:--|:--|:--|
| 0.9.6 | 1 h 59 min | 13.7 | 23.6 GB | 6,488 |
| 0.9.7 | 1 h 44 min | 12.1 | 24.8 GB | 6,513 |

Request 8 cores, 48 GB, and 4 hours.

```bash
singularity pull docker://ghcr.io/dtquocbao/arcsv-original:0.9.7
```

```bash
#!/bin/bash
#SBATCH --job-name=arcsv-original
#SBATCH --account=132702112504
#SBATCH --partition=medium
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
set -euo pipefail
cd "$SCRATCH/arcsv2"
singularity exec --bind "$SCRATCH/arcsv2":/work \
  arcsv-original_0.9.7.sif \
  arcsv-genome \
  -i /work/data/samples/HG00733/HG00733.final.cram \
  -R /work/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa \
  -o /work/data/orig_HG00733 \
  -j 8
```

## BCM (PBS)

Same resources as the Grace job: 8 cores, 48 GB, 4 hours. Set the queue name your BCM account uses.

```bash
#!/bin/bash
#PBS -N arcsv-original
#PBS -l nodes=1:ppn=8
#PBS -l mem=48gb
#PBS -l walltime=04:00:00
#PBS -j oe
set -euo pipefail
cd "$PBS_O_WORKDIR"
singularity exec --bind "$PBS_O_WORKDIR":/work \
  arcsv-original_0.9.7.sif \
  arcsv-genome \
  -i /work/sample.cram \
  -R /work/ref.fa \
  -o /work/out \
  -j 8
```

## Publish

`latest-dev` and `ml0` belong only to `arcsv2`. `PUSH_LATEST` defaults to 1, so 0.9.7 is pushed as the version tag and `latest`. 0.9.6 sets `PUSH_LATEST=0` and does not move `latest`.

```bash
export IMAGE_NAME=arcsv-original
export VERSION_TAG=0.9.7
bash scripts/publish_ghcr.sh

export VERSION_TAG=0.9.6
export PUSH_LATEST=0
bash scripts/publish_ghcr.sh
```

Then make the package public so Grace and BCM can pull without a token.
