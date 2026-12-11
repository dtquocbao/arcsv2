# Original ARC-SV image

`ghcr.io/dtquocbao/arcsv-original:0.9.7` is the unmodified [SUwonglab/arcsv](https://github.com/SUwonglab/arcsv) release **v0.9.7**, commit `afdd9e52952d8a23c559f6faadab3efe11c9b4eb` (2026-10-06). The image installs that tree with its own `uv.lock` (`uv sync --frozen --no-dev`). Nothing in the upstream source is patched.

Licence: MIT (upstream `LICENSE`). Citation: Zhou, Arthur, Guo et al., *Cell* 2024, [doi:10.1016/j.cell.2024.09.014](https://doi.org/10.1016/j.cell.2024.09.014).

This image is for a head-to-head with Dr. Bo's lab and for BCM. It is not ARC-SV2. It has no ML filter, and its merged table is `arcsv_out_filtered.tab`, not `merged.tab`.

The only pieces we add sit outside the package:

- `/usr/local/bin/arcsv` forwards a bare `--version` to `arcsv call --version`, because upstream defines `--version` only on the `call` subcommand. Every other argument is the upstream console script.
- `arcsv-genome` runs one `arcsv call` per chromosome, then `arcsv filter-merge`.

## Build

```bash
docker build -t arcsv-original:0.9.7 docker/original
```

The build clones the pinned commit and fails if `HEAD` is anything else. Python 3.12 and the locked wheels come from that install. `samtools` is the Debian package, used only to turn a CRAM into a per-chromosome BAM. A second conda Python is not installed.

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

chr20 took 24 minutes in the October comparison, and each call is single-threaded, so a whole genome is given 8 CPUs, 64 GB, and 24 hours. Grace `medium` allows 1440 minutes. These resources are the acceptance job; replace them with the measured wall time and MaxRSS after HG00733 finishes. Do not reuse the ARC-SV2 caller timing (that run was 44 minutes and 16.5 GB).

```bash
singularity pull docker://ghcr.io/dtquocbao/arcsv-original:0.9.7
```

```bash
#!/bin/bash
#SBATCH --job-name=arcsv-original
#SBATCH --account=132702112504
#SBATCH --partition=medium
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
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

Same resources as the Grace acceptance job: 8 cores, 64 GB, 24 hours. Set the queue name your BCM account uses.

```bash
#!/bin/bash
#PBS -N arcsv-original
#PBS -l nodes=1:ppn=8
#PBS -l mem=64gb
#PBS -l walltime=24:00:00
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

`latest-dev` and `ml0` belong only to `arcsv2`. This image is pushed as the version tag and `latest`:

```bash
export IMAGE_NAME=arcsv-original
export VERSION_TAG=0.9.7
bash scripts/publish_ghcr.sh
```

Then make the package public so Grace and BCM can pull without a token.
