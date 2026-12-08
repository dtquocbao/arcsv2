# arcsv2-caller at BCM

`arcsv2-caller` calls structural variants from an indexed BAM or CRAM and writes the ARC-SV table plus a VCF. It does not label haplotypes and it does not apply the ML filter. Those stay in `ghcr.io/dtquocbao/arcsv2`.

## Inputs

- An indexed BAM (`.bai`) or CRAM (`.crai`).
- For a CRAM, the reference FASTA the CRAM was written with, plus its `.fai`. `run` reads the `@SQ` lengths and stops if they disagree with that FASTA. A header that contains `chr1` must also contain `chr2`–`chr22` and `chrX`, with the same `chr1` length as the `.fai`. A regional BAM is checked only on contigs present in both.

On GRCh38 (chr1 length 248,956,422) `run` also applies the paper merge-filter BEDs: `gaps.bed`, `simple_repeats.bed`, and `segdups.bed`. Blacklist stays off unless you pass `--blacklist`. Those three files, plus `SHA256SUMS`, are in `export/ref_beds/GRCh38/`. The caller image build stops if any of them is missing or if `sha256sum -c` fails. `--no-paper-filter` forces gaps only.

## Docker

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/work" ghcr.io/dtquocbao/arcsv2-caller:<ver> \
  run -i sample.cram -R ref.fa -o out --threads 8
```

`<ver>` is the tag published with `IMAGE_NAME=arcsv2-caller` (`$VERSION_TAG` and `latest`). Build it with the version baked in:

```bash
docker build -f Dockerfile.caller --build-arg ARCSV2_VERSION=$VERSION_TAG -t arcsv2-caller:$VERSION_TAG .
```

The image sets `ARCSV2_EDITION=caller`. `ml-*`, `dashboard`, and `mmi-validate` exit 2 and name the full image. `call`, `run`, and `merge-filter` are the commands this image is for.

## Singularity / Apptainer

```bash
apptainer build arcsv2-caller.sif docker-daemon://arcsv2-caller:<ver>
apptainer exec --bind "$PWD:/work" arcsv2-caller.sif \
  arcsv2 run -i sample.cram -R ref.fa -o out --threads 8
```

`apptainer.caller.def` records the same `docker-daemon://` bootstrap.

## PBS

BCM's scheduler is PBS. The acceptance request for one 30x genome is 8 cores and 32 GB. HG00733 took 44 min with this request, so 2 hours leaves room for slower nodes or deeper coverage.

```bash
#!/bin/bash
#PBS -N arcsv2-caller
#PBS -l nodes=1:ppn=8,mem=32gb,walltime=02:00:00
#PBS -j oe
cd "$PBS_O_WORKDIR"
apptainer exec --bind "$PWD:/work" arcsv2-caller.sif \
  arcsv2 run -i HG00733.final.cram -R "$REF" -o out --threads 8
```

## Outputs

See [OUTPUT.md](OUTPUT.md). `run` writes, under `<out>/<sample>/`:

| File | What it is |
|:--|:--|
| `<chrom>/arcsv_out.tab` | Per-chromosome call table. This is the byte-stable record. |
| `<chrom>/arcsv_out.vcf.gz` | VCF for that chromosome, written by `call`. |
| `merged.tab` | Paper merge-filter across chromosomes. |
| `<sample>.arcsv2.vcf.gz` | Sample VCF of `merged.tab`. No model, so every record is `PASS` and the header has no `MLPROB`, `MLCLASS`, or `MLFAIL`. |
| `run_summary.json` | Threads, per-chromosome wall time, BED paths and sha256, image version. |

Chromosome BAMs under `_work/` are deleted after each call. `--keep-work` leaves them. A chromosome whose `arcsv_out.tab` is already non-empty is skipped.

## Resources for one 30x genome

Measured on HG00733 (30x, Grace, 2026-12-08), 8 cores and 32 GB requested: 44 min 17 s wall, 3.4 CPU-hours, peak memory 16.5 GB. chr1 is the slowest chromosome (12.3 min). Output was byte-identical to the Snakemake pipeline (images 1.6.1 and 1.7.5). At $0.05–0.10 per CPU-hour that is about $0.17–0.59 per genome, depending on whether used (3.4) or allocated (5.9) CPU-hours are billed.

## Known issue: `af`

`merged.tab` uses the Snakemake merge-filter exactly. Each per-chromosome table is treated as its own sample, so `af = ac / (2 * n_chrom_tables)`. The default chromosome list is chr1–chr22 and chrX, 23 tables, so `af = ac / 46`. `n_samples_called` counts chromosomes. This matches the validated tables. It is not a population allele frequency.
