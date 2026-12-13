# 1.9.0 release results

Local only. Nothing was pushed, no image was published, and no Grace job was submitted.

The uncommitted 0.9.6 original-image work is `stash@{0}` (`WIP 0.9.6 original image, kept out of 1.9.0`), not a separate commit. `git stash pop` will conflict on `README.md`, because this release edits that file and the stash still holds the 0.9.6 hunks.

`arcsv2-caller:1.9.0-rc2` (`d40932195cbe`) was not retagged or rebuilt.

## Tests that ran

Host, from the repo root:

```text
C:\Users\dtquocbao\anaconda3\python.exe -m pytest -q --tb=line
```

255 passed, 25 skipped, 191.35 s.

Caller image, defaults in `scripts/test_caller_rc.sh` (`arcsv2-caller:1.9.0`, tar `arcsv2-caller_1.9.0.tar`):

```text
bash scripts/test_caller_rc.sh
```

- `cargo test` in the build stage: 7 passed, 0 failed.
- pytest inside the image, native module loaded: 25 passed, 3 skipped, 1.02 s. The three skips are the chr20 BAM tests. That script does not mount the data volume, and `/data/work/HG01884/chr20.bam` is not in the image.
- Smoke passed. `arcsv2 --version` printed `1.9.0`. The demo run recorded `image: 1.9.0 (caller)`. Call parity was skipped: the smoke script has no `PARITY_IMAGE` or golden BAM.
- `docker save` wrote `arcsv2-caller_1.9.0.tar`. That file is gitignored and is not in the release commit.

Full image:

```text
docker build -t arcsv2:1.9.0 .
```

Smoke, with the data volume mounted. `/data/work/HG01884/chr20.bam` is gone, so the run symlinked `/data/studio_stage/HG01884.chr20.bam` (927 MB) and its `.bai` for the test and removed both links on exit. `/data/work` was empty again afterwards.

```text
docker run --rm -i --entrypoint bash -v arcsv2-data:/data -v "$PWD:/src" -w /src arcsv2:1.9.0 -s
```

- `arcsv2 --version` printed `1.9.0`.
- `arcsv2 ml-label --help` wrote 2,384 bytes. `arcsv2 ml-predict --help` wrote 1,211 bytes.
- `tests/test_rust_graph_identity.py::test_rust_python_graph_identity_chr20_window` (threads 1 and 8): 2 passed in 4.55 s.

## Images

| Image | Id | `docker image inspect` Size | `docker images` |
|:--|:--|---:|:--|
| `arcsv2-caller:1.9.0` | `sha256:bc1770d5db485b75a9a970c70e19291e7b782443bad3f4b8cd2e7500260db1a2` | 588,500,870 | 589 MB |
| `arcsv2:1.9.0` | `sha256:0d8da67b11afbe80b5a3a5712f81b4bec74ecf981b43cfbdcff0b0cdb74c127f` | 16,622,695,214 | 16.6 GB |

Caller tar: `arcsv2-caller_1.9.0.tar`, 607,437,824 bytes. Not committed.

`.dockerignore` now excludes `*.tar`, `*.tgz`, and `*.sif`, so the full-image build does not copy those archives into the image.

## Defaults moved to 1.9.0

- `python/arcsv2/__init__.py` `__version__` and `pyproject.toml` `version`.
- `Dockerfile.caller` `ARG ARCSV2_VERSION` default.
- `Dockerfile` `ARG` / `ENV` / `LABEL` `ARCSV2_VERSION`. `arcsv2 --version` prints the env value.
- `scripts/hpc/run_label.sh`: `ARCSV2_SIF` default `$SCRATCH/arcsv2/sif/arcsv2_1.9.0.sif`.
- `scripts/hpc/pull_sif.sh`: `ARCSV2_GHCR` default `ghcr.io/dtquocbao/arcsv2:1.9.0`, `ARCSV2_SIF` default `arcsv2_1.9.0.sif`. `pull_sif.sbatch` calls that script and has no tag of its own.
- `scripts/hpc/ins_trace.sbatch`: `CALLER_SIF` default `arcsv2-caller_1.9.0.sif`.
- `scripts/test_caller_rc.sh` and `scripts/test_caller_rc.ps1`: tag `arcsv2-caller:1.9.0`, tar `arcsv2-caller_1.9.0.tar`.
- `scripts/hpc/perf_throughput.sh`: the comment that names `run_label.sh`'s default image.
- README status box, image table, caller run examples, Grace pull example, and the publish example.
- `docs/BCM_QUICKSTART.md` Docker and Apptainer examples.
- `docs/CLUSTER.md` current-default row and the pull / run examples.
- `docs/CLUSTER_TAMU.md` current-setup row and the pull example. The golden check of `results_caller_v1` stays on `arcsv2_1.7.6.sif`.

1.6.1 stays the frozen baseline. The HG00733 byte-identity table (1.6.1 / 1.7.5 / caller 1.8.0) is unchanged. 1.9.0 is not that run.

## After review: push

`fix/hanging_reads` on the remote is still `55967d5`. These commits are only local.

```text
git push origin master
git push origin v1.9.0
git push origin fix/hanging_reads
```

## After review: publish

Caller `latest` moves. The full image `latest` does not. The full image does move `latest-dev` and `ml0`. The script's default source for `IMAGE_NAME=arcsv2` is `arcsv2:ml0`, so set `SRC_IMAGE`.

```text
IMAGE_NAME=arcsv2-caller VERSION_TAG=1.9.0 bash scripts/publish_ghcr.sh
SRC_IMAGE=arcsv2:1.9.0 IMAGE_NAME=arcsv2 VERSION_TAG=1.9.0 bash scripts/publish_ghcr.sh
```

Caller build, if the local tag is gone:

```text
docker build -f Dockerfile.caller --build-arg ARCSV2_VERSION=1.9.0 -t arcsv2-caller:1.9.0 .
```

Full image: `docker build -t arcsv2:1.9.0 .`

## After review: Grace pulls

Account `132702112504`. `/usr/bin/sbatch`, not `/sw/local/bin/sbatch`. `pull_sif.sbatch` already asks for `-N 1 -n 1`, 4 cores, 30 GB, `short`, 1 hour, and loads the pull script. `pull_sif.sh` loads `WebProxy` on the compute node. The caller image refuses `ml-*` (exit 2). Labelling uses the full image.

```text
module load WebProxy
cd $SCRATCH/arcsv2/repo
/usr/bin/sbatch -N 1 -n 1 --mem=30G --account=132702112504 \
  --export=ALL,ARCSV2_GHCR=ghcr.io/dtquocbao/arcsv2-caller:1.9.0,ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0.sif \
  scripts/hpc/pull_sif.sbatch
/usr/bin/sbatch -N 1 -n 1 --mem=30G --account=132702112504 \
  --export=ALL,ARCSV2_GHCR=ghcr.io/dtquocbao/arcsv2:1.9.0,ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2_1.9.0.sif \
  scripts/hpc/pull_sif.sbatch
```

`pull_sif.sh` then runs `arcsv2 --version` and `import arcsv2_native`.

## Overnight ML test (not submitted)

Twenty frozen test genomes, the `labels_ml2_test` ids in `export/ml2/dataset_v1.summary.json`, written to `workflows/config/samples.ml2_test20.tsv`. Config `workflows/config/label.ml2test.190.yaml` uses the full SIF `arcsv2_1.9.0.sif`, `results_ml2test_190`, and `labels_ml2test_190`. It does not use `results_ml2_*` or `labels_ml2_*`. Blacklist is empty. `call_threads: 2`, `call_mem_mb: 15000`. The profile cap is 200 jobs; launch with `--jobs 120` (commit `3ffe121`). `run_label.sh` stops if `$SCRATCH` has under 150 GB free.

`rule all` is still the labeled dataset only. Target `features` also requests `coverage.tsv`. Context columns are added afterwards by `scripts/build_ml2_dataset_v1.py`, which is what `scripts/hpc/ml_190_test_score.sbatch` runs before scoring. That build reads the ML-0 table at `$SCRATCH/arcsv2/repo/export/ml0/dataset_v0.tsv.gz` and the 1.7.5 table at `$SCRATCH/arcsv2/repo/export/ml2/dataset_v1.tsv.gz`. Both were written on the Grace checkout and are not in git. A fresh clone does not have them.

Smoke first, one genome, chr20, separate directories so it does not satisfy a chromosome of the full run. About 30 minutes. Do not submit the 20-genome run until this passes.

```text
cd $SCRATCH/arcsv2/repo
/usr/bin/sbatch --export=ALL,ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2_1.9.0.sif \
  scripts/hpc/run_label.sbatch workflows/config/label.ml2test.190.smoke.yaml --jobs 4 features
```

Then the 20 genomes. The controller is `run_label.sbatch`: 1 core, 4 GB, `long`, 7 days, `--rerun-incomplete`. Extra arguments go before `--configfile`.

```text
/usr/bin/sbatch --export=ALL,ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2_1.9.0.sif \
  scripts/hpc/run_label.sbatch workflows/config/label.ml2test.190.yaml --jobs 120 features
```

Scoring after that controller. 1 core, 10 GB, `medium`, `--dependency=afterok`. `scripts/hpc/ml_190_test_score.sbatch` builds `dataset_v1` into a new directory and scores with the saved manifest (`fit_s=0` when the classifiers are present). It does not rewrite `export/ml2/test/final/manifest.json`.

```text
/usr/bin/sbatch -N 1 -n 1 --cpus-per-task=1 --mem=10G --partition=medium \
  --account=132702112504 --dependency=afterok:CONTROLLER \
  scripts/hpc/ml_190_test_score.sbatch
```

SU, from measured rates, not a new measurement. Calling about 6 SU/genome at 1.7.5 with the same runtime now: 20 × 6 = 120 SU. Labelling from `export/perf/ml2_baseline/report.md` (123 genomes): label 0.58 SU/genome (70.1 SU), index_haps 0.21, coverage 0.14. That is about 12 + 4 + 3 SU on top of calling. Fetch in that same old report was 2.20 SU/genome. That figure is from the pre-thread-fix run (call 60.77 SU/genome, which is not the 6 SU rate). Treat fetch as extra, not as part of the 6.

Outputs:

- `$SCRATCH/arcsv2/data/results_ml2test_190`
- `$SCRATCH/arcsv2/data/labels_ml2test_190`
- `$SCRATCH/arcsv2/data/ml2test_190_dataset`
- `$SCRATCH/arcsv2/data/ml2test_190_score` (`report.md`, `report.json`)

Copy back the score report and `ml2test_190_dataset/dataset_v1.summary.json`. Do not copy over `export/ml2/dataset_v1`.

The local check of the scoring script is `tests/test_ml_190_test_score.py` (included in the 255 passed). It loads a small fitted manifest, scores a replicated fixture, and checks the chr20 smoke config (`HG00280` only) and the 20-sample TSV.
