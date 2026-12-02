# ML-0 S4 long run (pause / resume / unstick)

Moved from the README on 2026-12-02. S4 is finished (40/40 genomes labelled). This page is kept for reference and for any future long Docker run on a laptop.

S4 uses two detached containers (`arcsv2:ml0`, scripts under `archive/ml0/`):
- `arcsv2-ml0-s4` runs Snakemake;
- `arcsv2-ml0-s4-prefetch` runs the capped CRAM download.

Data stays in the `arcsv2-data` volume. On Windows, run these from a repo path **without an apostrophe** (for example the `C:\Users\dtquocbao\arcsv2-work` junction).

**Never** run `docker volume prune` or `docker compose down --volumes`: that destroys `arcsv2-data`.

**Pause.** This is safe: finished BAMs, calls and labels stay on `/data`.

```powershell
docker stop arcsv2-ml0-s4 arcsv2-ml0-s4-prefetch
```

**Resume**, while the same containers still exist:

```powershell
docker start arcsv2-ml0-s4-prefetch arcsv2-ml0-s4
```

**Clear a stuck run.** Use this on a `LockException` on `/work`, or when the wrapper retries every 90 s without progress. It stops the containers, removes stale locks, then recreates them:

```powershell
docker rm -f arcsv2-ml0-s4 arcsv2-ml0-s4-prefetch
docker run --rm --entrypoint bash `
  -v arcsv2-data:/data -v ${PWD}:/work -w /work arcsv2:ml0 `
  -lc "rm -rf .snakemake/locks; mkdir -p .snakemake/locks; snakemake -s workflows/label.smk --configfile workflows/config/label.ml0_s4.yaml --unlock || true"
docker run -d --name arcsv2-ml0-s4-prefetch --restart unless-stopped --entrypoint bash `
  -v arcsv2-data:/data -v ${PWD}:/work -w /work -e PYTHONPATH=/work/python arcsv2:ml0 `
  -lc "bash archive/ml0/ml0_s4_prefetch.sh >> bench/logs/ml0/s4_prefetch_host.log 2>> bench/logs/ml0/s4_prefetch_host.err.log"
docker run -d --name arcsv2-ml0-s4 --restart unless-stopped --entrypoint bash `
  -v arcsv2-data:/data -v ${PWD}:/work -w /work -e PYTHONPATH=/work/python arcsv2:ml0 `
  -lc "bash archive/ml0/ml0_s4_run.sh >> bench/logs/ml0/s4_host.log 2>> bench/logs/ml0/s4_host.err.log"
```

**Status:**
- running containers: `docker ps --filter name=arcsv2-ml0-s4`;
- recent log lines: `Get-Content .\bench\logs\ml0\s4_host.log -Tail 20`;
- disk use: `docker run --rm -v arcsv2-data:/data alpine df -h /data`.

**Progress snapshot.** This shows BAMs, calls and labels, SV type and genotype tallies, chromosome coverage, and live call stages from the host log:

```powershell
docker run --rm --entrypoint bash `
  -v arcsv2-data:/data -v ${PWD}:/work -w /work -e PYTHONPATH=/work/python `
  arcsv2:ml0 -lc "python scripts/ml0_progress.py --matrix"
# optional: python scripts/ml0_progress.py --by-sample HG01884
```

The dataset is described in `docs/ML_DATASET.md` (`/data/ml/dataset_v0.parquet`).
