# Cursor task: faster `fetch_region` (label workflow)

**Goal:** cut the cost of `fetch_region`, now 32% of the label workflow's SU (2.39 of 7.4 SU per genome in perf6, image 1.7.4). It is 69 jobs per genome, 1 core each, median 5 min, p95 13 min.

**Hard rule:** the reads in the region BAM must be the same records, in the same order, so `arcsv_out.tab`, `merged.tab` and `labeled.tsv` stay byte-identical. The caller depends on read arrival order (mate pairing), so the order matters, not just the set.

## Evidence (Grace, HG03195 chr20, 1 core, image 1.7.4, 2026-12-01)

| Command | Wall | User CPU | BAM size | `samtools view` md5 |
|---|---|---|---|---|
| current: `samtools view -u -T ref CRAM chr20 \| samtools sort -o a.bam` | 173.5 s | 139.4 s | 933 MB | `d8d457d19586` |
| `samtools view -b -T ref -o b.bam CRAM chr20` | 110.6 s | 103.6 s | 933 MB | `d8d457d19586` |
| **`samtools view -1 -T ref -o c.bam CRAM chr20`** | **53.5 s** | **46.2 s** | 1,060 MB (+14%) | `d8d457d19586` |

The 1000 Genomes CRAMs are coordinate-sorted, so a region slice comes out in exactly the order `samtools sort` produces (same record md5). The sort is a wasted pass, and default BAM compression (level 6) costs more CPU than the BAM is worth: it is `temp()` and deleted after `call` and `coverage`. Expected saving: about 3× on `fetch_region`, roughly 2.4 → 0.8 SU per genome.

## Changes (`workflows/label.smk`, rule `fetch_region`)

1. **Read the CRAM header (`samtools view -H`) first.**
   - If `@HD` has `SO:coordinate`, write the slice directly: `samtools view -1 -T {reference} -o {bam} {cram} {chrom}`, then `samtools index`.
   - Otherwise, keep the current `view -u | sort` pipeline (with `-l 1` on `sort`, the same fast compression).
   - A header read over HTTPS is cheap (one small range request), but check it once per job, not per read.
2. **Add a config key `fetch_sort: auto|always|never`, default `auto`** (the header check above). `always` keeps the old pipeline exactly, for anyone who wants the previous behaviour.
3. **Keep `samtools index` as it is.** `call` and `coverage` need the `.bai`.
4. **Log which branch ran** (one line to stderr: `fetch_region: direct slice (SO:coordinate)` or `fetch_region: sorted (SO:<x>)`), so it shows in the SLURM log.
5. **Add the new key to `workflows/config/label.grace.example.yaml` and `label.yaml`**, with a one-line comment.
6. **Leave resources unchanged** (1 core, 4 GB): the direct slice peaks lower than the sort.

## Do not change
- `call`, `coverage`, `merge`, `label` or anything in `python/`.
- The BAM is still `temp()`. +14% size per chromosome is fine for scratch (the largest chromosome BAM goes from about 9 to 10 GB, and they are deleted as genomes finish).

## Tests
1. **Existing suite** (same 9 known environment failures):
   `PYTHONPATH=python python -m pytest -q tests -p no:cacheprovider --ignore=tests/test_ml2_test_score.py`
   The cluster tests dry-run the profiles; they must still pass with the new shell command.
2. **Snakemake dry run** with the Grace example config (`snakemake -n`), showing the new `fetch_region` command.
3. **Unit test** in the existing workflow tests:
   - the `fetch_sort` value picks the branch;
   - `auto` with a `SO:coordinate` header takes the direct path;
   - `auto` with `SO:unsorted` or `SO:queryname`, or no `SO`, takes the sort path.
   Test the shell-string builder, not samtools itself.
4. **On Grace** (Bao runs this), after a new image or with the workflow from the repo:
   `PERF_TAG=perf7 ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2_1.7.4.sif bash scripts/hpc/perf_bench_pilot.sh submit`, then `report`.
   - All 3 genomes must be `identical` for `merged.tab` and `labeled.tsv`.
   - `fetch_region` SU per genome should drop from about 2.4 to under 1.

   This change is in the workflow file, not the image, so no image rebuild is needed: the controller reads `label.smk` from the repo checkout.

## Deliverable
Uncommitted changes for review (do not commit), plus a short note of what changed.
