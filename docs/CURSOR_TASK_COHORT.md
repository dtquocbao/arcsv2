# Cursor task: cohort readiness (preflight, failure isolation, per-sample QC, cohort status)

**Goal:** run hundreds to thousands of genomes in one controller on Grace without babysitting.
- One bad sample must not stop the run.
- A bad input fails in seconds, not after 23 chromosome jobs.
- Every finished sample gets a QC summary.
- One command says where the cohort stands.

**Hard rule:** no change to `arcsv_out.tab`, `merged.tab`, `labeled.tsv`, `scored.tab` or the VCF. Only new rules, new files and profile settings.

## What exists
- **`workflows/profiles/slurm-grace/config.yaml`:**
  - `restart-times: 2`, `jobs: 200`;
  - **no `keep-going`.** After a job fails its retries, Snakemake stops starting new jobs, so one bad genome halts a whole cohort.
- **`fetch_region` (per chromosome)** already checks the reference (chr1–22 and chrX; chr1 length vs `.fai`). A bad input therefore fails 23 times, once per chromosome, each as its own SLURM job.
- **`python/arcsv2/qc_report.py`** (`build_qc_payload`, `write_qc_report`, `_flags`: low coverage, unusual insert size, unusual read length) and **`python/arcsv2/input_checks.py`**. These are used by `arcsv2 run` / `arcsv2 batch` on a single machine, not by the Snakemake workflow.
- **Per-chromosome `coverage.tsv`:** has the chromosome median depth.
- **Call outputs:** carry the library fit (insert size, read length). Find where (`graph_log.txt`, `stage_times.json` or the call table) and report it in the summary.

## Changes

### 1. Failure isolation
- Add `keep-going: true` to `workflows/profiles/slurm-grace/config.yaml`, and to `slurm` and `slurm-faster` too. A sample whose job fails its retries stops; all other samples carry on.
- `scripts/hpc/run_label.sbatch` already passes `--rerun-incomplete`. Check that a second submission of the same config resumes: finished outputs are kept, and only the failed or missing ones rerun. Document it in `docs/CLUSTER_TAMU.md` ("Resume a cohort: submit the same config again").

### 2. `preflight` rule (one per sample, before any fetch)
- **Output:** `results/{sample}/preflight.json`.
- **`fetch_region` takes it as input,** so a bad sample fails once, before any chromosome job.
- **Checks** (1 core, 2 GB, short partition, through the same proxy settings as fetch):
  1. The input opens and has an index: `.crai` / `.bai` next to it, or reachable for a URL. Use `samtools idxstats` or `samtools view -c` on a tiny region.
  2. The reference check: move the existing one here from `fetch_region`, keeping the same function and message.
  3. The read length from the first 20,000 primary mapped reads (median). Fail outside 100–250 bp: the library model assumes paired short reads.
  4. Paired-end: at least 90% of those reads have the paired flag.
- **On success,** write `preflight.json` (input, index found, read length median, paired fraction, `@SQ` count, checks passed).
- **On failure,** exit non-zero with one clear line (`preflight HG00001: no index for <path>`), and write nothing.
- Leave the `@HD SO:` / fetch_sort logic in `fetch_region` as it is.

### 3. `sample_qc` rule (one per sample, after merge; clinical also after vcf)
- **Outputs:** `results/{sample}/qc.json` and `qc.html`, via `qc_report.write_qc_report`. Extend the payload as needed.
- **Contents:**
  - **from preflight:** read length, paired fraction;
  - **from the call outputs:** median insert size;
  - **from `coverage.tsv`:** coverage x (median of the chromosome medians, autosomes only);
  - **from `merged.tab`:** calls total and by type;
  - **from `scored.tab` when present:** PASS and MLFAIL counts and PASS fraction per SV class;
  - **flags:** `qc_report._flags`, plus `low_pass_fraction` when the overall PASS fraction is below 0.5.
- `clinical_all` and `all` include `qc.json` for every sample.
- **Do not** make a flag fail the job. A flag is information.

### 4. `scripts/hpc/cohort_status.py --config <yaml> [--out status.tsv]`
- Runs on the Grace login node's **python3.6**: no `from __future__ import annotations`, no 3.7+ syntax, standard library only.
- **One row per sample:**
  - sample;
  - state: `done` (final outputs exist), `failed` (a preflight / fetch / call / … log with an error and no output), `running` or `pending` (check `squeue -u $USER --noheader` for jobs, if reachable), `not_started`;
  - the failed rule and the first error line from its SLURM log (`.snakemake/slurm_logs/rule_<rule>/<sample>*/*.log`);
  - QC flags, total calls, PASS fraction.
- **Prints a short summary:** counts per state, then the failed samples with their error line.
- **Writes the TSV.**

### 5. Docs
- In the README "Running on Grace" and in `docs/CLUSTER_TAMU.md`, add a short "Running a cohort" paragraph:
  - keep-going and resume;
  - preflight;
  - where `qc.json` is;
  - `cohort_status.py`;
  - keep `jobs` at about 120 for scratch.

## Tests
1. **Existing suite** (same known environment failures; cluster tests skip without Snakemake).
2. **Preflight logic as pure functions** (read-length median, paired fraction, the message for each failure), tested on synthetic SAM headers and reads. The shell part stays thin.
3. **`sample_qc` payload** from small fixture files (coverage tables, merged.tab, scored.tab): correct coverage x, counts, PASS fraction and flags.
4. **`cohort_status.py`** on a fake results tree plus fake slurm logs: done / failed / not_started states, and the failed rule and error line. Also check that it imports under Python 3.6 syntax (compile with `ast` and a 3.6 `feature_version`).
5. **`snakemake -n clinical_all`** with the example config: `preflight` and `sample_qc` appear, and `fetch_region` depends on `preflight`.

## Grace check (Bao runs this)
Use a 3-sample clinical config: 2 good test genomes (reuse HG03583, HG01981 under a new results dir) plus 1 deliberately bad sample (a CRAM URL with a typo).
- The bad sample fails at preflight with one clear line, and no fetch jobs run for it.
- The 2 good samples finish. Their `merged.tab` is identical to ML2, and they have `qc.json`.
- `cohort_status.py` shows 2 done, 1 failed (preflight) with the error line.
- Submitting again resumes without redoing the finished samples.

## Deliverable
Uncommitted changes and a short summary, including where the insert size comes from.
