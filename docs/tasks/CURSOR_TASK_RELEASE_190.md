# Cursor task: release 1.9.0 and the overnight ML test on Grace

**Decision (Bao, 2026-12-12):**
- Release 1.9.0 from `fix/hanging_reads` at the rc3 code (e924a31 + trace fixes 63b399b, 55967d5).
- Publish both images: `arcsv2-caller:1.9.0` and the full `arcsv2:1.9.0`.
- Overnight, re-call the 20 frozen ML2 test genomes with 1.9.0, label them, score them with the current ML2 models, and compare with the 1.7.5 test results.

**Rules:**
- No AI attribution in commits.
- Commit only release files. The uncommitted 0.9.6 original-image work (`docker/original/*`, `scripts/publish_ghcr.*`, `scripts/smoke_original_image.*`, `README.md` hunks about 0.9.6, `docs/ORIGINAL_IMAGE.md`, `docs/tasks/CURSOR_TASK_ORIGINAL_096_IMAGE.md`, `docker/original/Dockerfile.0.9.6`) stays out. Stash it or commit it separately first, and tell me which.
- Nothing in `export/` is committed, except files that already exist there.

## Validation summary to put in the release notes

From the project doc `hg00733-insertion-investigation-2026-12-11`, HG00733, original 0.9.7 vs ARC-SV2, same merge-filter and matching:

**Fixes:**
- distant leftover reads kept;
- pair-class probabilities from the BAM (`process_aggregate_mapstats`);
- hanging-read in/out anchor by orientation;
- hanging-read adjacency;
- insertion window keeps edges with both ends inside.

**Results:**

| | 1.8.1 | 1.9.0 (rc3) |
|---|---|---|
| Insertions shared with the original | 1,429 / 3,154 (45.3%) | 2,930 / 3,154 (92.9%) |
| All calls shared | 67.5% | 90.6% |
| Matched-insertion score Spearman / genotype agreement | 0.225 / 73.1% | 0.994 / 99.4% |
| Non-insertion precision (assembly labels) | 82.7% | 83.1% (original 81.3%) |
| Runtime (8 cores) | – | 46 min, 16.7 GB, ≈3.5 CPU-h |

**Per-read trace:** 502/502 hanging reads within 0.01 of the original; site gains within 0.33.

**Behaviour change:**
- `score_vs_ref` / `score_vs_next` change a lot for insertions;
- `merged.tab` row counts change (HG00733: 5,456 → 6,272);
- DEL/DUP/CPX are almost unchanged.

## Part A: release

1. **Version and defaults.**
   - Set the release version to `1.9.0` wherever the images take it (`ARCSV2_VERSION` build arg in `Dockerfile.caller`; check how the full `Dockerfile` reports its version, and make `arcsv2 --version` print `1.9.0` in both).
   - Update every default that points at an older image to 1.9.0, and list each one in the results doc:
     - `scripts/hpc/run_label.sh` (`ARCSV2_SIF` default);
     - `ins_trace.sbatch` (`ARCSV2_SIF`);
     - `pull_sif.*`;
     - README and docs Grace examples (`arcsv2_1.7.5.sif`, `arcsv2-caller_1.8.1.sif`);
     - `docs/BCM_QUICKSTART.md`.
   - Keep the 1.6.1 frozen-baseline references.
2. **Release notes:** a `docs/RELEASE_1.9.0.md` with the summary above and a short "what changes for users" section. Link it from the README status box.
3. **Tests:** host pytest and `scripts/test_caller_rc.sh` with the tag set to `1.9.0` (rename or parameterise so it can build a release tag): cargo test, pytest with native, smoke.
   - Also build the full image (`Dockerfile`) as `arcsv2:1.9.0` and run its smoke. If there is no smoke for the full image, run `arcsv2 --version`, `arcsv2 ml-label --help`, `arcsv2 ml-predict --help` and the chr20 Rust-vs-Python graph identity test inside it.
4. **Merge and tag:**
   - merge `fix/hanging_reads` into `master` with `--no-ff` (it already contains `fix/insertion_trace`);
   - tag `v1.9.0` on the merge commit;
   - don't push and don't publish images. Bao does that after review.
5. **Commands in the results doc, for Bao to run after review:**
   - the push;
   - `publish_ghcr` for both images (`IMAGE_NAME=arcsv2-caller VERSION_TAG=1.9.0`, `IMAGE_NAME=arcsv2 VERSION_TAG=1.9.0`). Say whether `latest` moves; for the caller it should;
   - the Grace SIF pull for both (`scripts/hpc/pull_sif.sbatch`, WebProxy, `/usr/bin/sbatch -N 1 -n 1 --mem`, account 132702112504).

## Part B: overnight ML test on Grace (20 frozen test genomes)

**Goal:**
- per class, how the current ML2 models (fit on 140 training genomes called with 1.7.x) perform on 1.9.0 calls of the 20 frozen test genomes;
- compared with the 1.7.5 test result in `export/ml2/test/report.json` (AP, and precision/recall at the stored thresholds);
- plus how the calls themselves changed.

1. **Samples:**
   - take the 20 test sample IDs from the `split == test` rows of `dataset_v1` (or wherever `ml2_test_score.py` gets them), and write them to `workflows/config/samples.ml2_test20.tsv`;
   - CRAM/haplotype sources as in the ML2 batch configs that produced them (find the Grace config used for those genomes).
2. **Config:** `workflows/config/label.ml2test.190.yaml`, a copy of that ML2 config with:
   - the 1.9.0 SIF;
   - new `results_dir` / `labels_dir` (`data/results_ml2test_190`, `data/labels_ml2test_190`), never the old ones;
   - the same BEDs, coverage/context settings, resources and the jobs cap that avoided the scratch overflow (`3ffe121`).

   It must produce the same feature columns as `dataset_v1`, including the coverage and context features the models use. If that needs the dataset-build step (`build_ml2_dataset_v1.py`), add it as a target or a follow-up command.
3. **Scoring script** `scripts/ml_190_test_score.py`:
   - **Models:** load the final ML2 models (`export/ml2/test/final/manifest.json`). If the fitted models aren't saved as files, fit them exactly as `ml2_test_score.py` does on the `dataset_v1` training rows, save them, and note the time it takes.
   - **Scoring:** score the 1.9.0 test rows.
   - **Report** (`report.md` / `report.json`), per class:
     - n, AP with a bootstrap CI over the test genomes;
     - precision and recall at the stored thresholds;
     - the sr>0 baseline;
     - the same numbers from the 1.7.5 report beside them.
   - **Call counts:** per-class call counts for 1.7.5 (from `dataset_v1` test rows) vs 1.9.0, including insertions (unlabelled).
   - **Score stability:** the distribution of the model score on calls matched between 1.7.5 and 1.9.0 (same matching rules as the HG00733 comparison).
4. **Smoke first:** a target that runs one test genome on chr20 only, end to end through scoring, in about 30 minutes. The full run is submitted only after it passes.
5. **Grace job:**
   - one controller job via `scripts/hpc/run_label.sbatch` with the new config, then the scoring step in the 1.9.0 SIF (1 core, 10 GB, medium; dependency on the controller with `--dependency=afterok`);
   - give the exact commands;
   - estimate SU from the measured rates: about 6 SU/genome calling at 1.7.5, the same runtime now; labelling at its last measured rate;
   - say where outputs go and what to copy back.

## Acceptance

- **Part A:** tests pass; both images build and smoke at `1.9.0`; merge commit and tag exist locally; results doc `docs/tasks/RELEASE_1.9.0_RESULTS.md` with the commands.
- **Part B:** the chr20 smoke target and the scoring script work locally on a small fixture (unit test). The full run is only commands, not submitted.
