# Cursor task: repo cleanup and README after 1.9.0

**Branch:** `chore/cleanup-190` from `master`. No AI attribution. No behaviour change; docs and housekeeping only.

## 1. Keep the 0.9.6 work safe, but out of master
- `stash@{0}` holds the unfinished original 0.9.6 image work, including the untracked `docker/original/Dockerfile.0.9.6` and `docs/CURSOR_TASK_ORIGINAL_096_IMAGE.md`.
- Move it to a branch: `git checkout -b wip/original-096 master`, `git stash pop`, then resolve the `README.md` conflict by keeping master's 1.9.0 text and adding the 0.9.6 lines.
- Commit as WIP and push the branch. Do not merge it. Then `git stash list` should be empty.

## 2. Branches
`fix/insertion_trace` and `fix/hanging_reads` are fully merged into `master` (merge `b403ca9`). Delete them locally and on `origin` after checking with `git branch --merged master`.

## 3. Task docs
- Move the 22+ `docs/CURSOR_TASK_*.md` to `docs/tasks/`, together with the results notes that belong to finished tasks (`INS_TRACE_RESULTS.md`, `HANGING_FIX_RESULTS.md`, `RELEASE_1.9.0_RESULTS.md`).
- Keep `RELEASE_1.9.0.md` in `docs/`. Fix every link that points at a moved file (README, docs, scripts comments), and grep to confirm none are broken.

## 4. `export/`: keep the small results, ignore the bulk
- **Commit** under `export/hg00733_1.9.0/`:
  - the comparison CSVs: `orig097_vs_181_rc2_rc3_counts.csv`, `orig097_vs_181_vs_rc2_counts.csv`, `hg00733_truth_precision_by_group.csv`, `hg00733_truth_rc3_precision_by_group.csv`, `validated_unique_nearby.csv`, `ins_test_side_by_side.csv`, `matched_candidates_gain.csv`, `orig_only_ins_score82_nothing_1kb.tsv`;
  - the two sbatch files;
  - `ins_trace_sites.tsv` (keep its current tracked path, or move it with a link fix);
  - the ML test report `export/report.{md,json}` and `export/ml2test_190_summary.json` as `export/ml2test_190/`.
- **Ignore, and do not commit:** the labelled TSVs, `orig097_HG00733.merged.tab`, every `*.tgz` bundle, `export/hg00733_compare/`, `export/ins_trace_HG00733_x/`. Add `.gitignore` rules (e.g. `export/**/*.tgz`, `export/hg00733_compare/`, `export/ins_trace_*_x/`, `export/hg00733_truth/*.labeled.tsv`, `export/hg00733_truth/*.merged.tab`). Leave the files on disk.
- Delete the empty stray `caller_HG00733_rc2_tabs.tgz` in the repo root (0 bytes).

## 5. README
The status box and image table already say 1.9.0. Add:
- **A status-box line, "Agreement with the original ARC-SV (HG00733, 1.9.0)":**
  - 93% of the original's insertions and 91% of all calls shared (1.8.1: 45% / 67%);
  - matched insertion scores Spearman 0.994, genotypes 99.4% the same;
  - non-insertion precision against the HG00733 assemblies 83.1% (original 81.3%);
  - link `docs/RELEASE_1.9.0.md`.
- **Under ML filter, the 1.9.0 test result:** on the 20 frozen test genomes the ML2 models give the same AP / precision / recall as on 1.7.5 calls (DEL 0.998, DUP 0.996, complex 0.973, INV 0.994 AP); no retraining needed; insertions +59% and still unlabelled.
- **A short "Remaining differences from the original" paragraph** (by design):
  - the original's extra weak duplications (about 21% validate);
  - several SVs at one locus: the original writes MULTI, ARC-SV2 writes one complex call;
  - insertions not yet labelled (no inserted sequence).
- **`docs/ORIGINAL_COMPARISON.md`:** if it describes the pre-1.9.0 insertion gap as current, add a dated note pointing to the 1.9.0 numbers.
- **Release notes:** check that `docs/RELEASE_1.9.0.md` has the ML test line too.

Keep the README's current style; no new sections beyond these.

## 6. Check
- `pytest -q` still passes.
- `git status` is clean, apart from ignored files.
- Grep for links to moved files.
- Commit, open the branch for review; don't merge.
