# Cursor task: `af` in `merged.tab` = each call's allele fraction, as in the original ARC-SV

**Why:** Dr. Bo's lab (Yuqiao Tang, 2026-12-10) compared our HG00733 `merged.tab` with their results. Our `af` values are 0.021739 / 0.043478; they expect 0.5 / 1.0.

- **Original ARC-SV:** `af` is each call's allele fraction (`frac`, written `0.500` for HET, `1.000` for HOM), and `filter-merge` keeps it unchanged (`filter_output.py` only filters on it).
- **ARC-SV2:** `merge_filter.filter_and_merge` → `merge_calls` overwrites `af` with a cohort frequency, `ac / (2 × n_samples)`. In `per_table` mode the 23 per-chromosome tables count as 23 samples, so `af = 1/46` (HET) or `2/46` (HOM).

The per-chromosome `arcsv_out.tab` files are already correct: `af` comes from the caller (`1.0` if HOM else `rho`, written `0.500000` / `1.000000`).

**The catch:** `af` is an ML feature (`features.py` `"af"`, in the `arcsv2-f2` manifest `export/ml2/test/final`). The model was trained on the 1/46-style values. **Clinical ML scores must not change.**

## Hard rules
1. **No call changes.** Per-chromosome `arcsv_out.tab` files stay byte-identical. `merged.tab` keeps the same rows in the same order. Only the `af` column changes, plus one new column at the end (see 1).
2. **ML is unchanged.** For the same input, `context.tab` features and `scored.tab` `ml_prob` / `ml_pass` (clinical mode) are identical before and after. The ML2 training dataset (`dataset_v1`, built from old `merged.tab` files) must keep producing identical features.
3. **No AI attribution** in commits (`.cursor/rules/commits.mdc`).

## Changes

### 1. `merged.tab` columns
- Add `MERGED_COLUMNS = OUTPUT_COLUMNS + ("af_cohort",)` in `config.py`. Don't touch `OUTPUT_COLUMNS`: the caller writes `arcsv_out.tab` with it, and those files must stay identical.
- In `merge_filter.merged_table_text`:
  - `af` = the representative row's own `af`, copied unchanged from the caller row (`cluster[0]`'s `row["af"]`, the same row whose other columns are written today);
  - `af_cohort` = the value written to `af` today, `f"{rec['allele_frequency']:.6f}"`, byte-for-byte the same string;
  - write the header and rows with `MERGED_COLUMNS`.
- Apply it in both places that write merged tables: the `merge-filter` CLI and `run`, which both go through `write_merged_table`.

### 2. ML features read the legacy value
- `features.py`: `af = float(row.get("af_cohort") or row.get("af") or 0)`, with a comment explaining why. Old rows (the training datasets, old `merged.tab` and `labeled.tsv` files) have no `af_cohort` column and their `af` is already the legacy value. New rows carry the legacy value in `af_cohort`. Either way the feature is the value the model was trained on.
- Find every other reader of `af` that feeds ML: `context.py`, `predict.py`, `label.py` / `ml-label` passthrough, `scripts/build_ml0_dataset_v0.py`, `scripts/build_ml2_dataset_v1.py`, `ml1.py`.
  - Make `af_cohort` pass through wherever `af` does (e.g. labelled rows copied from `merged.tab`).
  - Make every feature path use the same rule. Report every place you changed.
- `dashboard/data.py` lists `af` as numeric: add `af_cohort`.

### 3. VCF
- `vcf.py`: check whether `af` reaches the VCF (INFO/FORMAT AF). If it does, it must be the per-call value (0.5 / 1.0), never `af_cohort`. If it doesn't, change nothing.

### 4. Tests
- **`tests/test_merge_filter_identity.py`:** update the frozen-legacy comparison so `merged.tab` equals the old output except that:
  - the old `af` column now appears as `af_cohort` (identical strings);
  - `af` equals each representative row's caller `af`.
  
  Add a test with a HOM and a HET call: `af` is `1.000000` / `0.500000` (the caller's strings), and `af_cohort` is `0.043478` / `0.021739` with 23 tables.
- **Feature equivalence:**
  - for the `tests/golden/*.merged.tab` fixtures (old format), and for the same rows re-merged in the new format, `featurize` gives identical feature vectors;
  - for the clinical test fixture (`tests/test_context_equivalence.py` / `test_clinical_*`), `ml-predict` output is byte-identical apart from the `af` / `af_cohort` columns.
- The full suite passes in the dev image.

### 5. Docs and version
- **`docs/OUTPUT.md` (`merged.tab` columns):**
  - `af` is each call's allele fraction, as in the original ARC-SV;
  - `af_cohort` is the earlier ARC-SV2 cohort value, `allele count / (2 × input tables)`, kept only because the ML filter was trained on it. It isn't a population allele frequency.
- **`docs/BCM_QUICKSTART.md`:** replace the "Known issue: `af`" section with one line on `af_cohort`.
- **README:** in the caller section, note that from 1.8.1 `af` matches the original ARC-SV.
- Bump the caller image to **1.8.1** and the full image to the next 1.7.x (the version you choose goes in the README defaults where 1.7.5 appears; tell me the number).

## Acceptance (Bao runs after review)
1. Laptop: full pytest in the dev image; build `arcsv2-caller:1.8.1`; `smoke_caller_image.ps1`.
2. Grace, HG00733 with the 1.8.1 SIF:
   - every `chr*/arcsv_out.tab` md5 equals `~/hg00733_caller.md5`;
   - `merged.tab`: `cut -f` of every column except `af`, plus `af_cohort`, equals the old `merged.tab` (compare with `paste`/`diff`);
   - `af` values are only `0.500000` / `1.000000`, or `rho` values if non-0.5 fractions are ever called.
3. Clinical: rerun `context → predict` on clin1 HG03583 with the new code. `scored.tab` `ml_prob` and `ml_pass` are identical to `results_*/HG03583/scored.tab` from 1.7.5.

## Paste-in prompt
> Implement `docs/tasks/CURSOR_TASK_AF_FIX.md`. Rules: per-chromosome `arcsv_out.tab` stays byte-identical (don't touch `OUTPUT_COLUMNS`); `merged.tab` gets `af` = the representative call's own `af` and a new last column `af_cohort` = exactly today's `af` string; every ML feature path reads `af_cohort` when present, otherwise `af`, so features and scores are unchanged. List every file that reads `af`, and how you handled each. Update tests (merge identity, HOM/HET af values, feature equivalence on old- and new-format rows, clinical predict unchanged), docs (OUTPUT, BCM_QUICKSTART, README) and versions (caller 1.8.1). Run the full test suite. Don't commit, and never add AI co-author lines.
