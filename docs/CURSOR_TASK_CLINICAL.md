# Cursor task: clinical mode, from a 30x BAM/CRAM to ML-filtered SV calls in VCF

**Goal:** one command that takes 30x WGS samples (BAM or CRAM, local path or URL) and produces, per sample:
- an ML-scored call table;
- a VCF with the ML filter applied.

No labelling or haplotype assemblies are involved. This is the run behind the cost we reported to Dr. Bo: about 5.4 CPU-hours per sample (call, region download, coverage, merge, plus scoring).

**Hard rules:**
1. **Calls are unchanged.** `arcsv_out.tab` and `merged.tab` stay byte-identical. Reuse the existing `fetch_region`, `call`, `coverage` and `merge` rules as they are.
2. **The ML features at prediction time must be exactly the features the model was trained on.** The deployed model (`export/ml2/test/final/manifest.json`, schema `arcsv2-f2`) was trained on rows built by `scripts/build_ml2_dataset_v1.py`. Context values computed any other way (different coordinates, flank, BED or rounding) would silently change the scores. So the context code must be **one shared function** used by both the dataset builder and clinical mode, and a test must prove the two give the same values.

## What exists today
- `arcsv2 ml-predict --model DIR --calls TABLE -o OUT` adds `sv_class`, `ml_prob`, `ml_pass` and `ml_model`. For an f2 manifest, it refuses input without the context columns (`predict._has_context`, `features.CONTEXT_FEATURES` = `frac_simple_repeat`, `frac_segdup`, `frac_gap`, `gc_flank_500`, `coverage_ratio`).
- **The context columns are computed only inside `scripts/build_ml2_dataset_v1.py`:**
  - `annotate_context()` uses helpers loaded from `scripts/build_ml0_dataset_v0.py` (`_frac`, `gc_fraction`, `FLANK`, `inslen_is_lower_bound`), with `frac_blacklist = 0.0`;
  - `coverage_ratio` comes from joining the per-chromosome `coverage.tsv` files (`as_coverage`, by call id).
  
  Nothing outside that script can produce f2 input.
- **`vcf.py`** has `vcf_header()` and record writers with `MLPROB` / `MLCLASS` INFO, a `MLFAIL` filter and `##arcsv2_ml_model`. Check whether a `write_vcf()` entry point exists and works end to end.
  - It reads `row["ml_class"]`, but `ml-predict` writes `sv_class`. Make them agree (accept `sv_class`).
  - `run.py` prints an `arcsv_out.vcf.gz` path if one exists, but nothing in the workflow writes it. Dr. Bo asked in October for VCF by default.
- **`workflows/label.smk`:** fetch_region → call → coverage → merge → (index_haps → label → dataset).

## Changes

### 1. `python/arcsv2/context.py`: one shared context function
- Move the context computation out of the scripts into the package:
  - the `_frac`, `gc_fraction`, `FLANK` and `inslen_is_lower_bound` helpers, and the row loop of `annotate_context()` (`frac_simple_repeat`, `frac_segdup`, `frac_blacklist`, `frac_gap`, `gc_flank_500`, `length_is_lower_bound`);
  - the coverage join (`coverage_ratio`, `coverage_ratio_chrom`, same NA handling as `as_coverage`).
- **Use the same coordinates as the dataset:** the builder uses `row["start"]` / `row["end"]` from labelled rows. Find out how those relate to the `merged.tab` columns (`minbp` / `maxbp` or others) and use exactly the same values for a `merged.tab` row. Write down what you found in the module docstring.
- **Change both scripts** (`build_ml2_dataset_v1.py` and, where it applies, `build_ml0_dataset_v0.py`) to import from `arcsv2.context`, so there is only one implementation. Behaviour must not change.

### 2. CLI
- **`arcsv2 ml-context --calls merged.tab --coverage <coverage.tsv ...> -R ref.fa --gaps --segdups --simple-repeats -o context.tab`:** the call table plus the context columns, nothing else changed.
- **`arcsv2 ml-vcf --calls scored.tab --sample ID -R ref.fa -o out.vcf.gz [--model-name NAME]`:**
  - bgzipped and tabix-indexed (pysam is in the image);
  - FILTER `PASS` / `MLFAIL` from `ml_pass`, with `MLPROB` / `MLCLASS` filled;
  - contigs from the reference `.fai`;
  - insertions are written with `MLCLASS` absent and FILTER PASS, as `ml-predict` already does (`ml_pass` = 1, `ml_model` = none);
  - records are sorted by position.
- `ml-predict` stays as it is, apart from the `sv_class` / `ml_class` agreement.

### 3. Workflow: a `clinical` target in `workflows/label.smk`
New per-sample rules after `merge`, all on the `short` partition with 1 core and small memory, like `merge`:
- `context`: merged.tab + that sample's coverage.tsv files → `results/{sample}/context.tab`;
- `predict`: `arcsv2 ml-predict --model {config[ml_model]}` → `results/{sample}/scored.tab`;
- `vcf`: → `results/{sample}/{sample}.arcsv2.vcf.gz` (+ `.tbi`).

Plus:
- `rule clinical_all`: the VCF and scored table for every sample. **It must not pull in `index_haps`, `label` or `dataset`**, and no haplotype paths are needed in the config.
- New config keys:
  - `ml_model` (default `export/ml2/test/final`);
  - `simple_repeats`, `segdups`, `gaps` (already used by merge-filter: reuse the same keys).
  
  If `ml_model` or a needed BED is missing, fail at DAG time with a clear message.
- **`workflows/config/label.clinical.example.yaml`:** a Grace example for 2 samples. Show one CRAM URL and one local BAM path, and comment that `cram:` accepts either.
- **`scripts/hpc/run_label.sh` with target `clinical_all`** should work as is, since it moves targets. Document `bash scripts/hpc/run_label.sh workflows/config/<clinical.yaml> clinical_all` in the README (Running on Grace) and in `docs/CLUSTER_TAMU.md`.

### 4. Input checks (cheap, fail early)
In the `fetch_region` shell (or a small rule before it), using the CRAM/BAM header that is already read:
- **Reference:** the input's `@SQ` names must include `chr1`–`chr22` and `chrX`, and the length of chr1 must match the configured reference's `.fai`. Otherwise stop with `reference mismatch: input uses <x>, config reference is <y>`.
- `fetch_sort=auto` already handles an unsorted input by sorting; leave that as it is.

Do not add QC beyond this in this task.

## Do not change
- `call`, `merge-filter`, the label rules, the training code, model files, or any number in `merged.tab`.

## Tests
1. **Existing suite** (same 9 known environment failures).
2. **`tests/test_context_equivalence.py`:**
   - on the committed fixtures (or a small synthetic reference + BEDs + a few calls), `arcsv2.context` gives the same values as the old script code path, kept as a frozen copy in the test, for every context column, including NA coverage;
   - `build_ml2_dataset_v1.py` output for a small fixture is unchanged before and after the refactor.
3. **VCF test:**
   - a small scored table gives a VCF that `pysam.VariantFile` reads back;
   - records are sorted, MLFAIL is set where `ml_pass` = 0, and insertions are PASS without MLCLASS.
4. **Workflow:** `snakemake -n clinical_all` with the example config lists fetch_region / call / coverage / merge / context / predict / vcf, and no index_haps / label / dataset.
5. **On Grace (Bao runs this):** run `clinical_all` on 2 of the 20 test genomes under a new results dir. Then check:
   - `merged.tab` is identical to `results_ml2_test`;
   - **every context feature equals the value in `export/ml2/dataset_v1` for the same calls** (write a small `scripts/check_clinical_features.py` that joins on call id and reports the max absolute difference per column; it must be 0, or within 1e-12 for floats if the dataset was stored with rounding, and say which);
   - `bcftools view -H` runs on the VCF;
   - SU per genome is about 5.4.

## Deliverable
Uncommitted changes for review (do not commit), plus a short summary:
- what you found about `start` / `end` vs `merged.tab`;
- anything in `vcf.py` you had to fix.
