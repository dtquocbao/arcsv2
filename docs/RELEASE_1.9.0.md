# ARC-SV2 1.9.0

Release from `fix/hanging_reads` at the 1.9.0-rc3 caller, plus the insertion-trace patch fixes. Both images are `1.9.0`: `arcsv2-caller` and the full `arcsv2`.

HG00733, original ARC-SV 0.9.7 against ARC-SV2, same merge-filter and the same matching (insertions within 200 bp, every other class reciprocal overlap at least 0.5).

## What changed in the caller

- Distant leftover reads are kept.
- Pair-class probabilities come from the BAM (`process_aggregate_mapstats`).
- A hanging read's in/out anchor follows its orientation.
- Hanging-read adjacency follows the original.
- The insertion window keeps edges whose both ends sit inside the window.

Per-read trace on the rc3 graph: 502/502 hanging reads within 0.01 of the original, and site gains within 0.33.

## HG00733

| | 1.8.1 | 1.9.0 (rc3) |
|:--|--:|--:|
| Insertions shared with the original | 1,429 / 3,154 (45.3%) | 2,930 / 3,154 (92.9%) |
| All calls shared | 67.5% | 90.6% |
| Matched-insertion score Spearman / genotype agreement | 0.225 / 73.1% | 0.994 / 99.4% |
| Non-insertion precision (assembly labels) | 82.7% | 83.1% (original 81.3%) |
| Runtime (8 cores) | | 46 min, 16.7 GB, about 3.5 CPU-h |

`score_vs_ref` and `score_vs_next` change a lot for insertions. `merged.tab` row counts change (HG00733: 5,456 to 6,272). DEL, DUP, and CPX are almost unchanged.

## What changes for users

- `arcsv2 --version` prints `1.9.0` in both images.
- Per-chromosome tables are no longer byte-identical to 1.6.1, 1.7.5, or caller 1.8.1. Those earlier comparisons stay in the README as the record of that run.
- Insertion coordinates, scores, and genotypes move toward the original ARC-SV. Non-insertion calls stay close to 1.8.1.
- `merged.tab` `af` is the call's own allele fraction, as it has been since caller 1.8.1. The full image writes that column from this release. `af_cohort` is still the last column.
- `pull_sif.sh` and `run_label.sh` default to `arcsv2_1.9.0.sif`. The caller trace job defaults to `arcsv2-caller_1.9.0.sif`. 1.6.1 remains the frozen baseline.
- The ML models are unchanged. On the 20 frozen test genomes they give the same AP, precision and recall as on the 1.7.5 calls (deletion 0.998, duplication 0.996, complex 0.973, inversion 0.994). No retraining. Insertions are up 59% and still unlabelled. See [RELEASE_1.9.0_RESULTS.md](tasks/RELEASE_1.9.0_RESULTS.md).
