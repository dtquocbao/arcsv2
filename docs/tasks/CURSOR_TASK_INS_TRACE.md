# Cursor task: trace insertion candidates, original ARC-SV 0.9.7 vs ARC-SV2 caller (HG00733)

**Type:** diagnostic only. No change to calls. With tracing off, every output must stay byte-identical.
**Commits:** no AI attribution (see `.cursor/rules/commits.mdc`).

## Why

On HG00733, under the same merge-filter, 1,527 original-only and 716 ARC-SV2-only insertions have no call from the other tool within 1 kb (`hg00733-orig097-vs-arcsv2-comparison-2026-12-11`). Both tools report sr = pe = 0 for insertions, so the difference is in which sites get the insertion test, or in how the test or the locus that follows comes out.

Profile of the 1,527 original-only insertions (computed 2026-12-11 from the bundle):
- 98.8% are a lone `A_B` insertion; 74.5% come from a 2-path locus.
- 9% HOM (shared insertions: 30%); 1,408 of 1,527 are 316 bp.
- 253 score >= 82 (`export/hg00733_truth/orig_only_ins_score82_nothing_1kb.tsv`).

## Code facts already found (read, not yet tested)

Original: `arcsv/sv_inference.py::do_inference` lines 98–242 (commit `afdd9e5`). ARC-SV2: `python/arcsv2/engine/caller.py::place_novel_insertions` and helpers.

| | original 0.9.7 | ARC-SV2 1.8.1 | possible effect |
|---|---|---|---|
| **H1. sites tested** | every block boundary `b` (skipping gaps), using `right_bp[b]`; tested when `supp_clip_left > 0 and supp_clip_right > 0`, or the breakpoint has an `Ins` PE cluster | each `Breakpoint` in `breakpoints` with `n_clip_left > 0 and n_clip_right > 0` or `"Ins" in drp_types`, mapped to a cut by `_boundary_index` (no cut means not tested) | a left-clip and a right-clip cluster that the original merges into one breakpoint can stay as two one-sided breakpoints in ARC-SV2, so neither is tested |
| **H2. search width** | `1.1 * max(q99)` (call_sv.py:338–346, 99th percentile of the insert pmf) | `1.1 * libs[0].q_high`, with `q_high` = **97.5th** percentile (library.py:286) | narrower window: fewer reads in the test, narrower `expand_subgraph` |
| **H3. reads in the test** | `get_edges_in_range(..., lower, upper-1)` keeps an edge only when **both** vertices are inside `[2*lower, 2*upper-1]` | `_reads_touching_sorted` keeps an edge when **either** end is in the window | ARC-SV2 scores extra reads with one end outside the window, which can push the test toward the reference |
| **H4. soft-clip counts** | `softclip.py::process_softclip`: mapq >= 10, >= 5 clipped bases after trimming low-quality bases (trim extra 5), median clipped quality >= 15; clusters need >= 2 reads and merge within 5 bp | check ARC-SV2's equivalents (`breakpoints.py`, `native/.../cigar.rs`) | one side counted 0 means the site is never tested |
| **H5. after the test** | a winning insertion adds locus `(b, b+1)`, expanded by width, then merged | same idea (`loci.append((after, after + 1))`); 2-block loci kept only if they touch an insertion | the test may pass but the locus may lose, or not be reported |

Not a difference: the original scores every boundary before adding any insertion. ARC-SV2's serial path adds each one immediately, but reads are a snapshot and new edges carry no reads, so scores do not change (the parallel path documents this).

## Sites

`export/hg00733_truth/ins_trace_sites.tsv`: 5 original-only insertions (score >= 216, no ARC-SV2 call within 1 kb, even unfiltered) and 1 shared control. Trace window = call +/- 50 kb.

| role | chrom | pos | inslen | gt | score |
|---|---|---|---|---|---|
| orig_only | chr13 | 60,888,205 | 1000 | HOM | 249.4 |
| orig_only | chr6 | 24,683,767 | 316 | HOM | 236.7 |
| orig_only | chr22 | 49,029,650 | 1000 | HOM | 227.4 |
| orig_only | chr2 | 26,714,468 | 1000 | HET | 216.2 |
| orig_only | chr20 | 63,441,144 | 316 | HOM | 216.1 |
| shared control | chr20 | 63,235,396 | 316 | HOM | 204.3 |

**Run whole chromosomes and trace only the windows.** Both callers estimate the insert distribution from the reads they are given. A +/-50 kb region run would change `q99` / `q_high` and could change the result, so it would not reproduce the genome run. Chromosomes: chr2, chr6, chr13, chr20, chr22. Before reading any trace, check that each traced run reproduces its genome-run `arcsv_out.tab` for that chromosome (md5 for ARC-SV2; same rows for the original).

## Part A: ARC-SV2 trace (Python only, no image rebuild)

Activate with environment variables, read once in `place_novel_insertions` and the locus loop:
- `ARCSV2_TRACE_INS=<dir>`: write the TSVs below there.
- `ARCSV2_TRACE_WINDOWS=chr20:63391144-63491144,...`: only records that overlap a window.

Unset, the code path must do no extra work and outputs stay byte-identical.

Write these files (tab-separated, header row, one file per chromosome is fine):

1. `bp.tsv`: every breakpoint overlapping a window (before the candidate filter). Columns: chrom, start, end, n_clip_left, n_clip_right, n_split, n_softclip, drp_types, clip_pos, candidate (0/1), boundary `after` (or NA), block_end of `after`.
   Also the raw soft-clip clusters in the window before breakpoint merging (position, side, read count), so H1 and H4 can be checked.
2. `ins_test.tsv`: one row per tested candidate in a window. Columns: chrom, bp start/end, after, block start/end, first, last, window start/end (bp), width, q_low, q_high, n_reads, n_edges, n_edges_both_in (both block ends in `[first, last-1]`), n_reads_both_in, ref_ll, then for each size `hom_<size>`, `het_<size>`, then chosen (0 = not placed).
3. **Shadow scores** (logged only, never applied): for the same candidate, rescore with
   - `width_q99`: width from the 99th percentile;
   - `both_in`: only edges with both ends in the window (the original rule);
   - both together.
   Log `ref_ll`, best score and chosen size for each variant. This shows whether H2 or H3 alone flips the decision. Write a helper to get the 0.99 quantile from the library cdf; do not change `LibraryModel`.
4. `locus.tsv`: each locus that overlaps a window and contains an appended insertion block, or was created by `loci.append((after, after+1))`. Columns: start, end (block indexes and bp), discarded (and reason), number of paths, chosen path, score_vs_ref, whether a row was written to `arcsv_out.tab`.

Run it on Grace with the repo's Python over the caller image: `PYTHONPATH=$SCRATCH/arcsv2/repo/python` and `singularity exec arcsv2-caller_1.8.1.sif arcsv2 call ...`. Check first that the image's compiled native module still loads with the repo's Python package (the clinical `context` rule already runs this way). If it does not, say so and stop; do not rebuild the image.

## Part B: original 0.9.7 trace (image unchanged)

`scripts/diagnostics/orig_ins_trace/`:
- `trace.patch`: a patch to `arcsv/sv_inference.py` (and `call_sv.py` only if needed) that writes the same columns as `bp.tsv`, `ins_test.tsv` and `locus.tsv` for boundaries in `ARCSV_TRACE_WINDOWS`, to `ARCSV_TRACE_INS`:
  - per boundary b in a window: block coords, `right_bp[b]` interval, `supp_clip_left`, `supp_clip_right`, `pe` types, tested (0/1), lower, upper, width, q01/q99 per library, number of edges and `total_reads` from `get_edges_in_range`, `ref_likelihood`, hom/het per size, `insertion_len[b]`;
  - `merge_breakpoints`' soft-clip clusters in the window (position, side, count);
  - each subgraph overlapping a window after merging: start, end, `npaths`, chosen path, score, written or not.
- `run_orig_trace.sh`: inside the 0.9.7 SIF, copy the installed `arcsv` package (find it from the launcher in `docker/original/arcsv`; `ARCSV_REAL`) to `$TMPDIR`, apply `trace.patch`, put the copy first on `PYTHONPATH`, and run `arcsv call` for one chromosome with the same options `arcsv-genome` uses. The SIF is not modified, and the published image stays unpatched.
- Sanity check: the patched run's `arcsv_out.tab` has the same rows as `$SCRATCH/arcsv2/data/orig_HG00733/arcsv_chr<N>/arcsv_out.tab`. If not, report that first.

## Part C: comparison

`scripts/diagnostics/compare_ins_trace.py ORIG_DIR ARCSV2_DIR -o OUT.tsv`:
- Join both `bp.tsv` and `ins_test.tsv` by chromosome and position (match within 50 bp).
- One row per original-tested candidate in a window, plus ARC-SV2 candidates that the original did not test.
- Columns: both tools' clip counts, tested, width, n_reads, ref_ll, best score, chosen size, locus outcome, shadow results.
- A `first_difference` column: the first stage where they diverge. Stages, in order: soft-clip cluster → breakpoint (merged interval and clip counts) → candidate → boundary → window/width → reads → likelihoods → chosen size → locus → output row.
- A short `README.md` per run with the per-site verdict.

## Grace

Job script `scripts/hpc/ins_trace.sbatch` (both tools, one chromosome per array task):
- `/usr/bin/sbatch`, `-N 1 -n 1`, `--cpus-per-task=4`, `--mem=30G`, `-t 4:00:00`, `-A 132702112504`, `--array=0-4` over chr2, chr6, chr13, chr20, chr22.
- Per-chromosome BAM: reuse the original run's extracted BAM if `arcsv-genome` kept it; else `samtools view -b` from `data/samples/HG00733/HG00733.final.cram` with the reference, as `arcsv-genome` does.
- Output: `$SCRATCH/arcsv2/data/ins_trace_HG00733/{orig,arcsv2}/<chrom>/`.
- No network is needed. If something must be downloaded, `module load WebProxy` first.

## Acceptance

1. Tracing off: chr21 (or the existing caller golden) `arcsv_out.tab` md5 unchanged. Unit tests pass.
2. Tracing on: per-chromosome `arcsv_out.tab` identical to the genome run, for both tools.
3. `compare_ins_trace.py` output for the 6 sites, with `first_difference` filled in. The shared control should show the same decision in both tools.
4. A results note `docs/tasks/INS_TRACE_RESULTS.md`: per site, the first difference and which of H1–H5 it supports. No change to candidate generation in this task. That decision comes after the review.
