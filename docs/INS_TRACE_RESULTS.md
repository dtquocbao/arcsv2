# Insertion trace (HG00733)

Diagnostic only. Candidate generation is unchanged. The published `arcsv-original:0.9.7` image was not modified and was not rebuilt.

The Grace array has not been submitted. This checkout has no BAM or CRAM, so the per-chromosome check (a traced `arcsv_out.tab` matching the genome run) has not been executed. There is no per-site verdict for H1–H5 until `scripts/hpc/ins_trace.sbatch` has run and `compare_ins_trace.py` has filled `first_difference`.

## Local checks

The stored chr21 caller table was not regenerated:

`export/hg00733_compare/caller_HG00733_181/HG00733/chr21/arcsv_out.tab`
md5 `b85d8a091f43ea38edf771bfc84a6139` (87,235 bytes).

The stored original chr21 table was not regenerated either:

`export/hg00733_compare/orig_HG00733/arcsv_chr21/arcsv_out.tab`
md5 `7ca4b218e3869cdb3db27af929bd49ab` (59,847 bytes).

`python -m pytest tests` — 237 passed, 22 skipped.

With `ARCSV2_TRACE_INS` unset, the insertion fixture produces the same placed insertions, the same block signature, and the same `call_evidence` rows and logs as a traced run. The TSVs are written only when the variable is set. `chosen` is the size `_score_one_insertion` already returned and then applied. `chosen_logged`, the next column, is the size the trace's own re-score picked for that same candidate. On one thread those two match. Shadow scores are a further pass on copied blocks and are discarded.

The Grace job asks for 4 CPUs and calls with `--threads 2`. That is the per-chromosome thread count of the 1.8.1 genome run (below). Workers score the graph from before the insertion loop. The log rescores in the parent, on that same edge snapshot, just before each insertion is applied. `chosen` stays the worker's value, the one that is applied. `chosen_logged` is the parent re-score. New insertion edges carry no reads, so the two sizes are expected to agree. A row where they differ is flagged `chosen_logged_differs=1`. The table is still the worker's result.

## What the trace records

ARC-SV2 (`ARCSV2_TRACE_INS`, `ARCSV2_TRACE_WINDOWS`), read in `place_novel_insertions` and again before `write_loci`:

- `bp.tsv` — breakpoints that overlap a window, before the candidate filter, plus soft-clip clusters (position, side, read count) from before the support filter.
- `ins_test.tsv` — each tested candidate in a window, including `n_edges_both_in` / `n_reads_both_in`, `chosen`, `chosen_logged`, and the three shadow rescores (`width_q99` from the library cdf at 0.99, `both_in`, and both together). `LibraryModel` is unchanged.
- `locus.tsv` — merged loci that overlap a window and cover an appended insertion.

The candidate filter is still `(n_clip_left > 0 and n_clip_right > 0) or "Ins" in drp_types`.

Original 0.9.7: `scripts/diagnostics/orig_ins_trace/trace.patch` patches a copy of `arcsv/sv_inference.py` and `arcsv/breakpoint_merge.py`. `call_sv.py` is not patched; q01 and q99 are read from the `insert_cdfs` already passed into `do_inference`. `run_orig_trace.sh` copies the installed package out of the SIF (`ARCSV_REAL`, default `/opt/arcsv/.venv/bin/arcsv`), applies the patch on the host, and puts that copy first on `PYTHONPATH`. The SIF is not written. With no `ARCSV_GAPS` override, `-G` is `/opt/arcsv/resources/hg38_gap.bed`, the image's `ARCSV_GAPS_HG38`. That path is inside the SIF, so the script does not `test -f` it on the host.

`scripts/diagnostics/compare_ins_trace.py ORIG_DIR ARCSV2_DIR -o OUT.tsv` joins breakpoints and tested candidates within 50 bp and writes `README.md` beside the TSV. `first_difference` is the earliest of: soft-clip cluster, breakpoint, candidate, boundary, window/width, reads, likelihoods, chosen size, locus, output row. A likelihood difference is a place/skip flip or a missing `ref_ll`, so float noise does not mark the stage. The README maps that stage onto H1–H5 (clip counts H4, one-sided or untested site H1, width or a q99 shadow flip H2, read count or a both-ends shadow flip H3, locus or output row H5). `--baseline orig=mismatch` (and the same for `arcsv2`) records a genome-run table that did not match; the README names that tool. `chosen_logged_differs` is 1 when `chosen` and `chosen_logged` disagree.

## Sites

Windows are the call ± 50 kb, inclusive. The job runs the whole chromosome and only records these windows.

| role | chrom | pos | inslen | gt | score | window |
|---|---|---|---|---|---|---|
| orig_only | chr13 | 60,888,205 | 1000 | HOM | 249.4 | chr13:60838205-60938205 |
| orig_only | chr6 | 24,683,767 | 316 | HOM | 236.7 | chr6:24633767-24733767 |
| orig_only | chr22 | 49,029,650 | 1000 | HOM | 227.4 | chr22:48979650-49079650 |
| orig_only | chr2 | 26,714,468 | 1000 | HET | 216.2 | chr2:26664468-26764468 |
| orig_only | chr20 | 63,441,144 | 316 | HOM | 216.1 | chr20:63391144-63491144 |
| shared | chr20 | 63,235,396 | 316 | HOM | 204.3 | chr20:63185396-63285396 |

The shared control is expected to show the same decision in both tools. That has not been checked on HG00733.

## Grace

Not submitted. From a checkout on Grace:

```bash
cd $SCRATCH/arcsv2/repo && /usr/bin/sbatch scripts/hpc/ins_trace.sbatch
```

`/usr/bin/sbatch`, not `/sw/local/bin/sbatch`. Array 0–4 is chr2, chr6, chr13, chr20, chr22. One node, one task, 4 CPUs, 30G, 4 hours, account 132702112504, partition medium.

The task checks that `arcsv2_native` still loads with `PYTHONPATH=$SCRATCH/arcsv2/repo/python` inside `arcsv2-caller_1.8.1.sif`. If it does not, the job stops. The image is not rebuilt. It reuses `$SCRATCH/arcsv2/data/orig_HG00733/work/<chrom>.bam` when that file exists, and otherwise extracts the chromosome from `data/samples/HG00733/HG00733.final.cram`. Output is `$SCRATCH/arcsv2/data/ins_trace_HG00733/{orig,arcsv2}/<chrom>/`, and the comparison is `.../compare/<chrom>/ins_trace.tsv` plus `README.md`. Both tools run even when one baseline check fails. The README names any tool whose `arcsv_out.tab` did not match, and the task exits nonzero at the end if either check failed. No network.

### The 1.8.1 per-chromosome call

The HG00733 caller 1.8.1 genome run was `arcsv2 run -i HG00733.final.cram -R $REF -o out --threads 8` inside `arcsv2-caller_1.8.1`, with the default bundled BEDs (8 cores, 32 GB). `run` does not shell out. For each chromosome it calls `call_sam` with `CallConfig(seed=204178949, engine="rust", threads=threads_per_job)` and gaps `/opt/arcsv2/ref_beds/GRCh38/gaps.bed`.

`resolve_jobs(8, …)` caps parallel chromosomes at 4. On that allocation `MemAvailable` is large enough for at least three jobs (chr1 needs about 9 GB each), so `threads_per_job` is `8 // 3` or `8 // 4`, which is 2. The trace job reproduces that call:

```bash
singularity exec -B /scratch \
  --env PYTHONPATH=$SCRATCH/arcsv2/repo/python \
  --env ARCSV2_TRACE_INS=$SCRATCH/arcsv2/data/ins_trace_HG00733/arcsv2/$chrom \
  --env ARCSV2_TRACE_WINDOWS=<the six windows> \
  $SCRATCH/arcsv2/sif/arcsv2-caller_1.8.1.sif \
  arcsv2 call \
    -i <chrom.bam> \
    -R $SCRATCH/arcsv2/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa \
    -G /opt/arcsv2/ref_beds/GRCh38/gaps.bed \
    -o $SCRATCH/arcsv2/data/ins_trace_HG00733/arcsv2/$chrom \
    --region $chrom \
    --threads 2 \
    --seed 204178949 \
    --engine rust
```

`--seed` and `--engine rust` are also the `arcsv2 call` defaults. The original trace uses `-G /opt/arcsv/resources/hg38_gap.bed`. Set `ARCSV_GAPS` or `ARCSV2_GAPS` only to replace one of those with a host file; the host file is then checked with `-f`.
