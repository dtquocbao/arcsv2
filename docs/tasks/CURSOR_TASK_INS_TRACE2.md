# Cursor task: per-read breakdown of the insertion test (follow-up to INS_TRACE)

**Type:** diagnostic only, same rules as `CURSOR_TASK_INS_TRACE.md`. With tracing off, outputs stay byte-identical. No AI attribution in commits. Branch `fix/insertion_trace`.

## What the first trace showed (HG00733, all 10 baseline checks `match`)

- **The same sites are tested.** At all 5 original-only sites, ARC-SV2 has the same breakpoint (same interval, same clip counts: e.g. chr20:63441144 L36/R8 in both) and tests it, 0–8 bp from the original's site. So H1 (site not tested) and H4 (clip counts) are ruled out.
- **The likelihoods agree where nothing is inserted.** For the 30 matched candidates where neither tool places an insertion, the best gain over the reference agrees to within about 1–7 log-likelihood units (e.g. -18.7 vs -18.9, -8.3 vs -8.3).
- **At real insertions they don't.** ARC-SV2's gain from adding the insertion is either about zero or about double the original's:

| site | original gain (chosen) | ARC-SV2 gain (chosen) |
|---|---|---|
| chr13:60888205 | +249 (1000) | -1.6 (0) |
| chr6:24683767 | +231 (316) | -2.3 (0) |
| chr22:49029650 | +227 (1000) | -2.0 (0) |
| chr2:26714468 | +216 (1000) | -3.6 (0) |
| chr20:63441144 | +216 (316) | -2.6 (0) |
| chr20:63235393 (shared control) | +204 (316) | +416 (316) |
| chr22:48985660 | +68 (316) | +320 (316) |
| chr20:63450527 | +69 (316) | +215 (316) |

  The original's gain appears at 316 bp and above, which looks like the hanging-read (unmapped-mate) term.
- **Neither shadow fixes it.** The q99-width shadow never flips a site. The both-ends shadow flips only chr20:63441144, and only to +3. So H2 and H3 are real differences but not the cause.
- **The compare script's `first_difference` is misleading here.** It reported "window/width" (4 sites) and "soft-clip cluster" (chr22 and the control) because the width differs and a 1-read cluster is filtered out. Neither changes the decision.

## Main suspect (H6): hanging-read orientation in the insertion-overlap term

- **Original** (`sv_parse_reads.py::add_hanging_pair`, `sv_inference_insertions.py::compute_hanging_edge_likelihood`):
  - each hanging read records `orientation = r[0] % 2`;
  - "out" reads are anchored at the block's out-vertex and "in" reads at its in-vertex, each with its own offsets (`get_overlap_insertion_probabilities(..., out_block, offset_out, ...)` and `(..., in_block, offset_in, ...)`).
- **ARC-SV2:**
  - `native/arcsv2-native/src/graph_build.rs::add_hanging` stores every hanging read on edge `(in_node, in_node+1)` with no orientation; `rev1` only changes `read_offset`;
  - `python/arcsv2/engine/likelihood.py::_hanging_probability` takes `anchored = ev if ev % 2 == 1 else eu`. That is always the out-vertex, whatever the read's strand.

  If this is it, reads on one side of the insertion would be scored as if their mate pointed away from it (no gain), and reads on the other side could be counted with the wrong anchor. That would fit "zero or about double".

Do not fix it in this task. Show it with numbers first.

## Part A: per-read dump at three sites (both tools)

Sites: chr20:63441144 (fails), chr13:60888201 (fails), chr20:63235393 (control, ARC-SV2 doubles).

Env `ARCSV2_TRACE_READS=1` (ARC-SV2) and `ARCSV_TRACE_READS=1` (original patch) add `reads.tsv`. Only for candidates whose breakpoint is within 20 bp of a listed site, write one row per read in the test, for the reference path and for the size-316 test path, homozygous. Columns:
- site, tool, path (`ref` / `ins316`);
- read key: query name if available, else edge + index;
- read class: concordant, discordant, hanging-unmapped, hanging-distant, split;
- block index and start/end, strand / orientation as stored, anchored vertex used, `which[0]` placement index;
- offset, mate/read length;
- overlap mass (hanging only), probability, log-probability.

Also one summary row per site and path: summed log-probability by read class, and the normalizer term.

ARC-SV2 read keys: if query names are not kept in the graph, use block, offset and strand. The join can be by those.

## Part B: comparison

`scripts/diagnostics/compare_ins_reads.py`: per site, a table of Δ(log-lik, ins316 − ref) by read class for both tools, and the 20 hanging reads with the largest difference between tools (orientation, anchored vertex, offset, overlap mass). Write `docs/tasks/INS_TRACE_RESULTS.md` section "Per-read breakdown": which read class carries the original's gain, and whether H6 explains it.

## Part C: compare_ins_trace.py fixes

- Count soft-clip clusters only at or above `min_softclip_support` when deciding `first_difference`.
- Report width as the first difference only if a q99 shadow changes the decision. Otherwise report the first stage where the decision changes.
- Add a column `gain_orig`, `gain_arcsv2` (best minus `ref_ll`).

## Grace

Reuse `scripts/hpc/ins_trace.sbatch` with the new env variables, array tasks for chr13 and chr20 only (`--array=2-3`). Same baseline checks.

## Acceptance

Unit tests pass; tracing off is byte-identical; baselines `match`; the per-site Δ by read class sums (within rounding) to the gain already in `ins_test.tsv` for both tools.
