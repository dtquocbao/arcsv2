# Cursor task: hanging-read fixes (distant mates, pair-class probabilities)

**Type:** behaviour change. Calls will change.
**Branch:** `fix/hanging_reads`, from `fix/insertion_trace` (2db6de5), so the trace tooling is available for validation.
**Commits:** no AI attribution.
**Release:** caller image `arcsv2-caller` 1.9.0. Do not publish until the validation below is reviewed.

## Why

HG00733 per-read trace (`docs/tasks/INS_TRACE_RESULTS.md`; project doc `hg00733-insertion-investigation-2026-12-11`). At original-only insertions, the original's gain comes from 94–95 hanging reads whose mate maps to another chromosome; ARC-SV2 has 0–2 such reads. Where ARC-SV2 does have hanging reads, each one is worth about 12 log units instead of about 5, so the gain doubles (control +416 vs +204). Two causes:

### R1. Reads whose mate maps elsewhere are dropped

- **Original** (`arcsv` afdd9e5):
  - `sv_parse_reads.py` lines ~328–375: every primary, mapped, non-duplicate read whose mate is not seen in the fetched region is kept in `seen_aln`. At the end each one goes to `block_parser_handle_hanging`.
  - `block_parser_handle_hanging` (~line 490): builds a synthetic mate (unmapped if `mate_is_unmapped`, else at `mrnm`/`mpos`, `mapq = 0`, length = the read's own `query_length`) and calls `block_parser_handle_pair`.
  - `block_parser_handle_pair` (~lines 570–645): a mate on another chromosome, or on the same chromosome farther than `max_pair_distance`, gives `add_hanging_pair(..., "distant", ...)` for the anchored read when it passes `min_mapq_reads`.
- **ARC-SV2:**
  - `native/arcsv2-native/src/bam_load.rs::finish_pending` keeps a leftover read only when `FLAG_MATE_UNMAPPED` is set (`continue` otherwise).
  - `python/arcsv2/samio.py` (~lines 715–720) does the same.
  - A mate on another chromosome is never in the per-chromosome BAM, so those reads are lost. Same-chromosome distant pairs work only when both mates are fetched.

### R2. Pair-class probabilities are never estimated

- `engine/caller.py::_libraries_from_inserts` calls `fit_library(...)` without `mapstats`, so `class_probs = [1, 0, 0, 0, 0]`.
- `likelihood.py::_hanging_probability` then gives a hanging read with no insertion overlap a probability of 0 (floored near e^-13.7); the original gives 0.0014 (unmapped) / 0.0104 (distant) on HG00733.
- It also sets `anchored_p = 1`.
- **Original:**
  - `bamparser_streaming.py` ~lines 205–320: `process_aggregate_mapstats` on every completed pair, and `handle_unpaired_read` → `process_aggregate_mapstats((aln, None), ...)` for reads with `mate_is_unmapped`, `rname != mrnm`, or no mate found.
  - Reads that are secondary/supplementary, unmapped or duplicate are skipped first.
  - `min_mapq_reads = 20`, `max_pair_distance = 2,000,000`.
  - Then `conditional_mappable_model.py::model_from_mapstats` (mirrored dummy observations, class order `(1,1),(1,0),(0,1),(1,-1),(-1,1)`). `engine/library.py::model_from_mapstats` already implements that last step.

## Changes

1. **Leftover reads (R1).** In `bam_load.rs::finish_pending` and in the Python `samio.py` path, a leftover read that is on target, primary, mapped and not a duplicate becomes a hanging pair when its mate is mapped, as well as when it is unmapped:
   - distant when the mate's chromosome (RNEXT) differs, or `|pos − PNEXT| > max_pair_distance`;
   - a mapped mate on the same chromosome within `max_pair_distance` that was simply not fetched (outside the region) stays as today: check what the original does for that case and match it, and say which in the results;
   - `mate_len` = the read's own query length (as the original's synthetic mate);
   - apply the same mapq rule as the existing distant branch (anchored read ≥ `min_mapq`).

   Keep the existing pending-map order so outputs stay deterministic.
2. **Pair-class counts (R2).**
   - While loading, count pair classes per library with the original's `process_aggregate_mapstats` rules, including `add_mirror` for intra-chromosomal distant pairs and the unpaired-read branch with `aln2 = None` (mate unmapped → (1,0); mate elsewhere → (1,-1); both need the read to pass `min_mapq_reads` and be mapped).
   - Return the counts from the Rust loader alongside the pairs (Python path the same), and pass them to `fit_library(..., mapstats=...)` in `_libraries_from_inserts`, pooled the same way as the inserts when `pool_libraries`.
   - Log the five class probabilities per library in the call log.
3. **No other changes.** Leave the q_high width, the read-window rule and the hanging-read anchoring as they are; they are measured separately. The insertion trace hooks stay.

## Tests

- **Unit:** a leftover read with the mate on another chromosome becomes a distant hanging read (Rust and Python paths give identical pairs). Mapstats counts on a small fixture match a direct port of `process_aggregate_mapstats` + `model_from_mapstats`.
- **Rust/Python parity:** the existing parity tests still pass; update their golden files only where R1/R2 change them, and say which.
- **Clean output:** no output change other than R1/R2.

## Validation on Grace (after review; give commands, no publishing)

1. **Per-read trace again**, chr13 + chr20 (`scripts/hpc/ins_trace.sbatch`, array 2–3) with the new code via `PYTHONPATH`. The Rust loader changes, so this needs either a locally built native module or a new SIF; say which.
   - The ARC-SV2 baseline will now differ from the 1.8.1 genome run; record it and compare against the original instead.
   - Expected: distant-hanging read counts close to the original's (94/95/18), class probabilities close to 0.0014 / 0.0104, and per-site Δ within a few log units of the original's (+247, +216, +204).
2. **chr20 golden** (HG01884, NA19700): calls and labels vs the v2fix11 freeze; report per-class counts and precision.
3. **HG00733 whole genome**, caller only: counts per class after the same merge-filter, and the comparison with original 0.9.7 using the same matching as `hg00733-orig097-vs-arcsv2-comparison` (insertions within 200 bp, others reciprocal overlap ≥ 0.5). Then `ml-label` the non-insertion calls as in `export/hg00733_truth/truth_label_hg00733.sbatch`.
4. **Runtime and memory** per chromosome vs 1.8.1 (more hanging reads).

Write `docs/tasks/HANGING_FIX_RESULTS.md` with these numbers. Do not change ML models or features in this task; note which features are likely to shift (`score_vs_ref`, `score_vs_next`).
