# Cursor task: hanging-read fix, round 3 (rc3): the two residuals

**Branch:** `fix/hanging_reads` (from 2ec30e4). Behaviour change. No publish. No AI attribution.
**Local image:** `arcsv2-caller:1.9.0-rc3` via `scripts/test_caller_rc.sh`.
**Note:** an HG00733 whole-genome run with the rc2 SIF is running on Grace. Don't change anything that run depends on (rc2 tag, SIF).

## rc2 result (Grace trace `data/ins_trace_HG00733_rc2`, laptop `export/ins_reads_rc2.tgz`)

- `class_probs` are identical to the original's: chr13 (1,0) 0.000969, (1,−1) 0.007701; chr20 0.001359 / 0.010422.
- Hanging reads joined per read (site, orientation, offset ±2 bp; 249/252): overlap mass within 0.01 for 249/249; probability within 0.01 for 247/249.
- Gain, hom 316 − ref:

| site | original | rc2 | Δ | hanging Δ (orig / rc2) | normalizer Δ (orig / rc2) |
|---|---|---|---|---|---|
| chr13:60888201 | +247.26 | +258.03 | +10.8 | +279.74 / +292.16 | −32.48 / −34.13 |
| chr20:63235393 | +204.25 | +197.60 | −6.7 | +253.33 / +253.14 | −49.08 / −55.54 |
| chr20:63441144 | +216.12 | +217.08 | +1.0 | +265.40 / +277.68 | −49.29 / −60.60 |

## Residual a: adjacency requirement on hanging reads

- **What the trace shows:** two distant hanging reads with orientation 1 (chr13 offset −13580 orig / −13579 rc2; chr20:63441144 offset −2062 / −2061) have overlap mass 0.61 in both tools. Their probability is **0** in the original and 0.31 in ARC-SV2, so each adds about +12.4.
- **Original** (`sv_parse_reads.py::add_hanging_pair`, `sv_inference_insertions.py::compute_hanging_edge_likelihood`):
  - when the anchored read's blocked alignment `r` spans more than one block, `adj = block_seq_to_path(r)` is stored in `edge["adj1"]`;
  - its internal joins add support to the graph (`add_support(badj[i], badj[i+1])`);
  - during scoring, `pr_out[i] = 0` / `pr_in[i] = 0` when `adj_satisfied[adj]` is False for the path.
- **ARC-SV2:** `graph_build.rs::add_hanging` (and the Python graph path) sets `adj1: None` and adds no support.

**Change:**
- For hanging reads, compute the anchored read's block sequence exactly as for paired reads (same split/clip handling as `get_blocked_alignment`), and store `adj1` when it spans blocks.
- Add the same adjacency support to the graph edges. Note that this can change path search and edge support elsewhere, not only insertions.
- In `_hanging_probability`, return 0 when the read's adjacency is not satisfied on the path, using the same check the paired reads use.
- Report how many hanging reads per chromosome now carry an adjacency, and how many edges gained support.

## Residual b: normalizer with an insertion

- The normalizer Δ differs by 1.6, 6.5 and 11.3.
- It got larger once `class_probs` became nonzero (1.8.1 at chr20:63441144: −51.7 vs −49.3). The original's `compute_normalizing_constant` uses `p_mapped[1] = class_prob[0] + class_prob[1] + class_prob[3]` and the `g[0..5]` combination over insertion- and gap-overlap intervals, with `rlen1` / `rlen2` from the read-length stats.

**Change:**
- Add the normalizer's parts to the per-read dump's summary rows for both tools, for ref and ins316 at the 3 sites: R, `g[0..5]`, `rlen1` / `rlen2`, the `ins_ov1` / `ins_ov2` / `gap_ov1` / `gap_ov2` intervals, and each `dbl_int` term.
- Find the first part that differs (likely candidates: the read lengths used, `class_prob[0]` in `p_mapped[1]`, interval open/closed ends, or the hanging-read count `n`), and match the original.

## Tests

- **Unit, adjacency:** a hanging read whose alignment spans a block boundary gets probability 0 on a path without that join and its normal value on a path with it, as in a direct port of the original.
- **Unit, normalizer:** `compute_normalizing_constant` against a direct port for an insertion path with nonzero class probabilities.
- **RC script:** `scripts/test_caller_rc.sh` → rc3 tar, with cargo test, pytest with native and the smoke test.

## Grace validation

Make sure the Grace repo is on `fix/hanging_reads` at the rc3 commit; `ins_trace.sbatch` loads the repo Python first.

```bash
EXPECT_A2_MISMATCH=1 ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc3.sif \
ARCSV_TRACE_OUT=$SCRATCH/arcsv2/data/ins_trace_HG00733_rc3 \
/usr/bin/sbatch scripts/hpc/ins_trace.sbatch
```

**Pass criteria:**
- all joined hanging reads have probability within 0.01 of the original;
- the normalizer Δ is within 1 unit of the original's;
- each site gain is within ±3 of the original's.

Record the numbers under "rc3" in `docs/tasks/HANGING_FIX_RESULTS.md`.
