# Cursor task: hanging-read fix, round 2 (rc2)

**Branch:** `fix/hanging_reads`. Behaviour change. No publish. No AI attribution.
**Release:** local image `arcsv2-caller:1.9.0-rc2` via `scripts/test_caller_rc.sh`.

## What the rc1 per-read trace showed (HG00733, chr13 + chr20)

Run: `$SCRATCH/arcsv2/data/ins_trace_HG00733_rc1`, copied to the laptop as `export/ins_reads_rc1.tgz`. The original's baselines match. ARC-SV2's mismatch against 1.8.1, which is expected.

**R1 (distant leftovers) works.** ARC-SV2 now has the same distant hanging reads as the original: 94 / 18 / 95 at chr13:60888201 / chr20:63235393 / chr20:63441144.

**R2 (class probabilities) did not reach the likelihood in this run.** The hanging reads' reference-path probability without overlap should be the original's base, but it is still the floor:

| | original | ARC-SV2 rc1 |
|---|---|---|
| distant, no overlap | 0.0077–0.0104 (log −4.6 to −4.9) | ≈1.1e-6 (log −13.7/−13.8, same as 1.8.1) |
| unmapped, no overlap | 0.0010–0.0014 | ≈1.1e-6 |

So `class_probs[1]` and `[3]` are still 0 in the libraries used by `place_novel_insertions` / `score_path` in `arcsv2 call --region chrN` on a per-chromosome BAM, although the rc1 smoke demo (`arcsv2 run`) logged a nonzero (1,0).

**H6 is real: hanging-read orientation.**
- Original (`sv_parse_reads.py::add_hanging_pair`, `sv_inference_insertions.py::compute_hanging_edge_likelihood`): `orientation = r[0] % 2`. Orientation-1 reads are anchored at the out-vertex, orientation-0 reads at the in-vertex, each with `get_overlap_insertion_probabilities(..., out_block | in_block, offsets, ...)`.
- ARC-SV2 `likelihood.py::_hanging_probability`: `anchored = ev if ev % 2 == 1 else eu`, always the out-vertex.
- Per-read result, matched on offset:
  - orientation 1: 5 / 5 reads have the same overlap mass as the original (e.g. 0.6906 vs 0.6907);
  - orientation 0: 5 / 25 match; ARC-SV2 mass is about 0 where the original's is 0.3–0.6. At chr20:63441144, the 55 right-side reads get median mass 0.003 vs the original's 0.58.
- Mapping: orientation 0 ↔ positive ARC-SV2 `offset` (25/25), i.e. the `rev1` branch of `graph_build.rs::read_offset`; orientation 1 ↔ negative offset.

**Net effect in rc1:** ARC-SV2 gains +825 / +567 / +808 vs the original's +247 / +204 / +216. Half the reads are credited, and each credited read is worth about 12 log units against the floor instead of about 5.

## Changes

1. **R2 wiring.**
   - Find why `class_probs` stays `[1,0,0,0,0]` on the `arcsv2 call` path. Read the `class_probs` line in `graph_log.txt` of the rc1 trace run, and trace the path: native `load_bam_region` → `samio` (`counts_from_arrays(raw.get("mapstats"))`) → `pipeline` → `call_evidence(mapstats=...)` → `_fit_libs`.
   - Also check that the dict keys match what `library.model_from_mapstats` reads (`(1,1)`, `(1,0)`, … tuples, not indices).
   - Fix it so every entry point (`arcsv2 call`, `arcsv2 run`, Python and Rust loaders, region and whole-chromosome) passes the counts.
   - Add a test that runs `arcsv2 call` on a fixture with distant and mate-unmapped reads and asserts nonzero `class_probs[1]` and `[3]` in the libraries actually used for scoring, not only in the log.
2. **H6 orientation.**
   - Store the hanging read's orientation on the edge read: Rust `graph_build.rs::add_hanging` (`rev1`) and the Python graph path. Add an `EdgeRead` field (and the CSR column / `_ReadRow`) and carry it through `_remap_edge_read`.
   - In `_hanging_probability`, anchor orientation-1 reads at the out-vertex and orientation-0 reads at the in-vertex, exactly as `compute_hanging_edge_likelihood` does with `out_block` / `in_block`. Check the `which[0]` / `block_5` / `idx % 2` arithmetic against `get_overlap_insertion_probabilities` for the in-vertex case.
   - Fill the orientation column in the ARC-SV2 `reads.tsv` dump.
3. **Use the original's per-read hanging terms.** `pm[1]` / `pm[3]` are the base and `pm[0] + pm[1] + pm[3]` is `panchored`, from the library `class_probs` (pooled, as now).

## Tests

- **Unit:** an orientation-0 hanging read anchored left of an insertion gets the same overlap mass as a direct port of `get_overlap_insertion_probabilities` with `in_block`; orientation 1 with `out_block`.
- **Rust vs Python:** the existing parity tests, plus the new orientation field equal in both.
- **RC script:** `scripts/test_caller_rc.sh` builds `1.9.0-rc2` and runs `cargo test`, pytest with the native module, and the smoke test.

## Validation on Grace (after review)

Same as rc1, with the rc2 SIF:

```bash
EXPECT_A2_MISMATCH=1 ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc2.sif \
ARCSV_TRACE_OUT=$SCRATCH/arcsv2/data/ins_trace_HG00733_rc2 \
/usr/bin/sbatch scripts/hpc/ins_trace.sbatch
```

**Pass criteria:**
- `class_probs` (1,0) ≈ 0.001 and (1,−1) ≈ 0.008–0.010;
- per-read overlap mass and probability within 0.01 of the original for at least 95% of hanging reads at the 3 sites;
- per-site gain within ±10 log units of the original (+247, +204, +216).

Write the numbers in `docs/tasks/HANGING_FIX_RESULTS.md` under "rc2".
