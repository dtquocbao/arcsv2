# Cursor task: move the post-load Python conversion into Rust (identical output)

**Do not commit.** Leave all changes uncommitted for Bao to review.

## Evidence

perf3 on Grace (image 1.7.1, 2 cores per call), `stage_times.json`. `load_bam` is now split into the
Rust read (`load_native`) and the Python work after it (`load_convert`):

| Genome / chrom | load_native | **load_convert** | genotype | total |
|---|---|---|---|---|
| HG03195 chr1 | 130 s | **506 s** | 939 s | 2,039 s |
| HG03195 chr2 | 129 s | **479 s** | 1,037 s | 1,922 s |
| HG01192 chr3 | 91 s | **973 s** | 549 s | 1,828 s |
| HG03195 chr3 | 119 s | **1,194 s** | 670 s | 2,200 s |

`load_convert` is the biggest single-threaded step left: 25–55% of a call, and on chr3 it is
larger than genotyping. It is `samio._load_region_rust` after `native_mod.load_bam_pairs` returns:
1. `Pairs.from_arrays` (columnar; probably cheap).
2. **A per-read Python loop over every take** (soft-clipped or SA read, typically millions per chromosome). For each read it:
   - calls `_cigar_has_softclip(cigar)`;
   - calls `parse_split(...)`, which parses the SA tag and CIGARs in Python;
   - calls `_qhash(qname)`;
   - calls `softclips_from_alignment(...)`, which decodes the whole quality string with `[ord(c) - 33 for c in qual]`, does a low-quality trim and a median, and builds a `Softclip` object.
3. `clip_breakpoints(clips, cfg)` (`cluster_softclips` + `merge_microhomology`) over millions of `Softclip` objects, plus `split_breakpoints`.
4. `softclip_pos = np.asarray([c.pos for c in clips])`, then `gc.collect()` and `malloc_trim` over all of those objects.

## What to do

### 0. Sub-timers first (Python, cheap)
- Time items 1–4 separately: `convert_pairs`, `convert_takes`, `convert_clip_bps`, `convert_gc`.
- Write them into `stage_times.json` beside `load_convert` (not into `total`).
- That tells us whether step 3 needs porting too.

### 1. Port the per-take loop to Rust (`native/arcsv2-native`)
The Rust loader already holds every take (`TakeRecord`: start, mapq, cigar, reverse, sa, qual, qname, rname). Implement in Rust, **exactly** as in `python/arcsv2/engine/evidence.py`:
- `_cigar_has_softclip`, `_softclip_counts`, `aligned_length`, `_query_coords`, `_lowqual_run`, `_median`;
- `parse_split` → `SplitHit` fields (bp1, bp2, kind/flags; every field the dataclass carries), plus `qname_hash` (same hash as Python `_qhash`);
- `softclips_from_alignment` → `Softclip` fields (pos, side, mapq, clipped_len, aligned_start, aligned_end).

**Contract:**
- `load_bam_pairs` returns columnar arrays: `split_*` for split hits and `clip_*` for softclips. Emit them in the same order the Python loop would: take order, then within a take L before R.
- With the new keys present, Python builds `SplitHit` objects (a few thousand) and passes softclips as arrays.
- If the keys are absent (older native), keep the current Python loop, so `PYTHONPATH` testing on old images still works.
- **Config values must come from `CallConfig`, not constants:** `min_mapq`, `min_mapq_softclip`, `max_edge_span`, `min_clipped_bases`, `min_clipped_qual`, `lowqual_trim_extra`. Pass them in.
- **Floating point:** `_median` of integer quality values. Match Python exactly, including the even-length median, which is (a+b)/2 as a float, and the `<` comparison.

### 2. Clustering from arrays (only if step 0 shows `convert_clip_bps` matters)
- Make `cluster_softclips` / `clip_breakpoints` accept the columnar arrays (numpy, or Rust if needed).
- Same clusters, same `Breakpoint` objects, same order.

### 3. Drop the per-object `gc.collect`
- With no millions of `Softclip` objects, `gc.collect()` / `malloc_trim` should be cheap.
- Keep them only if the timers show they still help memory.

## Acceptance
- **Equivalence tests:**
  - **Rust vs Python** on synthetic takes: random CIGARs with H/S/I/D/N/=/X, SA tags with 0/1/2+ records, wrong chromosome, mapq at the thresholds, quality strings including `*` and low-quality runs, and even and odd clip windows.
  - **Splits and softclips:** the Rust and Python paths give identical `SplitHit` lists and identical softclip tuples in the same order.
  - **End to end:** the golden chr20 fixture gives an identical `arcsv_out.tab`.
- `pytest -q` passes, with only the 9 known environment failures.
- **On Grace (image 1.7.2):**
  - `bench_call_threads.sh` must still match chr20 `32c7967f3bbf` and chr1 `08083814ec74`;
  - `perf_bench_pilot.sh` with `PERF_TAG=perf4` must give identical merged.tab and labels, with `load_convert` going from minutes to seconds.
- **Image:** step 1 needs a native rebuild (`1.7.2`).
