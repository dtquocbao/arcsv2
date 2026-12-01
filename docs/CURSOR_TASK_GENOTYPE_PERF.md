# Cursor task: genotype and insertions stage performance (call, Python only)

**Goal:** cut the time of the `insertions` and `genotype` stages of `arcsv2 call`.

**Hard rule:** `arcsv_out.tab` must stay **byte-identical**. Every change below removes overhead (repeated work, object creation, property access). None of them changes arithmetic: keep every floating-point sum in the same order with the same operations. Do not reorder loops, vectorise sums with numpy, or use `math.fsum`.

This is Python only, so no Rust changes and no image rebuild needed to test (Grace runs it via `BENCH_PYTHONPATH`).

## Evidence: cProfile, HG03195 chr20, `--threads 1`, image 1.7.3

The run took 1,932 s under the profiler (798 s without it).

| Function | Own time (s) | Cumulative (s) | Calls |
|---|---|---|---|
| `caller._evaluate_locus` | | 1,166 | 3,185 |
| `likelihood.genotype_locus` | 52 | 1,133 | 3,127 |
| `caller.place_novel_insertions` | | 654 | 1 |
| `caller._score_one_insertion` | | 651 | 2,622 |
| `likelihood.score_path` | 236 | 796 | 41,721 |
| `builtins.sorted` | 139 | 444 | 5.2 M |
| `likelihood.py:418 <lambda>` (sort key in `genotype_locus`) | 63 | 275 | 286 M |
| `graph.py:304 Edge.key` | 125 | 214 | 288 M |
| `graph.py:210 _EdgeReadSeq.__getitem__` | 110 | 238 | 97 M |
| `graph.py:116 EdgeReadView.__init__` | 32 | 32 | 97 M |
| `graph.py:131 _adj_from_store` (+ genexpr) | 77 (+30) | 107 | 115 M |
| `EdgeReadView` properties (`adj1`, `adj2`, `reads`, `hanging`, `lib_id`, `offset`, `pmapped`) | ~210 | | 60–98 M each |
| `likelihood._hap_blocks` | 128 | 150 | 18,859 |
| `likelihood.log_diploid` | 81 | 108 | 210 k |
| `math.log` | 30 | | 294 M |

**Conclusion:** the time is overhead, not math. `log_diploid` plus `math.log` is about 140 s. The rest of the genotype and insertion time goes to:
- re-sorting the edges of the whole graph once per locus;
- creating an `EdgeReadView` object and reading numpy scalars through properties for every read, for every candidate path;
- rebuilding the HapBlock list over the whole chromosome for every locus.

## Evidence: chr1, same setup

The chr1 run took 8,374 s under the profiler (3,790 s without it). In `stage_times`, `genotype` was 6,055 s and `insertions` 2,080 s, together **95% of the run**. Same pattern as chr20, but bigger:

| Function | Own time (s) | Cumulative (s) | Calls |
|---|---|---|---|
| `genotype_locus` | 303 | 5,807 | 9,775 |
| `sorted` called from `genotype_locus` | 830 | 2,801 | 19,550 |
| `likelihood.py:418 <lambda>` → `Edge.key` (+ `min` / `max`) | | 1,905 | 1.92 B |
| `_hap_blocks` called from `genotype_locus` | 1,268 | 1,466 | 9,775 |
| `score_path` | 674 | 2,086 | 100 k |
| ↳ from `_score_one_insertion` | | 1,073 | 39 k |
| ↳ from `genotype_locus` | | 1,013 | 61 k |
| `place_novel_insertions` | | 2,079 | 1 |
| ↳ `_insertion_test_window` → `_remap_edge_for_insertion` | | 480 / 462 | 6.6 k / 481 k |
| ↳ `_reads_touching_sorted` | 71 | 366 | 6.6 k |
| ↳ `_boundary_index` | 74 | 74 | 6.6 k |
| `_EdgeReadSeq.__getitem__` | 350 | 773 | 308 M |

`__getitem__` calls come from `score_path` (175 M), `_reads_touching_sorted` (91 M) and `_remap_edge_for_insertion` (28 M).

**Priorities:** changes 1 and 3 alone remove about 4,200 of the 6,055 genotype seconds at `--threads 1`. Change 3 also matters at production's 2 threads, because `_locus_view` keeps the full blocks list. Changes 2 and 5 target `score_path` and the insertion stage.

## Changes

### 1. `genotype_locus`: don't sort every edge in the graph for each locus (`likelihood.py` ~line 418)

```python
for edge in sorted(graph.edges.values(), key=lambda e: e.key()):
    if edge.u // 2 not in locus_blocks or edge.v // 2 not in locus_blocks: continue
```

At `--threads 1`, `_evaluate_locus` passes the **whole-chromosome graph**, so each of the 3,127 loci sorts about 91k edges. That is the 286 M lambda calls. With more than one thread the worker gets a `_locus_view`, which is small, but the threads=1 path (and any small run) pays the full cost.

**Fix:**
- First keep only the edges with both ends in `locus_blocks`, then sort that subset by `e.key()`. Edge keys are unique (they are the `graph.edges` dict keys), so the relative order is unchanged and `read_index` is identical.
- Optional: in the `workers == 1` branch of `call_evidence` (caller.py ~line 2347), use `_locus_view(graph, start, end, by_block)` like the worker path does. Only do this if the output stays identical. Otherwise keep the filter-then-sort fix, which is enough.

### 2. Build each read's values once per locus, not once per (read × path)

`score_path` loops over `read_index` and for every path does `read = edge.reads[ridx]`. That creates an `EdgeReadView`, then each property access converts a numpy scalar (`int(...)`, `float(...)`, and a fresh `tuple(...)` for `adj1` / `adj2`). For a locus with P paths and R reads that is P × R objects and about 8 × P × R property calls.

**Fix:**
- Add a small slotted class, e.g. `_ReadRow`, in `likelihood.py`, with the **same attribute names and Python types** that `EdgeReadView` returns: `offset` (int), `lib_id` (int), `pmapped` (float), `hanging` (bool), `distant` (bool), `mate_len` (int), `adj1` / `adj2` (tuple or None). Also store the edge's `u` and `v`.
- Build `rows = [_ReadRow.from_view(edge, edge.reads[ridx]) for edge, ridx in read_index]` **once**.
- Have `score_path` accept an optional precomputed `rows=` (same order as `read_index`) and use it instead of `edge.reads[ridx]`. Keep the existing signature working when `rows` is not passed, because tests and other callers use it.
- Pass the row into `_hanging_probability` as `read` (it only reads attributes), and use `row.u` / `row.v` where `edge.u` / `edge.v` were used, including the `anchored` node and the cache keys.
- **Call sites:**
  - `genotype_locus`: build `rows` once before the `scored = {...}` dict comprehension (line ~429), and pass it to every `score_path` call.
  - `caller._score_one_insertion`: build rows once from `local_reads`, and reuse them for `ref_scored` and for every `size` in the loop. The rows depend only on reads, not on `insertion_len`, so this is safe. Check that `_insertion_test_window` does not remap `adj1` / `adj2` per size. If it does, build rows after the remap, still once per site.
- Keep the arithmetic in `score_path` exactly as it is (same `total += pmf[t]` loop, same `total * read.pmapped`).

### 3. Cache `_hap_blocks`

`_hap_blocks(graph.blocks)` builds a HapBlock per block of the **whole chromosome**, and is called 18,859 times. The `_locus_view` keeps the full `blocks` list, so production pays this per locus too.

**Fix:**
- Compute the HapBlock list once per chromosome after insertions are placed (the blocks list is final by then), and pass it through to `genotype_locus` (new optional `hap=` argument), down to `score_path` and `normalizer`.
- For the worker path, bind it in `_bind_geno_context` the same way `by_block` is bound.
- During `place_novel_insertions`, blocks are appended and `insertion_len` is mutated, so do **not** reuse a cache there. Those calls use small local graphs (`Graph(ref_blocks)` / `Graph(test_blocks)`) and are cheap anyway.

### 4. `_locus_view`: stop scanning every block for each locus (`caller.py` ~line 1594)

`for block, edges in index.items(): if ... graph.blocks[block].is_insertion` walks every block of the chromosome for every locus, and `list(graph.blocks)` copies the whole list each time.
- Precompute the insertion-block edge list once (next to `by_block`), and use it.
- Keep `list(graph.blocks)` only if something mutates the view's blocks. If nothing does, share the list.

Keep the edge insertion order into `view.edges` the same as now. Change 1 sorts by key anyway, but keep it identical to be safe.

## Do not change
- Any floating-point expression or its order: `score_path` sums, `log_diploid`, `log_haploid`, `normalizer`.
- The candidate and `select_in_band` logic.
- Output sorting.

## Tests (must pass)
1. **Existing suite** (same 9 known environment failures as before):
   `PYTHONPATH=python python -m pytest -q tests -p no:cacheprovider --ignore=tests/test_ml2_test_score.py`
2. **New `tests/test_genotype_perf_equivalence.py`:**
   - Build a small graph with reads, including hanging reads, distant reads, adjacency-constrained reads, and a novel-insertion block.
   - Check that `score_path` with `rows=` gives a **bit-identical** `read_p` list and `log_g` to the old path, and that `genotype_locus` gives an identical `GenotypeCall`, with and without a precomputed `hap`.
   - Reuse whatever fixtures `tests/test_core.py` uses to build graphs.
3. **End-to-end on Grace** (Bao runs this):
   `BENCH_TAG=geno1 BENCH_PYTHONPATH=$PWD/python ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2_1.7.3.sif bash scripts/hpc/bench_call_threads.sh`
   Then run `--summary` with the same tag. Every row must be `identical` (chr20 `32c7967f3bbf`, chr1 `08083814ec74`), and `genotype` + `insertions` in `stage_times.json` should drop clearly.

## Also fix (one line)
In `scripts/hpc/profile_call.sh`, `report()` sets and uses `chrom` in one `local` statement, which fails under `set -u`. Split it:
```bash
  local chrom="$1"
  local prof="${OUT}/${chrom}.prof"
```

## Deliverable
Uncommitted changes for review (do not commit), plus a short note listing each change and the micro-benchmark numbers (`score_path` / `genotype_locus` before and after on a test locus).
