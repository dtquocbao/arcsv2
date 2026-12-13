# Cursor task: fix the two pathological slow paths in `arcsv2 call` (identical output)

**Do not commit.** Leave all changes uncommitted for Bao to review.

## Evidence

The perf2 run on Grace (image 1.7.0, 3 pilot genomes, 2 cores per call) wrote `stage_times.json`.
chr2 and chr3 set every genome's wall time, each through one single-threaded step:

| Genome | chr2 load_bam | chr1 load_bam | chr3 discover | chr1 discover |
|---|---|---|---|---|
| HG01192 | 2,496 s | 971 s | 4,617 s | 74 s |
| HG03195 | 6,701 s | 1,366 s | 4,073 s | 73 s |
| NA18960 | 11,629 s | 1,533 s | 4,300 s | 77 s |

- **chr2 has the same data volume as chr1.** NA18960 chr2 is 57.6M alignments → 27.9M pairs, 75k breakpoints; chr1 is 54.7M → 27.1M. Yet load_bam is up to 8× slower, and the slowdown varies a lot between genomes.
- **chr3's time is all in one step: the Dup step of `discover_breakpoints`.** NA18960 log:
  - `889.4s discover: Dup: 76,616 DRPs + 4 null reps`
  - `5112.3s discover: Dup: null rep 2/4`
  - `5113.2s discover: Dup: null rep 4/4`
  - So the real-data `cluster_drps` (plus null rep 1) took about 4,200 s, while the relocated null reps take under a second. chr3 has 76,616 Dup DRPs, against 11–24k on chr1/chr2.

## 1. chr2: O(n) mate removal in the Rust loader (`native/arcsv2-native/src/bam_load.rs`)
- Pending mates live in `IndexMap<String, CompactRead>` and are removed with `shift_remove_entry` (line ~670; it was `shift_remove` before e5f6b50). **`shift_remove` is O(n)**: it shifts every later entry.
- When many reads wait long for their mate (long-range, discordant or messy pairs in some region), each removal shifts most of the map, so the cost is about quadratic and depends on the genome.
- The Python reference uses a dict (O(1) delete, order kept).
- **Fix, with identical output:**
  - store an arrival sequence number with each pending read;
  - use O(1) removal (`swap_remove`, or a `HashMap`);
  - in `finish_pending`, sort the leftover reads by arrival number before processing, which restores the exact insertion order the old code saw.
  - Check every other place that relies on `pending` order and keep it identical.
- Log the peak pending-map size in the `load_bam done` line, so we can see the effect.

## 2. chr3: quadratic `cluster_drps` (`python/arcsv2/engine/breakpoints.py`)
- **Step 0, evidence:** on Grace,
  ```
  grep -E "exceeded cap|clique search cap" results_perf2/NA18960/chr3/graph_log.txt
  ```
  **Result:** `1 component size 69210 exceeded cap 80`, and `Dup: 76616 DRPs, 428 clusters, 120 passing 308 failing`.
  - One connected component holds 69,210 of chr3's 76,616 Dup DRPs, so it is dense and long.
  - It is not fully compatible, so it is dropped after the O(m²) check.
  - Build the regression fixture so it includes a component of at least 20k DRPs that is connected but not fully compatible. It must run in seconds.
- **(a) The full-compatibility check on components over `max_cluster_size`:**
  ```python
  fully = all(compatible(members[a], members[b], ...) for a ... for b ...)
  ```
  This is O(m²) in Python.
  - For non-Ins types, `compatible` is `|Δa| ≤ d and |Δb| ≤ d and max(a_p, a_q) < min(b_p, b_q)`. Over a set of m ≥ 2 members, "all pairs compatible" is **exactly**:
    - `max(a) − min(a) ≤ d`, and
    - `max(b) − min(b) ≤ d`, and
    - `max(a) < min(b)`.
  - Use that O(m) test for non-Ins types and keep the pairwise loop for Ins.
  - Prove it with a property test (random sets, including edge cases with equal coordinates).
- **(b) BFS component discovery:** `neighbors(u)` scans every DRP whose `a` lies within `max_distance`, so a dense pile-up is O(m²) as well.
  - Make each scan skip already-seen indices: for example, two "next unseen" pointer structures (union-find style skip lists), one going left and one going right in `ordered`.
  - Then each index is visited a near-constant number of times.
  - The **order** in which new members are appended must stay exactly as now: backward window first (j = i−1 downward), then forward (j = i+1 upward), skipping seen indices. `largest_cliques` and the cluster ordering may depend on member order.
- **Test:**
  - random dense DRP sets (thousands of near-identical DRPs, plus mixed types and Ins);
  - new `cluster_drps` output == old output: same clusters, same member order, same logs.
  - Keep the old implementation in the test as the reference.
- If, after (a) and (b), `largest_cliques` dominates on big components (each up to `node_cap`), report it, but don't change its semantics.

## 3. load_bam sub-timers (`python/arcsv2/samio.py`, `_load_region_rust`)
- Split the `load_bam` time in `stage_times.json` into:
  - `load_native` (the Rust call itself);
  - `load_convert` (building pairs / extras / splits / softclips on the Python side).
- The earlier Rust record-loop change didn't reduce chr1 load time, so we need to know where the remaining roughly 20 min goes.

## Acceptance
- `arcsv_out.tab` md5 identical to the current baseline on the golden chr20 fixture and in unit tests.
- On Grace, Bao reruns:
  - `scripts/hpc/bench_call_threads.sh`, which must still match chr20 `32c7967f3bbf` and chr1 `08083814ec74`;
  - `perf_bench_pilot.sh` with `PERF_TAG=perf3`: merged.tab and labels identical. The target is chr2 load ≈ chr1 load and chr3 discover in minutes.
- `pytest -q` passes, apart from the 9 known environment failures (no native module / no example BAM in the test VM).
- **Image:** item 1 needs a native rebuild (`1.7.1`). Items 2–3 are Python-only (they can be tested with `PYTHONPATH` on 1.7.0).
