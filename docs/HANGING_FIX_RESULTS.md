# Hanging-read fix

Branch `fix/hanging_reads`, from `fix/insertion_trace` at `2db6de5`. Behaviour change in both loaders. No model, feature, or image publish. Grace was not run; the commands below are for review, not jobs that have been submitted.

## What changed

Two differences from original 0.9.7 (`afdd9e5`) were dropping insertion support on HG00733.

**Leftover reads.** `finish_pending` and the Python leftover loop used to emit a hanging pair only when `FLAG_MATE_UNMAPPED` was set. A mate on another chromosome is never in the per-chromosome fetch, so that read was discarded. Both loaders now follow `sv_parse_reads.block_parser_handle_hanging`: the unseen mate is synthetic (MAPQ 0, query length = the anchored read's own query length, `reverse2` false, insert 0).

- Mate unmapped: hanging, not distant. `mate_len` is the anchored read's query length. It used to be 0 when the mate line was absent.
- Mate reference differs, including RNEXT `*` (`mate_tid < 0`): distant hanging. `start2` and `end2` are 0-based PNEXT.
- Same chromosome and `|POS − PNEXT| > max_pair_distance` (2,000,000): distant hanging, same synthetic mate.
- Same chromosome and within `max_pair_distance`, mate simply not fetched: **not emitted**. The original returns immediately in `block_parser_handle_pair` when the synthetic mate is mapped, on the same chromosome, not distant, and has no query qualities ("not hanging, but aln2 was not in fetch range"). PNEXT 0, stored as -1, is not by itself distant: `abs(pos − (−1))` is the pysam comparison and is inside the cap unless the read's own position already exceeds it.

The MAPQ cut is the one the fetched distant branch already uses. The loaders do not drop a low-MAPQ leftover. `add_hanging` skips an anchor below `min_mapq` (20), which is the original `aln1_ok` check. A MAPQ 10 cross-chromosome leftover is in the pair table and does not enter the graph. Leftovers stay in arrival order.

**Pair classes.** While loading, both engines count `process_aggregate_mapstats` (original `conditional_mappable_model.py`). Completed same-chromosome pairs are one observation, and an intra-chromosomal distant pair is mirrored. A read whose mate is unmapped, or whose mate reference differs, is the unpaired branch `(aln, None)`: mate unmapped → `(1,0)`, mate elsewhere or farther than `max_pair_distance` → `(1,-1)`, and only if the read is mapped with MAPQ ≥ `min_mapq`. A same-chromosome mate within the cap that never arrives is not counted. Secondary, supplementary, duplicate, QC-fail, and unmapped records are skipped. `model_from_mapstats` is the existing function; it was not reimplemented.

Counts are returned with the pairs. `_libraries_from_inserts` passes them to `fit_library`. With `pool_libraries` (the default) the five counts are summed across libraries the same way inserts are pooled. The call log (`graph_log.txt`, and the progress log) records one line per library:

```text
library pooled class_probs (1,1)=… (1,0)=… (0,1)=… (1,-1)=… (-1,1)=…
```

`(1,0)` is the unmapped hanging base and `(1,-1)` is the distant hanging base. They were fixed at 0.

No change to q_high, the read window, hanging-read anchoring, candidate generation, or the insertion-trace hooks.

## Features that will move

`score_vs_ref` is best path log-likelihood minus the reference, and `score_vs_next` is best minus the next-best genotype. Both move because hanging probabilities move. `score_vs_ref_per_bp` moves with `score_vs_ref`. The feature code and the trained models are unchanged. Do not publish `arcsv2-caller` until the Grace runs below are reviewed. The release note for that image, when it is built, is 1.9.0.

## Tests on this machine

`pytest -q`: **245 passed, 25 skipped**, 240.25 s. Before this branch the suite was 239 passed, 22 skipped. The hanging-fix tests in `tests/test_hanging_fix.py` pass here, including `test_caller_rc_scripts_build_locally_and_do_not_push`. `test_rust_and_python_pairs_and_mapstats_agree` and `test_rust_python_pairs_identity_small_bam` skip: this Windows environment has neither `pysam` nor `arcsv2_native`, and `cargo test` in `native/arcsv2-native` stopped in `hts-sys` with "No OpenSSL dependency -- need OpenSSL headers". The Rust cases `leftover_other_chromosome_is_a_distant_hanging_read` and `mapstats_follow_process_aggregate_mapstats` are in `bam_load.rs` and were not executed here. `scripts/test_caller_rc.sh` runs them inside the caller image.

What the Python tests lock to a direct port of `process_aggregate_mapstats` plus the existing `model_from_mapstats`:

| observation | count before the mirror-dummy |
|---|---|
| concordant pair | (1,1) = 1 |
| mate unmapped | (1,0) = 1 |
| other chromosome, MAPQ 60 | (1,−1) = 1 |
| same chromosome, 3 Mb, mate not in the file | (1,−1) = 1 |
| same chromosome, 500 bp, mate not in the file | no pair, no count |
| other chromosome, MAPQ 10 | pair emitted, no count |
| both ends of a 2.5 Mb pair fetched | (1,−1) = 1 and (−1,1) = 1 |

Raw counts `(1,1),(1,0),(0,1),(1,-1),(-1,1)` = `[1, 1, 0, 3, 1]`. After `model_from_mapstats` the probabilities are `[2/12, 1/12, 1/12, 4/12, 4/12]`. The other-chromosome leftover is a distant hanging read at the anchored position, `mate_len` 100, MAPQ2 0, `start2` = 0-based PNEXT. Rust and Python pair fields are asserted equal when both loaders can run. `tests/test_rust_bam_identity.py` requires the count dicts to be equal on chr20 when `/data/work/HG01884/chr20.bam` is present. `test_rust_python_pairs_identity_small_bam` writes a small indexed BAM (concordant pair, cross-chromosome leftover, unmapped mate, same-chromosome distant leftover, same-chromosome near leftover) so that comparison runs inside the caller image.

No golden file was rewritten. `tests/golden` and `export/v2fix11` are the v2fix11 snapshot. They are not produced by this suite. R1 and R2 will change live calls relative to that freeze; that comparison is the chr20 run below, not a local table edit.

## Grace commands

Do not submit these until the diff is reviewed. None of them have been run. The release-candidate scripts stay on the local machine and do not push.

Build the candidate with Docker:

```bash
bash scripts/test_caller_rc.sh
```

On Windows: `.\scripts\test_caller_rc.ps1`.

The script builds the `build` stage of `Dockerfile.caller`, runs `cargo test` for `native/arcsv2-native` inside that stage, builds `arcsv2-caller:1.9.0-rc1`, runs `tests/test_hanging_fix.py`, `tests/test_rust_bam_identity.py`, and `tests/test_samio.py` in that image with the image's `arcsv2_native` loaded, runs the caller smoke test, and writes `arcsv2-caller_1.9.0-rc1.tar`. The Rust-vs-Python tests use a small BAM the test writes; a skip of those tests fails the script. These commands were not run here, so this note has no image size or container pytest log.

Copy the tar to Grace and build the SIF in a compute job (`-N 1 -n 1`, account `132702112504`, partition `medium`):

```bash
scp arcsv2-caller_1.9.0-rc1.tar grace.hprc.tamu.edu:/scratch/user/dtquocbao/arcsv2/sif/
```

```bash
mkdir -p $SCRATCH/arcsv2/sif
singularity build $SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc1.sif \
  docker-archive://$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc1.tar
```

The validation runs use that SIF and the repo Python package. The native module is the one inside the SIF. `ins_trace.sbatch` sets `PYTHONPATH` to `${REPO}/python`.

```bash
export ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc1.sif
export PYTHONPATH=$SCRATCH/arcsv2/repo/python
```

`EXPECT_A2_MISMATCH=1` records an ARC-SV2 table that differs from the 1.8.1 genome run as `expected`. The task still fails if the call writes no table, the original baseline is not a match, or a compare script fails. A table that actually matches stays `match`.

### 1. Per-read trace, chr13 and chr20

The ARC-SV2 table will differ from the 1.8.1 genome run. Record that baseline as `expected` and compare to original 0.9.7. Expectations from the earlier trace, not measurements of this build: distant-hanging counts near the original's 94 / 95 / 18, class probabilities near 0.0014 (unmapped) and 0.0104 (distant), and per-site gains within a few log units of the original's +247, +216, and +204. Read the five probabilities from `graph_log.txt`.

```bash
# array 2–3 is chr13 and chr20. /usr/bin/sbatch, not /sw/local/bin/sbatch.
cd $SCRATCH/arcsv2/repo
export ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc1.sif
export EXPECT_A2_MISMATCH=1
/usr/bin/sbatch --export=ALL scripts/hpc/ins_trace.sbatch
```

Same call as the 1.8.1 per-chromosome trace, with the release-candidate SIF and the repo `PYTHONPATH`:

```bash
chrom=chr13   # then chr20
bam=$SCRATCH/arcsv2/data/orig_HG00733/work/${chrom}.bam
out=$SCRATCH/arcsv2/data/ins_trace_HG00733_hanging/arcsv2/${chrom}
mkdir -p "$out"
singularity exec -B /scratch \
  --env PYTHONPATH=$SCRATCH/arcsv2/repo/python \
  --env ARCSV2_TRACE_INS=$out \
  --env ARCSV2_TRACE_WINDOWS="chr13:60838205-60938205,chr6:24633767-24733767,chr22:48979650-49079650,chr2:26664468-26764468,chr20:63391144-63491144,chr20:63185396-63285396" \
  --env ARCSV2_TRACE_READS=1 \
  $ARCSV2_SIF \
  arcsv2 call \
    -i "$bam" \
    -R $SCRATCH/arcsv2/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa \
    -G /opt/arcsv2/ref_beds/GRCh38/gaps.bed \
    -o "$out" \
    --region "$chrom" \
    --threads 2 \
    --seed 204178949 \
    --engine rust
```

Then the original trace (`scripts/diagnostics/orig_ins_trace/run_orig_trace.sh`) and `compare_ins_trace.py` / `compare_ins_reads.py`, as `ins_trace.sbatch` does. The 1.8.1 `arcsv_out.tab` difference is recorded as `expected`. Keep going and compare to the original.

### 2. chr20 golden, HG01884 and NA19700

Write a new results directory. Leave `results_caller_v1` and `export/v2fix11` as they are. The v2fix11 freeze is 222 validated, precision 0.5904. Report this run beside that freeze, per class. Use the same H3 label config as `docs/CLUSTER_TAMU.md` with `results_dir: results_hanging_chr20` and `labels_dir: labels_hanging_chr20`, and with `ARCSV2_SIF` plus `PYTHONPATH=$SCRATCH/arcsv2/repo/python` on the caller step. Then:

```bash
singularity exec -B /scratch \
  --env PYTHONPATH=$SCRATCH/arcsv2/repo/python \
  $ARCSV2_SIF \
  python scripts/check_golden.py \
    --results /scratch/user/dtquocbao/arcsv2/data/results_hanging_chr20 \
    --labels /scratch/user/dtquocbao/arcsv2/data/labels_hanging_chr20
```

`check_golden.py` exits nonzero on any row difference and prints precision from the label summary. Record per-class call counts and that precision next to the freeze. That exit is a report of the row diff.

### 3. HG00733 whole genome, caller only

Same invocation as the 1.8.1 genome run, new output directory, 8 cores. `arcsv2 run` merge-filters. Training stays out of this run.

```bash
singularity exec -B /scratch \
  --env PYTHONPATH=$SCRATCH/arcsv2/repo/python \
  $ARCSV2_SIF \
  arcsv2 run \
    -i $SCRATCH/arcsv2/data/samples/HG00733/HG00733.final.cram \
    -R $SCRATCH/arcsv2/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa \
    -o $SCRATCH/arcsv2/data/caller_HG00733_hanging \
    --threads 8
```

Count classes on `merged.tab` after that merge-filter. Match original 0.9.7 the way `hg00733-orig097-vs-arcsv2-comparison` did: insertions within 200 bp, every other class at reciprocal overlap ≥ 0.5. Original table: `export/hg00733_truth/orig097_HG00733.merged.tab` (on Grace, the 0.9.7 merged table used for that comparison).

`ml-label` is not in the caller image. Use the full image, as `export/hg00733_truth/truth_label_hg00733.sbatch` does (`arcsv2_1.7.5.sif`, hap1/hap2 under `$SCRATCH/arcsv2/data/samples/HG00733/haps`). Point `--calls` at the new `merged.tab`. Insertions come out `NA` (`no_sequence`); label the non-insertion calls. Example shape, not submitted:

```bash
SIF=$SCRATCH/arcsv2/sif/arcsv2_1.7.5.sif
REF=$SCRATCH/arcsv2/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa
OUT=$SCRATCH/arcsv2/data/caller_HG00733_hanging
singularity exec -B /scratch "$SIF" arcsv2 ml-label \
  --calls $OUT/HG00733/merged.tab \
  --reference "$REF" \
  --hap1 "$H1" --hap2 "$H2" \
  --hap1-index "$I1" --hap2-index "$I2" \
  --threads 4 --sample HG00733 \
  -o $OUT/HG00733.labeled.tsv
```

`$H1`, `$H2`, `$I1`, `$I2` are the haplotype FASTAs and `.mmi` indexes from the truth sbatch.

### 4. Runtime and memory

More hanging reads are loaded. Compare per chromosome to the 1.8.1 run: `stage_times.json` (`load_bam`, `total`) in each chromosome directory, and `sacct -j JOBID --format=JobID,Elapsed,MaxRSS,TotalCPU`. No 1.8.1 numbers are repeated here as if they were remeasured.

## rc2

Local image `arcsv2-caller:1.9.0-rc2`, built by `scripts/test_caller_rc.sh`. No push. The Grace trace later in this section is the measured rc2 result.

### What rc1 scored

The rc1 image smoke (`arcsv2 run` on the demo chrSim BAM, 20,216 alignments) wrote:

```text
library pooled class_probs (1,1)=0.997230 (1,0)=0.001385 (0,1)=0.001385 (1,-1)=0.000000 (-1,1)=0.000000
```

`(1,-1)` is 0 there because that BAM has no distant mates. The chromosome trace is different. `export/ins_reads_rc1.tgz` has no `graph_log.txt`. The ARC-SV2 `reads.tsv` rows for hanging reads on the reference path have probability `0.000000` and log-probability `-13.682678`, which is `log(π)` when the class probability is 0. So the libraries `place_novel_insertions` and `score_path` used on those `arcsv2 call --region chrN` jobs had `class_probs[1] = class_probs[3] = 0`.

Per-site gain, homozygous 316 bp minus reference (`class_delta.tsv`):

| site | original | ARC-SV2 rc1 |
|---|---|---|
| chr13:60888201 | +247.26 | +825.11 |
| chr20:63235393 | +204.25 | +567.36 |
| chr20:63441144 | +216.12 | +807.92 |

Distant hanging counts already match the original (94 / 18 / 95). Half of the hanging reads (orientation 0) were anchored at the out-vertex, so their overlap mass was about 0 where the original's was 0.3–0.6. Each credited read was then worth about 12 log units against the floor instead of about 5.

### Class probabilities

`load_bam_region` finishes mapstats and returns `{lib_id: [5 counts]}`. `counts_from_arrays` turns that into tuple keys `(1,1)`, `(1,0)`, `(0,1)`, `(1,-1)`, `(-1,1)`. `call_sam` passes the dict to `call_evidence`, which fits one library list and passes that same list to `place_novel_insertions` and `score_path`. `arcsv2 run` uses `call_sam`.

`model_from_mapstats` only reads those tuples. An index-keyed dict or a raw length-5 array used to miss every lookup and return `[1, 0, 0, 0, 0]`. `_pool_mapstats` and `model_from_mapstats` now convert index keys and length-5 sequences to the tuple keys before summing or dividing. `tests/test_hanging_fix.py::test_call_scores_with_nonzero_hanging_class_probs` runs `arcsv2 call --engine python` on a SAM with a mate-unmapped read and a cross-chromosome mate, and asserts `class_probs[1]` and `class_probs[3]` are nonzero on the library objects `place_novel_insertions` and `score_path` receive, and that `graph_log.txt` is not the zero line.

### Orientation

A hanging read stores orientation on the edge read. Reverse (`rev1`, positive offset) is 0 and anchors at the in-vertex (`min` of the edge). Forward is 1 and anchors at the out-vertex (`max` of the edge). That is `r[0] % 2` in `compute_hanging_edge_likelihood`. The in-vertex CDF branch was already the original formula; the bug was which vertex was chosen. The hang-probability cache key includes orientation. Non-hanging reads stay at orientation 1.

Rust `add_hanging` writes the field, `GraphColumns.read_orientation` carries it, and the Python graph path sets it in `_add_hanging`. `_remap_edge_read` and `_ReadRow` keep it. ARC-SV2 `reads.tsv` writes that integer for hanging reads. The per-read base is still `class_probs[1]` or `class_probs[3]`, and the anchored weight is `class_probs[0] + class_probs[1] + class_probs[3]`, times 0.5.

### Tests on this machine

Host `pytest -q`: **248 passed, 25 skipped**, 153.98 s. `arcsv2_native` is not installed here, so the Rust-vs-Python tests skip.

`scripts/test_caller_rc.sh` built `arcsv2-caller:1.9.0-rc2` (`d40932195cbe`, uncompressed 588,475,944 bytes) and wrote `arcsv2-caller_1.9.0-rc2.tar`. It did not push. Inside the build stage, `cargo test --no-default-features`: **7 passed**. Inside the image, with the native module loaded: **22 passed, 3 skipped** (`tests/test_hanging_fix.py`, `tests/test_rust_bam_identity.py`, `tests/test_samio.py`); the two Rust-vs-Python pair tests ran. The chr20 BAM tests skipped. Smoke reported version `1.9.0-rc2` and the same chrSim line as rc1, which is the demo BAM (no distant mates):

```text
library pooled class_probs (1,1)=0.997230 (1,0)=0.001385 (0,1)=0.001385 (1,-1)=0.000000 (-1,1)=0.000000
```

### Grace (after review, not submitted)

```bash
scp arcsv2-caller_1.9.0-rc2.tar grace.hprc.tamu.edu:/scratch/user/dtquocbao/arcsv2/sif/
```

Build the SIF in a compute job:

```bash
mkdir -p $SCRATCH/arcsv2/sif
singularity build $SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc2.sif \
  docker-archive://$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc2.tar
```

```bash
cd $SCRATCH/arcsv2/repo
EXPECT_A2_MISMATCH=1 ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc2.sif \
ARCSV_TRACE_OUT=$SCRATCH/arcsv2/data/ins_trace_HG00733_rc2 \
/usr/bin/sbatch scripts/hpc/ins_trace.sbatch
```

The repo `PYTHONPATH` is set by the sbatch. The native module is the one in the rc2 SIF.

### Grace rc2 (measured)

`data/ins_trace_HG00733_rc2`, laptop `export/ins_reads_rc2.tgz`. `class_probs` match the original: chr13 `(1,0)=0.000969`, `(1,-1)=0.007701`; chr20 `0.001359` / `0.010422`. Hanging reads joined per read (site, orientation, offset ±2 bp; 249/252): overlap mass within 0.01 for 249/249; probability within 0.01 for 247/249.

| site | original | rc2 | Δ | hanging Δ (orig / rc2) | normalizer Δ (orig / rc2) |
|---|---|---|---|---|---|
| chr13:60888201 | +247.26 | +258.03 | +10.8 | +279.74 / +292.16 | −32.48 / −34.13 |
| chr20:63235393 | +204.25 | +197.60 | −6.7 | +253.33 / +253.14 | −49.08 / −55.54 |
| chr20:63441144 | +216.12 | +217.08 | +1.0 | +265.40 / +277.68 | −49.29 / −60.60 |

Two orientation-1 hanging reads stay at probability 0 in the original and about 0.31 in rc2 (chr13 offset −13580 / −13579, chr20:63441144 offset −2062 / −2061). Their overlap mass is about 0.61 in both. The normalizer ratio `log(G_ins/G_ref)` matches to about 0.0001; the Δ differs because the scored read count `n` is higher in rc2 (chr13 1755 vs 1670, chr20:63235393 1091 vs 964, chr20:63441144 583 vs 474). Hanging counts already match.

## rc3

Local image `arcsv2-caller:1.9.0-rc3`, built by `scripts/test_caller_rc.sh`. The rc2 tag and `arcsv2-caller_1.9.0-rc2.tar` are left in place. No push. Grace rc3 has not been run.

### Adjacency

A hanging read resolves the anchored alignment the same way a paired end does, including a split on that read. The read stays on the `(in, out)` edge of `r[0]`'s block. When that alignment spans more than one block, `adj1` is `block_seq_to_path` and each internal join gets one support. `_hanging_probability` returns 0 when that adjacency fails at the first zero-distance placement of the edge's in-vertex, including on the reference path. A forward read that runs into the next block fails that check on both the reference path and an insertion path, which is the chr13 residual. A reverse read that spans the boundary keeps its class probability on a path that contains the join and is 0 on a path that does not.

`graph_log.txt` records `hanging adjacency: N reads span blocks, M edges gained support` for the chromosome that was loaded. This machine has no HG00733 BAM, so those counts are whatever the Grace log prints.

### Normalizer

`compute_normalizing_constant` already uses `p_mapped[1] = class_prob[0] + class_prob[1] + class_prob[3]` and the original `g[0..5]` loops. On the rc2 trace, `log(G_ins/G_ref)` agrees with the original. The normalizer Δ is `-n * log(G_ins/G_ref)`, and rc2's `n` is larger because the insertion window kept edges with only one end inside it. `get_edges_in_range` keeps an edge only when both vertices are in the block window. `_reads_touching_sorted` now does that. Summary rows of `reads.tsv`, for both tools, add `n`, `R`, `G`, `g0`–`g5`, `rlen1` / `rlen2`, the four overlap-interval lists, and the nine `double_int` groups (`t_full` through `t_gap_gap`).

### Tests on this machine

Host `pytest -q`: **251 passed, 25 skipped**, 151 s. `arcsv2_native` is not installed here, so the Rust-vs-Python tests skip. The new tests are a spanning hanging read against a direct port of the zero-distance adjacency check, `compute_normalizing_constant` against a direct port on an insertion path with nonzero class probabilities, and the both-endpoints window filter.

`scripts/test_caller_rc.sh` built `arcsv2-caller:1.9.0-rc3` (`ea0664e55e63`, uncompressed 588,500,564 bytes) and wrote `arcsv2-caller_1.9.0-rc3.tar` (607,437,312 bytes). It did not push. `arcsv2-caller:1.9.0-rc2` is still `d40932195cbe`. Inside the build stage, `cargo test --no-default-features`: **7 passed**. Inside the image, with the native module loaded: **25 passed, 3 skipped** (`tests/test_hanging_fix.py`, `tests/test_rust_bam_identity.py`, `tests/test_samio.py`); the two Rust-vs-Python pair tests ran. The chr20 BAM tests skipped. Smoke reported version `1.9.0-rc3` and the chrSim line, which is the demo BAM (no distant mates):

```text
library pooled class_probs (1,1)=0.997230 (1,0)=0.001385 (0,1)=0.001385 (1,-1)=0.000000 (-1,1)=0.000000
```

### Rust vs Python graph, chr20 window

`/data/work/HG01884/chr20.bam` is not on the `arcsv2-data` volume (`/data/work` is empty). The same sample's chr20 extract is `/data/studio_stage/HG01884.chr20.bam` (927 MB, indexed; `samtools view -T … HG01884.cram chr20`). The two window tests were run inside `arcsv2-caller:1.9.0-rc3` with that file linked at the path the test opens, the image's `arcsv2_native` from site-packages, and the repo on `PYTHONPATH`. Region `chr20:10,000,000–11,000,000`, threads 1 and 8:

```text
2 passed in 4.73s
```

Edge keys, support, reference flags, and read fields (including `adj1`, `adj2`, and orientation) match. The link was removed afterward. No graph change.

### Grace (after review, not submitted)

```bash
scp arcsv2-caller_1.9.0-rc3.tar grace.hprc.tamu.edu:/scratch/user/dtquocbao/arcsv2/sif/
```

Build the SIF in a compute job. Leave the rc2 SIF where the genome run is using it.

```bash
mkdir -p $SCRATCH/arcsv2/sif
singularity build $SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc3.sif \
  docker-archive://$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc3.tar
```

The repo must be `fix/hanging_reads` at the rc3 commit. `ins_trace.sbatch` loads that repo's Python first.

```bash
cd $SCRATCH/arcsv2/repo
EXPECT_A2_MISMATCH=1 ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc3.sif \
ARCSV_TRACE_OUT=$SCRATCH/arcsv2/data/ins_trace_HG00733_rc3 \
/usr/bin/sbatch scripts/hpc/ins_trace.sbatch
```

Pass: every joined hanging read has probability within 0.01 of the original; the normalizer Δ is within 1 of the original; each site gain is within ±3 of +247, +204, and +216. Write those numbers here when the job finishes.
