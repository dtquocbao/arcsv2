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
