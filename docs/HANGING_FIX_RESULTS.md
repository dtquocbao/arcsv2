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

`pytest -q` : **244 passed, 23 skipped**, 142.59 s. Before this branch the suite was 239 passed, 22 skipped. The five new passing tests are in `tests/test_hanging_fix.py`. The new skip is `test_rust_and_python_pairs_and_mapstats_agree`: this Windows environment has neither `pysam` nor `arcsv2_native`, and `cargo test` in `native/arcsv2-native` stopped in `hts-sys` with "No OpenSSL dependency -- need OpenSSL headers". The Rust cases `leftover_other_chromosome_is_a_distant_hanging_read` and `mapstats_follow_process_aggregate_mapstats` are in `bam_load.rs` and were not executed here.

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

Raw counts `(1,1),(1,0),(0,1),(1,-1),(-1,1)` = `[1, 1, 0, 3, 1]`. After `model_from_mapstats` the probabilities are `[2/12, 1/12, 1/12, 4/12, 4/12]`. The other-chromosome leftover is a distant hanging read at the anchored position, `mate_len` 100, MAPQ2 0, `start2` = 0-based PNEXT. Rust and Python pair fields are asserted equal when both loaders can run. `tests/test_rust_bam_identity.py` now also requires the count dicts to be equal; that test still skips without `/data/work/HG01884/chr20.bam`.

No golden file was rewritten. `tests/golden` and `export/v2fix11` are the v2fix11 snapshot. They are not produced by this suite. R1 and R2 will change live calls relative to that freeze; that comparison is the chr20 run below, not a local table edit.

## Grace commands

Do not submit these until the diff is reviewed. None of them have been run. Do not `docker push` or otherwise publish an image.

The 1.8.1 SIF's `arcsv2_native` does not contain this loader. `PYTHONPATH=$SCRATCH/arcsv2/repo/python` replaces the Python package only. The Rust change needs a wheel built on Grace and placed ahead of the image module. `scripts/hpc/ins_trace.sbatch` sets `PYTHONPATH` to the repo `python` directory, so as written it would keep the 1.8.1 loader.

```bash
cd $SCRATCH/arcsv2/repo
export OPENSSL_NO_VENDOR=1
bash scripts/rebuild_native.sh
# scripts/rebuild_native.sh installs the wheel into the active env.
# For the caller SIF, install it somewhere the container can see:
WHEEL=$(ls -t target/wheels/arcsv2_native-*.whl | head -1)
mkdir -p $SCRATCH/arcsv2/hanging-native
pip install --target $SCRATCH/arcsv2/hanging-native --force-reinstall --no-deps "$WHEEL"
export PYTHONPATH=$SCRATCH/arcsv2/hanging-native:$SCRATCH/arcsv2/repo/python
singularity exec -B /scratch --env PYTHONPATH="$PYTHONPATH" \
  $SCRATCH/arcsv2/sif/arcsv2-caller_1.8.1.sif \
  python -c 'import arcsv2_native, pathlib; print(pathlib.Path(arcsv2_native.__file__).resolve())'
```

The printed path has to be under `hanging-native`. If it is the SIF `site-packages`, stop. Do not publish a new SIF to get there.

### 1. Per-read trace, chr13 and chr20

The ARC-SV2 table will not match the 1.8.1 genome run. Record that baseline as a mismatch and compare to original 0.9.7. Expectations from the earlier trace, not measurements of this build: distant-hanging counts near the original's 94 / 95 / 18, class probabilities near 0.0014 (unmapped) and 0.0104 (distant), and per-site gains within a few log units of the original's +247, +216, and +204. Read the five probabilities from `graph_log.txt`.

```bash
# array 2–3 is chr13 and chr20. /usr/bin/sbatch, not /sw/local/bin/sbatch.
# Prefix PYTHONPATH inside the job; the script overwrites a login-shell value.
cd $SCRATCH/arcsv2/repo
export PYTHONPATH=$SCRATCH/arcsv2/hanging-native:$SCRATCH/arcsv2/repo/python
/usr/bin/sbatch --export=ALL,PYTHONPATH scripts/hpc/ins_trace.sbatch
```

`--export` does not survive the script's own `PYTHONPATH=` assignment. Before submitting, the script's assignment has to be the hanging-native prefix plus the repo `python` directory. Same call as the 1.8.1 per-chromosome trace, with that prefix:

```bash
chrom=chr13   # then chr20
bam=$SCRATCH/arcsv2/data/orig_HG00733/work/${chrom}.bam
out=$SCRATCH/arcsv2/data/ins_trace_HG00733_hanging/arcsv2/${chrom}
mkdir -p "$out"
singularity exec -B /scratch \
  --env PYTHONPATH=$SCRATCH/arcsv2/hanging-native:$SCRATCH/arcsv2/repo/python \
  --env ARCSV2_TRACE_INS=$out \
  --env ARCSV2_TRACE_WINDOWS="chr13:60838205-60938205,chr6:24633767-24733767,chr22:48979650-49079650,chr2:26664468-26764468,chr20:63391144-63491144,chr20:63185396-63285396" \
  --env ARCSV2_TRACE_READS=1 \
  $SCRATCH/arcsv2/sif/arcsv2-caller_1.8.1.sif \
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

Then the original trace (`scripts/diagnostics/orig_ins_trace/run_orig_trace.sh`) and `compare_ins_trace.py` / `compare_ins_reads.py`, as `ins_trace.sbatch` does. The 1.8.1 `arcsv_out.tab` baseline check is expected to fail. Keep going and compare to the original.

### 2. chr20 golden, HG01884 and NA19700

Write a new results directory. Do not reuse `results_caller_v1` or overwrite `export/v2fix11`. The v2fix11 freeze is 222 validated, precision 0.5904. Report this run beside that freeze, per class. Use the same H3 label config as `docs/CLUSTER_TAMU.md` with `results_dir: results_hanging_chr20` and `labels_dir: labels_hanging_chr20`, and with the hanging-native `PYTHONPATH` on the caller step. Then:

```bash
singularity exec -B /scratch \
  --env PYTHONPATH=$SCRATCH/arcsv2/hanging-native:$SCRATCH/arcsv2/repo/python \
  $SCRATCH/arcsv2/sif/arcsv2-caller_1.8.1.sif \
  python scripts/check_golden.py \
    --results /scratch/user/dtquocbao/arcsv2/data/results_hanging_chr20 \
    --labels /scratch/user/dtquocbao/arcsv2/data/labels_hanging_chr20
```

`check_golden.py` exits nonzero on any row difference and prints precision from the label summary. Record per-class call counts and that precision next to the freeze. That exit is a report, not a failed build.

### 3. HG00733 whole genome, caller only

Same invocation as the 1.8.1 genome run, new output directory, 8 cores. `arcsv2 run` merge-filters. Do not train.

```bash
singularity exec -B /scratch \
  --env PYTHONPATH=$SCRATCH/arcsv2/hanging-native:$SCRATCH/arcsv2/repo/python \
  $SCRATCH/arcsv2/sif/arcsv2-caller_1.8.1.sif \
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
