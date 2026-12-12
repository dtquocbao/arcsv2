#!/bin/bash
#SBATCH --job-name=arcsv2-ins-trace
#SBATCH --account=132702112504
#SBATCH --partition=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=30G
#SBATCH --time=04:00:00
#SBATCH --array=2-3
#SBATCH --output=%x-%A_%a.out
#SBATCH --error=%x-%A_%a.err
#
# Insertion-candidate trace for HG00733. One chromosome per array task:
#   0 chr2, 1 chr6, 2 chr13, 3 chr20, 4 chr22.
# This follow-up runs chr13 and chr20 only (array 2-3), with per-read dumps.
# Override with --array=0-4 to repeat the five-chromosome trace.
# Submit with /usr/bin/sbatch, not /sw/local/bin/sbatch.
# No network. Whole chromosomes, trace windows only.
#
# EXPECT_A2_MISMATCH=1 records an ARC-SV2 arcsv_out.tab that differs from
# the 1.8.1 genome run as expected. The task still fails if the call writes
# no table, the original baseline is not a match, or a compare script fails.
#
#   cd $SCRATCH/arcsv2/repo && /usr/bin/sbatch scripts/hpc/ins_trace.sbatch
#   EXPECT_A2_MISMATCH=1 ARCSV2_SIF=$SCRATCH/arcsv2/sif/arcsv2-caller_1.9.0-rc1.sif \
#     /usr/bin/sbatch --export=ALL scripts/hpc/ins_trace.sbatch

set -euo pipefail

if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  echo "ins_trace.sbatch is an array job. Submit with /usr/bin/sbatch." >&2
  exit 1
fi

CHROMS=(chr2 chr6 chr13 chr20 chr22)
chrom=${CHROMS[$SLURM_ARRAY_TASK_ID]}

SCRATCH=${SCRATCH:-/scratch/user/dtquocbao}
REPO=${ARCSV2_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}
if [[ ! -f "${REPO}/python/arcsv2/engine/ins_trace.py" ]]; then
  REPO=${SCRATCH}/arcsv2/repo
fi
REF=${ARCSV_REF:-${SCRATCH}/arcsv2/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa}
CALLER_SIF=${ARCSV2_SIF:-${SCRATCH}/arcsv2/sif/arcsv2-caller_1.8.1.sif}
ORIG_SIF=${ARCSV_ORIGINAL_SIF:-${SCRATCH}/arcsv2/sif/arcsv-original_0.9.7.sif}
CRAM=${ARCSV_CRAM:-${SCRATCH}/arcsv2/data/samples/HG00733/HG00733.final.cram}
ORIG_ROOT=${ARCSV_ORIG_BASE:-${SCRATCH}/arcsv2/data/orig_HG00733}
A2_ROOT=${ARCSV2_BASE:-${SCRATCH}/arcsv2/data/caller_HG00733_181/HG00733}
OUT=${ARCSV_TRACE_OUT:-${SCRATCH}/arcsv2/data/ins_trace_HG00733}
WINDOWS="chr13:60838205-60938205,chr6:24633767-24733767,chr22:48979650-49079650,chr2:26664468-26764468,chr20:63391144-63491144,chr20:63185396-63285396"
# Defaults are the gap BEDs inside each image. A host override is optional.
A2_GAPS=${ARCSV2_GAPS:-/opt/arcsv2/ref_beds/GRCh38/gaps.bed}

for path in "${REF}" "${CALLER_SIF}" "${ORIG_SIF}"; do
  if [[ ! -f "${path}" ]]; then
    echo "missing ${path}" >&2
    exit 1
  fi
done
if [[ -n "${ARCSV_GAPS:-}" && ! -f "${ARCSV_GAPS}" ]]; then
  echo "missing ${ARCSV_GAPS}" >&2
  exit 1
fi
if [[ -n "${ARCSV2_GAPS:-}" && ! -f "${ARCSV2_GAPS}" ]]; then
  echo "missing ${ARCSV2_GAPS}" >&2
  exit 1
fi

orig_dir="${OUT}/orig/${chrom}"
a2_dir="${OUT}/arcsv2/${chrom}"
mkdir -p "${orig_dir}" "${a2_dir}" "${OUT}/work" "${OUT}/compare/${chrom}"
rm -f "${a2_dir}/bp.tsv" "${a2_dir}/ins_test.tsv" "${a2_dir}/locus.tsv" "${a2_dir}/reads.tsv"

bam="${ORIG_ROOT}/work/${chrom}.bam"
if [[ ! -f "${bam}" ]]; then
  bam="${OUT}/work/${chrom}.bam"
fi
if [[ ! -f "${bam}" ]]; then
  if [[ ! -f "${CRAM}" ]]; then
    echo "no per-chromosome BAM and CRAM is missing: ${CRAM}" >&2
    exit 1
  fi
  echo "extracting ${chrom} from ${CRAM}"
  singularity exec -B /scratch "${CALLER_SIF}" \
    samtools view -b -T "${REF}" -o "${bam}" "${CRAM}" "${chrom}"
  singularity exec -B /scratch "${CALLER_SIF}" \
    samtools index "${bam}"
fi
if [[ ! -f "${bam}.bai" && ! -f "${bam}.csi" ]]; then
  singularity exec -B /scratch "${CALLER_SIF}" samtools index "${bam}"
fi

export REPO_PYTHON="${REPO}/python"
export PYTHONPATH="${REPO}/python${PYTHONPATH:+:${PYTHONPATH}}"
echo "checking arcsv2_native against ${REPO_PYTHON}"
singularity exec -B /scratch --env REPO_PYTHON="${REPO_PYTHON}" --env PYTHONPATH="${PYTHONPATH}" \
  "${CALLER_SIF}" \
  python -c 'import os, pathlib, sys
sys.path.insert(0, os.environ["REPO_PYTHON"])
import arcsv2
from arcsv2.native import rust_available
loaded = pathlib.Path(arcsv2.__file__).resolve()
root = pathlib.Path(os.environ["REPO_PYTHON"]).resolve()
print("arcsv2", loaded)
if root not in loaded.parents:
    raise SystemExit("loaded %s; expected the repo under %s. Stop. Do not rebuild the image." % (loaded, root))
if not rust_available():
    raise SystemExit("arcsv2_native did not load with the repo Python. Stop. Do not rebuild the image.")
print("native ok")'

export ARCSV_ORIGINAL_SIF="${ORIG_SIF}"
export ARCSV_REF="${REF}"
export ARCSV_TRACE_WINDOWS="${WINDOWS}"
export ARCSV_TRACE_READS=1
export ARCSV2_TRACE_READS=1
export ARCSV_ORIG_TAB="${ORIG_ROOT}/arcsv_${chrom}/arcsv_out.tab"
export ARCSV_TRACE_WORK="${OUT}/work/orig_pkg_${chrom}"
# Leave ARCSV_GAPS unset unless the user exported an override, so the
# original trace uses the image gap BED and skips the host -f check.
if [[ -z "${ARCSV_GAPS:-}" ]]; then
  unset ARCSV_GAPS
fi
set +e
bash "${REPO}/scripts/diagnostics/orig_ins_trace/run_orig_trace.sh" \
  "${chrom}" "${bam}" "${orig_dir}"
orig_rc=$?
set -e
if [[ -f "${orig_dir}/baseline.status" ]]; then
  orig_baseline=$(tr -d '[:space:]' < "${orig_dir}/baseline.status")
else
  orig_baseline=error
fi
echo "original baseline: ${orig_baseline} (exit ${orig_rc})"

echo "ARC-SV2 call ${chrom}"
echo "gaps ${A2_GAPS}"
export ARCSV2_TRACE_INS="${a2_dir}"
export ARCSV2_TRACE_WINDOWS="${WINDOWS}"
# Same call the 1.8.1 genome run makes per chromosome: arcsv2 run --threads 8
# on the 8-core 32 GB job uses CallConfig(seed=204178949, engine=rust,
# threads=2) and /opt/arcsv2/ref_beds/GRCh38/gaps.bed. run calls call_sam
# in-process; this CLI builds that same config.
set +e
singularity exec -B /scratch \
  --env PYTHONPATH="${PYTHONPATH}" \
  --env ARCSV2_TRACE_INS="${a2_dir}" \
  --env ARCSV2_TRACE_WINDOWS="${WINDOWS}" \
  --env ARCSV2_TRACE_READS=1 \
  "${CALLER_SIF}" \
  arcsv2 call \
    -i "${bam}" \
    -R "${REF}" \
    -G "${A2_GAPS}" \
    -o "${a2_dir}" \
    --region "${chrom}" \
    --threads 2 \
    --seed 204178949 \
    --engine rust
a2_rc=$?
set -e

a2_got="${a2_dir}/arcsv_out.tab"
a2_base="${A2_ROOT}/${chrom}/arcsv_out.tab"
if [[ "${a2_rc}" -ne 0 || ! -f "${a2_got}" ]]; then
  a2_baseline=missing
  echo "arcsv2 call did not write ${a2_got} (exit ${a2_rc})" >&2
elif [[ ! -f "${a2_base}" ]]; then
  a2_baseline=missing
  echo "ARC-SV2 genome-run tab is missing: ${a2_base}" >&2
else
  echo "ARC-SV2 baseline ${a2_base}"
  md5sum "${a2_got}" "${a2_base}"
  if cmp -s "${a2_got}" "${a2_base}"; then
    a2_baseline=match
    echo "ARC-SV2 arcsv_out.tab matches the genome run"
  elif [[ "${EXPECT_A2_MISMATCH:-}" == 1 ]]; then
    a2_baseline=expected
    echo "ARC-SV2 arcsv_out.tab differs from the genome run; EXPECT_A2_MISMATCH=1 records this as expected"
    diff -u "${a2_base}" "${a2_got}" | head -n 60 >&2 || true
  else
    a2_baseline=mismatch
    echo "ARC-SV2 arcsv_out.tab differs from the genome run" >&2
    diff -u "${a2_base}" "${a2_got}" | head -n 60 >&2 || true
  fi
fi
printf '%s\n' "${a2_baseline}" > "${a2_dir}/baseline.status"
echo "ARC-SV2 baseline: ${a2_baseline} (exit ${a2_rc})"
printf 'orig\t%s\narcsv2\t%s\n' "${orig_baseline}" "${a2_baseline}" \
  > "${OUT}/compare/${chrom}/baseline.tsv"

set +e
singularity exec -B /scratch "${CALLER_SIF}" \
  python "${REPO}/scripts/diagnostics/compare_ins_trace.py" \
    "${orig_dir}" "${a2_dir}" \
    -o "${OUT}/compare/${chrom}/ins_trace.tsv" \
    --baseline "orig=${orig_baseline}" \
    --baseline "arcsv2=${a2_baseline}"
cmp_rc=$?
set -e
if [[ "${cmp_rc}" -ne 0 ]]; then
  echo "compare_ins_trace.py exited ${cmp_rc}" >&2
fi
set +e
singularity exec -B /scratch "${CALLER_SIF}" \
  python "${REPO}/scripts/diagnostics/compare_ins_reads.py" \
    "${orig_dir}" "${a2_dir}" \
    -o "${OUT}/compare/${chrom}"
reads_rc=$?
set -e
if [[ "${reads_rc}" -ne 0 ]]; then
  echo "compare_ins_reads.py exited ${reads_rc}" >&2
fi
a2_ok=0
if [[ "${a2_baseline}" == match ]]; then
  a2_ok=1
elif [[ "${EXPECT_A2_MISMATCH:-}" == 1 && "${a2_baseline}" == expected ]]; then
  a2_ok=1
fi
if [[ "${orig_baseline}" != match || "${a2_ok}" -ne 1 || "${cmp_rc}" -ne 0 || "${reads_rc}" -ne 0 ]]; then
  echo "trace ${chrom} finished with a baseline mismatch" >&2
  exit 1
fi
echo "trace ${chrom} done"
