#!/bin/bash
#SBATCH --job-name=arcsv2-regions-110
#SBATCH --account=132702112504
#SBATCH --partition=medium
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=30
#SBATCH --mem=180G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#
# HG00733, one Grace node, caller image arcsv2-caller:1.10.0-rc1.
# Default regions are Dr. Bo's lab list. Each task gets one core.
# 1.9.0 on 8 cores was 46 min and about 3.5 CPU-hours.
#
# Submit with /usr/bin/sbatch, not /sw/local/bin/sbatch:
#   cd $SCRATCH/arcsv2/repo
#   /usr/bin/sbatch -N 1 -n 1 --cpus-per-task=30 --mem=180G \
#     --account=132702112504 scripts/hpc/regions_parallel_hg00733.sbatch
#
# (a) chr1, chr2, and chr8 region tabs must match arcsv2 call --region.
# (b) merged.tab against the 1.9.0 whole-chromosome table (BASELINE).
# (c) wall clock is this job; per-region peak RSS is in run_summary.json.
# Clinical ml-predict is not in this image. The command is in
# docs/tasks/REGIONS_PARALLEL_RESULTS.md.

set -euo pipefail

SCRATCH=${SCRATCH:-/scratch/user/dtquocbao}
REPO=${ARCSV2_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}
if [[ ! -f "${REPO}/scripts/compare_region_calls.py" ]]; then
  REPO=${SCRATCH}/arcsv2/repo
fi
SIF=${ARCSV2_SIF:-${SCRATCH}/arcsv2/sif/arcsv2-caller_1.10.0-rc1.sif}
REF=${ARCSV_REF:-${SCRATCH}/arcsv2/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa}
CRAM=${ARCSV_CRAM:-${SCRATCH}/arcsv2/data/samples/HG00733/HG00733.final.cram}
GAPS=${ARCSV2_GAPS:-/opt/arcsv2/ref_beds/GRCh38/gaps.bed}
BASELINE=${ARCSV2_BASELINE:-${SCRATCH}/arcsv2/data/caller_HG00733_rc3/HG00733/merged.tab}
OUT=${ARCSV2_OUT:-${SCRATCH}/arcsv2/data/caller_HG00733_regions_110}
REGIONS=${ARCSV2_REGIONS:-${REPO}/python/arcsv2/data/regions_grch38_drbo.txt}

for path in "${SIF}" "${REF}" "${CRAM}" "${REGIONS}"; do
  if [[ ! -f "${path}" ]]; then
    echo "missing ${path}" >&2
    exit 1
  fi
done

mkdir -p "${OUT}/call_region"
echo "start $(date -Is)"

singularity exec -B /scratch "${SIF}" \
  arcsv2 run \
    -i "${CRAM}" \
    -R "${REF}" \
    -o "${OUT}" \
    --threads 30 \
    --threads-per-job 1 \
    --keep-work

SAMPLE="${OUT}/HG00733"
if [[ ! -f "${SAMPLE}/merged.tab" ]]; then
  echo "missing ${SAMPLE}/merged.tab" >&2
  exit 1
fi

compare_one() {
  local chrom="$1"
  local region="$2"
  local span="$3"
  local bam="${OUT}/_work/${chrom}.bam"
  local call_dir="${OUT}/call_region/${chrom}"
  local got="${SAMPLE}/${chrom}/${span}/arcsv_out.tab"
  if [[ ! -f "${bam}" ]]; then
    echo "missing extracted BAM ${bam}" >&2
    exit 1
  fi
  mkdir -p "${call_dir}"
  singularity exec -B /scratch "${SIF}" \
    arcsv2 call \
      -i "${bam}" \
      -R "${REF}" \
      -G "${GAPS}" \
      --region "${region}" \
      --threads 1 \
      -o "${call_dir}"
  if ! cmp -s "${got}" "${call_dir}/arcsv_out.tab"; then
    echo "region tab differs for ${chrom}" >&2
    exit 1
  fi
  echo "identical ${chrom} ${region}"
}

compare_one chr1 "chr1:0-122503247" "0-122503247"
compare_one chr2 "chr2:0-92188145" "0-92188145"
compare_one chr8 "chr8:0-44033744" "0-44033744"

if [[ ! -f "${BASELINE}" ]]; then
  echo "baseline not found (${BASELINE}); region tabs matched, merged comparison skipped" >&2
  exit 2
fi

singularity exec -B /scratch "${SIF}" \
  python "${REPO}/scripts/compare_region_calls.py" \
    --new "${SAMPLE}/merged.tab" \
    --baseline "${BASELINE}" \
    --regions "${REGIONS}" \
    --out "${OUT}/compare_190.tsv"

echo "run_summary ${SAMPLE}/run_summary.json"
echo "end $(date -Is)"
