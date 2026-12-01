#!/bin/bash
# Profile `arcsv2 call` on one chromosome with cProfile, to find the hot spots
# inside the genotype stage (the biggest remaining stage after load_convert).
#
# Runs with --threads 1 so genotype stays in-process and cProfile sees it
# (with more threads the loci run in worker processes the profiler misses).
# Uses the BAMs fetched by bench_call_threads.sh (HG03195 chr20 / chr1).
#
#   cd $SCRATCH/arcsv2/repo
#   bash scripts/hpc/profile_call.sh [chr20|chr1]        # submit (default chr20)
#   bash scripts/hpc/profile_call.sh --report [chr20|chr1]
#
# Env: ARCSV2_SIF (default 1.7.3), PROF_PYTHONPATH (run repo Python over the
# image's native module, like BENCH_PYTHONPATH), PROF_TAG (output subdir).
# Cost: chr20 about 15 min on 1 core (~0.3 SU); chr1 about 70 min (~1.2 SU).

set -euo pipefail
ROOT="${SCRATCH}/arcsv2"
BENCH="${ROOT}/bench/call_threads"
SIF="${ARCSV2_SIF:-${ROOT}/sif/arcsv2_1.7.3.sif}"
REF="${ROOT}/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa"
GAPS="${ROOT}/ref/gaps.bed"
ACCOUNT="132702112504"
SAMPLE="HG03195"
TAG="${PROF_TAG:-prof}"
OUT="${ROOT}/bench/profile/${TAG}"
PYENV=""
[[ -n "${PROF_PYTHONPATH:-}" ]] && PYENV="env PYTHONPATH=${PROF_PYTHONPATH}"

report() {
  local chrom="$1" 
  local prof="${OUT}/${chrom}.prof"
  [[ -s "${prof}" ]] || { echo "no profile yet: ${prof}" >&2; exit 1; }
  singularity exec -B /scratch "${SIF}" python - "${prof}" <<'PY' | tee "${OUT}/${chrom}.prof.txt"
import pstats, sys
p = pstats.Stats(sys.argv[1])
p.strip_dirs()
print("=== top 30 by own time (tottime) ===")
p.sort_stats("tottime").print_stats(30)
print("=== top 30 by cumulative time ===")
p.sort_stats("cumulative").print_stats(30)
print("=== callers of the top 8 own-time functions ===")
p.sort_stats("tottime").print_callers(8)
PY
  echo
  echo "stage_times: $(tr -d '\n ' < "${OUT}/${chrom}/stage_times.json" 2>/dev/null)"
  echo "saved: ${OUT}/${chrom}.prof.txt"
}

if [[ "${1:-}" == "--report" ]]; then
  report "${2:-chr20}"
  exit 0
fi

CHROM="${1:-chr20}"
BAM="${BENCH}/bam/${SAMPLE}.${CHROM}.bam"
[[ -s "${BAM}.bai" ]] || { echo "missing ${BAM}.bai (run bench_call_threads.sh first)" >&2; exit 1; }
mkdir -p "${OUT}/${CHROM}" "${OUT}/logs"
J=$(/usr/bin/sbatch --parsable -J "prof-${CHROM}" -A "${ACCOUNT}" -p medium \
  -N 1 -n 1 -c 1 --mem=16G -t 04:00:00 -o "${OUT}/logs/${CHROM}-%j.out" --wrap "
/usr/bin/time -v -o ${OUT}/${CHROM}.time \
  singularity exec -B /scratch ${SIF} ${PYENV} python -m cProfile -o ${OUT}/${CHROM}.prof \
  -m arcsv2 call -i ${BAM} -R ${REF} -G ${GAPS} -o ${OUT}/${CHROM} --region ${CHROM} --threads 1 --engine rust
")
echo "profile job ${J} (${CHROM}, 1 core) -> ${OUT}"
echo "when done: bash scripts/hpc/profile_call.sh --report ${CHROM}"
