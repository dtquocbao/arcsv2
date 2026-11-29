#!/bin/bash
# Thread-scaling benchmark for `arcsv2 call` on Grace.
#
# The ML2 baseline showed every call job ran on 1 allocated CPU even though the
# workflow passes --threads 4 (threads were not turned into --cpus-per-task).
# This measures whether call actually gets faster with real cores before the
# workflow resources are changed.
#
# One sample, chr20 and chr1, at 1 / 2 / 4 / 8 cores. Each thread count is its
# own job with exactly that many cores and 16 GB (chr1 peaked at 10 GB), so the
# SU per run is billed fairly. Outputs per thread count are compared by md5.
#
#   cd $SCRATCH/arcsv2/repo && bash scripts/hpc/bench_call_threads.sh [SAMPLE]
#   ...when done:
#   bash scripts/hpc/bench_call_threads.sh --summary
#
# Cost: roughly 15-25 SU in total.

set -euo pipefail
ROOT="${SCRATCH}/arcsv2"
BENCH="${ROOT}/bench/call_threads"
SIF="${ARCSV2_SIF:-${ROOT}/sif/arcsv2_1.6.1.sif}"
REF="${ROOT}/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa"
GAPS="${ROOT}/ref/gaps.bed"
ACCOUNT="132702112504"
CHROMS="chr20 chr1"
THREADS="${BENCH_THREADS:-1 2 4 8}"
# BENCH_TAG keeps a new run's outputs apart from the baseline (out/ -> out_<tag>/).
# BENCH_PYTHONPATH runs the repo's Python over the image's native module
# (Python-only changes, no image rebuild). ARCSV2_SIF picks another image.
TAG="${BENCH_TAG:-}"
OUTDIR="${BENCH}/out${TAG:+_${TAG}}"
PYENV=""
[[ -n "${BENCH_PYTHONPATH:-}" ]] && PYENV="env PYTHONPATH=${BENCH_PYTHONPATH}"
# md5 (first 12) of the baseline outputs, HG03195, image 1.6.1 (2026-11-29).
declare -A BASE_MD5=([chr20]=32c7967f3bbf [chr1]=08083814ec74)

if [[ "${1:-}" == "--summary" ]]; then
  echo "outputs: ${OUTDIR}"
  printf "%-6s %-7s %10s %10s %8s  %-12s %s\n" chrom threads wall_s maxrss_gb speedup md5 vs_baseline
  for chrom in ${CHROMS}; do
    base=""
    for t in ${THREADS}; do
      log="${OUTDIR}/t${t}/${chrom}.time"
      tab="${OUTDIR}/t${t}/${chrom}/arcsv_out.tab"
      if [[ ! -s "${log}" ]]; then
        printf "%-6s %-7s %10s\n" "${chrom}" "${t}" "missing"
        continue
      fi
      wall=$(awk -F': ' '/Elapsed \(wall clock\)/{print $2}' "${log}" |
        awk -F: '{ if (NF==3) print $1*3600+$2*60+$3; else print $1*60+$2 }')
      rss=$(awk -F': ' '/Maximum resident/{printf "%.2f", $2/1024/1024}' "${log}")
      [[ -z "${base}" ]] && base="${wall}"
      speed=$(awk -v b="${base}" -v w="${wall}" 'BEGIN{ printf "%.2f", b/w }')
      md5=$( [[ -s "${tab}" ]] && md5sum "${tab}" | cut -c1-12 || echo "no-tab")
      same=$([[ "${md5}" == "${BASE_MD5[$chrom]:-}" ]] && echo "identical" || echo "DIFFERENT")
      printf "%-6s %-7s %10.0f %10s %8s  %-12s %s\n" "${chrom}" "${t}" "${wall}" "${rss}" "${speed}x" "${md5}" "${same}"
    done
  done
  echo
  echo "stage seconds (stage_times.json, when the code writes it):"
  for chrom in ${CHROMS}; do
    for t in ${THREADS}; do
      js="${OUTDIR}/t${t}/${chrom}/stage_times.json"
      [[ -s "${js}" ]] && echo "  ${chrom} t${t}: $(tr -d '\n ' < "${js}" | cut -c1-200)"
    done
  done
  exit 0
fi

SAMPLE="${1:-HG03195}"
CRAM=$(grep -hv '^#' "${ROOT}"/repo/workflows/config/samples.ml2.*.tsv |
  awk -F'\t' -v s="${SAMPLE}" '$1=="sample"{for(i=1;i<=NF;i++) if($i=="cram_url") c=i; next} c && $1==s && !done{print $c; done=1}' || true)
if [[ -z "${CRAM}" ]]; then
  echo "no cram_url for ${SAMPLE} in samples.ml2.*.tsv" >&2
  exit 1
fi
mkdir -p "${BENCH}/bam" "${OUTDIR}" "${BENCH}/logs"
echo "sample ${SAMPLE}"
echo "cram   ${CRAM}"

DEP=""
if ls "${BENCH}"/bam/"${SAMPLE}".chr1.bam.bai >/dev/null 2>&1 && ls "${BENCH}"/bam/"${SAMPLE}".chr20.bam.bai >/dev/null 2>&1; then
  echo "BAMs already fetched; skipping fetch"
  FETCH=""
else
FETCH=$(/usr/bin/sbatch --parsable -J bench-fetch -A "${ACCOUNT}" -p short -N 1 -n 1 -c 2 --mem=8G -t 02:00:00 \
  -o "${BENCH}/logs/fetch-%j.out" --wrap "
module load WebProxy
for chrom in ${CHROMS}; do
  bam=${BENCH}/bam/${SAMPLE}.\${chrom}.bam
  [[ -s \${bam}.bai ]] && continue
  singularity exec -B /scratch ${SIF} bash -c \"samtools view -u -T ${REF} ${CRAM} \${chrom} | samtools sort -@2 -o \${bam} && samtools index \${bam}\"
done
ls -la ${BENCH}/bam")
echo "fetch job ${FETCH}"
DEP="--dependency=afterok:${FETCH}"
fi

for t in ${THREADS}; do
  J=$(/usr/bin/sbatch --parsable ${DEP} -J "bench${TAG:+-${TAG}}-t${t}" -A "${ACCOUNT}" -p medium \
    -N 1 -n 1 -c "${t}" --mem=16G -t 08:00:00 -o "${BENCH}/logs/${TAG:+${TAG}-}t${t}-%j.out" --wrap "
for chrom in ${CHROMS}; do
  out=${OUTDIR}/t${t}/\${chrom}
  mkdir -p \${out}
  /usr/bin/time -v -o ${OUTDIR}/t${t}/\${chrom}.time \
    singularity exec -B /scratch ${SIF} ${PYENV} arcsv2 call -i ${BENCH}/bam/${SAMPLE}.\${chrom}.bam \
    -R ${REF} -G ${GAPS} -o \${out} --region \${chrom} --threads ${t} --engine rust
done")
  echo "threads ${t}: job ${J}"
done
echo
echo "When all bench jobs finish: BENCH_TAG=${TAG} bash scripts/hpc/bench_call_threads.sh --summary"
