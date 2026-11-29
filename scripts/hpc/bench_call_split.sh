#!/bin/bash
# Split-chromosome test for `arcsv2 call` on Grace.
#
# The thread benchmark showed that BAM load, library fit and the insertion test
# are single-threaded and dominate at 2+ cores. All three scale with region
# size, so calling a chromosome in two halves should cut wall time. The caller
# fits its library model per region and seeds its RNG per call, so the halves
# may not reproduce the full-chromosome calls exactly. This measures both.
#
# Reuses the BAMs and the 2-core full-chromosome outputs of bench_call_threads.sh.
# Each chromosome is split at the midpoint of its largest gap in gaps.bed (the
# centromere for chr1 and chr20). Each half is its own 2-core job.
#
#   cd $SCRATCH/arcsv2/repo && bash scripts/hpc/bench_call_split.sh
#   ...when done:
#   bash scripts/hpc/bench_call_split.sh --summary
#
# Cost: about 2-3 SU.

set -euo pipefail
ROOT="${SCRATCH}/arcsv2"
BENCH="${ROOT}/bench/call_threads"
SPLIT="${ROOT}/bench/call_split"
SIF="${ARCSV2_SIF:-${ROOT}/sif/arcsv2_1.6.1.sif}"
REF="${ROOT}/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa"
GAPS="${ROOT}/ref/gaps.bed"
ACCOUNT="132702112504"
SAMPLE="${SAMPLE:-HG03195}"
CHROMS="chr20 chr1"
THREADS=2

split_point() {
  # Midpoint (1-based) of the largest gap on this chromosome.
  awk -v c="$1" '$1==c { len=$3-$2; if (len>best) { best=len; mid=int(($2+$3)/2) } } END { print mid }' "${GAPS}"
}

chrom_len() {
  awk -v c="$1" '$1==c { print $2 }' "${REF}.fai"
}

if [[ "${1:-}" == "--summary" ]]; then
  for chrom in ${CHROMS}; do
    full="${BENCH}/out/t${THREADS}/${chrom}/arcsv_out.tab"
    left="${SPLIT}/out/${chrom}_left/arcsv_out.tab"
    right="${SPLIT}/out/${chrom}_right/arcsv_out.tab"
    echo "== ${chrom} (split at $(cat "${SPLIT}/out/${chrom}.split" 2>/dev/null))"
    for part in full left right; do
      case "${part}" in
        full) log="${BENCH}/out/t${THREADS}/${chrom}.time" ;;
        *) log="${SPLIT}/out/${chrom}_${part}.time" ;;
      esac
      [[ -s "${log}" ]] || { echo "  ${part}: missing"; continue; }
      wall=$(awk -F': ' '/Elapsed \(wall clock\)/{print $2}' "${log}" |
        awk -F: '{ if (NF==3) print $1*3600+$2*60+$3; else print $1*60+$2 }')
      rss=$(awk -F': ' '/Maximum resident/{printf "%.2f", $2/1024/1024}' "${log}")
      printf "  %-6s wall %6.0f s  maxrss %5s GB\n" "${part}" "${wall}" "${rss}"
    done
    if [[ -s "${full}" && -s "${left}" && -s "${right}" ]]; then
      tmp=$(mktemp -d)
      # Data rows only (skip header), whole line and first-3-column keys.
      tail -n +2 "${full}" | sort > "${tmp}/full"
      { tail -n +2 "${left}"; tail -n +2 "${right}"; } | sort > "${tmp}/split"
      cut -f1-3 "${tmp}/full" | sort > "${tmp}/full3"
      cut -f1-3 "${tmp}/split" | sort > "${tmp}/split3"
      echo "  header: $(head -1 "${full}" | cut -f1-6 | tr '\t' ' ')"
      echo "  calls: full $(wc -l < "${tmp}/full"), split $(wc -l < "${tmp}/split")"
      echo "  identical rows: $(comm -12 "${tmp}/full" "${tmp}/split" | wc -l)"
      echo "  same first 3 columns: $(comm -12 "${tmp}/full3" "${tmp}/split3" | wc -l)"
      echo "  only in full (first 3 cols): $(comm -23 "${tmp}/full3" "${tmp}/split3" | wc -l)"
      echo "  only in split (first 3 cols): $(comm -13 "${tmp}/full3" "${tmp}/split3" | wc -l)"
      rm -rf "${tmp}"
    fi
  done
  exit 0
fi

mkdir -p "${SPLIT}/out" "${SPLIT}/logs"
for chrom in ${CHROMS}; do
  bam="${BENCH}/bam/${SAMPLE}.${chrom}.bam"
  [[ -s "${bam}.bai" ]] || { echo "missing ${bam}; run bench_call_threads.sh first" >&2; exit 1; }
  mid=$(split_point "${chrom}")
  len=$(chrom_len "${chrom}")
  [[ -n "${mid}" && -n "${len}" ]] || { echo "no gap or length for ${chrom}" >&2; exit 1; }
  echo "${chrom}:1-${mid} | ${chrom}:$((mid + 1))-${len}" > "${SPLIT}/out/${chrom}.split"
  for part in left right; do
    if [[ "${part}" == left ]]; then region="${chrom}:1-${mid}"; else region="${chrom}:$((mid + 1))-${len}"; fi
    J=$(/usr/bin/sbatch --parsable -J "split-${chrom}-${part}" -A "${ACCOUNT}" -p medium \
      -N 1 -n 1 -c "${THREADS}" --mem=15G -t 04:00:00 -o "${SPLIT}/logs/${chrom}_${part}-%j.out" --wrap "
mkdir -p ${SPLIT}/out/${chrom}_${part}
/usr/bin/time -v -o ${SPLIT}/out/${chrom}_${part}.time \
  singularity exec -B /scratch ${SIF} arcsv2 call -i ${bam} -R ${REF} -G ${GAPS} \
  -o ${SPLIT}/out/${chrom}_${part} --region ${region} --threads ${THREADS} --engine rust")
    echo "${region}: job ${J}"
  done
done
echo
echo "When all split-* jobs finish: bash scripts/hpc/bench_call_split.sh --summary"
