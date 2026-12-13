#!/usr/bin/env bash
# Trace insertion candidates with original ARC-SV 0.9.7.
# The SIF is not modified: the installed package is copied to a work directory,
# trace.patch is applied there, and that copy is put first on PYTHONPATH.
#
# Usage: run_orig_trace.sh CHROM BAM OUTDIR
#   ARCSV_ORIGINAL_SIF   default $SCRATCH/arcsv2/sif/arcsv-original_0.9.7.sif
#   ARCSV_REAL           default /opt/arcsv/.venv/bin/arcsv (inside the SIF)
#   ARCSV_REF            host reference FASTA
#   ARCSV_GAPS           host gap BED. Unset: /opt/arcsv/resources/hg38_gap.bed
#                        inside the SIF (ARCSV_GAPS_HG38). That path is not
#                        checked with -f on the host.
#   ARCSV_ORIG_TAB       baseline arcsv_out.tab
#   ARCSV_TRACE_WINDOWS  default: the six HG00733 windows
#   ARCSV_TRACE_READS    set (any non-empty value) to also write reads.tsv
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "Usage: run_orig_trace.sh CHROM BAM OUTDIR" >&2
  exit 2
fi

chrom=$1
bam=$2
outdir=$3

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=${ARCSV2_REPO:-$(cd "${HERE}/../../.." && pwd)}
SCRATCH=${SCRATCH:-/scratch/user/dtquocbao}
SIF=${ARCSV_ORIGINAL_SIF:-${SCRATCH}/arcsv2/sif/arcsv-original_0.9.7.sif}
ARCSV_REAL=${ARCSV_REAL:-/opt/arcsv/.venv/bin/arcsv}
PY="$(dirname "${ARCSV_REAL}")/python"
REF=${ARCSV_REF:-${SCRATCH}/arcsv2/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa}
GAPS_IS_OVERRIDE=0
if [[ -n "${ARCSV_GAPS:-}" ]]; then
  GAPS=${ARCSV_GAPS}
  GAPS_IS_OVERRIDE=1
else
  GAPS=/opt/arcsv/resources/hg38_gap.bed
fi
BASELINE=${ARCSV_ORIG_TAB:-${SCRATCH}/arcsv2/data/orig_HG00733/arcsv_${chrom}/arcsv_out.tab}
WINDOWS=${ARCSV_TRACE_WINDOWS:-chr13:60838205-60938205,chr6:24633767-24733767,chr22:48979650-49079650,chr2:26664468-26764468,chr20:63391144-63491144,chr20:63185396-63285396}
PATCH="${HERE}/trace.patch"
work=${ARCSV_TRACE_WORK:-${outdir}/.arcsv_trace_copy}

for path in "${SIF}" "${bam}" "${REF}" "${PATCH}"; do
  if [[ ! -f "${path}" ]]; then
    echo "missing ${path}" >&2
    exit 1
  fi
done
if [[ "${GAPS_IS_OVERRIDE}" -eq 1 && ! -f "${GAPS}" ]]; then
  echo "missing ${GAPS}" >&2
  exit 1
fi
echo "gaps ${GAPS}"

mkdir -p "${outdir}"
rm -f "${outdir}/bp.tsv" "${outdir}/ins_test.tsv" "${outdir}/locus.tsv" "${outdir}/reads.tsv"
rm -rf "${work}"
mkdir -p "${work}"

echo "copying arcsv out of ${SIF} (image is not modified)"
singularity exec \
  --env TRACE_DEST=/trace_work \
  -B "${work}:/trace_work:rw" \
  -B "${HERE}:/trace_src:ro" \
  -B /scratch \
  "${SIF}" \
  "${PY}" /trace_src/copy_package.py

if [[ ! -f "${work}/arcsv/sv_inference.py" ]]; then
  echo "package copy did not produce ${work}/arcsv/sv_inference.py" >&2
  exit 1
fi

echo "applying ${PATCH}"
if command -v git >/dev/null 2>&1; then
  git -C "${work}" apply --whitespace=nowarn "${PATCH}"
elif command -v patch >/dev/null 2>&1; then
  patch -d "${work}" -p1 --forward --batch < "${PATCH}"
else
  echo "need git or patch on the host to apply trace.patch" >&2
  exit 1
fi

echo "compiling patched Python"
compile_args=()
while IFS= read -r rel; do
  [[ -z "${rel}" ]] && continue
  target="${work}/${rel}"
  if [[ ! -f "${target}" ]]; then
    echo "patched file is missing: ${target}" >&2
    exit 1
  fi
  compile_args+=("/trace_work/${rel}")
done < <(grep -E '^\+\+\+ b/.*\.py$' "${PATCH}" | sed 's|^+++ b/||')
if [[ ${#compile_args[@]} -eq 0 ]]; then
  echo "trace.patch lists no Python files to compile" >&2
  exit 1
fi
if ! singularity exec \
  -B "${work}:/trace_work:rw" \
  -B /scratch \
  "${SIF}" \
  "${PY}" -m py_compile "${compile_args[@]}"
then
  echo "patched file failed to compile after applying ${PATCH}" >&2
  echo "trace.patch applied, but the result is not valid Python" >&2
  exit 1
fi
find "${work}" -type d -name __pycache__ -prune -exec rm -rf {} +

grep -q "_InsTrace" "${work}/arcsv/sv_inference.py"
grep -q "_trace_softclips" "${work}/arcsv/breakpoint_merge.py"

echo "arcsv call ${chrom}"
singularity exec \
  --env PYTHONPATH=/trace_work \
  --env ARCSV_TRACE_INS="${outdir}" \
  --env ARCSV_TRACE_WINDOWS="${WINDOWS}" \
  --env ARCSV_TRACE_READS="${ARCSV_TRACE_READS:-}" \
  -B "${work}:/trace_work:ro" \
  -B /scratch \
  "${SIF}" \
  "${ARCSV_REAL}" call \
    -i "${bam}" \
    -r "${chrom}" \
    -R "${REF}" \
    -G "${GAPS}" \
    -o "${outdir}" \
    --overwrite

got="${outdir}/arcsv_out.tab"
status="${outdir}/baseline.status"
if [[ ! -f "${got}" ]]; then
  printf '%s\n' missing > "${status}"
  echo "arcsv call did not write ${got}" >&2
  exit 1
fi
if [[ ! -f "${BASELINE}" ]]; then
  printf '%s\n' missing > "${status}"
  echo "baseline tab is missing: ${BASELINE}" >&2
  exit 1
fi
echo "baseline ${BASELINE}"
md5sum "${got}" "${BASELINE}"
if cmp -s "${got}" "${BASELINE}"; then
  printf '%s\n' match > "${status}"
  echo "arcsv_out.tab matches the genome run"
  exit 0
fi
printf '%s\n' mismatch > "${status}"
echo "patched arcsv_out.tab differs from the genome run" >&2
diff -u "${BASELINE}" "${got}" | head -n 60 >&2 || true
exit 1
