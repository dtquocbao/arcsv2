#!/usr/bin/env bash
# Smoke-check the caller image. Does not push.
#   docker build -f Dockerfile.caller -t arcsv2-caller:dev .
#   bash scripts/smoke_caller_image.sh
set -euo pipefail
# Git bash rewrites arguments that start with / into Windows paths. Docker
# needs the container path (/data, /work) left alone.
export MSYS_NO_PATHCONV=1

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CALLER_IMAGE="${CALLER_IMAGE:-arcsv2-caller:dev}"
PARITY_IMAGE="${PARITY_IMAGE:-}"
DEMO="$ROOT/python/arcsv2/dashboard/demo/example_bam"

if ! docker image inspect "$CALLER_IMAGE" >/dev/null 2>&1; then
  echo "caller image missing: $CALLER_IMAGE" >&2
  exit 1
fi

echo "=== size ==="
docker image ls "$CALLER_IMAGE"
docker image inspect --format 'uncompressed_bytes {{.Size}}' "$CALLER_IMAGE"

echo "=== version ==="
docker run --rm "$CALLER_IMAGE" --version

echo "=== imports ==="
docker run --rm --entrypoint python "$CALLER_IMAGE" -c 'import arcsv2_native, pysam; print("native+pysam ok")'
if docker run --rm --entrypoint python "$CALLER_IMAGE" -c 'import sklearn' >/dev/null 2>&1; then
  echo "sklearn must not be installed" >&2
  exit 1
fi
echo "sklearn absent"

echo "=== demo run ==="
if [[ ! -f "$DEMO/ref.fa" ]]; then
  echo "SKIP demo run: $DEMO/ref.fa is not in the repo (example.bam and ref.fa.fai are). Wall time: not run."
else
  out="$ROOT/work/smoke-caller"
  rm -rf "$out"
  mkdir -p "$out"
  start=$(date +%s)
  docker run --rm -v "$DEMO:/data:ro" -v "$out:/work" "$CALLER_IMAGE" \
    run -i /data/example.bam -R /data/ref.fa -o /work --threads 2 --jobs 1 --chroms chrSim
  end=$(date +%s)
  echo "demo wall time: $((end - start))s"
  merged=$(find "$out" -name merged.tab -print -quit)
  vcf=$(find "$out" -name '*.arcsv2.vcf.gz' -print -quit)
  if [[ -z "$merged" || -z "$vcf" ]]; then
    echo "demo run did not write merged.tab and a sample VCF" >&2
    exit 1
  fi
  docker run --rm -v "$out:/work" --entrypoint bgzip "$CALLER_IMAGE" -t "/work/${vcf#"$out"/}"
  docker run --rm -v "$out:/work" --entrypoint python "$CALLER_IMAGE" -c \
    "import pysam; pysam.VariantFile('/work/${vcf#"$out"/}'); print('vcf open ok')"
fi

echo "=== call parity ==="
if [[ -z "$PARITY_IMAGE" ]]; then
  if docker image inspect arcsv2:ml0 >/dev/null 2>&1; then
    PARITY_IMAGE=arcsv2:ml0
  elif docker image inspect arcsv2:dev >/dev/null 2>&1; then
    PARITY_IMAGE=arcsv2:dev
  fi
fi
PARITY_BAM="${PARITY_BAM:-}"
PARITY_REF="${PARITY_REF:-}"
PARITY_GAPS="${PARITY_GAPS:-}"
PARITY_REGION="${PARITY_REGION:-}"
if [[ -z "$PARITY_IMAGE" || -z "$PARITY_BAM" || -z "$PARITY_REF" || -z "$PARITY_GAPS" || -z "$PARITY_REGION" ]]; then
  echo "SKIP call parity: need PARITY_IMAGE (arcsv2:ml0 or arcsv2:dev), PARITY_BAM, PARITY_REF, PARITY_GAPS, and PARITY_REGION. No golden BAM is under tests/."
else
  work="$ROOT/work/smoke-parity"
  rm -rf "$work"
  mkdir -p "$work/full" "$work/caller"
  docker run --rm \
    -v "$(dirname "$PARITY_BAM"):/in:ro" \
    -v "$(dirname "$PARITY_REF"):/ref:ro" \
    -v "$(dirname "$PARITY_GAPS"):/gaps:ro" \
    -v "$work/full:/out" \
    --entrypoint arcsv2 "$PARITY_IMAGE" call \
    -i "/in/$(basename "$PARITY_BAM")" \
    -R "/ref/$(basename "$PARITY_REF")" \
    -G "/gaps/$(basename "$PARITY_GAPS")" \
    --region "$PARITY_REGION" \
    -o /out/arcsv_out.tab
  docker run --rm \
    -v "$(dirname "$PARITY_BAM"):/in:ro" \
    -v "$(dirname "$PARITY_REF"):/ref:ro" \
    -v "$(dirname "$PARITY_GAPS"):/gaps:ro" \
    -v "$work/caller:/out" \
    "$CALLER_IMAGE" call \
    -i "/in/$(basename "$PARITY_BAM")" \
    -R "/ref/$(basename "$PARITY_REF")" \
    -G "/gaps/$(basename "$PARITY_GAPS")" \
    --region "$PARITY_REGION" \
    -o /out/arcsv_out.tab
  full_md5=$(docker run --rm -v "$work:/work" --entrypoint md5sum "$CALLER_IMAGE" /work/full/arcsv_out.tab | awk '{print $1}')
  caller_md5=$(docker run --rm -v "$work:/work" --entrypoint md5sum "$CALLER_IMAGE" /work/caller/arcsv_out.tab | awk '{print $1}')
  echo "full $full_md5"
  echo "caller $caller_md5"
  if [[ "$full_md5" != "$caller_md5" ]]; then
    echo "arcsv_out.tab md5 differs" >&2
    exit 1
  fi
fi

echo "smoke finished"
