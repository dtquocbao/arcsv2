#!/usr/bin/env bash
# Smoke-check the unmodified original ARC-SV image. Does not push.
#   docker build -t arcsv-original:0.9.7 docker/original
#   bash scripts/smoke_original_image.sh
export MSYS_NO_PATHCONV=1
set -euo pipefail

IMAGE="${ORIGINAL_IMAGE:-arcsv-original:0.9.7}"

docker image inspect "$IMAGE" >/dev/null
echo "=== size ==="
docker image ls "$IMAGE"
docker image inspect --format 'uncompressed_bytes {{.Size}}' "$IMAGE"

echo "=== version ==="
ver=$(docker run --rm --entrypoint arcsv "$IMAGE" --version)
printf '%s\n' "$ver"
printf '%s\n' "$ver" | grep -q 0.9.7

echo "=== example ==="
docker run --rm --entrypoint bash "$IMAGE" -lc '
  set -euo pipefail
  rm -rf /tmp/example-out
  arcsv call -i /opt/arcsv/example/input.bam -r 20:0-250000 \
    -R /opt/arcsv/example/reference.fa -G /opt/arcsv/example/gaps.bed \
    -o /tmp/example-out
  diff -u /opt/arcsv/example/expected_output.tab /tmp/example-out/arcsv_out.tab
'
echo "EXAMPLE OK"

echo "=== arcsv-genome --help ==="
docker run --rm --entrypoint arcsv-genome "$IMAGE" --help >/dev/null
echo "arcsv-genome --help ok"
