#!/usr/bin/env bash
# Smoke-check the unmodified original ARC-SV image. Does not push.
#   docker build -t arcsv-original:0.9.7 docker/original
#   bash scripts/smoke_original_image.sh
#   EXPECT_VERSION=0.9.6 bash scripts/smoke_original_image.sh
export MSYS_NO_PATHCONV=1
set -euo pipefail

EXPECT_VERSION="${EXPECT_VERSION:-0.9.7}"
IMAGE="${ORIGINAL_IMAGE:-arcsv-original:${EXPECT_VERSION}}"

docker image inspect "$IMAGE" >/dev/null
echo "=== size ==="
docker image ls "$IMAGE"
docker image inspect --format 'uncompressed_bytes {{.Size}}' "$IMAGE"

echo "=== version ==="
ver=$(docker run --rm --entrypoint arcsv "$IMAGE" --version)
printf '%s\n' "$ver"
printf '%s\n' "$ver" | grep -F -q "$EXPECT_VERSION"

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

echo "=== large header ==="
docker run --rm --entrypoint bash "$IMAGE" -lc '
set -euo pipefail
ex=/opt/arcsv/example
{
  printf ">chr1\nA\n"
  n=1
  while [ "$n" -le 4000 ]; do
    printf ">fake%s\nN\n" "$n"
    n=$((n + 1))
  done
} > /tmp/big.fa
samtools faidx /tmp/big.fa
samtools view -H "$ex/input.bam" > /tmp/ex.hdr
awk -v drop=@SQ "\$1 != drop" /tmp/ex.hdr > /tmp/big.sam
{
  cat /tmp/big.sam
  printf "@SQ\tSN:chr1\tLN:1\n"
  n=1
  while [ "$n" -le 4000 ]; do
    printf "@SQ\tSN:fake%s\tLN:1\n" "$n"
    n=$((n + 1))
  done
  printf "r1\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\t*\n"
} > /tmp/big.body
mv /tmp/big.body /tmp/big.sam
samtools view -C -T /tmp/big.fa -o /tmp/big.cram /tmp/big.sam
rm -rf /tmp/big-out
arcsv-genome -i /tmp/big.cram -R /tmp/big.fa -G "$ex/gaps.bed" -o /tmp/big-out --chroms chr1 --check-only
'
echo "LARGE HEADER OK"
