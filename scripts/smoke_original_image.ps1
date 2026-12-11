# Smoke-check the unmodified original ARC-SV image. Does not push.
#   docker build -t arcsv-original:0.9.7 docker/original
#   .\scripts\smoke_original_image.ps1
$ErrorActionPreference = "Continue"
$Image = if ($env:ORIGINAL_IMAGE) { $env:ORIGINAL_IMAGE } else { "arcsv-original:0.9.7" }

docker image inspect $Image 2>$null | Out-Null
if ($LASTEXITCODE -ne 0) { throw "original image missing: $Image" }

Write-Host "=== size ==="
docker image ls $Image
docker image inspect --format "uncompressed_bytes {{.Size}}" $Image
if ($LASTEXITCODE -ne 0) { throw "docker image inspect failed" }

Write-Host "=== version ==="
$ver = docker run --rm --entrypoint arcsv $Image --version
if ($LASTEXITCODE -ne 0) { throw "arcsv --version failed" }
Write-Host $ver
if ($ver -notmatch "0.9.7") { throw "version is not 0.9.7: $ver" }

Write-Host "=== example ==="
docker run --rm --entrypoint bash $Image -lc "set -euo pipefail; rm -rf /tmp/example-out; arcsv call -i /opt/arcsv/example/input.bam -r 20:0-250000 -R /opt/arcsv/example/reference.fa -G /opt/arcsv/example/gaps.bed -o /tmp/example-out; diff -u /opt/arcsv/example/expected_output.tab /tmp/example-out/arcsv_out.tab"
if ($LASTEXITCODE -ne 0) { throw "upstream example diff failed" }
Write-Host "EXAMPLE OK"

Write-Host "=== arcsv-genome --help ==="
docker run --rm --entrypoint arcsv-genome $Image --help | Out-Null
if ($LASTEXITCODE -ne 0) { throw "arcsv-genome --help failed" }
Write-Host "arcsv-genome --help ok"
