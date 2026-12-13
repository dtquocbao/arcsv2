# Smoke-check the unmodified original ARC-SV image. Does not push.
#   docker build -t arcsv-original:0.9.7 docker/original
#   .\scripts\smoke_original_image.ps1
#   $env:EXPECT_VERSION = "0.9.6"; .\scripts\smoke_original_image.ps1
$ErrorActionPreference = "Continue"
$Expect = if ($env:EXPECT_VERSION) { $env:EXPECT_VERSION } else { "0.9.7" }
$Image = if ($env:ORIGINAL_IMAGE) { $env:ORIGINAL_IMAGE } else { "arcsv-original:$Expect" }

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
if ($ver -notmatch [regex]::Escape($Expect)) { throw "version is not ${Expect}: $ver" }

Write-Host "=== example ==="
docker run --rm --entrypoint bash $Image -lc "set -euo pipefail; rm -rf /tmp/example-out; arcsv call -i /opt/arcsv/example/input.bam -r 20:0-250000 -R /opt/arcsv/example/reference.fa -G /opt/arcsv/example/gaps.bed -o /tmp/example-out; diff -u /opt/arcsv/example/expected_output.tab /tmp/example-out/arcsv_out.tab"
if ($LASTEXITCODE -ne 0) { throw "upstream example diff failed for $Expect; output is not that release's expected_output.tab" }
Write-Host "EXAMPLE OK"

Write-Host "=== arcsv-genome --help ==="
docker run --rm --entrypoint arcsv-genome $Image --help | Out-Null
if ($LASTEXITCODE -ne 0) { throw "arcsv-genome --help failed" }
Write-Host "arcsv-genome --help ok"

Write-Host "=== large header ==="
# No double quotes in this script: PowerShell strips them before docker.exe.
docker run --rm --entrypoint bash $Image -lc @'
set -euo pipefail
ex=/opt/arcsv/example
{
  printf '>chr1\nA\n'
  n=1
  while [ $n -le 4000 ]; do
    printf '>fake%s\nN\n' $n
    n=$((n + 1))
  done
} > /tmp/big.fa
samtools faidx /tmp/big.fa
samtools view -H $ex/input.bam > /tmp/ex.hdr
awk -v drop=@SQ '$1 != drop' /tmp/ex.hdr > /tmp/big.sam
{
  cat /tmp/big.sam
  printf '@SQ\tSN:chr1\tLN:1\n'
  n=1
  while [ $n -le 4000 ]; do
    printf '@SQ\tSN:fake%s\tLN:1\n' $n
    n=$((n + 1))
  done
  printf 'r1\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\t*\n'
} > /tmp/big.body
mv /tmp/big.body /tmp/big.sam
samtools view -C -T /tmp/big.fa -o /tmp/big.cram /tmp/big.sam
rm -rf /tmp/big-out
arcsv-genome -i /tmp/big.cram -R /tmp/big.fa -G $ex/gaps.bed -o /tmp/big-out --chroms chr1 --check-only
'@
if ($LASTEXITCODE -eq 13 -or $LASTEXITCODE -eq 141) {
    throw "large-header check died with exit $LASTEXITCODE"
}
if ($LASTEXITCODE -ne 0) { throw "large-header check failed: $LASTEXITCODE" }
Write-Host "LARGE HEADER OK"
