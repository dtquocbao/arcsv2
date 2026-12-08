# Smoke-check the caller image. Does not push.
#   docker build -f Dockerfile.caller -t arcsv2-caller:dev .
#   .\scripts\smoke_caller_image.ps1
$ErrorActionPreference = "Continue"
$Root = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
$CallerImage = if ($env:CALLER_IMAGE) { $env:CALLER_IMAGE } else { "arcsv2-caller:dev" }
$Demo = Join-Path $Root "python\arcsv2\dashboard\demo\example_bam"

docker image inspect $CallerImage 2>$null | Out-Null
if ($LASTEXITCODE -ne 0) { throw "caller image missing: $CallerImage" }

Write-Host "=== size ==="
docker image ls $CallerImage
docker image inspect --format "uncompressed_bytes {{.Size}}" $CallerImage
if ($LASTEXITCODE -ne 0) { throw "docker image inspect failed" }

Write-Host "=== version ==="
docker run --rm $CallerImage --version
if ($LASTEXITCODE -ne 0) { throw "arcsv2 --version failed" }

Write-Host "=== imports ==="
docker run --rm --entrypoint python $CallerImage -c "import arcsv2_native, pysam; print('native+pysam ok')"
if ($LASTEXITCODE -ne 0) { throw "native or pysam import failed" }
docker run --rm --entrypoint python $CallerImage -c "import sklearn" 2>$null | Out-Null
if ($LASTEXITCODE -eq 0) { throw "sklearn must not be installed" }
Write-Host "sklearn absent"

Write-Host "=== demo run ==="
$Ref = Join-Path $Demo "ref.fa"
if (-not (Test-Path $Ref)) {
    Write-Host "SKIP demo run: $Ref is not in the repo (example.bam and ref.fa.fai are). Wall time: not run."
} else {
    $Out = Join-Path $Root "work\smoke-caller"
    if (Test-Path $Out) { Remove-Item -Recurse -Force $Out }
    New-Item -ItemType Directory -Path $Out | Out-Null
    $Start = Get-Date
    docker run --rm -v "${Demo}:/data:ro" -v "${Out}:/work" $CallerImage run -i /data/example.bam -R /data/ref.fa -o /work --threads 2 --jobs 1 --chroms chrSim
    if ($LASTEXITCODE -ne 0) { throw "demo run failed" }
    $Seconds = [int]((Get-Date) - $Start).TotalSeconds
    Write-Host "demo wall time: ${Seconds}s"
    $Merged = Get-ChildItem -Recurse -Filter merged.tab $Out | Select-Object -First 1
    $Vcf = Get-ChildItem -Recurse -Filter *.arcsv2.vcf.gz $Out | Select-Object -First 1
    if (-not $Merged -or -not $Vcf) { throw "demo run did not write merged.tab and a sample VCF" }
    $Rel = $Vcf.FullName.Substring($Out.Length).TrimStart('\').Replace('\', '/')
    docker run --rm -v "${Out}:/work" --entrypoint bgzip $CallerImage -t "/work/$Rel"
    if ($LASTEXITCODE -ne 0) { throw "bgzip -t failed" }
    docker run --rm -v "${Out}:/work" --entrypoint python $CallerImage -c "import pysam; pysam.VariantFile('/work/$Rel'); print('vcf open ok')"
    if ($LASTEXITCODE -ne 0) { throw "pysam open failed" }
}

Write-Host "=== call parity ==="
$ParityImage = $env:PARITY_IMAGE
if (-not $ParityImage) {
    docker image inspect arcsv2:ml0 2>$null | Out-Null
    if ($LASTEXITCODE -eq 0) { $ParityImage = "arcsv2:ml0" }
    else {
        docker image inspect arcsv2:dev 2>$null | Out-Null
        if ($LASTEXITCODE -eq 0) { $ParityImage = "arcsv2:dev" }
    }
}
if (-not $ParityImage -or -not $env:PARITY_BAM -or -not $env:PARITY_REF -or -not $env:PARITY_GAPS -or -not $env:PARITY_REGION) {
    Write-Host "SKIP call parity: need PARITY_IMAGE (arcsv2:ml0 or arcsv2:dev), PARITY_BAM, PARITY_REF, PARITY_GAPS, and PARITY_REGION. No golden BAM is under tests/."
} else {
    $BamDir = Split-Path -Parent $env:PARITY_BAM
    $RefDir = Split-Path -Parent $env:PARITY_REF
    $GapsDir = Split-Path -Parent $env:PARITY_GAPS
    $BamName = Split-Path -Leaf $env:PARITY_BAM
    $RefName = Split-Path -Leaf $env:PARITY_REF
    $GapsName = Split-Path -Leaf $env:PARITY_GAPS
    $Work = Join-Path $Root "work\smoke-parity"
    if (Test-Path $Work) { Remove-Item -Recurse -Force $Work }
    New-Item -ItemType Directory -Path (Join-Path $Work "full") | Out-Null
    New-Item -ItemType Directory -Path (Join-Path $Work "caller") | Out-Null
    docker run --rm -v "${BamDir}:/in:ro" -v "${RefDir}:/ref:ro" -v "${GapsDir}:/gaps:ro" -v "${Work}/full:/out" --entrypoint arcsv2 $ParityImage call -i "/in/$BamName" -R "/ref/$RefName" -G "/gaps/$GapsName" --region $env:PARITY_REGION -o /out/arcsv_out.tab
    if ($LASTEXITCODE -ne 0) { throw "parity call on $ParityImage failed" }
    docker run --rm -v "${BamDir}:/in:ro" -v "${RefDir}:/ref:ro" -v "${GapsDir}:/gaps:ro" -v "${Work}/caller:/out" $CallerImage call -i "/in/$BamName" -R "/ref/$RefName" -G "/gaps/$GapsName" --region $env:PARITY_REGION -o /out/arcsv_out.tab
    if ($LASTEXITCODE -ne 0) { throw "parity call on $CallerImage failed" }
    $Full = docker run --rm -v "${Work}:/work" --entrypoint md5sum $CallerImage /work/full/arcsv_out.tab
    $Caller = docker run --rm -v "${Work}:/work" --entrypoint md5sum $CallerImage /work/caller/arcsv_out.tab
    Write-Host "full $Full"
    Write-Host "caller $Caller"
    if (($Full -split '\s+')[0] -ne ($Caller -split '\s+')[0]) { throw "arcsv_out.tab md5 differs" }
}

Write-Host "smoke finished"
