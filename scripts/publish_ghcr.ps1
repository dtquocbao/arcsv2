# Publish to GHCR.
# IMAGE_NAME=arcsv2 (default) pushes VERSION_TAG, latest-dev, and ml0.
# IMAGE_NAME=arcsv2-caller pushes VERSION_TAG and latest only; SRC_IMAGE defaults
# to arcsv2-caller:$VERSION_TAG.
# IMAGE_NAME=arcsv-original pushes VERSION_TAG and latest; SRC_IMAGE defaults
# to arcsv-original:$VERSION_TAG. PUSH_LATEST=0 skips latest (use that for 0.9.6).
# PUSH_LATEST defaults to 1.
# Only arcsv2 receives latest-dev and ml0. Any other name is refused.
# Usage:
#   $env:GHCR_USER = "dtquocbao"
#   $env:GHCR_TOKEN = "ghp_..."   # PAT: write:packages, read:packages
#   $env:VERSION_TAG = "1.7.4"    # required. 1.6.1 is the frozen baseline.
#   .\scripts\publish_ghcr.ps1
param(
    [string]$GhcrUser = $(if ($env:GHCR_USER) { $env:GHCR_USER } else { "dtquocbao" }),
    [string]$ImageName = $(if ($env:IMAGE_NAME) { $env:IMAGE_NAME } else { "arcsv2" }),
    [string]$SrcImage = $(if ($env:SRC_IMAGE) { $env:SRC_IMAGE } else { "" }),
    [string]$VersionTag = $(if ($env:VERSION_TAG) { $env:VERSION_TAG } else { "" })
)

# Continue, not Stop: Docker Desktop on WSL prints warnings (e.g. blkio) to stderr,
# which Windows PowerShell 5.1 turns into terminating errors under Stop. Each docker
# call below is checked with $LASTEXITCODE instead.
$ErrorActionPreference = "Continue"
if ([string]::IsNullOrWhiteSpace($VersionTag)) {
    Write-Error "VERSION_TAG is required. Refusing to default to 1.6.1, which would overwrite the baseline."
    exit 1
}
if ($ImageName -ne "arcsv2" -and $ImageName -ne "arcsv2-caller" -and $ImageName -ne "arcsv-original") {
    Write-Error "IMAGE_NAME must be arcsv2, arcsv2-caller, or arcsv-original (got $ImageName). Refusing to push: only arcsv2 receives latest-dev and ml0."
    exit 1
}
if ([string]::IsNullOrWhiteSpace($SrcImage)) {
    if ($ImageName -eq "arcsv2-caller") {
        $SrcImage = "arcsv2-caller:$VersionTag"
    } elseif ($ImageName -eq "arcsv-original") {
        $SrcImage = "arcsv-original:$VersionTag"
    } else {
        $SrcImage = "arcsv2:ml0"
    }
}
$Registry = "ghcr.io/$GhcrUser/$ImageName"
if ($ImageName -eq "arcsv2-caller") {
    $Tags = @($VersionTag, "latest")
    Write-Host "Reminder: build the caller image with --build-arg ARCSV2_VERSION=`$VERSION_TAG"
    Write-Host "  docker build -f Dockerfile.caller --build-arg ARCSV2_VERSION=$VersionTag -t arcsv2-caller:${VersionTag} ."
} elseif ($ImageName -eq "arcsv-original") {
    $PushLatest = if ($env:PUSH_LATEST) { $env:PUSH_LATEST } else { "1" }
    if ($PushLatest -eq "0") {
        $Tags = @($VersionTag)
        Write-Host "PUSH_LATEST=0: not moving latest."
    } else {
        $Tags = @($VersionTag, "latest")
    }
    Write-Host "Reminder: build the original image from docker/original (no source patches)."
    Write-Host "  docker build -t arcsv-original:0.9.7 docker/original"
    Write-Host "  docker build -f docker/original/Dockerfile.0.9.6 -t arcsv-original:0.9.6 docker/original"
    Write-Host "  Publish 0.9.6 with PUSH_LATEST=0 so latest stays on 0.9.7."
} else {
    $Tags = @($VersionTag, "latest-dev", "ml0")
}

docker info 2>$null | Out-Null
if ($LASTEXITCODE -ne 0) {
    throw "Docker daemon is not running. Start Docker Desktop and retry."
}
docker image inspect $SrcImage 2>$null | Out-Null
if ($LASTEXITCODE -ne 0) {
    throw "Source image missing: $SrcImage. Retag with: docker tag arcsv2:dev arcsv2:ml0"
}

if ($env:GHCR_TOKEN) {
    $env:GHCR_TOKEN | docker login ghcr.io -u $GhcrUser --password-stdin
    if ($LASTEXITCODE -ne 0) { throw "docker login ghcr.io failed" }
}

Write-Host "Tagging $SrcImage → ${Registry}:$($Tags -join ',')"
foreach ($tag in $Tags) {
    docker tag $SrcImage "${Registry}:${tag}"
    if ($LASTEXITCODE -ne 0) { throw "docker tag :$tag failed" }
}

Write-Host "Pushing…"
foreach ($tag in $Tags) {
    docker push "${Registry}:${tag}"
    if ($LASTEXITCODE -ne 0) { throw "push :$tag failed" }
}

Write-Host ""
Write-Host "Pushed:"
foreach ($tag in $Tags) {
    Write-Host "  ${Registry}:${tag}"
}
Write-Host ""
Write-Host "Make package public (Grace pull without token):"
Write-Host "  gh api --method PUT -H `"Accept: application/vnd.github+json`" ``"
Write-Host "    /user/packages/container/$ImageName/visibility -f visibility=public"
Write-Host "Or: https://github.com/users/$GhcrUser/packages/container/package/$ImageName"
