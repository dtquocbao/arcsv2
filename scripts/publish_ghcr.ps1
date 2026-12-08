# Publish to GHCR. IMAGE_NAME defaults to arcsv2 (tags: VERSION_TAG, latest-dev, ml0).
# IMAGE_NAME=arcsv2-caller pushes VERSION_TAG and latest only, and defaults
# SRC_IMAGE to arcsv2-caller:$VERSION_TAG.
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
if ([string]::IsNullOrWhiteSpace($SrcImage)) {
    if ($ImageName -eq "arcsv2-caller") {
        $SrcImage = "arcsv2-caller:$VersionTag"
    } else {
        $SrcImage = "arcsv2:ml0"
    }
}
$Registry = "ghcr.io/$GhcrUser/$ImageName"
if ($ImageName -eq "arcsv2-caller") {
    $Tags = @($VersionTag, "latest")
    Write-Host "Reminder: build the caller image with --build-arg ARCSV2_VERSION=`$VERSION_TAG"
    Write-Host "  docker build -f Dockerfile.caller --build-arg ARCSV2_VERSION=$VersionTag -t arcsv2-caller:${VersionTag} ."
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
