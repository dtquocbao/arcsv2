# Local caller image. Default tag is the 1.9.0 release. Does not push.
#   .\scripts\test_caller_rc.ps1
$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
Set-Location $Root

$Tag = if ($env:CALLER_RC_TAG) { $env:CALLER_RC_TAG } else { "arcsv2-caller:1.9.0" }
$BuildTag = "${Tag}-build"
$Version = if ($env:CALLER_RC_VERSION) { $env:CALLER_RC_VERSION } else { "1.9.0" }
$Tar = if ($env:CALLER_RC_TAR) { $env:CALLER_RC_TAR } else { Join-Path $Root "arcsv2-caller_1.9.0.tar" }

function Invoke-DockerBash {
    param(
        [Parameter(Mandatory = $true)][string]$Image,
        [Parameter(Mandatory = $true)][string]$Script,
        [string[]]$DockerArgs = @()
    )
    $unix = $Script -replace "`r`n", "`n" -replace "`r", "`n"
    if (-not $unix.EndsWith("`n")) { $unix += "`n" }
    # --entrypoint bash is already the program. Another bash argument makes
    # that program try to execute /usr/bin/bash as a shell script. PowerShell
    # also pipes stdin to native programs as UTF-16, so the script is a file.
    $path = Join-Path ([System.IO.Path]::GetTempPath()) ("arcsv-rc-" + [guid]::NewGuid().ToString("n") + ".sh")
    $utf8 = New-Object System.Text.UTF8Encoding $false
    [System.IO.File]::WriteAllText($path, $unix, $utf8)
    try {
        & docker run --rm @DockerArgs -v "${path}:/tmp/arcsv-rc.sh:ro" --entrypoint bash $Image /tmp/arcsv-rc.sh
        if ($LASTEXITCODE -ne 0) { throw "docker run failed: $Image" }
    } finally {
        Remove-Item -LiteralPath $path -Force -ErrorAction SilentlyContinue
    }
}

Write-Host "=== build stage ==="
docker build -f Dockerfile.caller --target build --build-arg "ARCSV2_VERSION=$Version" -t $BuildTag .
if ($LASTEXITCODE -ne 0) { throw "build stage failed" }

Write-Host "=== cargo test native/arcsv2-native ==="
$Cargo = @'
set -euo pipefail
export PATH="/opt/conda/bin:${PATH}"
export OPENSSL_NO_VENDOR=1
export PKG_CONFIG_PATH=/opt/conda/lib/pkgconfig
export LIBCLANG_PATH=/opt/conda/lib
export PYO3_PYTHON=/opt/conda/bin/python
export LD_LIBRARY_PATH="/opt/conda/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
cd /src/native/arcsv2-native
# extension-module is a default feature so the wheel does not link libpython.
# The test harness is a standalone binary, so that feature stays off.
cargo test --no-default-features --manifest-path Cargo.toml
'@
Invoke-DockerBash -Image $BuildTag -Script $Cargo

Write-Host "=== caller image $Tag ==="
docker build -f Dockerfile.caller --build-arg "ARCSV2_VERSION=$Version" -t $Tag .
if ($LASTEXITCODE -ne 0) { throw "caller image build failed" }

Write-Host "=== pytest in $Tag ==="
$Pytest = @'
set -euo pipefail
export PATH="/opt/conda/bin:${PATH}"
export PYTHONPATH=/src/python
python -c "import arcsv2_native, pathlib; p=pathlib.Path(arcsv2_native.__file__).resolve(); print(p); assert 'site-packages' in p.parts"
pip install --no-cache-dir pytest
python -m pytest \
  tests/test_hanging_fix.py \
  tests/test_rust_bam_identity.py \
  tests/test_samio.py \
  -q --tb=short -rs --junitxml=/tmp/rc-pytest.xml
python - <<'PY'
import sys
import xml.etree.ElementTree as ET

root = ET.parse("/tmp/rc-pytest.xml").getroot()
need = (
    "test_rust_python_pairs_identity_small_bam",
    "test_rust_and_python_pairs_and_mapstats_agree",
)
ran = set()
skipped = []
for case in root.iter("testcase"):
    name = case.get("name") or ""
    for req in need:
        if name == req or name.startswith(req + "["):
            if case.find("skipped") is not None:
                skipped.append(name)
            else:
                ran.add(req)
missing = [req for req in need if req not in ran]
if missing or skipped:
    sys.exit(
        "Rust-vs-Python test did not run: missing=%s skipped=%s" % (missing, skipped)
    )
print("Rust-vs-Python tests ran")
PY
'@
Invoke-DockerBash -Image $Tag -Script $Pytest -DockerArgs @("--user", "root", "-v", "${Root}:/src", "-w", "/src")

Write-Host "=== smoke ==="
$env:CALLER_IMAGE = $Tag
& "$Root\scripts\smoke_caller_image.ps1"

Write-Host "=== docker save ==="
docker save -o $Tar $Tag
if ($LASTEXITCODE -ne 0) { throw "docker save failed" }
Write-Host "saved $Tar"
Write-Host "local only; not pushed"
