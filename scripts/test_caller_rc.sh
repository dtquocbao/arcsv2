#!/usr/bin/env bash
# Local caller image. Default tag is the 1.9.0 release. Does not push.
#   bash scripts/test_caller_rc.sh
#   CALLER_RC_TAG=arcsv2-caller:1.9.0-rc3 CALLER_RC_VERSION=1.9.0-rc3 bash scripts/test_caller_rc.sh
set -euo pipefail
# Git bash rewrites arguments that start with / into Windows paths.
export MSYS_NO_PATHCONV=1

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

TAG="${CALLER_RC_TAG:-arcsv2-caller:1.9.0}"
BUILD_TAG="${TAG}-build"
VERSION="${CALLER_RC_VERSION:-1.9.0}"
TAR="${CALLER_RC_TAR:-$ROOT/arcsv2-caller_1.9.0.tar}"

echo "=== build stage ==="
docker build -f Dockerfile.caller --target build \
  --build-arg "ARCSV2_VERSION=${VERSION}" \
  -t "$BUILD_TAG" .

echo "=== cargo test native/arcsv2-native ==="
# --entrypoint bash is already the program. Another bash argument makes
# that program try to execute /usr/bin/bash as a shell script.
docker run --rm -i --entrypoint bash "$BUILD_TAG" -s <<'EOF'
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
EOF

echo "=== caller image ${TAG} ==="
docker build -f Dockerfile.caller \
  --build-arg "ARCSV2_VERSION=${VERSION}" \
  -t "$TAG" .

echo "=== pytest in ${TAG} ==="
docker run --rm -i --user root --entrypoint bash \
  -v "${ROOT}:/src" \
  -w /src \
  "$TAG" -s <<'EOF'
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
EOF

echo "=== smoke ==="
CALLER_IMAGE="$TAG" bash "$ROOT/scripts/smoke_caller_image.sh"

echo "=== docker save ==="
# Bind mounts accept the Git-bash /d/ form. docker save does not.
SAVE_PATH="$TAR"
if command -v cygpath >/dev/null 2>&1; then
  SAVE_PATH="$(cygpath -m "$TAR")"
fi
docker save -o "$SAVE_PATH" "$TAG"
echo "saved ${TAR}"
echo "local only; not pushed"
