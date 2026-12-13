#!/usr/bin/env bash
# Publish frozen arcsv2:ml0 (caller-v1.6.1) to GitHub Container Registry.
#
# Usage (laptop with Docker Desktop running):
#   export GHCR_USER=dtquocbao          # GitHub username / org that owns the package
#   export GHCR_TOKEN=ghp_...           # PAT with write:packages (and read:packages)
#   # or: echo "$GHCR_TOKEN" | docker login ghcr.io -u "$GHCR_USER" --password-stdin
#   export VERSION_TAG=1.7.4            # required. 1.6.1 is the frozen baseline.
#   bash scripts/publish_ghcr.sh
#
# IMAGE_NAME=arcsv2 (the default) pushes:
#   ghcr.io/$GHCR_USER/arcsv2:$VERSION_TAG
#   ghcr.io/$GHCR_USER/arcsv2:latest-dev
#   ghcr.io/$GHCR_USER/arcsv2:ml0
# IMAGE_NAME=arcsv2-caller pushes only:
#   ghcr.io/$GHCR_USER/arcsv2-caller:$VERSION_TAG
#   ghcr.io/$GHCR_USER/arcsv2-caller:latest
# and defaults SRC_IMAGE to arcsv2-caller:$VERSION_TAG.
# IMAGE_NAME=arcsv-original pushes:
#   ghcr.io/$GHCR_USER/arcsv-original:$VERSION_TAG
#   and latest, unless PUSH_LATEST=0 (use that for 0.9.6; latest stays on 0.9.7)
# and defaults SRC_IMAGE to arcsv-original:$VERSION_TAG.
# PUSH_LATEST defaults to 1.
# Only arcsv2 receives latest-dev and ml0. Any other name is refused.
#
# After push, make the package public (one-time) so Grace can pull without a token:
#   gh api --method PUT -H "Accept: application/vnd.github+json" \
#     "/user/packages/container/arcsv2/visibility" -f visibility=public
# Or: GitHub → Packages → arcsv2 → Package settings → Change visibility → Public
set -euo pipefail

GHCR_USER="${GHCR_USER:-dtquocbao}"
IMAGE_NAME="${IMAGE_NAME:-arcsv2}"
if [[ -z "${VERSION_TAG:-}" ]]; then
  echo "VERSION_TAG is required. Refusing to default to 1.6.1, which would overwrite the baseline." >&2
  exit 1
fi
case "$IMAGE_NAME" in
  arcsv2|arcsv2-caller|arcsv-original) ;;
  *)
    echo "IMAGE_NAME must be arcsv2, arcsv2-caller, or arcsv-original (got ${IMAGE_NAME})." >&2
    echo "Refusing to push: only arcsv2 receives latest-dev and ml0." >&2
    exit 1
    ;;
esac
if [[ -z "${SRC_IMAGE:-}" ]]; then
  case "$IMAGE_NAME" in
    arcsv2-caller) SRC_IMAGE="arcsv2-caller:${VERSION_TAG}" ;;
    arcsv-original) SRC_IMAGE="arcsv-original:${VERSION_TAG}" ;;
    arcsv2) SRC_IMAGE="arcsv2:ml0" ;;
  esac
fi
REGISTRY="ghcr.io/${GHCR_USER}/${IMAGE_NAME}"
case "$IMAGE_NAME" in
  arcsv2-caller)
    TAGS=("$VERSION_TAG" latest)
    echo "Reminder: build the caller image with --build-arg ARCSV2_VERSION=\$VERSION_TAG" >&2
    echo "  docker build -f Dockerfile.caller --build-arg ARCSV2_VERSION=${VERSION_TAG} -t arcsv2-caller:${VERSION_TAG} ." >&2
    ;;
  arcsv-original)
    if [[ "${PUSH_LATEST:-1}" == "0" ]]; then
      TAGS=("$VERSION_TAG")
      echo "PUSH_LATEST=0: not moving latest." >&2
    else
      TAGS=("$VERSION_TAG" latest)
    fi
    echo "Reminder: build the original image from docker/original (no source patches)." >&2
    echo "  docker build -t arcsv-original:0.9.7 docker/original" >&2
    echo "  docker build -f docker/original/Dockerfile.0.9.6 -t arcsv-original:0.9.6 docker/original" >&2
    echo "  Publish 0.9.6 with PUSH_LATEST=0 so latest stays on 0.9.7." >&2
    ;;
  arcsv2)
    TAGS=("$VERSION_TAG" latest-dev ml0)
    ;;
esac

if ! command -v docker >/dev/null 2>&1; then
  echo "docker not found" >&2
  exit 1
fi
if ! docker info >/dev/null 2>&1; then
  echo "Docker daemon is not running. Start Docker Desktop and retry." >&2
  exit 1
fi
if ! docker image inspect "$SRC_IMAGE" >/dev/null 2>&1; then
  echo "Source image missing: $SRC_IMAGE" >&2
  echo "Retag from current freeze, e.g.: docker tag arcsv2:dev arcsv2:ml0" >&2
  exit 1
fi

if [[ -n "${GHCR_TOKEN:-}" ]]; then
  echo "$GHCR_TOKEN" | docker login ghcr.io -u "$GHCR_USER" --password-stdin
elif ! docker pull "ghcr.io/${GHCR_USER}/hello-world:nonexistent" >/dev/null 2>&1; then
  # Probe login: if not logged in, docker info about auth may still pass; try a no-op login check.
  if ! grep -q "ghcr.io" "${HOME}/.docker/config.json" 2>/dev/null \
     && ! grep -q "ghcr.io" "${USERPROFILE:-}/.docker/config.json" 2>/dev/null; then
    echo "Not logged in to ghcr.io. Set GHCR_TOKEN or run: docker login ghcr.io -u $GHCR_USER" >&2
    exit 1
  fi
fi

echo "Tagging $SRC_IMAGE → ${REGISTRY}:$(IFS=,; echo "${TAGS[*]}")"
for tag in "${TAGS[@]}"; do
  docker tag "$SRC_IMAGE" "${REGISTRY}:${tag}"
done

echo "Pushing…"
for tag in "${TAGS[@]}"; do
  docker push "${REGISTRY}:${tag}"
done

echo ""
echo "Pushed:"
for tag in "${TAGS[@]}"; do
  echo "  ${REGISTRY}:${tag}"
done
echo ""
echo "Make package public (so Grace singularity pull needs no token):"
echo "  gh api --method PUT -H 'Accept: application/vnd.github+json' \\"
echo "    /user/packages/container/${IMAGE_NAME}/visibility -f visibility=public"
echo "Or open: https://github.com/users/${GHCR_USER}/packages/container/package/${IMAGE_NAME}"
