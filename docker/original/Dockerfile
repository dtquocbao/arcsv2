# Unmodified original ARC-SV (SUwonglab/arcsv v0.9.7).
#
# Base: python:3.12-slim-bookworm for both stages. `uv sync` builds the
# virtualenv against that image's /usr/local/bin/python3.12, and the venv
# python is a symlink to that path, so the runtime stage has to be the same
# CPython. samtools comes from Debian apt. A conda/micromamba Python would
# be a second interpreter next to the locked wheels; samtools is only used
# to slice a CRAM into per-chromosome BAMs.
#
# Nothing in the cloned tree is patched. The scripts copied from this
# directory (arcsv, arcsv-genome) live outside the upstream package.

ARG PYTHON_IMAGE=python:3.12-slim-bookworm
FROM ${PYTHON_IMAGE} AS build

RUN apt-get update && apt-get install -y --no-install-recommends \
        git \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY --from=ghcr.io/astral-sh/uv:0.13.14 /uv /uvx /usr/local/bin/

ARG ARCSV_COMMIT=afdd9e52952d8a23c559f6faadab3efe11c9b4eb
WORKDIR /opt/arcsv
RUN git init \
    && git remote add origin https://github.com/SUwonglab/arcsv.git \
    && git fetch --depth 1 origin ${ARCSV_COMMIT} \
    && git checkout --detach FETCH_HEAD \
    && test "$(git rev-parse HEAD)" = "${ARCSV_COMMIT}"

ENV UV_PROJECT_ENVIRONMENT=/opt/arcsv/.venv \
    UV_LINK_MODE=copy \
    UV_COMPILE_BYTECODE=1
RUN uv sync --frozen --no-dev \
    && rm -rf /opt/arcsv/.git

FROM ${PYTHON_IMAGE}

RUN apt-get update && apt-get install -y --no-install-recommends \
        samtools \
        tabix \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/* \
    && useradd --create-home --uid 1000 --shell /bin/bash arcsv \
    && mkdir -p /work /tmp/matplotlib \
    && chmod 1777 /tmp/matplotlib \
    && chown arcsv:arcsv /work

COPY --from=build /opt/arcsv /opt/arcsv
COPY arcsv arcsv-genome /usr/local/bin/
RUN sed -i 's/\r$//' /usr/local/bin/arcsv /usr/local/bin/arcsv-genome \
    && chmod 755 /usr/local/bin/arcsv /usr/local/bin/arcsv-genome

ENV PATH="/usr/local/bin:/opt/arcsv/.venv/bin:${PATH}" \
    ARCSV_REAL=/opt/arcsv/.venv/bin/arcsv \
    ARCSV_GAPS_HG38=/opt/arcsv/resources/hg38_gap.bed \
    ARCSV_VERSION=0.9.7 \
    ARCSV_COMMIT=afdd9e52952d8a23c559f6faadab3efe11c9b4eb \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/matplotlib

LABEL org.opencontainers.image.source="https://github.com/SUwonglab/arcsv" \
      org.opencontainers.image.revision="afdd9e52952d8a23c559f6faadab3efe11c9b4eb" \
      org.opencontainers.image.version="0.9.7" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.title="arcsv-original"

RUN bash -lc 'set -o pipefail; arcsv --version | grep -F 0.9.7' \
    && /opt/arcsv/.venv/bin/python -c "import arcsv, pysam, igraph, sklearn" \
    && samtools --version

USER arcsv
WORKDIR /work
ENTRYPOINT ["arcsv"]
