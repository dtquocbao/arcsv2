# Cursor task: original ARC-SV **0.9.6** image (`arcsv-original:0.9.6`)

**Goal:** Dr. Bo asked (2026-12-11) for a second image of the original ARC-SV at his **0.9.6** release, next to `arcsv-original:0.9.7` (`docs/CURSOR_TASK_ORIGINAL_IMAGE.md`). Same rules: **unmodified upstream code**, our wrapper only outside the package, no AI attribution in commits.

## 0.9.6 facts (checked 2026-12-11)
- **Tag:** `0.9.6` = commit `3f4583b1a922bb535600747d8d7343ab27763c99` (2018-07-09). 18 commits older than `dd6f795`; it lacks the later fixes "fix pmf_kernel_smooth for newer versions of numpy", "python-graph → igraph; remove pysam pinning", the minimum KDE bandwidth of 1, read-through DRPs, and `-t highsplit`.
- **Packaging:** `setup.py` with `install_requires = pysam==0.11.2.2, numpy, scipy, scikit-learn, matplotlib, python-igraph, pyinter`; script `bin/arcsv` (`#!/usr/bin/env python`). The README says Python 3, tested on 3.3.2 / 3.5.0.
- **The code needs a 2018-era stack:** `np.Inf` everywhere (removed in NumPy 2), `pmf_kernel_smooth` broke on newer NumPy (fixed only after 0.9.6), and `pysam` is pinned to 0.11.2.2.
- **CLI flags our wrapper uses all exist in 0.9.6:** `call -i -r -R -G -o --overwrite --version`, `filter-merge --min_size --no_insertions --outdir --outname (default arcsv_out_filtered.tab) --overwrite`.
- **`example/`:** input.bam, reference.fa, gaps.bed and `expected_output.tab` exist at the tag. That's our correctness check for the old environment.

## Changes

### 1. `docker/original/Dockerfile.0.9.6`
- **Source:** fetch `SUwonglab/arcsv` at `3f4583b1a922bb535600747d8d7343ab27763c99`, fail if `git rev-parse HEAD` differs, drop `.git`. **No patches, no sed.**
- **Environment:** a micromamba env pinned to versions from mid-2018, all from conda-forge/bioconda, every version pinned exactly. Start from:
  - `python=3.6`, `pysam=0.11.2.2`, `numpy=1.14.*`, `scipy=1.1.*`, `scikit-learn=0.19.*`, `matplotlib=2.2.*`, `python-igraph=0.7.1*`;
  - `pyinter` via pip at the version current in 2018 (0.1.9 or 0.2.x; check which installs).
  
  If a pin won't resolve, adjust to the nearest 2018 release and **report every final version** (`micromamba list` output goes into `/opt/arcsv/ENVIRONMENT.txt` in the image).
- **Install the package with `pip install --no-deps .`** from the clone, so `setup.py` can't pull newer packages.
- **samtools:** in a **separate** micromamba env (modern samtools ≥1.17 for CRAM 3.x), symlinked to `/usr/local/bin/samtools`. It must not share htslib with old pysam.
- **Our scripts:**
  - make the `arcsv` launcher's path configurable: `ARCSV_REAL`, default the 0.9.7 venv path. In the 0.9.6 image, set `ENV ARCSV_REAL=<0.9.6 env>/bin/arcsv`;
  - reuse `arcsv-genome` unchanged.
  
  Both images must still build from the same script files.
- **ENV and labels:** `ARCSV_VERSION=0.9.6`, `ARCSV_COMMIT=3f4583b…`, `ARCSV_GAPS_HG38=/opt/arcsv/resources/hg38_gap.bed`, `MPLBACKEND=Agg`; labels source/revision/version/licence as in 0.9.7. Non-root user, `WORKDIR /work`, `ENTRYPOINT ["arcsv"]`.
- **Build checks:**
  - `arcsv --version` prints 0.9.6;
  - `python -c "import arcsv, pysam, igraph, sklearn, numpy; print(pysam.__version__, numpy.__version__)"` shows pysam 0.11.2.2;
  - `samtools --version` is the modern one.

### 2. Smoke
- `scripts/smoke_original_image.{sh,ps1}` take `ORIGINAL_IMAGE` and `EXPECT_VERSION` (default 0.9.7).
- **For 0.9.6:** the upstream example run must `diff` identical to **0.9.6's own** `example/expected_output.tab` (`EXAMPLE OK`). If it differs, **stop and report the diff**. Don't loosen the check. It means the environment doesn't reproduce 0.9.6.
- The large-header CRAM check and `arcsv-genome --help` as for 0.9.7.

### 3. Publish
- `publish_ghcr.{sh,ps1}` with `IMAGE_NAME=arcsv-original VERSION_TAG=0.9.6` must **not** move `latest`, which stays on 0.9.7. Add `PUSH_LATEST` (default 1; set 0 here), or push `latest` for `arcsv-original` only when `VERSION_TAG` is the newest. Pick the simpler one and document it.

### 4. Docs
- **`docs/ORIGINAL_IMAGE.md`:**
  - a "Versions" table: 0.9.6 (2018, commit, Python 3.6 stack with the exact versions) and 0.9.7 (2026, uv.lock);
  - what changed between them: the 18 upstream commits after 0.9.6, plus 0.9.7's modernisation and `-t vhigh` fix;
  - how to pick a version (the tag in the pull command).
- **README "Docker images" table:** `arcsv-original` versions 0.9.6 and 0.9.7.

## Acceptance (Bao)
1. Laptop: `docker build -f docker/original/Dockerfile.0.9.6 -t arcsv-original:0.9.6 docker/original`, then smoke with `EXPECT_VERSION=0.9.6` → `EXAMPLE OK`.
2. Test on Grace before publishing (docker save → scp → `singularity build … docker-archive://…`), chr21 only on HG00733 as for 0.9.7.
3. Publish without moving `latest`; whole-genome HG00733 job (8 cores, 48 GB, 6 h). The old stack may be slower than 0.9.7.

## Paste-in prompt
> Implement `docs/CURSOR_TASK_ORIGINAL_096_IMAGE.md`. Build `docker/original/Dockerfile.0.9.6` for unmodified SUwonglab/arcsv tag 0.9.6 (commit 3f4583b1a922bb535600747d8d7343ab27763c99; fail if HEAD differs). Use a micromamba env pinned to mid-2018 versions (python 3.6, pysam 0.11.2.2, numpy 1.14, scipy 1.1, scikit-learn 0.19, matplotlib 2.2, python-igraph 0.7.1, pyinter), `pip install --no-deps .`, modern samtools in a separate env, and write the final versions to /opt/arcsv/ENVIRONMENT.txt. Make the `arcsv` launcher path configurable (`ARCSV_REAL`) and reuse `arcsv-genome`. Parametrise the smoke scripts with EXPECT_VERSION; the 0.9.6 example must diff identical to 0.9.6's own expected_output.tab, otherwise stop and report. Publishing 0.9.6 must not move `latest`. Update docs/ORIGINAL_IMAGE.md and the README images table. Don't commit, and never add AI co-author lines.
