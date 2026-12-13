# Label calls from haplotype assemblies.
# Run this inside the Linux container (docs/CROSS_PLATFORM.md). Paths below
# are container paths. Fill workflows/config/label.yaml before a pilot.
# Inside the container the tools are already on PATH, so omit --use-conda.
# Outside it, `snakemake --use-conda` builds environment.yml per rule.
# fetch_region indexes the BAM; pysam fetch requires the .bai. A
# coordinate-sorted CRAM (fetch_sort=auto) is sliced directly.
#
# Set data_root: /data in label.yaml (or label.auto.yaml) so haps/work/results/
# labels live on the Docker volume. Pilot configs keep data_root: "." .
#
# Paper merge-filter BEDs (Methods p. 27): set simple_repeats / segdups /
# blacklist / gaps in the config (fetch with scripts/fetch_filter_beds.py).
# Leave those keys empty to keep min-size-only filtering (with-vs-without).
#
# C4: call is one Snakemake job per (sample, chrom); merge joins chroms for
# each sample. chr20-only configs (one entry in chroms) keep working. For
# whole-genome call-only (no labels), see workflows/Snakefile.

configfile: "workflows/config/label.yaml"

import math
import os
import shlex

# Global container: every rule runs inside the SIF when --sdm apptainer is set.
# Empty config and unset ARCSV2_SIF leave CI/laptop runs on the host (Snakemake
# ignores container: unless that deployment method is passed). Paths in the
# config must be the same on the host and in the container (Grace binds /scratch).
_SIF = str(config.get("container") or os.environ.get("ARCSV2_SIF") or "").strip()
if _SIF:
    container: _SIF

# Rules declare conda: for host runs. Inside the SIF the tools are already on
# PATH and the image has micromamba, not conda; Snakemake 8 still runs
# `conda info` in the container when a rule has conda:, so drop it there.
_CONDA_ENV = None if _SIF else "../environment.yml"

DATA = config.get("data_root", ".").rstrip("/") or "."
RESULTS = config.get("results_dir", "results").rstrip("/") or "results"
LABELS = config.get("labels_dir", "labels").rstrip("/") or "labels"

# M4: length-scaled mem_mb = ceil(chrom_Mb * MB_PER_MB * 1.2). See Snakefile.
REF_FAI = str(config.get("reference", "")) + ".fai"
CHROM_LEN_BP: dict[str, int] = {}
if os.path.isfile(REF_FAI):
    with open(REF_FAI, encoding="utf-8") as _fh:
        for _line in _fh:
            _name, _length, *_rest = _line.split("\t")
            CHROM_LEN_BP[_name] = int(_length)
MEM_MB_PER_MB = float(config.get("mem_mb_per_mb", 30.68))
MEM_MB_FLOOR = int(config.get("mem_mb_floor", 4000))

# Call walltime is minutes: max(floor, ceil(chrom_Mb * min_per_mb)).
# chr1 (248.96 Mb) at 0.5 min/Mb is ceil(124.5) = 125 min, not the old
# max(180, Mb*12) ≈ 50 h. Retries multiply runtime and mem_mb by attempt
# (attempt 1 is the base). The SLURM plugin wants runtime in minutes.
#
# Grace walltime caps (minutes). short is 2 h, so a 120 min merge cannot
# retry: attempt 2 would ask for 240 min and sbatch rejects it. _cap keeps
# every request inside the partition the slurm-grace profile assigns
# (merge and dataset on short; the other rules on medium).
PARTITION_LIMIT_MIN = {"short": 120, "medium": 1440, "long": 10080}
FETCH_RUNTIME_MIN = 90
MERGE_RUNTIME_MIN = 30
DATASET_RUNTIME_MIN = 30
COVERAGE_RUNTIME_MIN = 30
CLINICAL_RUNTIME_MIN = 30


def _cap(minutes, partition) -> int:
    """Minutes that fit the named Grace partition (short 2 h, medium 1 day, long 7 days)."""
    limit = PARTITION_LIMIT_MIN[str(partition)]
    return min(int(minutes), int(limit))


def call_runtime_min(wildcards) -> int:
    """Base call runtime in minutes. Unknown contigs use the floor."""
    floor = int(config.get("call_runtime_floor_min", 60))
    length = CHROM_LEN_BP.get(wildcards.chrom)
    if length is None:
        return floor
    per_mb = float(config.get("call_min_per_mb", 0.5))
    mb = length / 1_000_000.0
    return max(floor, int(math.ceil(mb * per_mb)))


def index_runtime_min(_wildcards) -> int:
    return int(config.get("index_runtime_min", 360))


def label_runtime_min(_wildcards) -> int:
    return int(config.get("label_runtime_min", 480))


# Call threads become real SLURM cores (cpus_per_task). Without it the slurm
# plugin allocated 1 CPU per job and ``--threads 4`` ran on that one core
# (ML2 baseline, export/perf/ml2_baseline). Thread benchmark on Grace
# (bench_call_threads.sh, HG03195 chr1): 1/2/4/8 cores -> 1.00/1.83/2.60/2.97x,
# identical output. 2 cores is the cost/speed sweet spot (+9% core-hours).
CALL_THREADS = int(config.get("call_threads", config.get("threads", 4)))


def call_mem_mb(wildcards) -> int:
    # Fixed call memory. Grace bills max(cores, GB / 7.5), so 15 GB is free at
    # 2 cores; ML2 peak RSS was 10 GB (chr1). Retries still multiply by attempt.
    if config.get("call_mem_mb"):
        return int(config["call_mem_mb"])
    if str(config.get("mem_mb_mode", "scaled")).lower() == "flat":
        return int(config.get("mem_mb", 8000))
    length = CHROM_LEN_BP.get(wildcards.chrom)
    if length is None:
        return int(config.get("mem_mb", 8000))
    return max(
        MEM_MB_FLOOR,
        int(math.ceil((length / 1_000_000.0) * MEM_MB_PER_MB * 1.2)),
    )


def data(path: str) -> str:
    return path if DATA in (".", "") else f"{DATA}/{path}"


def results(path: str) -> str:
    return data(f"{RESULTS}/{path}")


def labels(path: str) -> str:
    return data(f"{LABELS}/{path}")


def hap_fasta(sample, which):
    """Prefer uncompressed FASTA; accept .fa.gz from scripts/fetch_data.py."""
    for ext in (".fa", ".fa.gz"):
        path = data(f"haps/{sample}.{which}{ext}")
        if os.path.exists(path):
            return path
    return data(f"haps/{sample}.{which}.fa")


def fetch_sort_mode() -> str:
    """``auto`` reads @HD. ``always`` sorts. ``never`` writes the slice directly."""
    mode = str(config.get("fetch_sort", "auto")).strip()
    if mode not in {"auto", "always", "never"}:
        raise ValueError(f"fetch_sort must be auto, always, or never (got {mode!r})")
    return mode


def coverage_flags() -> str:
    """Reference and gaps for ``arcsv2 ml-coverage``. Empty paths are omitted."""
    parts: list[str] = []
    reference = str(config.get("reference") or "").strip()
    if reference:
        parts.extend(["--reference", shlex.quote(reference)])
    gaps = str(config.get("gaps") or "").strip()
    if gaps:
        parts.extend(["--gaps", shlex.quote(gaps)])
    return " ".join(parts)


def clinical_model() -> str:
    return str(config.get("ml_model") or "export/ml2/test/final").strip()


def require_clinical() -> None:
    """Fail the DAG when clinical mode has no model or no feature BED.

    The feature keys are ``context_gaps``, ``context_segdups``, and
    ``context_simple_repeats``. Merge-filter still uses ``simple_repeats``,
    ``segdups``, and ``blacklist`` through ``merge_filter_bed_args``.
    """
    missing = []
    model = clinical_model()
    manifest = model if model.endswith("manifest.json") else os.path.join(model, "manifest.json")
    if not model or not os.path.isfile(manifest):
        missing.append(f"ml_model ({model or 'unset'})")
    for key in ("context_gaps", "context_segdups", "context_simple_repeats"):
        if not str(config.get(key) or "").strip():
            missing.append(key)
    if missing:
        raise ValueError(
            "clinical mode needs a model manifest and context_gaps, context_segdups, "
            "context_simple_repeats; missing " + ", ".join(missing)
        )


def context_calls(wildcards):
    require_clinical()
    return results(f"{wildcards.sample}/merged.tab")


def context_coverage_args(wildcards, input) -> str:
    return " ".join(f"--coverage {shlex.quote(str(path))}" for path in input.coverage)


def merge_filter_bed_args():
    """Optional paper merge-filter BED flags from config (empty = skip).

    Annotation keys empty => min-size only (matches prior v2fix* tables).
    When any of simple_repeats/segdups/blacklist is set, also pass ``gaps``
    so the full Methods p. 27 filter is applied together.
    """
    parts = []
    annotation = (
        ("--simple-repeats", "simple_repeats"),
        ("--segdups", "segdups"),
        ("--blacklist", "blacklist"),
    )
    any_annotation = False
    for flag, key in annotation:
        path = str(config.get(key) or "").strip()
        if path:
            any_annotation = True
            parts.extend([flag, shlex.quote(path)])
    if any_annotation:
        gaps = str(config.get("gaps") or "").strip()
        if gaps:
            parts.extend(["--gaps", shlex.quote(gaps)])
    return " ".join(parts)


rule all:
    input:
        labels("dataset.tsv"),
        labels("dataset.summary.json"),


rule features:
    """Labeled dataset plus per-chromosome coverage.

    dataset_v1 joins coverage on these tables. Context columns that the
    labeled rows do not already have are added by scripts/build_ml2_dataset_v1.py.
    """
    input:
        labels("dataset.tsv"),
        expand(
            results("{sample}/{chrom}/coverage.tsv"),
            sample=config["samples"],
            chrom=config["chroms"],
        ),


rule fetch_region:
    # Default priority. coverage (20) and call (10) run first so a finished
    # region BAM is deleted before another fetch adds one.
    priority: 0
    output:
        # temp() so the per-chromosome BAM and index are removed once call and
        # coverage have both finished. coverage lists them as inputs, so they
        # stay until the depth table is written.
        bam=temp(data("work/{sample}/{chrom}.bam")),
        bai=temp(data("work/{sample}/{chrom}.bam.bai")),
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
        runtime=lambda wc, attempt: _cap(FETCH_RUNTIME_MIN * attempt, "medium"),
    params:
        reference=config["reference"],
        cram=lambda wildcards: config["cram"][wildcards.sample],
        # auto reads @HD once. always is view -u | sort -l 1. never is view -1.
        fetch_sort=fetch_sort_mode(),
    conda:
        _CONDA_ENV
    shell:
        """
        set -euo pipefail
        export FETCH_SORT={params.fetch_sort:q}
        export FETCH_REFERENCE={params.reference:q}
        export FETCH_CRAM={params.cram:q}
        export FETCH_CHROM={wildcards.chrom:q}
        export FETCH_BAM={output.bam:q}
        export FETCH_BAI={output.bai:q}
        export FETCH_HEADER=
        # Header stays in the shell. Only the @HD line is exported (Linux limits one variable to 128 KB).
        FETCH_ALL=$(samtools view -H -T "$FETCH_REFERENCE" "$FETCH_CRAM") || exit 1
        if [ "$FETCH_SORT" = auto ]; then
            FETCH_HEADER=$(printf '%s\n' "$FETCH_ALL" | awk '/^@HD/')
        fi
        printf '%s\n' "$FETCH_ALL" | python -c 'import sys; sys.path.insert(0, "."); from workflows.fetch_region import check_reference_stdin; check_reference_stdin()'
        eval "$(python -c 'import sys; sys.path.insert(0, "."); from workflows.fetch_region import emit; emit()')"
        """

rule call:
    # Ahead of fetch_region so a fetched BAM is consumed before more are downloaded.
    priority: 10
    input:
        bam=data("work/{sample}/{chrom}.bam"),
        bai=data("work/{sample}/{chrom}.bam.bai"),
    output:
        results("{sample}/{chrom}/arcsv_out.tab"),
    threads: CALL_THREADS
    resources:
        cpus_per_task=CALL_THREADS,
        mem_mb=lambda wc, attempt: call_mem_mb(wc) * attempt,
        runtime=lambda wc, attempt: _cap(call_runtime_min(wc) * attempt, "medium"),
    params:
        reference=config["reference"],
        gaps=config["gaps"],
        engine=config.get("engine", "rust"),
        out=lambda wildcards: results(f"{wildcards.sample}/{wildcards.chrom}"),
    conda:
        _CONDA_ENV
    shell:
        "arcsv2 call -i {input.bam:q} -R {params.reference:q} -G {params.gaps:q} "
        "-o {params.out:q} --region {wildcards.chrom:q} --threads {threads} "
        "--engine {params.engine}"

rule coverage:
    """Depth columns for this chromosome. Does not rewrite arcsv_out.tab.

    PYTHONPATH=python loads this repo's arcsv2 so the frozen 1.6.1 image,
    which has no ml-coverage command, still runs the working tree. The call
    rule does not set PYTHONPATH, so the caller stays the image build.
    """
    # Highest: this is the job that lets Snakemake delete the temp region BAM.
    priority: 20
    input:
        calls=results("{sample}/{chrom}/arcsv_out.tab"),
        bam=data("work/{sample}/{chrom}.bam"),
        bai=data("work/{sample}/{chrom}.bam.bai"),
    output:
        results("{sample}/{chrom}/coverage.tsv"),
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
        runtime=lambda wc, attempt: _cap(COVERAGE_RUNTIME_MIN * attempt, "short"),
    params:
        extra=coverage_flags(),
    conda:
        _CONDA_ENV
    shell:
        "PYTHONPATH=python arcsv2 ml-coverage --calls {input.calls:q} "
        "--reads {input.bam:q} {params.extra} -o {output:q}"


rule merge:
    input:
        tabs=lambda wildcards: expand(
            results("{sample}/{chrom}/arcsv_out.tab"),
            sample=wildcards.sample,
            chrom=config["chroms"],
        ),
        # Coverage must be in this DAG so the temp BAM is not deleted first.
        # merge-filter still sees only the call tables, so merged.tab is unchanged.
        cov=lambda wildcards: expand(
            results("{sample}/{chrom}/coverage.tsv"),
            sample=wildcards.sample,
            chrom=config["chroms"],
        ),
    output:
        results("{sample}/merged.tab"),
    resources:
        mem_mb=lambda wc, attempt: 8000 * attempt,
        runtime=lambda wc, attempt: _cap(MERGE_RUNTIME_MIN * attempt, "short"),
    params:
        beds=merge_filter_bed_args(),
    conda:
        _CONDA_ENV
    shell:
        "arcsv2 merge-filter {input.tabs:q} {params.beds} -o {output:q}"


rule context:
    """Context columns for the f2 model. Does not rewrite merged.tab.

    PYTHONPATH=python loads this repo so an image built before ml-context still runs it.
    """
    input:
        calls=context_calls,
        coverage=lambda wildcards: expand(
            results("{sample}/{chrom}/coverage.tsv"),
            sample=wildcards.sample,
            chrom=config["chroms"],
        ),
    output:
        results("{sample}/context.tab"),
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
        runtime=lambda wc, attempt: _cap(CLINICAL_RUNTIME_MIN * attempt, "short"),
    params:
        reference=config["reference"],
        # Feature BEDs for the model. merge_filter_bed_args() reads
        # simple_repeats / segdups / blacklist on its own.
        gaps=config.get("context_gaps", ""),
        segdups=config.get("context_segdups", ""),
        simple_repeats=config.get("context_simple_repeats", ""),
        coverage_flags=context_coverage_args,
    conda:
        _CONDA_ENV
    shell:
        "PYTHONPATH=python arcsv2 ml-context --calls {input.calls:q} "
        "{params.coverage_flags} -R {params.reference:q} --gaps {params.gaps:q} "
        "--segdups {params.segdups:q} --simple-repeats {params.simple_repeats:q} "
        "-o {output:q}"


rule predict:
    input:
        results("{sample}/context.tab"),
    output:
        results("{sample}/scored.tab"),
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
        runtime=lambda wc, attempt: _cap(CLINICAL_RUNTIME_MIN * attempt, "short"),
    params:
        model=clinical_model(),
    conda:
        _CONDA_ENV
    shell:
        "PYTHONPATH=python arcsv2 ml-predict --model {params.model:q} "
        "--calls {input:q} -o {output:q}"


rule vcf:
    input:
        results("{sample}/scored.tab"),
    output:
        vcf=results("{sample}/{sample}.arcsv2.vcf.gz"),
        tbi=results("{sample}/{sample}.arcsv2.vcf.gz.tbi"),
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
        runtime=lambda wc, attempt: _cap(CLINICAL_RUNTIME_MIN * attempt, "short"),
    params:
        reference=config["reference"],
        model=clinical_model(),
    conda:
        _CONDA_ENV
    shell:
        "PYTHONPATH=python arcsv2 ml-vcf --calls {input:q} --sample {wildcards.sample:q} "
        "-R {params.reference:q} --model-name {params.model:q} -o {output.vcf:q}"


rule clinical_all:
    """Scored table and VCF for every sample. No haplotypes, labels, or dataset."""
    input:
        expand(results("{sample}/scored.tab"), sample=config["samples"]),
        expand(results("{sample}/{sample}.arcsv2.vcf.gz"), sample=config["samples"]),
        expand(results("{sample}/{sample}.arcsv2.vcf.gz.tbi"), sample=config["samples"]),


rule index_haps:
    """Build one haplotype index, then reject a too-small or unloadable .mmi.

    The size check is the HG00140 failure (stale index, mass no_hit labels).
    ``ml-label`` repeats it, with a smoke alignment, before mapping.
    """
    input:
        lambda wildcards: hap_fasta(wildcards.sample, wildcards.which),
    output:
        # Removed once label, the only consumer, has finished.
        temp(data("haps/{sample}.{which}.mmi")),
    resources:
        mem_mb=lambda wc, attempt: 16000 * attempt,
        runtime=lambda wc, attempt: _cap(index_runtime_min(wc) * attempt, "medium"),
    params:
        reference=config["reference"],
    conda:
        _CONDA_ENV
    shell:
        "minimap2 -d {output:q} {input:q} && "
        "arcsv2 mmi-validate {output:q} --fasta {input:q} --reference {params.reference:q}"

def label_mem_mb(_wildcards) -> int:
    return int(config.get("label_mem_mb", 32000))


def label_threads(_wildcards) -> int:
    return int(config.get("label_threads", config.get("threads", 4)))


rule label:
    input:
        calls=results("{sample}/merged.tab"),
        hap1=lambda wildcards: hap_fasta(wildcards.sample, "hap1"),
        hap2=lambda wildcards: hap_fasta(wildcards.sample, "hap2"),
        idx1=data("haps/{sample}.hap1.mmi"),
        idx2=data("haps/{sample}.hap2.mmi"),
    output:
        labels("{sample}.labeled.tsv"),
    threads: label_threads
    resources:
        cpus_per_task=lambda wc: label_threads(wc),
        mem_mb=lambda wc, attempt: label_mem_mb(wc) * attempt,
        runtime=lambda wc, attempt: _cap(label_runtime_min(wc) * attempt, "medium"),
    params:
        reference=config["reference"],
        unreliable=config.get("unreliable", ""),
        sequential="--sequential" if config.get("sequential") else "",
    conda:
        _CONDA_ENV
    shell:
        "arcsv2 ml-label --calls {input.calls:q} --reference {params.reference:q} "
        "--hap1 {input.hap1:q} --hap2 {input.hap2:q} "
        "--hap1-index {input.idx1:q} --hap2-index {input.idx2:q} "
        "--unreliable {params.unreliable:q} --threads {threads} {params.sequential} "
        "--sample {wildcards.sample:q} -o {output:q}"

rule dataset:
    input:
        expand(labels("{sample}.labeled.tsv"), sample=config["samples"]),
    output:
        tsv=labels("dataset.tsv"),
        summary=labels("dataset.summary.json"),
    resources:
        mem_mb=lambda wc, attempt: 4000 * attempt,
        runtime=lambda wc, attempt: _cap(DATASET_RUNTIME_MIN * attempt, "short"),
    conda:
        _CONDA_ENV
    shell:
        "arcsv2 ml-dataset {input:q} -o {output.tsv:q}"
