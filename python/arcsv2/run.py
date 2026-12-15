"""U2: end-to-end ``arcsv2 run`` orchestration (CRAM → per-chrom calls → merged.tab)."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from collections.abc import Callable
from pathlib import Path

from arcsv2.atomic_io import atomic_write_json
from arcsv2.beds import read_bed
from arcsv2.config import CallConfig
from arcsv2.fetch import (
    fai_lengths,
    fetch_log_line,
    fetch_uses_direct_slice,
    reference_mismatch,
    sq_lengths,
)
from arcsv2.input_checks import InputCheckError, validate_run_inputs, validate_run_inputs_early
from arcsv2.merge_filter import filter_and_merge, write_merged_table
from arcsv2.pipeline import call_sam, fasta_length
from arcsv2.regions import (
    RegionSpec,
    count_calls_near_splits,
    load_bundled_regions,
    load_region_file,
    mem_mb_for_bp,
    select_regions,
    split_points,
    whole_chromosome_regions,
)
from arcsv2.vcf import contigs_from_fai, sample_from_bam, write_vcf_gz

PRIMARY_CHROMS: tuple[str, ...] = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX",)

GRCH38_ALIASES = frozenset(
    {"grch38", "hg38", "grch38_full_analysis_set_plus_decoy_hla", "grch38_full_analysis_set_plus_decoy_hla.fa"}
)

GRCH38_REF_URL = (
    "s3://1000genomes/technical/reference/GRCh38_reference_genome/"
    "GRCh38_full_analysis_set_plus_decoy_hla.fa"
)
GRCH38_REF_NAME = "GRCh38_full_analysis_set_plus_decoy_hla.fa"
GRCH38_MIN_FA_BYTES = 2_800_000_000
# Uncompressed GRCh38_full_analysis_set_plus_decoy_hla.fa is ~3.04 GiB; reject
# doubled/corrupt caches from concurrent resume downloads (seen at ~6 GiB).
GRCH38_MAX_FA_BYTES = 3_500_000_000
# GRCh38 full analysis set, chr1. Used to turn on the bundled paper-filter BEDs.
GRCH38_CHR1_BP = 248_956_422
_PAPER_BED_NAMES = ("gaps.bed", "simple_repeats.bed", "segdups.bed")

S3_HTTPS = {
    "1000genomes": "https://s3.amazonaws.com/1000genomes",
}

USER_AGENT = "arcsv2-run/1"


def _resolve_url(url: str) -> str:
    if not url.startswith("s3://"):
        return url
    rest = url[5:]
    bucket, _, key = rest.partition("/")
    base = S3_HTTPS.get(bucket)
    if base is None:
        raise RuntimeError(
            f"Unknown S3 bucket {bucket!r}. Pass an https:// URL or a local FASTA path for --reference."
        )
    return f"{base}/{key}"


def default_cache_dir() -> Path:
    base = os.environ.get("ARCSV2_CACHE", "").strip()
    if base:
        return Path(base).expanduser()
    return Path.home() / ".cache" / "arcsv2"


def parse_chroms(chroms: str | None) -> tuple[str, ...]:
    if not chroms or not chroms.strip():
        return PRIMARY_CHROMS
    return tuple(c.strip() for c in chroms.replace(",", " ").split() if c.strip())


def resolve_threads(threads: str | int) -> int:
    """Core budget. ``auto`` is ``os.cpu_count()`` with no cap."""
    if isinstance(threads, str) and threads.lower() == "auto":
        return max(1, os.cpu_count() or 1)
    return max(1, int(threads))


def read_mem_available_mb() -> int | None:
    """``MemAvailable`` from ``/proc/meminfo``, or ``None`` when it cannot be read."""
    try:
        with open("/proc/meminfo", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) // 1024
    except OSError:
        return None
    return None


def resolve_jobs(
    cores: int,
    region_lengths_bp: list[int],
    *,
    threads_per_job: int = 1,
    mem_available_mb: int | None = None,
) -> tuple[int, int, int]:
    """Return ``(jobs, threads_per_job, mem_mb_per_task)``.

    Auto jobs are ``min(cores, regions, floor(free_mem / mem_per_task))``.
    ``mem_per_task`` uses the longest region, not the longest chromosome.
    When free memory cannot be read, memory does not limit the count.
    """
    per = max(1, int(threads_per_job))
    if not region_lengths_bp:
        return 1, per, mem_mb_for_bp(0)
    mem_mb = mem_mb_for_bp(max(region_lengths_bp))
    n_regions = len(region_lengths_bp)
    if mem_available_mb is None:
        mem_available_mb = read_mem_available_mb()
    if mem_available_mb is None or mem_mb <= 0:
        by_mem = n_regions
    else:
        by_mem = max(1, mem_available_mb // mem_mb)
    jobs = max(1, min(max(1, cores), n_regions, by_mem))
    return jobs, per, mem_mb


def _digest_file(path: Path, algo: str) -> str:
    h = hashlib.md5() if algo == "md5" else hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def _parse_checksum(text: str) -> tuple[str, str] | None:
    text = (text or "").strip()
    if not text or text.lower() == "none":
        return None
    if text.startswith("md5:"):
        return "md5", text[4:].lower()
    if text.startswith("sha256:"):
        return "sha256", text[7:].lower()
    if len(text) == 32 and all(c in "0123456789abcdef" for c in text.lower()):
        return "md5", text.lower()
    return "sha256", text.lower()


def download_with_progress(
    url: str,
    dest: Path,
    *,
    expected_checksum: str = "",
    on_progress: Callable[[int, int | None], None] | None = None,
    max_bytes: int | None = None,
) -> None:
    """Download ``url`` to ``dest`` with optional resume and checksum verify."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    lock = dest.with_suffix(dest.suffix + ".lock")
    lock_fh = None
    try:
        lock_fh = lock.open("a+b")
        try:
            if sys.platform == "win32":
                import msvcrt

                msvcrt.locking(lock_fh.fileno(), msvcrt.LK_LOCK, 1)
            else:
                import fcntl

                fcntl.flock(lock_fh.fileno(), fcntl.LOCK_EX)
        except OSError:
            pass
        parsed = _parse_checksum(expected_checksum)
        if parsed and dest.is_file():
            algo, expected = parsed
            if _digest_file(dest, algo) == expected:
                return
        if (
            dest.is_file()
            and dest.stat().st_size >= GRCH38_MIN_FA_BYTES
            and (max_bytes is None or dest.stat().st_size <= max_bytes)
            and not parsed
        ):
            return
        resolved = _resolve_url(url)
        tmp = dest.with_suffix(dest.suffix + ".partial")
        existing = tmp.stat().st_size if tmp.is_file() else 0
        if max_bytes is not None and existing > max_bytes:
            tmp.unlink(missing_ok=True)
            existing = 0
        headers = {"User-Agent": USER_AGENT}
        if existing:
            headers["Range"] = f"bytes={existing}-"
        request = urllib.request.Request(resolved, headers=headers)
        with urllib.request.urlopen(request, timeout=120) as response:
            total_raw = response.headers.get("Content-Length")
            total = int(total_raw) + existing if total_raw and existing else (int(total_raw) if total_raw else None)
            status = getattr(response, "status", 200)
            if existing and status == 200:
                tmp.unlink(missing_ok=True)
                existing = 0
                if total_raw:
                    total = int(total_raw)
            if max_bytes is not None and total is not None and total > max_bytes:
                raise RuntimeError(
                    f"Download size {total} exceeds max_bytes={max_bytes} for {dest.name}; "
                    "refusing to write (possible corrupt resume)."
                )
            mode = "ab" if existing else "wb"
            written = existing
            with tmp.open(mode) as handle:
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    handle.write(chunk)
                    written += len(chunk)
                    if max_bytes is not None and written > max_bytes:
                        handle.close()
                        tmp.unlink(missing_ok=True)
                        raise RuntimeError(
                            f"Download exceeded max_bytes={max_bytes} for {dest.name}; "
                            "removed partial (concurrent resume corruption)."
                        )
                    if on_progress:
                        on_progress(written, total)
        if parsed:
            algo, expected = parsed
            digest = _digest_file(tmp, algo)
            if digest != expected:
                tmp.unlink(missing_ok=True)
                raise RuntimeError(
                    f"Checksum mismatch for {dest.name}: got {algo}:{digest}, expected {algo}:{expected}"
                )
        tmp.replace(dest)
    finally:
        if lock_fh is not None:
            try:
                if sys.platform == "win32":
                    import msvcrt

                    lock_fh.seek(0)
                    msvcrt.locking(lock_fh.fileno(), msvcrt.LK_UNLCK, 1)
                else:
                    import fcntl

                    fcntl.flock(lock_fh.fileno(), fcntl.LOCK_UN)
            except OSError:
                pass
            lock_fh.close()
            lock.unlink(missing_ok=True)


def _gaps_from_fasta(fasta: Path, out_bed: Path) -> None:
    """Write half-open N-run intervals (same rule as scripts/make_ref_beds.py)."""
    intervals: list[tuple[str, int, int]] = []
    chrom = ""
    pos = 0
    run_start: int | None = None
    with fasta.open("rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if chrom and run_start is not None:
                    intervals.append((chrom, run_start, pos))
                    run_start = None
                chrom = line[1:].split()[0]
                pos = 0
                continue
            for base in line.strip():
                if base in "Nn":
                    if run_start is None:
                        run_start = pos
                elif run_start is not None:
                    intervals.append((chrom, run_start, pos))
                    run_start = None
                pos += 1
        if chrom and run_start is not None:
            intervals.append((chrom, run_start, pos))
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    with out_bed.open("w", encoding="utf-8", newline="\n") as bed:
        for chrom_name, start, end in intervals:
            bed.write(f"{chrom_name}\t{start}\t{end}\n")


def _write_fai_from_fasta(fasta: Path, fai: Path) -> None:
    """Minimal .fai for small FASTAs when samtools is unavailable (tests only)."""
    text = fasta.read_text(encoding="utf-8", errors="replace")
    lines_out: list[str] = []
    name = ""
    length = 0
    line_bases = 0
    offset = 0
    pos = 0
    while pos < len(text):
        line_end = text.find("\n", pos)
        if line_end < 0:
            line_end = len(text)
        raw = text[pos:line_end]
        pos = line_end + 1
        if raw.startswith(">"):
            if name:
                lines_out.append(f"{name}\t{length}\t{offset}\t{line_bases}\t{line_bases + 1}\n")
            name = raw[1:].split()[0]
            length = 0
            line_bases = 0
            offset = pos
            continue
        strip = raw.strip()
        if strip:
            length += len(strip)
            line_bases = len(strip)
    if name:
        lines_out.append(f"{name}\t{length}\t{offset}\t{line_bases}\t{line_bases + 1}\n")
    fai.write_text("".join(lines_out), encoding="utf-8")


def ensure_fai(fasta: Path) -> Path:
    fai = fasta.with_suffix(fasta.suffix + ".fai") if fasta.suffix else Path(str(fasta) + ".fai")
    if not fai.is_file():
        if shutil.which("samtools"):
            _run_samtools(["faidx", str(fasta)])
        else:
            _write_fai_from_fasta(fasta, fai)
    return fai


def resolve_reference(reference: str, *, cache_dir: Path | None = None) -> tuple[Path, Path]:
    """Return (fasta, gaps.bed). ``reference`` may be GRCh38 alias or a local path."""
    ref = reference.strip()
    if ref.lower() in GRCH38_ALIASES or ref.upper() == "GRCH38":
        root = (cache_dir or default_cache_dir()) / "GRCh38"
        fasta = root / GRCH38_REF_NAME
        gaps = root / "gaps.bed"
        size = fasta.stat().st_size if fasta.is_file() else 0
        if size > GRCH38_MAX_FA_BYTES:
            print(
                f"Removing oversized/corrupt reference cache ({size} bytes) at {fasta}",
                file=sys.stderr,
                flush=True,
            )
            fasta.unlink(missing_ok=True)
            fasta.with_suffix(fasta.suffix + ".fai").unlink(missing_ok=True)
            fasta.with_suffix(fasta.suffix + ".partial").unlink(missing_ok=True)
            size = 0
        if size < GRCH38_MIN_FA_BYTES:
            last_pct = [-1]

            def progress(done: int, total: int | None) -> None:
                if total:
                    pct = min(100, int(100 * done / total))
                    if pct != last_pct[0] and pct % 5 == 0:
                        mb = done // (1024 * 1024)
                        tot_mb = total // (1024 * 1024)
                        print(f"  reference download: {pct}% ({mb}/{tot_mb} MiB)", file=sys.stderr, flush=True)
                        last_pct[0] = pct

            print(f"Downloading GRCh38 reference to {fasta} …", file=sys.stderr, flush=True)
            download_with_progress(
                GRCH38_REF_URL, fasta, on_progress=progress, max_bytes=GRCH38_MAX_FA_BYTES
            )
        ensure_fai(fasta)
        if not gaps.is_file():
            print(f"Building {gaps.name} from reference N-runs …", file=sys.stderr, flush=True)
            _gaps_from_fasta(fasta, gaps)
        return fasta, gaps
    fasta = Path(ref).expanduser().resolve()
    if not fasta.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {fasta}")
    ensure_fai(fasta)
    gaps = fasta.parent / "gaps.bed"
    if not gaps.is_file():
        _gaps_from_fasta(fasta, gaps)
    return fasta, gaps


def _run_samtools(args: list[str]) -> None:
    exe = shutil.which("samtools")
    if not exe:
        raise RuntimeError("samtools is required on PATH for arcsv2 run (indexing and CRAM extraction).")
    proc = subprocess.run([exe, *args], capture_output=True, text=True)
    if proc.returncode != 0:
        msg = (proc.stderr or proc.stdout or "").strip()
        raise RuntimeError(f"samtools {' '.join(args)} failed: {msg}")


def ensure_index(reads: Path) -> None:
    if reads.suffix == ".cram":
        idx = Path(str(reads) + ".crai")
        if not idx.is_file():
            _run_samtools(["index", str(reads)])
        return
    if reads.suffix in (".bam", ".sam"):
        idx = reads.with_suffix(reads.suffix + ".bai") if reads.suffix == ".bam" else None
        if idx and not idx.is_file():
            _run_samtools(["index", str(reads)])


def fai_chroms(fai: Path) -> list[str]:
    names: list[str] = []
    with fai.open(encoding="utf-8") as handle:
        for line in handle:
            if line.strip():
                names.append(line.split("\t", 1)[0])
    return names


def detect_chrom_style(reads: Path, fai: Path, chroms: tuple[str, ...]) -> tuple[str, ...]:
    """Map requested chrom names to names present in the reference index."""
    del reads
    ref_names = set(fai_chroms(fai))
    if all(c in ref_names for c in chroms):
        return chroms
    alt = tuple(c[3:] if c.startswith("chr") else f"chr{c}" for c in chroms)
    if all(c in ref_names for c in alt):
        return alt
    missing = [c for c in chroms if c not in ref_names][:5]
    raise InputCheckError(
        f"Chromosome names not in reference index: {', '.join(missing)}.",
        "Set --chroms to names that match the FASTA (e.g. chr20 vs 20).",
    )


def cram_reference_warning(reads: Path, fasta: Path) -> str | None:
    try:
        import pysam
    except ImportError:
        return None
    try:
        with pysam.AlignmentFile(str(reads), "rb") as handle:
            cram_ref = handle.header.get("HD", {}).get("SQ", [])
            if not cram_ref:
                return None
            # Best-effort: compare first SQ length to fai
            fai = fasta.with_suffix(fasta.suffix + ".fai") if fasta.suffix else Path(str(fasta) + ".fai")
            if not fai.is_file():
                return None
            sq0 = handle.header.references[0] if handle.header.references else None
            if sq0 and sq0 not in fai_chroms(fai):
                return (
                    f"CRAM header references contig {sq0!r} which is not in {fasta.name}; "
                    "ensure -T/--reference matches the CRAM encoding."
                )
    except (OSError, ValueError):
        return None
    return None


def estimate_read_stats(reads: Path, reference: Path, *, max_reads: int = 20_000) -> tuple[int | None, int | None]:
    """Median read length and insert size from a small header scan."""
    try:
        import pysam
    except ImportError:
        return None, None
    lengths: list[int] = []
    isizes: list[int] = []
    try:
        kwargs = {}
        if str(reads).lower().endswith(".cram") and reference.is_file():
            kwargs["reference_filename"] = str(reference)
        with pysam.AlignmentFile(str(reads), "rb", **kwargs) as handle:
            for i, read in enumerate(handle):
                if i >= max_reads:
                    break
                if read.query_length:
                    lengths.append(int(read.query_length))
                if read.is_paired and read.is_proper_pair and not read.is_unmapped and read.template_length:
                    isizes.append(abs(int(read.template_length)))
    except (OSError, ValueError, TypeError):
        return None, None
    if not lengths:
        return None, None
    lengths.sort()
    med_len = lengths[len(lengths) // 2]
    med_isize = None
    if isizes:
        isizes.sort()
        med_isize = isizes[len(isizes) // 2]
    return med_len, med_isize


def read_alignment_header(reads: Path, reference: Path) -> str:
    """SAM header from ``samtools view -H``. One read per sample."""
    samtools = shutil.which("samtools")
    if not samtools:
        raise RuntimeError("samtools is required on PATH for arcsv2 run.")
    proc = subprocess.run(
        [samtools, "view", "-H", "-T", str(reference), str(reads)],
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        msg = (proc.stderr or proc.stdout or "").strip()
        raise RuntimeError(f"samtools view -H failed for {reads.name}: {msg}")
    return proc.stdout


def check_input_reference(header: str, fasta: Path) -> None:
    """Fail when ``@SQ`` lengths disagree with the reference ``.fai``.

    A header that contains chr1 uses :func:`reference_mismatch` (chr1–chr22,
    chrX, and the chr1 length). A regional BAM, such as the demo, is checked
    only on contigs present in both the header and the fai.
    """
    config_lengths = fai_lengths(str(fasta))
    seen = sq_lengths(header)
    if "chr1" in seen:
        message = reference_mismatch(header, config_lengths)
        if message:
            raise RuntimeError(message)
        return
    for name, length in seen.items():
        config_len = config_lengths.get(name)
        if config_len is not None and config_len != length:
            raise RuntimeError(
                f"reference mismatch: input uses {name} length {length}, "
                f"config reference is {name} length {config_len}"
            )


def extract_chrom_bam(
    reads: Path,
    reference: Path,
    chrom: str,
    dest_bam: Path,
    *,
    fetch_sort: str = "auto",
    header: str = "",
) -> Path:
    """Write one chromosome BAM the same way ``fetch_region`` does, then index it."""
    dest_bam.parent.mkdir(parents=True, exist_ok=True)
    bai = dest_bam.with_suffix(dest_bam.suffix + ".bai")
    if dest_bam.is_file() and dest_bam.stat().st_size > 0 and bai.is_file():
        return dest_bam
    samtools = shutil.which("samtools")
    if not samtools:
        raise RuntimeError("samtools is required on PATH for arcsv2 run.")
    direct = fetch_uses_direct_slice(fetch_sort, header)
    print(fetch_log_line(fetch_sort, header), file=sys.stderr)
    tmp = dest_bam.with_suffix(".bam.tmp")
    tmp.unlink(missing_ok=True)
    if direct:
        proc = subprocess.run(
            [samtools, "view", "-1", "-T", str(reference), "-o", str(tmp), str(reads), chrom],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            tmp.unlink(missing_ok=True)
            raise RuntimeError(f"Failed to extract {chrom} from {reads.name}: {(proc.stderr or '').strip()}")
    else:
        err_path = tmp.with_suffix(".err")
        with err_path.open("w", encoding="utf-8") as err:
            view = subprocess.Popen(
                [samtools, "view", "-u", "-T", str(reference), str(reads), chrom],
                stdout=subprocess.PIPE,
                stderr=err,
            )
            assert view.stdout is not None
            sort = subprocess.run(
                [samtools, "sort", "-l", "1", "-o", str(tmp)],
                stdin=view.stdout,
                stderr=err,
            )
            view.stdout.close()
            view.wait()
        err_text = err_path.read_text(encoding="utf-8", errors="replace") if err_path.is_file() else ""
        err_path.unlink(missing_ok=True)
        if view.returncode != 0 or sort.returncode != 0:
            tmp.unlink(missing_ok=True)
            raise RuntimeError(f"Failed to extract {chrom} from {reads.name}: {err_text.strip()}")
    tmp.replace(dest_bam)
    _run_samtools(["index", str(dest_bam), str(bai)])
    return dest_bam


def merge_chrom_tables(
    tables: list[Path],
    out_merged: Path,
    *,
    sample: str = "SAMPLE",
    gaps_bed: Path | None = None,
    simple_repeats: Path | None = None,
    segdups: Path | None = None,
    blacklist: Path | None = None,
    min_size: int = 50,
    sample_mode: str = "per_table",
) -> int:
    """Write ``merged.tab``. Default ``per_table`` matches the Snakemake merge-filter CLI."""
    present = [table for table in tables if table.is_file()]
    merged = filter_and_merge(
        present,
        simple_repeats=simple_repeats,
        segdups=segdups,
        blacklist=blacklist,
        gaps=gaps_bed,
        min_size=min_size,
        sample_mode=sample_mode,
        sample=sample,
    )
    write_merged_table(merged, out_merged)
    return len(merged)


def _summarize_calls(tables: list[Path]) -> dict[str, object]:
    by_type: dict[str, int] = {}
    size_bins = {"50-499": 0, "500-4999": 0, "5000-49999": 0, "50000+": 0}
    total = 0
    for table in tables:
        if not table.is_file():
            continue
        lines = table.read_text(encoding="utf-8").splitlines()
        if len(lines) < 2:
            continue
        header = lines[0].split("\t")
        for line in lines[1:]:
            if not line.strip():
                continue
            row = dict(zip(header, line.split("\t")))
            total += 1
            st = row.get("svtype") or "UNK"
            by_type[st] = by_type.get(st, 0) + 1
            try:
                length = int(float(row.get("len_affected", 0)))
            except ValueError:
                length = 0
            if length < 500:
                size_bins["50-499"] += 1
            elif length < 5000:
                size_bins["500-4999"] += 1
            elif length < 50000:
                size_bins["5000-49999"] += 1
            else:
                size_bins["50000+"] += 1
    return {"total": total, "by_type": by_type, "size_bins": size_bins}


def _call_one_region(
    chrom: str,
    bam: Path,
    reference: Path,
    gaps_path: Path,
    out_tab: Path,
    cfg: CallConfig,
    start: int | None = None,
    end: int | None = None,
) -> None:
    """Same arguments ``arcsv2 call --region`` passes to ``call_sam``."""
    gap_list = read_bed(gaps_path, chrom) if gaps_path.is_file() else []
    chrom_len = fasta_length(str(reference), chrom)
    call_sam(
        str(bam),
        str(out_tab),
        cfg,
        chrom=chrom,
        chrom_len=chrom_len,
        gaps=gap_list,
        start=start,
        end=end,
        reference=str(reference),
    )


def bundled_grch38_bed_dir() -> Path | None:
    """Directory with the validated GRCh38 gaps, segdups, and simple-repeat BEDs."""
    candidates: list[Path] = []
    env = os.environ.get("ARCSV2_REF_BEDS", "").strip()
    if env:
        candidates.append(Path(env))
    candidates.append(Path("/opt/arcsv2/ref_beds/GRCh38"))
    candidates.append(Path(__file__).resolve().parents[2] / "export" / "ref_beds" / "GRCh38")
    for directory in candidates:
        if all((directory / name).is_file() for name in _PAPER_BED_NAMES):
            return directory
    return None


def reference_is_grch38(fasta: Path) -> bool:
    return fai_lengths(str(fasta)).get("chr1") == GRCH38_CHR1_BP


def select_run_beds(
    *,
    fasta: Path,
    default_gaps: Path,
    gaps: Path | None = None,
    simple_repeats: Path | None = None,
    segdups: Path | None = None,
    blacklist: Path | None = None,
    paper_filter: bool | None = None,
) -> tuple[Path, Path | None, Path | None, Path | None, str | None]:
    """Choose gap and paper-filter BEDs.

    Returns ``(gaps, simple_repeats, segdups, blacklist, warning)``.
    ``paper_filter=False`` is ``--no-paper-filter`` (gaps only). ``None`` turns
    the paper filter on when chr1 is the GRCh38 length and a bundled BED dir
    is present. Explicit BED paths are kept. Blacklist stays off unless passed.
    """
    if paper_filter is False:
        return (gaps or default_gaps), None, None, None, None
    use_defaults = paper_filter is True or reference_is_grch38(fasta)
    bundled = bundled_grch38_bed_dir() if use_defaults else None
    gaps_out = gaps
    repeats_out = simple_repeats
    segdups_out = segdups
    warning = None
    if use_defaults and bundled is not None:
        if gaps_out is None:
            gaps_out = bundled / "gaps.bed"
        if repeats_out is None:
            repeats_out = bundled / "simple_repeats.bed"
        if segdups_out is None:
            segdups_out = bundled / "segdups.bed"
    if gaps_out is None:
        gaps_out = default_gaps
    if use_defaults and (repeats_out is None or segdups_out is None) and simple_repeats is None and segdups is None:
        warning = (
            "GRCh38 simple_repeats.bed and segdups.bed were not found; "
            "both the call gaps (FASTA N-runs) and the merge filter differ from the validated runs"
        )
    elif not use_defaults and simple_repeats is None and segdups is None and blacklist is None:
        warning = (
            "paper filter is off (reference chr1 length is not 248956422); merge-filter uses gaps only"
        )
    return gaps_out, repeats_out, segdups_out, blacklist, warning


def _file_sha256(path: Path | None) -> str | None:
    if path is None or not Path(path).is_file():
        return None
    return _digest_file(Path(path), "sha256")


def peak_rss_mb() -> float | None:
    """Peak resident set of this process, in megabytes."""
    if sys.platform == "win32":
        try:
            import ctypes
            from ctypes import wintypes

            class _Counters(ctypes.Structure):
                _fields_ = [
                    ("cb", wintypes.DWORD),
                    ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t),
                    ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t),
                    ("PeakPagefileUsage", ctypes.c_size_t),
                ]

            counters = _Counters()
            counters.cb = ctypes.sizeof(counters)
            kernel = ctypes.WinDLL("kernel32", use_last_error=True)
            psapi = ctypes.WinDLL("psapi", use_last_error=True)
            kernel.GetCurrentProcess.restype = wintypes.HANDLE
            psapi.GetProcessMemoryInfo.argtypes = [
                wintypes.HANDLE,
                ctypes.POINTER(_Counters),
                wintypes.DWORD,
            ]
            psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
            if psapi.GetProcessMemoryInfo(kernel.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
                return counters.PeakWorkingSetSize / (1024 * 1024)
        except (AttributeError, OSError):
            return None
        return None
    try:
        import resource

        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    except (ImportError, AttributeError, OSError, ValueError):
        return None
    if sys.platform == "darwin":
        return rss / (1024 * 1024)
    return rss / 1024


def _record_region_resources(out_tab: Path, wall_sec: float, peak_mb: float | None) -> None:
    path = out_tab.with_name("stage_times.json")
    payload: dict = {}
    if path.is_file():
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            payload = {}
    payload["wall_sec"] = round(wall_sec, 3)
    if peak_mb is not None:
        payload["peak_rss_mb"] = round(peak_mb, 1)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def _extract_job(spec: dict) -> dict:
    """Extract one chromosome BAM. Regions of that chromosome are called later."""
    bam = extract_chrom_bam(
        Path(spec["reads"]),
        Path(spec["reference"]),
        spec["chrom"],
        Path(spec["bam"]),
        fetch_sort=spec["fetch_sort"],
        header=spec["header"],
    )
    return {"chrom": spec["chrom"], "bam": str(bam)}


def _region_job(spec: dict) -> dict:
    """Call one region from an extracted BAM. The parent deletes the BAM."""
    out_tab = Path(spec["out_tab"])
    started = time.perf_counter()
    _call_one_region(
        spec["chrom"],
        Path(spec["bam"]),
        Path(spec["reference"]),
        Path(spec["gaps"]),
        out_tab,
        CallConfig.model_validate(spec["cfg"]),
        start=spec["start"],
        end=spec["end"],
    )
    wall = time.perf_counter() - started
    peak = peak_rss_mb()
    _record_region_resources(out_tab, wall, peak)
    return {
        "chrom": spec["chrom"],
        "start": spec["start"],
        "end": spec["end"],
        "span": spec["span"],
        "wall_sec": wall,
        "peak_rss_mb": peak,
        "tab": str(out_tab),
    }


def _delete_chrom_bam(bam: Path) -> None:
    bam.unlink(missing_ok=True)
    bam.with_suffix(bam.suffix + ".bai").unlink(missing_ok=True)


def _map_jobs(jobs: int, fn: Callable, items: list[dict]) -> list[dict]:
    if jobs <= 1 or len(items) <= 1:
        return [fn(item) for item in items]
    from concurrent.futures import ProcessPoolExecutor

    with ProcessPoolExecutor(max_workers=jobs) as pool:
        return list(pool.map(fn, items))


def _write_sample_vcf(merged: Path, fasta: Path, sample: str, dest: Path) -> None:
    lines = merged.read_text(encoding="utf-8").splitlines()
    if not lines:
        rows: list[dict[str, str]] = []
    else:
        header = lines[0].split("\t")
        rows = [dict(zip(header, line.split("\t"))) for line in lines[1:] if line]
    write_vcf_gz(rows, dest, sample, contigs_from_fai(fasta), model=None)


def _apply_job_count(
    threads: int,
    jobs: int | None,
    region_lengths_bp: list[int],
    *,
    threads_per_job: int = 1,
    mem_available_mb: int | None = None,
) -> tuple[int, int, int]:
    per = max(1, int(threads_per_job))
    if jobs is None:
        return resolve_jobs(
            threads,
            region_lengths_bp,
            threads_per_job=per,
            mem_available_mb=mem_available_mb,
        )
    chosen = max(1, int(jobs))
    mem_mb = mem_mb_for_bp(max(region_lengths_bp) if region_lengths_bp else 0)
    return chosen, per, mem_mb


def resolve_run_regions(regions: str, chroms: str | None) -> list[RegionSpec]:
    """``default`` is the lab list. ``whole`` is one region per chromosome.

    With ``whole`` and no ``--chroms``, the chromosomes are ``PRIMARY_CHROMS``
    (chr1–22 and chrX), which is the 1.9.0 set. With the lab list and no
    ``--chroms``, chromosomes are those in the file (no chrX, no chrY).
    """
    mode = (regions or "default").strip()
    requested = parse_chroms(chroms) if chroms and str(chroms).strip() else None
    if mode == "whole":
        names = requested if requested is not None else PRIMARY_CHROMS
        return whole_chromosome_regions(names)
    loaded = load_bundled_regions() if mode == "default" else load_region_file(Path(mode).expanduser())
    if requested is None:
        return loaded
    return select_regions(loaded, requested)


def _region_tab(sample_root: Path, region: RegionSpec) -> Path:
    if region.span:
        return sample_root / region.chrom / region.span / "arcsv_out.tab"
    return sample_root / region.chrom / "arcsv_out.tab"


def _chrom_bp(fasta: Path, chrom: str) -> int:
    try:
        length = fasta_length(str(fasta), chrom)
    except (OSError, ValueError):
        length = None
    if not length:
        return 100_000_000
    return int(length)


def _merged_spans(path: Path) -> list[tuple[str, int, int]]:
    if not path.is_file():
        return []
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 2:
        return []
    header = lines[0].split("\t")
    rows: list[tuple[str, int, int]] = []
    for line in lines[1:]:
        if not line.strip():
            continue
        row = dict(zip(header, line.split("\t")))
        try:
            rows.append((row["chrom"], int(float(row["minbp"])), int(float(row["maxbp"]))))
        except (KeyError, TypeError, ValueError):
            continue
    return rows


def run_sample(
    *,
    reads: Path,
    reference: str,
    out_dir: Path,
    chroms: str | None = None,
    regions: str = "default",
    threads: str | int = "auto",
    jobs: int | None = None,
    threads_per_job: int = 1,
    fetch_sort: str = "auto",
    keep_work: bool = False,
    gaps: Path | None = None,
    simple_repeats: Path | None = None,
    segdups: Path | None = None,
    blacklist: Path | None = None,
    paper_filter: bool | None = None,
    seed: int = 204178949,
    engine: str = "rust",
    min_size: int = 50,
    nest_sample_dir: bool = True,
) -> dict[str, object]:
    """Extract each chromosome once, call each region, then merge-filter."""
    t0 = time.perf_counter()
    reads = reads.expanduser().resolve()
    out_dir = out_dir.expanduser().resolve()
    region_list = resolve_run_regions(regions, chroms)
    requested = tuple(dict.fromkeys(region.chrom for region in region_list))
    validate_run_inputs_early(reads, reference, out_dir, requested)

    fasta, gaps_path = resolve_reference(reference)
    ensure_index(reads)
    sample = sample_from_bam(reads, default=reads.stem)
    warn = cram_reference_warning(reads, fasta)
    if warn:
        print(f"Warning: {warn}", file=sys.stderr)

    fai = ensure_fai(fasta)
    chrom_list = detect_chrom_style(reads, fai, requested)
    name_map = dict(zip(requested, chrom_list))
    region_list = [
        RegionSpec(name_map[region.chrom], region.start, region.end, region.span) for region in region_list
    ]
    med_rlen, med_isize = estimate_read_stats(reads, fasta)
    chrom_bp = {chrom: _chrom_bp(fasta, chrom) for chrom in chrom_list}
    region_bp = [region.length_bp(chrom_bp[region.chrom]) for region in region_list]
    mem_mb = mem_mb_for_bp(max(region_bp) if region_bp else 0)
    validate_run_inputs(
        reads,
        reference,
        out_dir,
        chrom_list,
        fasta,
        median_read_length=med_rlen,
        job_mem_mb=mem_mb,
    )

    if fetch_sort not in ("auto", "always", "never"):
        raise ValueError("fetch_sort must be auto, always, or never")
    header = read_alignment_header(reads, fasta)
    check_input_reference(header, fasta)

    gaps_path, repeats_path, segdups_path, blacklist_path, bed_warning = select_run_beds(
        fasta=fasta,
        default_gaps=gaps_path,
        gaps=gaps,
        simple_repeats=simple_repeats,
        segdups=segdups,
        blacklist=blacklist,
        paper_filter=paper_filter,
    )
    if bed_warning:
        print(f"Warning: {bed_warning}", file=sys.stderr)

    thread_n = resolve_threads(threads)
    job_n, threads_per_job, mem_mb = _apply_job_count(
        thread_n,
        jobs,
        region_bp,
        threads_per_job=threads_per_job,
    )
    cfg = CallConfig(seed=seed, threads=threads_per_job, engine=engine)
    mem_gb = mem_mb / 1024
    print(
        f"regions={len(region_list)} jobs={job_n} threads_per_job={threads_per_job} "
        f"mem_per_task≈{mem_gb:.1f} GB"
    )

    work = out_dir / "_work"
    work.mkdir(parents=True, exist_ok=True)
    sample_root = (out_dir / sample) if nest_sample_dir else out_dir
    sample_root.mkdir(parents=True, exist_ok=True)

    tab_for = {region: _region_tab(sample_root, region) for region in region_list}
    pending_regions = [
        region
        for region in region_list
        if not (tab_for[region].is_file() and tab_for[region].stat().st_size > 0)
    ]
    pending_chroms = list(dict.fromkeys(region.chrom for region in pending_regions))
    pending_chroms.sort(key=lambda chrom: chrom_bp[chrom], reverse=True)

    def _progress(**fields: object) -> None:
        try:
            path = sample_root / "progress.json"
            payload: dict[str, object] = {}
            if path.is_file():
                import json as _json

                payload.update(_json.loads(path.read_text(encoding="utf-8")))
            payload.update(fields)
            payload["updated_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
            atomic_write_json(path, payload)
        except Exception:
            pass

    _progress(
        stage="extract" if pending_regions else "call",
        percent=5.0 if pending_regions else 50.0,
        started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        chroms=list(chrom_list),
        n_chroms=len(chrom_list),
        n_regions=len(region_list),
        jobs=job_n,
        threads_per_job=threads_per_job,
        mem_per_task_mb=mem_mb,
    )

    bam_for = {chrom: work / f"{chrom}.bam" for chrom in pending_chroms}
    extract_specs = [
        {
            "chrom": chrom,
            "bam": str(bam_for[chrom]),
            "reads": str(reads),
            "reference": str(fasta),
            "fetch_sort": fetch_sort,
            "header": header,
        }
        for chrom in pending_chroms
    ]
    for extracted in _map_jobs(job_n, _extract_job, extract_specs):
        bam_for[extracted["chrom"]] = Path(extracted["bam"])

    call_regions = sorted(pending_regions, key=lambda region: region.length_bp(chrom_bp[region.chrom]), reverse=True)
    call_specs = [
        {
            "chrom": region.chrom,
            "start": region.start,
            "end": region.end,
            "span": region.span,
            "bam": str(bam_for[region.chrom]),
            "out_tab": str(tab_for[region]),
            "reference": str(fasta),
            "gaps": str(gaps_path),
            "cfg": cfg.model_dump(),
        }
        for region in call_regions
    ]
    region_times: dict[tuple, dict] = {}
    finished = 0

    def _take_region(result: dict) -> None:
        nonlocal finished
        finished += 1
        region_times[(result["chrom"], result["start"], result["end"], result["span"])] = result
        chrom = result["chrom"]
        still = [
            item
            for item in call_specs
            if item["chrom"] == chrom and (item["chrom"], item["start"], item["end"], item["span"]) not in region_times
        ]
        if not still and not keep_work:
            _delete_chrom_bam(bam_for[chrom])
        _progress(
            stage="call",
            percent=10.0 + 70.0 * (finished / max(1, len(call_specs) or 1)),
            done_regions=finished,
            n_regions=len(region_list),
        )

    if job_n <= 1 or len(call_specs) <= 1:
        for spec in call_specs:
            _take_region(_region_job(spec))
    else:
        from concurrent.futures import ProcessPoolExecutor, as_completed

        with ProcessPoolExecutor(max_workers=job_n) as pool:
            futures = [pool.submit(_region_job, spec) for spec in call_specs]
            for future in as_completed(futures):
                _take_region(future.result())

    _progress(stage="merge", percent=90.0)

    ordered_tabs = [tab_for[region] for region in region_list]
    merged = sample_root / "merged.tab"
    n_merged = merge_chrom_tables(
        ordered_tabs,
        merged,
        sample=sample,
        gaps_bed=gaps_path,
        simple_repeats=repeats_path,
        segdups=segdups_path,
        blacklist=blacklist_path,
        min_size=min_size,
        sample_mode="per_table",
    )
    sample_vcf = sample_root / f"{sample}.arcsv2.vcf.gz"
    vcf_error = None
    try:
        _write_sample_vcf(merged, fasta, sample, sample_vcf)
    except ImportError as exc:
        vcf_error = str(exc)
        print(f"Warning: sample VCF was not written ({exc}). merged.tab is complete.", file=sys.stderr)
        sample_vcf = None
    stats = _summarize_calls(ordered_tabs)
    points = split_points(region_list)
    near_split = count_calls_near_splits(_merged_spans(merged), points)
    elapsed = time.perf_counter() - t0
    chrom_times: dict[str, float] = {}
    region_stats: list[dict[str, object]] = []
    for region in region_list:
        found = region_times.get((region.chrom, region.start, region.end, region.span))
        wall = float(found["wall_sec"]) if found else None
        peak = found["peak_rss_mb"] if found else None
        if wall is not None:
            chrom_times[region.chrom] = chrom_times.get(region.chrom, 0.0) + wall
        region_stats.append(
            {
                "chrom": region.chrom,
                "start": region.start,
                "end": region.end,
                "span": region.span,
                "wall_sec": None if wall is None else round(wall, 3),
                "peak_rss_mb": None if peak is None else round(float(peak), 1),
                "skipped": found is None,
            }
        )
    _progress(stage="done", percent=100.0)
    coverage_x = None
    if chrom_list:
        try:
            from arcsv2.input_checks import estimate_coverage_x

            clen = fasta_length(str(fasta), chrom_list[0])
            coverage_x = estimate_coverage_x(reads, chrom_list[0], clen, med_rlen)
        except (OSError, ValueError):
            coverage_x = None

    import arcsv2

    beds = {
        "gaps": str(gaps_path),
        "simple_repeats": str(repeats_path) if repeats_path else None,
        "segdups": str(segdups_path) if segdups_path else None,
        "blacklist": str(blacklist_path) if blacklist_path else None,
    }
    meta: dict[str, object] = {
        "sample": sample,
        "coverage_x": coverage_x,
        "reference": str(fasta),
        "gaps": str(gaps_path),
        "beds": beds,
        "bed_sha256": {name: _file_sha256(Path(path) if path else None) for name, path in beds.items()},
        "paper_filter": bool(repeats_path or segdups_path or blacklist_path),
        "fetch_sort": fetch_sort,
        "regions_arg": regions,
        "chroms": list(chrom_list),
        "n_regions": len(region_list),
        "chrom_wall_sec": chrom_times,
        "region_stats": region_stats,
        "split_points": [{"chrom": chrom, "pos": pos} for chrom, pos in points],
        "merged_within_10kb_of_split": near_split,
        "threads": thread_n,
        "jobs": job_n,
        "threads_per_job": threads_per_job,
        "mem_per_task_mb": mem_mb,
        "median_read_length": med_rlen,
        "median_insert_size": med_isize,
        "merged_calls": n_merged,
        "stats": stats,
        "image_version": os.environ.get("ARCSV2_VERSION", "").strip() or arcsv2.__version__,
        "edition": os.environ.get("ARCSV2_EDITION", "").strip() or "full",
        "paths": {
            "out_dir": str(out_dir),
            "sample_dir": str(sample_root),
            "merged_tab": str(merged),
            "sample_vcf": str(sample_vcf) if sample_vcf else None,
            "chrom_tabs": [str(p) for p in ordered_tabs],
        },
        "runtime_sec": elapsed,
    }
    if vcf_error:
        meta["vcf_error"] = vcf_error
    if bed_warning:
        meta["bed_warning"] = bed_warning
    atomic_write_json(sample_root / "run_summary.json", meta)
    return meta


def print_run_summary(meta: dict[str, object]) -> None:
    stats = meta.get("stats") or {}
    by_type = stats.get("by_type") or {}
    size_bins = stats.get("size_bins") or {}
    paths = meta.get("paths") or {}
    print("")
    print("=== arcsv2 run summary ===")
    print(f"sample: {meta.get('sample')}")
    print(f"runtime: {float(meta.get('runtime_sec', 0)):.1f}s")
    mem_gb = float(meta.get("mem_per_task_mb") or 0) / 1024
    print(
        f"threads: {meta.get('threads')} ({meta.get('jobs')} task(s), "
        f"{meta.get('threads_per_job')} per task, mem_per_task≈{mem_gb:.1f} GB, "
        f"regions={meta.get('n_regions')})"
    )
    if meta.get("merged_within_10kb_of_split") is not None:
        print(f"merged calls within 10 kb of a split: {meta.get('merged_within_10kb_of_split')}")
    print(f"image: {meta.get('image_version')} ({meta.get('edition', 'full')})")
    if meta.get("median_read_length"):
        print(f"median read length: {meta.get('median_read_length')} bp")
    if meta.get("median_insert_size"):
        print(f"median insert size: {meta.get('median_insert_size')} bp")
    print(f"raw calls (all chroms): {stats.get('total', 0)}")
    print(f"merged/filtered (≥{50} bp): {meta.get('merged_calls')}")
    if by_type:
        print("by type:")
        for key in sorted(by_type):
            print(f"  {key}: {by_type[key]}")
    if size_bins:
        print("by affected length:")
        for key in ("50-499", "500-4999", "5000-49999", "50000+"):
            print(f"  {key} bp: {size_bins.get(key, 0)}")
    print("outputs:")
    print(f"  {paths.get('merged_tab')}")
    if paths.get("sample_vcf"):
        print(f"  {paths.get('sample_vcf')}")
    for p in paths.get("chrom_tabs") or []:
        vcf = Path(str(p)).with_name("arcsv_out.vcf.gz")
        if vcf.is_file():
            print(f"  {p}")
            print(f"  {vcf}")
        else:
            print(f"  {p}")
