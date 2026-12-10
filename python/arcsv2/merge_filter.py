"""Paper merge-filter (§4.9). Interval overlap is computed on sorted arrays."""

from __future__ import annotations

from pathlib import Path

from arcsv2.atomic_io import atomic_write_text
from arcsv2.beds import read_bed_by_chrom
from arcsv2.config import MERGED_COLUMNS


def _overlap_bp(start: int, end: int, intervals: list[tuple[int, int]]) -> int:
    """Overlap of half-open ``[start, end)`` with a sorted interval list."""
    if end <= start or not intervals:
        return 0
    total = 0
    for a, b in intervals:
        if b <= start:
            continue
        if a >= end:
            break
        total += max(0, min(end, b) - max(start, a))
    return total


def _frac(start: int, end: int, intervals: list[tuple[int, int]]) -> float:
    span = end - start
    if span <= 0:
        return 0.0
    return _overlap_bp(start, end, intervals) / span


def inslen_is_lower_bound(text: str | None) -> bool:
    """True when ``inslen`` is a minimum (``>N``) rather than a point estimate."""
    return ">" in (text or "")


def passes_filter(
    start: int,
    end: int,
    affected: int,
    *,
    simple_repeats: list[tuple[int, int]] | None = None,
    segdups: list[tuple[int, int]] | None = None,
    blacklist: list[tuple[int, int]] | None = None,
    gaps: list[tuple[int, int]] | None = None,
    min_affected: int = 50,
    length_is_lower_bound: bool = False,
) -> tuple[bool, str]:
    """Return whether one call survives §4.9, and the first reason it failed.

    A censored insertion length is a minimum, so it is not dropped for being short.
    """
    if affected < min_affected and not length_is_lower_bound:
        return False, "short"
    if _frac(start, end, simple_repeats or []) > 0.85:
        return False, "simple_repeat"
    if _frac(start, end, segdups or []) > 0.50:
        return False, "segdup"
    if _overlap_bp(start, end, blacklist or []) > 0:
        return False, "blacklist"
    if _overlap_bp(start, end, gaps or []) > 0:
        return False, "gap"
    return True, "PASS"


def reciprocal_overlap(a0: int, a1: int, b0: int, b1: int) -> float:
    inter = max(0, min(a1, b1) - max(a0, b0))
    if inter == 0:
        return 0.0
    return min(inter / (a1 - a0), inter / (b1 - b0))


def merge_calls(
    records: list[dict],
    *,
    n_samples: int,
) -> list[dict]:
    """Merge calls with ≥ 50% reciprocal overlap and the same class.

    Allele frequency is allele count / (2 × samples). ``records`` need
    ``chrom, start, end, sv_class, gt``.
    """
    grouped: dict[tuple, list[dict]] = {}
    for rec in records:
        grouped.setdefault((rec["chrom"], rec.get("sv_class") or rec.get("complextype") or rec.get("svtype")), []).append(rec)
    merged: list[dict] = []
    for (_chrom, _cls), group in grouped.items():
        group.sort(key=lambda r: (r["start"], r["end"]))
        clusters: list[list[dict]] = []
        for rec in group:
            placed = False
            for cluster in clusters:
                anchor = cluster[0]
                if reciprocal_overlap(rec["start"], rec["end"], anchor["start"], anchor["end"]) >= 0.5:
                    cluster.append(rec)
                    placed = True
                    break
            if not placed:
                clusters.append([rec])
        for cluster in clusters:
            # One dose per sample. A repeated call from the same sample keeps
            # the larger genotype (homozygous = 2, heterozygous = 1).
            per_sample: dict[str, int] = {}
            for i, rec in enumerate(cluster):
                sample = rec.get("sample")
                key = str(sample) if sample not in (None, "") else f"#{i}"
                dose = 2 if rec.get("gt") == "HOM" else 1
                per_sample[key] = max(per_sample.get(key, 0), dose)
            ac = sum(per_sample.values())
            out = dict(cluster[0])
            out["allele_count"] = ac
            out["allele_frequency"] = ac / (2 * n_samples) if n_samples else 0.0
            out["n_samples_called"] = len(per_sample)
            merged.append(out)
    merged.sort(key=lambda r: (r["chrom"], r["start"], r["end"]))
    return merged


def _bed_or_empty(path: Path | None) -> dict[str, list[tuple[int, int]]]:
    if path is not None and Path(path).is_file():
        return read_bed_by_chrom(path)
    return {}


def filter_and_merge(
    tables: list[Path],
    *,
    simple_repeats: Path | None = None,
    segdups: Path | None = None,
    blacklist: Path | None = None,
    gaps: Path | None = None,
    min_size: int = 50,
    sample_mode: str = "per_table",
    sample: str = "SAMPLE",
) -> list[dict]:
    """Filter call tables and merge overlaps.

    ``sample_mode="per_table"`` is the merge-filter CLI, which is what
    Snakemake runs: ``sample`` is the parent directory of each table and
    ``n_samples`` is ``max(1, len(tables))``. With one table per chromosome
    ``af_cohort`` is ``ac / (2 * n_chroms)`` and ``n_samples_called`` counts
    chromosomes. ``af`` stays the representative call's own allele fraction.
    ``sample_mode="single"`` uses one sample, ``n_samples=1``.
    """
    if sample_mode not in ("per_table", "single"):
        raise ValueError(f"sample_mode must be per_table or single (got {sample_mode!r})")
    repeat_iv = _bed_or_empty(simple_repeats)
    segdup_iv = _bed_or_empty(segdups)
    black_iv = _bed_or_empty(blacklist)
    gap_iv = _bed_or_empty(gaps)
    records = []
    for table in tables:
        lines = Path(table).read_text(encoding="utf-8").splitlines()
        if not lines:
            continue
        header = lines[0].split("\t")
        for line in lines[1:]:
            row = dict(zip(header, line.split("\t")))
            start = int(row["minbp"])
            end = int(row["maxbp"])
            affected = int(float(row["len_affected"]))
            chrom = row["chrom"]
            ok, _reason = passes_filter(
                start,
                end,
                affected,
                simple_repeats=repeat_iv.get(chrom, []),
                segdups=segdup_iv.get(chrom, []),
                blacklist=black_iv.get(chrom, []),
                gaps=gap_iv.get(chrom, []),
                min_affected=min_size,
                length_is_lower_bound=inslen_is_lower_bound(row.get("inslen")),
            )
            if not ok:
                continue
            if sample_mode == "per_table":
                row_sample = Path(table).parent.name
            else:
                row_sample = sample
            records.append(
                {
                    "chrom": row["chrom"],
                    "start": start,
                    "end": end,
                    "sv_class": row.get("complextype")
                    if row.get("complextype") not in ("", "NA")
                    else row.get("svtype"),
                    "gt": row.get("gt", "HET"),
                    "sample": row_sample,
                    "row": row,
                }
            )
    if sample_mode == "per_table":
        n_samples = max(1, len(tables))
    else:
        n_samples = 1
    return merge_calls(records, n_samples=n_samples)


def merged_table_text(merged: list[dict]) -> str:
    """TSV bytes the merge-filter CLI writes, including the trailing newline.

    ``af`` is copied from the representative call (``cluster[0]``). ``af_cohort``
    is the cohort frequency previously written into ``af``.
    """
    lines = ["\t".join(MERGED_COLUMNS)]
    for rec in merged:
        row = dict(rec["row"])
        row["af_cohort"] = f"{rec['allele_frequency']:.6f}"
        lines.append("\t".join(row.get(col, "NA") for col in MERGED_COLUMNS))
    return "\n".join(lines) + "\n"


def write_merged_table(merged: list[dict], out: Path) -> None:
    atomic_write_text(Path(out), merged_table_text(merged))
