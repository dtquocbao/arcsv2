"""Context columns the f2 model was trained on.

One implementation, shared by ``scripts/build_ml2_dataset_v1.py``,
``scripts/build_ml0_dataset_v0.py``, and ``arcsv2 ml-context``.

Coordinates. The dataset builder scores ``row["start"]`` and ``row["end"]``.
On a labelled row those are not separate from the call table: ``normalize_call``
copies ``minbp`` into ``start`` and ``maxbp`` into ``end`` when start/end are
blank, and ``build_ml0_dataset_v0.py`` sets start/end from ``minbp``/``maxbp``
of the labelled table directly. ``merged.tab`` has no start/end columns. Its
``minbp`` and ``maxbp`` are those coordinates: 0-based, the caller span, the
same numbers ``_frac`` and ``gc_fraction`` see. A row that already has
start/end keeps them, even if minbp/maxbp differ.
"""

from __future__ import annotations

import math
from pathlib import Path

from arcsv2.beds import read_bed_by_chrom
from arcsv2.merge_filter import _frac, inslen_is_lower_bound

FLANK = 500

_MISSING = {"", "NA", "na", "NaN", "nan", "None", "."}

CONTEXT_COLUMNS = (
    "frac_simple_repeat",
    "frac_segdup",
    "frac_blacklist",
    "frac_gap",
    "gc_flank_500",
    "coverage_ratio",
    "coverage_ratio_chrom",
    "length_is_lower_bound",
)


def call_interval(row: dict) -> tuple[int, int]:
    """``start``/``end`` when set, otherwise ``minbp``/``maxbp``."""
    start = str(row.get("start") or "").strip()
    end = str(row.get("end") or "").strip()
    if not start:
        start = str(row.get("minbp") or "").strip()
    if not end:
        end = str(row.get("maxbp") or "").strip()
    return int(start), int(end)


def gc_fraction(fasta, chrom: str, start: int, end: int, flank: int) -> float:
    """GC in ``[start - flank, end + flank)``, ACGT only. Matches the v0 builder."""
    lo = max(0, start - flank)
    hi = end + flank
    try:
        seq = fasta.fetch(chrom, lo, hi).upper()
    except (ValueError, KeyError):
        return float("nan")
    n_gc = n = 0
    for base in seq:
        if base in "ACGT":
            n += 1
            if base in "GC":
                n_gc += 1
    return (n_gc / n) if n else float("nan")


def as_coverage(value: object) -> str:
    """Coverage text for the table. Missing stays ``NA``; nothing is imputed."""
    if isinstance(value, float):
        if math.isnan(value):
            return "NA"
        return format(value, ".12g")
    if value is None:
        return "NA"
    text = str(value).strip()
    if text in _MISSING:
        return "NA"
    return text


def context_values(
    chrom: str,
    start: int,
    end: int,
    fasta,
    *,
    simple: list[tuple[int, int]],
    segdup: list[tuple[int, int]],
    gap: list[tuple[int, int]],
    blacklist: list[tuple[int, int]] | None,
    inslen: str | None,
    flank: int = FLANK,
) -> dict[str, float | bool]:
    """Overlap fractions, flank GC, and whether ``inslen`` is a lower bound.

    ``blacklist is None`` is the ML2 rule: ``frac_blacklist`` stays 0.0 and the
    bed is not read. A list, including an empty one, is the ML-0 rule.
    """
    if blacklist is None:
        frac_blacklist: float = 0.0
    else:
        frac_blacklist = _frac(start, end, blacklist)
    return {
        "frac_simple_repeat": _frac(start, end, simple),
        "frac_segdup": _frac(start, end, segdup),
        "frac_blacklist": frac_blacklist,
        "frac_gap": _frac(start, end, gap),
        "gc_flank_500": gc_fraction(fasta, chrom, start, end, flank),
        "length_is_lower_bound": inslen_is_lower_bound(inslen),
    }


def _has_context(row: dict) -> bool:
    text = row.get("frac_simple_repeat")
    if text is None:
        return False
    return str(text).strip() not in ("",)


def _open_fasta(path: Path):
    import pysam

    return pysam.FastaFile(str(path))


def annotate_missing(
    rows: list[dict],
    reference: Path | None,
    gaps: Path | None,
    segdups: Path | None,
    simple_repeats: Path | None,
) -> None:
    """Fill context on rows that lack ``frac_simple_repeat``. Blacklist stays 0.

    Rows that already have the column are left untouched. ``coverage_ratio``
    is set to NaN only when the row has no such key; the coverage join replaces it.
    """
    missing = [row for row in rows if not _has_context(row)]
    if not missing:
        return
    if reference is None or not Path(reference).is_file():
        raise SystemExit(
            "labeled rows lack frac_simple_repeat; pass --reference, --gaps, "
            "--segdups, and --simple-repeats"
        )
    gap_bed = read_bed_by_chrom(gaps) if gaps is not None and Path(gaps).is_file() else {}
    seg_bed = read_bed_by_chrom(segdups) if segdups is not None and Path(segdups).is_file() else {}
    simp_bed = (
        read_bed_by_chrom(simple_repeats)
        if simple_repeats is not None and Path(simple_repeats).is_file()
        else {}
    )
    fasta = _open_fasta(Path(reference))
    try:
        for row in missing:
            chrom = row["chrom"]
            start, end = call_interval(row)
            fields = context_values(
                chrom,
                start,
                end,
                fasta,
                simple=simp_bed.get(chrom, []),
                segdup=seg_bed.get(chrom, []),
                gap=gap_bed.get(chrom, []),
                blacklist=None,
                inslen=row.get("inslen"),
            )
            row["frac_simple_repeat"] = fields["frac_simple_repeat"]
            row["frac_segdup"] = fields["frac_segdup"]
            row["frac_blacklist"] = fields["frac_blacklist"]
            row["frac_gap"] = fields["frac_gap"]
            row["gc_flank_500"] = fields["gc_flank_500"]
            if not str(row.get("length_is_lower_bound") or "").strip():
                row["length_is_lower_bound"] = fields["length_is_lower_bound"]
            if "coverage_ratio" not in row:
                row["coverage_ratio"] = float("nan")
    finally:
        fasta.close()


def join_coverage(rows: list[dict], coverage_rows: list[dict]) -> None:
    """Write ``coverage_ratio`` and ``coverage_ratio_chrom`` from coverage tables.

    Keyed by call id (``id``, else ``call_id``). A coverage table from one
    sample has no sample column, and ``merged.tab`` ids are unique inside a
    sample, so the id is the dataset's ``(sample, call_id)`` key. Missing
    values stay ``NA`` via ``as_coverage``. Later rows for the same id win.
    """
    index: dict[str, dict] = {}
    for row in coverage_rows:
        cid = str(row.get("id") or row.get("call_id") or "").strip()
        if cid:
            index[cid] = row
    for row in rows:
        cid = str(row.get("id") or row.get("call_id") or "").strip()
        hit = index.get(cid)
        if hit is None:
            row["coverage_ratio"] = as_coverage(row.get("coverage_ratio"))
            row["coverage_ratio_chrom"] = as_coverage(row.get("coverage_ratio_chrom"))
            continue
        row["coverage_ratio"] = as_coverage(hit.get("coverage_ratio"))
        row["coverage_ratio_chrom"] = as_coverage(hit.get("coverage_ratio_chrom"))


def format_context_cell(name: str, value: object) -> str:
    """Text for a context column.

    Computed floats use ``repr``, the shortest round-trip form, so the text
    is the same float pandas wrote into ``dataset_v1``. ``NaN`` stays ``NA``.
    Coverage columns stay on ``as_coverage``.
    """
    if name in ("coverage_ratio", "coverage_ratio_chrom"):
        return as_coverage(value)
    if name == "length_is_lower_bound":
        if isinstance(value, bool):
            return "True" if value else "False"
        return str(value)
    if isinstance(value, float):
        if math.isnan(value):
            return "NA"
        return repr(value)
    if value is None:
        return "NA"
    return str(value)


def read_tsv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    import csv

    lines = Path(path).read_text(encoding="utf-8").splitlines()
    lines = [line for line in lines if line.strip() and not line.startswith("#")]
    if not lines:
        return [], []
    reader = csv.DictReader(lines, delimiter="\t")
    header = list(reader.fieldnames or [])
    return header, list(reader)


def _require_bed(path: Path | None, name: str) -> Path:
    if path is None or not Path(path).is_file():
        raise ValueError(f"clinical context needs {name} ({path})")
    return Path(path)


def write_context_table(
    calls: Path,
    coverage: list[Path],
    out: Path,
    *,
    reference: Path,
    gaps: Path | None,
    segdups: Path | None,
    simple_repeats: Path | None,
) -> int:
    """Call table plus context columns. Existing columns are not rewritten."""
    gaps = _require_bed(gaps, "gaps")
    segdups = _require_bed(segdups, "segdups")
    simple_repeats = _require_bed(simple_repeats, "simple_repeats")
    header, rows = read_tsv(calls)
    if not header:
        raise ValueError(f"no calls in {calls}")
    annotate_missing(rows, reference, gaps, segdups, simple_repeats)
    coverage_rows: list[dict] = []
    for path in coverage:
        _header, table = read_tsv(path)
        coverage_rows.extend(table)
    join_coverage(rows, coverage_rows)
    extra = [name for name in CONTEXT_COLUMNS if name not in header]
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\t".join([*header, *extra]) + "\n")
        for row in rows:
            cells = [row.get(col, "NA") for col in header]
            cells.extend(format_context_cell(name, row.get(name)) for name in extra)
            handle.write("\t".join(cells) + "\n")
    return len(rows)
