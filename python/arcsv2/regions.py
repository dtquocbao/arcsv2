"""Region lists for ``arcsv2 run`` and ``arcsv2 batch``.

``parse_region`` is unchanged. A written start of ``0`` therefore becomes
``start = -1``, and a right-hand end is kept even when it is past the
chromosome length. Callers pass those values straight through to ``call_sam``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from arcsv2.pipeline import parse_region

MEM_FLOOR_MB = 4000
# Same coefficients ``resolve_jobs`` used for a whole chromosome.
MEM_MB_PER_MB = 30.68 * 1.2

BUNDLED_NAME = "regions_grch38_drbo.txt"


class RegionFileError(ValueError):
    """A region list is empty, unreadable, unsorted, or overlapping."""


@dataclass(frozen=True)
class RegionSpec:
    """One call window.

    ``start`` and ``end`` are the 0-based half-open values ``call_sam``
    receives. Both are ``None`` for a whole chromosome. ``span`` is the
    output directory name, empty for a whole chromosome.
    """

    chrom: str
    start: int | None
    end: int | None
    span: str

    def length_bp(self, chrom_length: int) -> int:
        if self.start is None or self.end is None:
            return chrom_length
        return max(0, self.end - self.start)


def bundled_region_path() -> Path:
    """Path of the lab list inside this install."""
    return Path(__file__).resolve().parent / "data" / BUNDLED_NAME


def mem_mb_for_bp(length_bp: int) -> int:
    """Planning RAM for one task. Floor stays 4000 MB until a real run remeasures it."""
    length_mb = max(0, length_bp) / 1_000_000
    return max(MEM_FLOOR_MB, int(length_mb * MEM_MB_PER_MB))


def bam_fetch_start(start: int | None) -> int:
    """Start coordinate ``pysam.fetch`` receives.

    ``start or 0`` does not rewrite ``-1``: a written region start of 0 stays
    negative. An omitted start becomes 0.
    """
    return start or 0


def _is_int(token: str) -> bool:
    if not token:
        return False
    body = token[1:] if token[0] in "+-" else token
    return body.isdigit()


def parse_region_line(line: str) -> RegionSpec | None:
    """One region-file line, or ``None`` for a blank or ``#`` comment.

    A ``chrom:start-end`` line goes through ``parse_region``. A line of three
    or more columns whose second and third fields are integers is a 0-based
    half-open BED interval and is not passed through ``parse_region``.
    """
    raw = line.strip()
    if not raw or raw.startswith("#"):
        return None
    parts = raw.split()
    if len(parts) >= 3 and ":" not in parts[0] and _is_int(parts[1]) and _is_int(parts[2]):
        chrom = parts[0]
        start = int(parts[1])
        end = int(parts[2])
        if end < start:
            raise RegionFileError(f"BED end is before start on {chrom}: {parts[1]}-{parts[2]}")
        return RegionSpec(chrom, start, end, f"{start}-{end}")
    token = parts[0]
    chrom, start, end = parse_region(token)
    if not chrom:
        raise RegionFileError(f"Could not parse region line: {raw!r}")
    if start is None and end is None:
        if ":" in token:
            raise RegionFileError(f"Region line needs chrom or chrom:start-end: {raw!r}")
        return RegionSpec(chrom, None, None, "")
    if start is None or end is None:
        raise RegionFileError(f"Region line needs chrom or chrom:start-end: {raw!r}")
    _chrom, span = token.split(":", 1)
    left, right = span.split("-", 1)
    return RegionSpec(chrom, start, end, f"{int(left)}-{int(right)}")


def _interval(region: RegionSpec) -> tuple[int, int]:
    if region.start is None or region.end is None:
        return (-10**18, 10**18)
    return region.start, region.end


def validate_regions(regions: list[RegionSpec]) -> None:
    """Require each chromosome's regions to be in order and non-overlapping.

    Half-open intervals may touch. A whole chromosome overlaps any other
    region on that chromosome.
    """
    grouped: dict[str, list[RegionSpec]] = {}
    for region in regions:
        grouped.setdefault(region.chrom, []).append(region)
    for chrom, group in grouped.items():
        previous: RegionSpec | None = None
        prev_start = -10**18
        prev_end = -10**18
        for region in group:
            start, end = _interval(region)
            if start < prev_start:
                prev_label = previous.span if previous and previous.span else previous.chrom
                label = region.span or region.chrom
                raise RegionFileError(
                    f"Regions on {chrom} are not sorted: {label} follows {prev_label}"
                )
            if start < prev_end:
                raise RegionFileError(f"Regions on {chrom} overlap")
            previous = region
            prev_start = start
            prev_end = end


def load_region_text(text: str, *, source: str = "regions") -> list[RegionSpec]:
    regions: list[RegionSpec] = []
    for line in text.splitlines():
        parsed = parse_region_line(line)
        if parsed is not None:
            regions.append(parsed)
    if not regions:
        raise RegionFileError(f"No regions in {source}")
    validate_regions(regions)
    return regions


def load_region_file(path: Path) -> list[RegionSpec]:
    path = Path(path)
    if not path.is_file():
        raise RegionFileError(f"Region file not found: {path}")
    return load_region_text(path.read_text(encoding="utf-8"), source=str(path))


def load_bundled_regions() -> list[RegionSpec]:
    path = bundled_region_path()
    if not path.is_file():
        raise RegionFileError(
            f"Bundled region list is missing ({path}). Reinstall arcsv2 so package data is included."
        )
    return load_region_file(path)


def whole_chromosome_regions(chroms: tuple[str, ...]) -> list[RegionSpec]:
    return [RegionSpec(chrom, None, None, "") for chrom in chroms]


def select_regions(regions: list[RegionSpec], chroms: tuple[str, ...]) -> list[RegionSpec]:
    """Keep regions on ``chroms``. A requested chromosome with none is added whole.

    ``--chroms chrX`` with the lab list therefore calls chrX alone, as one
    region. To call the lab list and chrX, name chr1–chr22 and chrX.
    """
    wanted = tuple(chroms)
    by_chrom: dict[str, list[RegionSpec]] = {}
    for region in regions:
        if region.chrom in wanted:
            by_chrom.setdefault(region.chrom, []).append(region)
    ordered: list[RegionSpec] = []
    for chrom in wanted:
        group = by_chrom.get(chrom)
        if group:
            ordered.extend(group)
        else:
            ordered.append(RegionSpec(chrom, None, None, ""))
    return ordered


def split_points(regions: list[RegionSpec]) -> list[tuple[str, int]]:
    """Interior edges of a split chromosome, in the same coordinates as ``call_sam``.

    The outer start of the first region and the outer end of the last region
    are chromosome ends, not split points.
    """
    grouped: dict[str, list[RegionSpec]] = {}
    for region in regions:
        grouped.setdefault(region.chrom, []).append(region)
    points: list[tuple[str, int]] = []
    for chrom, group in grouped.items():
        if len(group) < 2:
            continue
        for index, region in enumerate(group):
            if index > 0 and region.start is not None:
                points.append((chrom, region.start))
            if index < len(group) - 1 and region.end is not None:
                points.append((chrom, region.end))
    return points


def _near(start: int, end: int, point: int, window: int) -> bool:
    if start <= point <= end:
        return True
    return min(abs(start - point), abs(end - point)) <= window


def count_calls_near_splits(
    rows: list[tuple[str, int, int]],
    points: list[tuple[str, int]],
    *,
    window: int = 10_000,
) -> int:
    """How many calls come within ``window`` bp of a split point.

    ``rows`` are ``(chrom, minbp, maxbp)`` as written in the merged table.
    """
    by_chrom: dict[str, list[int]] = {}
    for chrom, point in points:
        by_chrom.setdefault(chrom, []).append(point)
    count = 0
    for chrom, start, end in rows:
        chrom_points = by_chrom.get(chrom)
        if not chrom_points:
            continue
        if any(_near(start, end, point, window) for point in chrom_points):
            count += 1
    return count
