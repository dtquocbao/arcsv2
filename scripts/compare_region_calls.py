#!/usr/bin/env python3
"""Compare a region-split merged.tab with a whole-chromosome merged.tab.

Insertions match within 200 bp. Every other class needs reciprocal overlap
of at least 0.5. Split points come from the region list (the same parser
``arcsv2 run`` uses). A call is near a split when it lies within 10 kb of one.

    python scripts/compare_region_calls.py \
      --new merged.tab --baseline baseline.merged.tab \
      --regions python/arcsv2/data/regions_grch38_drbo.txt
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from arcsv2.merge_filter import reciprocal_overlap
from arcsv2.regions import load_region_file, split_points

INSERTION_BP = 200
OVERLAP = 0.5
NEAR_BP = 10_000


def _rows(path: Path) -> list[dict[str, str]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines:
        return []
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:] if line.strip()]


def _span(row: dict[str, str]) -> tuple[int, int]:
    start = int(float(row["minbp"]))
    end = int(float(row["maxbp"]))
    if end < start:
        return end, start
    return start, end


def _class(row: dict[str, str]) -> str:
    return (row.get("svtype") or row.get("complextype") or "NA").split(",")[0]


def _same(old: dict[str, str], new: dict[str, str]) -> bool:
    if old.get("chrom") != new.get("chrom") or _class(old) != _class(new):
        return False
    a0, a1 = _span(old)
    b0, b1 = _span(new)
    if _class(old) == "INS":
        return abs(a0 - b0) <= INSERTION_BP
    if a1 <= a0 or b1 <= b0:
        return False
    return reciprocal_overlap(a0, a1, b0, b1) >= OVERLAP


def match_calls(
    baseline: list[dict[str, str]], new_rows: list[dict[str, str]]
) -> list[tuple[dict[str, str], dict[str, str]]]:
    """Greedy one-to-one match. Baseline rows are visited in coordinate order."""
    used: set[int] = set()
    pairs: list[tuple[dict[str, str], dict[str, str]]] = []
    order = sorted(range(len(baseline)), key=lambda i: (baseline[i].get("chrom") or "", _span(baseline[i])[0], i))
    for index in order:
        old = baseline[index]
        for new_index, new in enumerate(new_rows):
            if new_index in used:
                continue
            if _same(old, new):
                used.add(new_index)
                pairs.append((old, new))
                break
    return pairs


def _near(row: dict[str, str], points: dict[str, list[int]]) -> bool:
    chrom_points = points.get(row.get("chrom") or "")
    if not chrom_points:
        return False
    start, end = _span(row)
    for point in chrom_points:
        if start <= point <= end or min(abs(start - point), abs(end - point)) <= NEAR_BP:
            return True
    return False


def report(
    baseline: list[dict[str, str]],
    new_rows: list[dict[str, str]],
    points: list[tuple[str, int]],
) -> str:
    pairs = match_calls(baseline, new_rows)
    by_chrom: dict[str, list[int]] = {}
    for chrom, pos in points:
        by_chrom.setdefault(chrom, []).append(pos)
    base_near = [row for row in baseline if _near(row, by_chrom)]
    matched_near = sum(1 for old, _new in pairs if _near(old, by_chrom))
    base_x = sum(1 for row in baseline if row.get("chrom") == "chrX")
    new_x = sum(1 for row in new_rows if row.get("chrom") == "chrX")
    n_base = len(baseline)
    n_new = len(new_rows)
    shared = len(pairs)
    lines = [
        f"baseline_calls\t{n_base}",
        f"new_calls\t{n_new}",
        f"shared\t{shared}",
        f"shared_fraction_of_baseline\t{shared / n_base if n_base else 0:.4f}",
        f"shared_fraction_of_new\t{shared / n_new if n_new else 0:.4f}",
        f"baseline_within_10kb_of_split\t{len(base_near)}",
        f"shared_within_10kb_of_split\t{matched_near}",
        f"chrX_baseline\t{base_x}",
        f"chrX_new\t{new_x}",
        f"chrX_lost\t{base_x - new_x if base_x >= new_x else 0}",
    ]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Compare region-split calls with a whole-chromosome run.")
    parser.add_argument("--new", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--regions", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args(argv)
    text = report(_rows(args.baseline), _rows(args.new), split_points(load_region_file(args.regions)))
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text, encoding="utf-8", newline="\n")
    sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
