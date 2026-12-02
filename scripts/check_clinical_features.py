#!/usr/bin/env python3
"""Compare clinical context columns to dataset_v1 for the same call ids.

Parses each context column as a float and counts rows that are not exactly
equal. NA on both sides matches. A value missing on only one side counts as
a difference. Zero differing rows in every column is the pass.

    python scripts/check_clinical_features.py \
      --clinical $SCRATCH/arcsv2/data/results_clinical/HG03195/context.tab \
      --dataset $SCRATCH/arcsv2/repo/export/ml2/dataset_v1.tsv.gz \
      --sample HG03195
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
from pathlib import Path

COLUMNS = (
    "frac_simple_repeat",
    "frac_segdup",
    "frac_gap",
    "gc_flank_500",
    "coverage_ratio",
    "length_is_lower_bound",
    "coverage_ratio_chrom",
    "frac_blacklist",
)

_MISSING = {"", "NA", "na", "NaN", "nan", "None", "."}


def read_tsv(path: Path) -> list[dict[str, str]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def call_id(row: dict[str, str]) -> str:
    return (row.get("call_id") or row.get("id") or "").strip()


def as_float(text: str | None) -> float | None:
    if text is None:
        return None
    raw = str(text).strip()
    if raw in _MISSING:
        return None
    lowered = raw.lower()
    if lowered in ("1", "true", "t", "yes"):
        return 1.0
    if lowered in ("0", "false", "f", "no"):
        return 0.0
    try:
        value = float(raw)
    except ValueError:
        return None
    if math.isnan(value):
        return None
    return value


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clinical", type=Path, required=True, help="context.tab or scored.tab")
    parser.add_argument("--dataset", type=Path, required=True, help="dataset_v1 TSV or TSV.GZ")
    parser.add_argument("--sample", default="", help="Keep this sample from the dataset")
    args = parser.parse_args(argv)

    clinical = read_tsv(args.clinical)
    dataset = read_tsv(args.dataset)
    if args.sample:
        dataset = [row for row in dataset if (row.get("sample") or "").strip() == args.sample]
    by_id = {call_id(row): row for row in dataset if call_id(row)}
    paired = []
    missing = 0
    for row in clinical:
        cid = call_id(row)
        other = by_id.get(cid)
        if other is None:
            missing += 1
            continue
        paired.append((row, other))
    print(f"paired {len(paired)}  clinical calls with no dataset row {missing}")
    if not paired:
        print("no shared call ids")
        return 1

    failed = False
    print(f"{'column':<24} {'differing_rows':>15}")
    for name in COLUMNS:
        differing = 0
        for left, right in paired:
            a = as_float(left.get(name))
            b = as_float(right.get(name))
            if a is None and b is None:
                continue
            if a is None or b is None or a != b:
                differing += 1
        if differing:
            failed = True
        print(f"{name:<24} {differing:15d}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
