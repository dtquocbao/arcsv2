"""Clinical context matches the dataset builder's old code, frozen in this file."""

from __future__ import annotations

import csv
import gzip
import math
from pathlib import Path

import pytest
from scripts.build_ml2_dataset_v1 import annotate_context, main, normalize_call

from arcsv2.context import (
    annotate_missing,
    as_coverage,
    call_interval,
    join_coverage,
    write_context_table,
)

# Frozen copy of the pre-refactor helpers. Do not import these from arcsv2.
FLANK = 500
_MISSING = {"", "NA", "na", "NaN", "nan", "None", "."}


def frozen_overlap(start: int, end: int, intervals: list[tuple[int, int]]) -> int:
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


def frozen_frac(start: int, end: int, intervals: list[tuple[int, int]]) -> float:
    span = end - start
    if span <= 0:
        return 0.0
    return frozen_overlap(start, end, intervals) / span


def frozen_gc(fasta, chrom: str, start: int, end: int, flank: int) -> float:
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


def frozen_inslen(text: str | None) -> bool:
    return ">" in (text or "")


def frozen_as_coverage(value: object) -> str:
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


def frozen_annotate(rows: list[dict], fasta, simp, seg, gap) -> None:
    for row in rows:
        text = row.get("frac_simple_repeat")
        if text is not None and str(text).strip() not in ("",):
            continue
        chrom = row["chrom"]
        start = int(row["start"])
        end = int(row["end"])
        row["frac_simple_repeat"] = frozen_frac(start, end, simp.get(chrom, []))
        row["frac_segdup"] = frozen_frac(start, end, seg.get(chrom, []))
        row["frac_blacklist"] = 0.0
        row["frac_gap"] = frozen_frac(start, end, gap.get(chrom, []))
        row["gc_flank_500"] = frozen_gc(fasta, chrom, start, end, FLANK)
        if not str(row.get("length_is_lower_bound") or "").strip():
            row["length_is_lower_bound"] = frozen_inslen(row.get("inslen"))
        if "coverage_ratio" not in row:
            row["coverage_ratio"] = float("nan")


class _Fasta:
    def __init__(self, seq: str):
        self.seq = seq
        self.closed = False

    def fetch(self, chrom: str, start: int, end: int) -> str:
        if chrom != "chr1":
            raise KeyError(chrom)
        if start < 0 or end > len(self.seq):
            raise ValueError("out of range")
        return self.seq[start:end]

    def close(self) -> None:
        self.closed = True


def _same(left, right) -> bool:
    if isinstance(left, float) or isinstance(right, float):
        left_nan = isinstance(left, float) and math.isnan(left)
        right_nan = isinstance(right, float) and math.isnan(right)
        if left_nan or right_nan:
            return left_nan and right_nan
        return float(left) == float(right)
    return left == right


COLUMNS = (
    "frac_simple_repeat",
    "frac_segdup",
    "frac_blacklist",
    "frac_gap",
    "gc_flank_500",
    "length_is_lower_bound",
    "coverage_ratio",
    "coverage_ratio_chrom",
)


def test_as_coverage_matches_the_frozen_helper():
    samples = [None, "", "NA", "nan", "None", ".", "1.25", "1.2500", float("nan"), 1.5, 0.0]
    for value in samples:
        assert as_coverage(value) == frozen_as_coverage(value)


def test_merged_tab_interval_is_minbp_maxbp():
    """Labelled start/end are minbp/maxbp. A merged.tab row has only those."""
    labeled = {"start": "100", "end": "250", "minbp": "1", "maxbp": "9"}
    assert call_interval(labeled) == (100, 250)
    merged = {"minbp": "100", "maxbp": "250", "chrom": "chr1"}
    assert call_interval(merged) == (100, 250)
    blank = {"start": "", "end": "  ", "minbp": "100", "maxbp": "250"}
    assert call_interval(blank) == (100, 250)


def test_context_matches_frozen_loop(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    seq = ("ACGT" * 400) + ("GGGG" * 100)
    fasta = _Fasta(seq)
    monkeypatch.setattr("arcsv2.context._open_fasta", lambda _path: fasta)
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + seq + "\n", encoding="utf-8")
    gaps = tmp_path / "gaps.bed"
    seg = tmp_path / "seg.bed"
    simp = tmp_path / "simp.bed"
    gaps.write_text("chr1\t100\t120\n", encoding="utf-8")
    seg.write_text("chr1\t180\t220\n", encoding="utf-8")
    simp.write_text("chr1\t100\t150\nchr1\t900\t950\n", encoding="utf-8")

    def row(call_id: str, inslen: str) -> dict:
        return {
            "chrom": "chr1",
            "minbp": "100",
            "maxbp": "200",
            "start": "100",
            "end": "200",
            "id": call_id,
            "inslen": inslen,
        }

    fresh = [row("a", "40"), row("b", ">40"), row("c", "NA")]
    kept = {
        "chrom": "chr1",
        "start": "100",
        "end": "200",
        "minbp": "100",
        "maxbp": "200",
        "id": "keep",
        "frac_simple_repeat": "0.25",
        "inslen": ">1",
    }
    new_rows = [dict(item) for item in fresh] + [dict(kept)]
    old_rows = [dict(item) for item in fresh] + [dict(kept)]
    beds = {
        "chr1": {
            "simple": [(100, 150), (900, 950)],
            "seg": [(180, 220)],
            "gap": [(100, 120)],
        }
    }
    annotate_missing(new_rows, ref, gaps, seg, simp)
    frozen_annotate(
        old_rows,
        fasta,
        {"chr1": beds["chr1"]["simple"]},
        {"chr1": beds["chr1"]["seg"]},
        {"chr1": beds["chr1"]["gap"]},
    )
    assert fasta.closed
    for new, old in zip(new_rows[:-1], old_rows[:-1]):
        for name in (
            "frac_simple_repeat",
            "frac_segdup",
            "frac_blacklist",
            "frac_gap",
            "gc_flank_500",
            "length_is_lower_bound",
            "coverage_ratio",
        ):
            assert _same(new[name], old[name]), name
        assert new["frac_blacklist"] == 0.0
        assert old["frac_simple_repeat"] != 0.0
    assert new_rows[-1]["frac_simple_repeat"] == "0.25"
    assert "gc_flank_500" not in new_rows[-1]

    # A merged.tab row has minbp/maxbp and no start/end. Same numbers.
    merged = {"chrom": "chr1", "minbp": "100", "maxbp": "200", "id": "m", "inslen": ">40"}
    labeled = {"chrom": "chr1", "start": "100", "end": "200", "id": "m", "inslen": ">40"}
    annotate_missing([merged], ref, gaps, seg, simp)
    frozen_annotate(
        [labeled],
        _Fasta(seq),
        {"chr1": beds["chr1"]["simple"]},
        {"chr1": beds["chr1"]["seg"]},
        {"chr1": beds["chr1"]["gap"]},
    )
    for name in ("frac_simple_repeat", "frac_segdup", "frac_gap", "gc_flank_500", "length_is_lower_bound"):
        assert _same(merged[name], labeled[name])

    coverage = [
        {"id": "a", "coverage_ratio": "1.25", "coverage_ratio_chrom": "0.5"},
        {"id": "b", "coverage_ratio": "NA", "coverage_ratio_chrom": ""},
    ]
    join_coverage(new_rows, coverage)
    assert new_rows[0]["coverage_ratio"] == frozen_as_coverage("1.25")
    assert new_rows[0]["coverage_ratio_chrom"] == frozen_as_coverage("0.5")
    assert new_rows[1]["coverage_ratio"] == "NA"
    assert new_rows[1]["coverage_ratio_chrom"] == "NA"
    assert new_rows[2]["coverage_ratio"] == "NA"
    assert new_rows[2]["coverage_ratio_chrom"] == "NA"


def _write(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    header = list(rows[0])
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def test_dataset_builder_output_matches_frozen_path(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    seq = "ACGT" * 500
    monkeypatch.setattr("arcsv2.context._open_fasta", lambda _path: _Fasta(seq))
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + seq + "\n", encoding="utf-8")
    simp = tmp_path / "simp.bed"
    simp.write_text("chr1\t100\t150\n", encoding="utf-8")
    (tmp_path / "gaps.bed").write_text("chr1\t0\t10\n", encoding="utf-8")
    (tmp_path / "seg.bed").write_text("chr1\t190\t210\n", encoding="utf-8")

    ml0 = {
        "sample": "M0A",
        "superpopulation": "AFR",
        "population": "ACB",
        "sex": "female",
        "family_id": "F1",
        "chrom": "chr1",
        "start": "100",
        "end": "200",
        "call_id": "c0",
        "id": "c0",
        "svtype": "DEL",
        "label": "1",
        "sv_class": "deletion",
        "frac_simple_repeat": "0",
        "frac_segdup": "0",
        "frac_blacklist": "0",
        "frac_gap": "0",
        "gc_flank_500": "0.5",
        "coverage_ratio": "NA",
        "length_is_lower_bound": "False",
    }
    labeled = {
        "sample": "ADD1",
        "superpopulation": "AFR",
        "population": "ACB",
        "sex": "female",
        "family_id": "F1",
        "chrom": "chr1",
        "minbp": "100",
        "maxbp": "200",
        "id": "c4",
        "svtype": "DEL",
        "label": "1",
        "sv_class": "deletion",
        "inslen": ">80",
    }
    _write(tmp_path / "ml0" / "dataset_v0.tsv", [ml0])
    _write(tmp_path / "labels" / "batch" / "A.labeled.tsv", [labeled])
    (tmp_path / "config").mkdir()
    (tmp_path / "config" / "samples.ml2.test.tsv").write_text(
        "# frozen\nsample\tsuperpopulation\n",
        encoding="utf-8",
        newline="\n",
    )
    _write(
        tmp_path / "results" / "run" / "ADD1" / "chr1" / "coverage.tsv",
        [{"id": "c4", "coverage_ratio": "NA", "coverage_ratio_chrom": "1.5"}],
    )
    argv = [
        "--data-root",
        str(tmp_path),
        "--out",
        str(tmp_path / "out"),
        "--ml0",
        str(tmp_path / "ml0" / "dataset_v0.tsv"),
        "--config-dir",
        str(tmp_path / "config"),
        "--test-samples",
        str(tmp_path / "config" / "samples.ml2.test.tsv"),
        "--labels-dir",
        str(tmp_path / "labels" / "batch"),
        "--results-dir",
        str(tmp_path / "results"),
        "--reference",
        str(ref),
        "--gaps",
        str(tmp_path / "gaps.bed"),
        "--segdups",
        str(tmp_path / "seg.bed"),
        "--simple-repeats",
        str(simp),
    ]
    assert main(argv) == 0
    with gzip.open(tmp_path / "out" / "dataset_v1.tsv.gz", "rt", encoding="utf-8", newline="") as handle:
        written = list(csv.DictReader(handle, delimiter="\t"))
    got = next(row for row in written if row["sample"] == "ADD1")

    expected = normalize_call(dict(labeled), {})
    frozen_annotate(
        [expected],
        _Fasta(seq),
        {"chr1": [(100, 150)]},
        {"chr1": [(190, 210)]},
        {"chr1": [(0, 10)]},
    )
    expected["coverage_ratio"] = frozen_as_coverage("NA")
    expected["coverage_ratio_chrom"] = frozen_as_coverage("1.5")
    for name in ("frac_simple_repeat", "frac_segdup", "frac_blacklist", "frac_gap", "gc_flank_500"):
        assert float(got[name]) == float(expected[name])
    assert got["length_is_lower_bound"] in ("True", "true", "1")
    assert expected["length_is_lower_bound"] is True
    assert got["coverage_ratio"] == "NA"
    assert got["coverage_ratio_chrom"] == "1.5"
    assert got["frac_blacklist"] in ("0", "0.0")
    # The script entry point is the shared function.
    again = [normalize_call(dict(labeled), {})]
    annotate_context(again, ref, tmp_path / "gaps.bed", tmp_path / "seg.bed", simp)
    assert _same(again[0]["gc_flank_500"], expected["gc_flank_500"])
    assert _same(again[0]["frac_simple_repeat"], expected["frac_simple_repeat"])


def test_precise_float_survives_write_context_table(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Computed floats are written with repr, so float() gets the same value back."""
    precise = 0.1234567890123456
    assert float(repr(precise)) == precise
    assert float(format(precise, ".12g")) != precise
    monkeypatch.setattr("arcsv2.context._open_fasta", lambda _path: _Fasta("N" * 2000))

    def fake_values(_chrom, start, _end, _fasta, **_kwargs):
        gc = float("nan") if start == 300 else precise
        return {
            "frac_simple_repeat": precise,
            "frac_segdup": precise,
            "frac_blacklist": precise,
            "frac_gap": precise,
            "gc_flank_500": gc,
            "length_is_lower_bound": False,
        }

    monkeypatch.setattr("arcsv2.context.context_values", fake_values)
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + ("N" * 2000) + "\n", encoding="utf-8")
    for name in ("gaps.bed", "seg.bed", "simp.bed"):
        (tmp_path / name).write_text("", encoding="utf-8")
    _write(
        tmp_path / "merged.tab",
        [
            {"chrom": "chr1", "minbp": "100", "maxbp": "200", "id": "c1", "inslen": "40"},
            {"chrom": "chr1", "minbp": "300", "maxbp": "400", "id": "c2", "inslen": "40"},
        ],
    )
    out = tmp_path / "context.tab"
    write_context_table(
        tmp_path / "merged.tab",
        [],
        out,
        reference=ref,
        gaps=tmp_path / "gaps.bed",
        segdups=tmp_path / "seg.bed",
        simple_repeats=tmp_path / "simp.bed",
    )
    with out.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    kept = (
        "frac_simple_repeat",
        "frac_segdup",
        "frac_blacklist",
        "frac_gap",
        "gc_flank_500",
    )
    for name in kept:
        assert rows[0][name] == repr(precise)
        assert float(rows[0][name]) == precise
    assert rows[1]["gc_flank_500"] == "NA"
    assert float(rows[1]["frac_simple_repeat"]) == precise
