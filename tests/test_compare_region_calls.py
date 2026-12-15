"""The Grace comparison helper matches insertions within 200 bp."""

from __future__ import annotations

import importlib.util
from pathlib import Path

_PATH = Path(__file__).resolve().parents[1] / "scripts" / "compare_region_calls.py"
_SPEC = importlib.util.spec_from_file_location("compare_region_calls", _PATH)
assert _SPEC and _SPEC.loader
compare = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(compare)


def _row(chrom: str, start: int, end: int, svtype: str) -> dict[str, str]:
    return {"chrom": chrom, "minbp": str(start), "maxbp": str(end), "svtype": svtype}


def test_match_insertions_within_200_bp_and_counts_chrx():
    baseline = [
        _row("chr1", 100000, 100100, "INS"),
        _row("chr1", 5000, 6000, "DEL"),
        _row("chrX", 100, 200, "DEL"),
    ]
    new_rows = [
        _row("chr1", 100100, 100200, "INS"),
        _row("chr1", 5000, 6000, "DEL"),
    ]
    pairs = compare.match_calls(baseline, new_rows)
    assert len(pairs) == 2
    text = compare.report(baseline, new_rows, [("chr1", 5000)])
    assert "shared\t2" in text
    assert "chrX_lost\t1" in text
    assert "shared_within_10kb_of_split\t1" in text


def test_grace_sbatch_is_lf_and_names_the_node():
    text = (Path(__file__).resolve().parents[1] / "scripts" / "hpc" / "regions_parallel_hg00733.sbatch").read_bytes()
    assert b"\r" not in text
    body = text.decode("utf-8")
    assert "--account=132702112504" in body
    assert "#SBATCH -N 1" in body
    assert "#SBATCH -n 1" in body
    assert "--cpus-per-task=30" in body
    assert "--mem=180G" in body
    assert "singularity exec" in body
    assert "/usr/bin/sbatch" in body
