"""fetch_region picks a direct slice or a sort from the CRAM header."""

from __future__ import annotations

from pathlib import Path

import pytest
from workflows.fetch_region import (
    build_fetch_shell,
    fetch_log_line,
    header_sort_order,
    reference_mismatch,
)

import arcsv2.fetch as fetch

ROOT = Path(__file__).resolve().parents[1]

_PATHS = dict(
    reference="/data/ref/GRCh38.fa",
    cram="https://example.test/sample.final.cram",
    chrom="chr20",
    bam="/scratch/work/HG1/chr20.bam",
    bai="/scratch/work/HG1/chr20.bam.bai",
)

_COORD = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr20\tLN:100\n"
_UNSORTED = "@HD\tVN:1.6\tSO:unsorted\n"
_QUERYNAME = "@HD\tVN:1.5\tSO:queryname\n@SQ\tSN:chr1\tLN:10\n"
_NO_SO = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:10\n"
_NO_HD = "@SQ\tSN:chr1\tLN:10\n@CO\tSO:coordinate\n"


def _shell(mode: str, header: str = "") -> str:
    return build_fetch_shell(mode, header, **_PATHS)


def _is_direct(script: str) -> bool:
    return "samtools view -1 " in script and "samtools sort" not in script


def _is_sorted(script: str) -> bool:
    return "samtools view -u " in script and "samtools sort -l 1 -o " in script


def test_header_sort_order():
    assert header_sort_order(_COORD) == "coordinate"
    assert header_sort_order(_UNSORTED) == "unsorted"
    assert header_sort_order(_QUERYNAME) == "queryname"
    assert header_sort_order(_NO_SO) is None
    assert header_sort_order(_NO_HD) is None


def test_auto_coordinate_is_a_direct_slice():
    script = _shell("auto", _COORD)
    assert _is_direct(script)
    assert "fetch_region: direct slice (SO:coordinate)" in script
    assert "samtools index " in script
    assert " chr20\n" in script


@pytest.mark.parametrize("header", [_UNSORTED, _QUERYNAME, _NO_SO, _NO_HD])
def test_auto_without_coordinate_sorts(header: str):
    script = _shell("auto", header)
    assert _is_sorted(script)
    assert script.startswith("echo ")
    assert fetch_log_line("auto", header) in script
    order = header_sort_order(header)
    shown = order if order else "none"
    assert f"fetch_region: sorted (SO:{shown})" in script


def test_fetch_sort_mode_overrides_the_header():
    assert _is_sorted(_shell("always", _COORD))
    assert "fetch_region: sorted (fetch_sort=always)" in _shell("always", _COORD)
    assert _is_direct(_shell("never", _UNSORTED))
    assert "fetch_region: direct slice (fetch_sort=never)" in _shell("never", "")
    with pytest.raises(ValueError):
        _shell("sometimes", _COORD)


def test_paths_with_spaces_are_quoted():
    script = build_fetch_shell(
        "never",
        "",
        reference="/data/my ref/GRCh38.fa",
        cram="/tmp/sample file.cram",
        chrom="chr20",
        bam="/tmp/out dir/chr20.bam",
        bai="/tmp/out dir/chr20.bam.bai",
    )
    assert "'/data/my ref/GRCh38.fa'" in script
    assert "'/tmp/sample file.cram'" in script
    assert "'/tmp/out dir/chr20.bam'" in script


def test_fetch_header_keeps_only_the_hd_line():
    """A full CRAM header is ~640 KB and cannot be exported (Linux limits one variable to 128 KB)."""
    text = (ROOT / "workflows" / "label.smk").read_text(encoding="utf-8")
    rule = text.split("rule fetch_region:", 1)[1].split("\nrule ", 1)[0]
    assert "awk '/^@HD/'" in rule
    hd = "@HD\tVN:1.6\tSO:coordinate"
    sq_lines = [
        f"@SQ\tSN:chr{i}\tLN:248956422\tM5:{'a' * 32}\tUR:https://example.test/ref/chr{i}.fa"
        for i in range(3400)
    ]
    header = "\n".join([hd, *sq_lines]) + "\n"
    assert len(header.encode("utf-8")) > 128 * 1024
    kept = "\n".join(line for line in header.splitlines() if line.startswith("@HD"))
    assert len(kept.encode("utf-8")) < 1024
    assert header_sort_order(kept) == "coordinate"
    assert _is_direct(_shell("auto", kept))


def test_fetch_region_rule_calls_the_helper():
    text = (ROOT / "workflows" / "label.smk").read_text(encoding="utf-8")
    rule = text.split("rule fetch_region:", 1)[1].split("\nrule ", 1)[0]
    assert "fetch_sort" in rule
    assert "samtools view -H" in rule
    assert "workflows.fetch_region" in rule
    assert "samtools index " in _shell("auto", _COORD)
    call = text.split("rule call:", 1)[1].split("\nrule ", 1)[0]
    assert "fetch_sort" not in call
    assert "PYTHONPATH" not in call
    assert "check_reference_stdin" in rule
    assert "export FETCH_ALL" not in rule


def _sq_header(chr1_len: int, *, drop: str | None = None) -> str:
    lines = ["@HD\tVN:1.6\tSO:coordinate"]
    names = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    for name in names:
        if name == drop:
            continue
        length = chr1_len if name == "chr1" else 1000
        lines.append(f"@SQ\tSN:{name}\tLN:{length}")
    return "\n".join(lines) + "\n"


def test_reference_check_matches_chr1_length():
    fai = {"chr1": 248956422}
    assert reference_mismatch(_sq_header(248956422), fai) is None
    short = reference_mismatch(_sq_header(100), fai)
    assert short is not None
    assert short.startswith("reference mismatch: input uses ")
    assert "chr1 length 100" in short
    assert "config reference is chr1 length 248956422" in short
    missing = reference_mismatch(_sq_header(248956422, drop="chrX"), fai)
    assert missing is not None
    assert "missing chrX" in missing


def test_workflow_reexports_package_fetch():
    assert build_fetch_shell is fetch.build_fetch_shell
    assert fetch_log_line is fetch.fetch_log_line
    assert header_sort_order is fetch.header_sort_order
    assert reference_mismatch is fetch.reference_mismatch
