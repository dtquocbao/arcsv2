"""Tests for ``arcsv2 run`` helpers (U2)."""

from __future__ import annotations

from pathlib import Path

import pytest

from arcsv2.input_checks import InputCheckError
from arcsv2.run import (
    PRIMARY_CHROMS,
    _apply_job_count,
    _gaps_from_fasta,
    _summarize_calls,
    check_input_reference,
    detect_chrom_style,
    merge_chrom_tables,
    parse_chroms,
    resolve_reference,
    resolve_threads,
    select_run_beds,
)


def test_parse_chroms_default():
    assert parse_chroms(None) == PRIMARY_CHROMS
    assert parse_chroms("") == PRIMARY_CHROMS
    assert parse_chroms("chr20, chr21") == ("chr20", "chr21")


def test_resolve_threads_auto():
    assert resolve_threads("auto") >= 1
    assert resolve_threads("4") == 4


def test_gaps_and_local_reference(tmp_path: Path):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\nACGTNNNAC\n>chr2\nA\n", encoding="utf-8")
    gaps = tmp_path / "gaps.bed"
    _gaps_from_fasta(fa, gaps)
    text = gaps.read_text(encoding="utf-8")
    assert "chr1\t4\t7\n" in text

    fasta, gaps_out = resolve_reference(str(fa), cache_dir=tmp_path / "cache")
    assert fasta == fa.resolve()
    assert gaps_out.is_file()


def test_detect_chrom_style(tmp_path: Path):
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr20\t1000\t0\t60\t61\nchr21\t1000\t0\t60\t61\n", encoding="utf-8")
    cram = tmp_path / "x.cram"
    cram.write_text("", encoding="utf-8")
    assert detect_chrom_style(cram, fai, ("chr20",)) == ("chr20",)
    assert detect_chrom_style(cram, fai, ("20",)) == ("chr20",)


def test_summarize_and_merge(tmp_path: Path):
    header = "chrom\tminbp\tmaxbp\tlen_affected\tsvtype\tcomplextype\tinslen\tgt"
    tab = tmp_path / "chr20" / "arcsv_out.tab"
    tab.parent.mkdir()
    tab.write_text(
        header + "\n"
        "chr20\t100\t200\t150\tDel\tNA\tNA\tHET\n"
        "chr20\t1000\t2000\t800\tDup\tNA\tNA\tHET\n",
        encoding="utf-8",
    )
    stats = _summarize_calls([tab])
    assert stats["total"] == 2
    assert stats["by_type"]["Del"] == 1

    merged = tmp_path / "merged.tab"
    n = merge_chrom_tables([tab], merged, sample="S1", min_size=50)
    assert n == 2
    body = merged.read_text(encoding="utf-8")
    assert body.count("\n") >= 2
    # One table is n_samples=1. The caller left af blank, so the column is NA
    # and the heterozygous dose is af_cohort 0.500000.
    header_cols = body.splitlines()[0].split("\t")
    data = body.splitlines()[1].split("\t")
    assert data[header_cols.index("af")] == "NA"
    assert data[header_cols.index("af_cohort")] == "0.500000"


def test_per_table_af_counts_chrom_tables(tmp_path: Path):
    """Two chromosome tables are two 'samples', so one het dose is af_cohort 0.250000."""
    header = "chrom\tminbp\tmaxbp\tlen_affected\tsvtype\tcomplextype\tinslen\tgt\taf"
    first = tmp_path / "chr20" / "arcsv_out.tab"
    second = tmp_path / "chr21" / "arcsv_out.tab"
    first.parent.mkdir()
    second.parent.mkdir()
    first.write_text(header + "\nchr20\t100\t200\t150\tDel\tNA\tNA\tHET\t0.500000\n", encoding="utf-8")
    second.write_text(header + "\nchr21\t100\t200\t150\tDel\tNA\tNA\tHET\t0.500000\n", encoding="utf-8")
    merged = tmp_path / "merged.tab"
    n = merge_chrom_tables([first, second], merged, sample="S1", min_size=50)
    assert n == 2
    lines = merged.read_text(encoding="utf-8").splitlines()
    cols = lines[0].split("\t")
    af_i = cols.index("af")
    cohort_i = cols.index("af_cohort")
    parsed = [line.split("\t") for line in lines[1:]]
    assert [row[af_i] for row in parsed] == ["0.500000", "0.500000"]
    assert [row[cohort_i] for row in parsed] == ["0.250000", "0.250000"]


def test_merge_uses_simple_repeats_bed(tmp_path: Path):
    header = "chrom\tminbp\tmaxbp\tlen_affected\tsvtype\tcomplextype\tinslen\tgt"
    tab = tmp_path / "chr20" / "arcsv_out.tab"
    tab.parent.mkdir()
    tab.write_text(
        header + "\n"
        "chr20\t100\t200\t100\tDel\tNA\tNA\tHET\n"
        "chr20\t1000\t2000\t800\tDup\tNA\tNA\tHET\n",
        encoding="utf-8",
    )
    repeats = tmp_path / "simple_repeats.bed"
    repeats.write_text("chr20\t100\t200\n", encoding="utf-8")
    merged = tmp_path / "merged.tab"
    n = merge_chrom_tables([tab], merged, simple_repeats=repeats, min_size=50)
    assert n == 1
    assert "chr20\t1000\t" in merged.read_text(encoding="utf-8")


def test_jobs_override_keeps_one_core_per_task():
    jobs, per, mem = _apply_job_count(8, 8, [100_000_000], threads_per_job=1)
    assert jobs == 8
    assert per == 1
    assert mem >= 4000
    jobs, per, _mem = _apply_job_count(8, None, [100_000_000], threads_per_job=1, mem_available_mb=10**9)
    assert jobs == 1
    assert per == 1


def test_select_run_beds_gaps_only_off_grch38(tmp_path: Path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chrSim\nACGT\n", encoding="utf-8")
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chrSim\t100000\t8\t100000\t100001\n", encoding="utf-8")
    gaps = tmp_path / "gaps.bed"
    gaps.write_text("chrSim\t1\t2\n", encoding="utf-8")
    chosen, repeats, segdups, blacklist, warning = select_run_beds(fasta=fasta, default_gaps=gaps)
    assert chosen == gaps
    assert repeats is None and segdups is None and blacklist is None
    assert warning and "paper filter is off" in warning


def test_reference_check_accepts_a_regional_contig(tmp_path: Path):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chrSim\nAC\n", encoding="utf-8")
    (tmp_path / "ref.fa.fai").write_text("chrSim\t100000\t8\t100000\t100001\n", encoding="utf-8")
    header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrSim\tLN:100000\n"
    check_input_reference(header, fasta)
    bad = "@SQ\tSN:chrSim\tLN:50\n"
    with pytest.raises(RuntimeError, match="reference mismatch: input uses"):
        check_input_reference(bad, fasta)


def test_detect_chrom_style_missing(tmp_path: Path):
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100\n", encoding="utf-8")
    cram = tmp_path / "x.cram"
    cram.write_text("", encoding="utf-8")
    with pytest.raises(InputCheckError, match="not in reference"):
        detect_chrom_style(cram, fai, ("chr99",))
