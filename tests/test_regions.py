"""Region lists, job choice, and byte identity with ``arcsv2 call --region``."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

from arcsv2.config import CallConfig
from arcsv2.pipeline import parse_region
from arcsv2.regions import (
    RegionFileError,
    bam_fetch_start,
    bundled_region_path,
    count_calls_near_splits,
    load_bundled_regions,
    load_region_text,
    select_regions,
    split_points,
)
from arcsv2.run import (
    GRCH38_CHR1_BP,
    PRIMARY_CHROMS,
    _apply_job_count,
    _call_one_region,
    resolve_jobs,
    resolve_run_regions,
    resolve_threads,
    run_sample,
)
from arcsv2.samio import SamRead, _in_window

BUNDLED_SHA256 = "d40cdd2bf84684dce19e93ca605290937a2d00e93ddda2b791c1a76faf51d0fd"


def test_bundled_lab_list_is_thirty_lines_and_unchanged():
    regions = load_bundled_regions()
    assert len(regions) == 30
    assert regions[0].chrom == "chr1"
    assert regions[0].start == -1
    assert regions[0].span == "0-122503247"
    assert regions[-1].chrom == "chr22"
    assert regions[-1].start is None
    assert all(region.chrom != "chrX" for region in regions)
    raw = bundled_region_path().read_bytes()
    assert hashlib.sha256(raw).hexdigest() == BUNDLED_SHA256
    assert b"\r" not in raw


def test_zero_start_and_past_the_end_are_not_rewritten():
    """``parse_region`` turns a written 0 into -1 and keeps an end past chr1."""
    chrom, start, end = parse_region("chr1:0-122503247")
    assert (chrom, start, end) == ("chr1", -1, 122503247)
    # pysam.fetch receives ``start or 0``. -1 is truthy, so it is not clamped here.
    assert bam_fetch_start(start) == -1
    assert bam_fetch_start(None) == 0
    _chrom, right_start, right_end = parse_region("chr1:124785432-248956423")
    assert right_start == 124_785_431
    assert right_end == GRCH38_CHR1_BP + 1

    def read(start_pos: int) -> SamRead:
        return SamRead(
            qname="q",
            flag=0,
            rname="chr1",
            start=start_pos,
            mapq=60,
            cigar="1M",
            seq="A",
            qual="I",
            tlen=0,
            tags={},
        )

    # start -1 does not drop an alignment that ends at 0.
    assert _in_window(read(0), -1, 100)
    # end one past chr1 keeps a read that starts on the last base and one that
    # starts on the extra coordinate. The true chromosome end drops that extra read.
    last = GRCH38_CHR1_BP - 1
    assert _in_window(read(last), -1, GRCH38_CHR1_BP + 1)
    assert _in_window(read(GRCH38_CHR1_BP), -1, GRCH38_CHR1_BP + 1)
    assert not _in_window(read(GRCH38_CHR1_BP), -1, GRCH38_CHR1_BP)


def test_bed_and_comments_and_errors():
    regions = load_region_text("# comment\n\nchrSim\nchrSim2\t10\t20\textra\n")
    assert [(r.chrom, r.start, r.end, r.span) for r in regions] == [
        ("chrSim", None, None, ""),
        ("chrSim2", 10, 20, "10-20"),
    ]
    with pytest.raises(RegionFileError, match="not sorted"):
        load_region_text("chr1:5000-6000\nchr1:1-1000\n")
    with pytest.raises(RegionFileError, match="overlap"):
        load_region_text("chr1:1-5000\nchr1:4000-8000\n")
    with pytest.raises(RegionFileError, match="overlap"):
        load_region_text("chr1\nchr1:1-1000\n")


def test_chroms_keeps_listed_regions_and_adds_a_missing_chromosome_whole():
    loaded = load_bundled_regions()
    only_x = select_regions(loaded, ("chrX",))
    assert [(r.chrom, r.span) for r in only_x] == [("chrX", "")]
    plus = select_regions(loaded, ("chr1", "chrX"))
    assert plus[0].chrom == "chr1" and plus[0].span == "0-122503247"
    assert plus[-1].chrom == "chrX" and plus[-1].span == ""
    whole = resolve_run_regions("whole", None)
    assert [r.chrom for r in whole] == list(PRIMARY_CHROMS)
    assert all(r.span == "" for r in whole)
    default = resolve_run_regions("default", None)
    assert [r.chrom for r in default].count("chr1") == 2
    assert "chrX" not in {r.chrom for r in default}


def test_auto_jobs_follow_cores_regions_and_memory():
    thirty = [10_000_000] * 30
    jobs, per, _mem = resolve_jobs(4, thirty, threads_per_job=1, mem_available_mb=10**9)
    assert (jobs, per) == (4, 1)
    jobs, per, _mem = resolve_jobs(30, [10_000_000] * 3, threads_per_job=1, mem_available_mb=10**9)
    assert (jobs, per) == (3, 1)
    regions = load_bundled_regions()
    lengths = [region.length_bp(50_000_000) for region in regions]
    jobs, per, mem = resolve_jobs(30, lengths, threads_per_job=1, mem_available_mb=128 * 1024)
    assert per == 1
    assert jobs == min(30, len(lengths), (128 * 1024) // mem)
    assert jobs < 30
    assert mem >= 4000


def test_resolve_threads_auto_is_not_capped(monkeypatch):
    monkeypatch.setattr("arcsv2.run.os.cpu_count", lambda: 32)
    assert resolve_threads("auto") == 32
    assert resolve_threads("4") == 4


def test_calls_near_a_split_are_counted():
    regions = load_region_text("chr1:1-10000\nchr1:20001-30000\n")
    points = split_points(regions)
    assert points == [("chr1", 10000), ("chr1", 20000)]
    rows = [("chr1", 40000, 40100), ("chr1", 9500, 9600), ("chr2", 9500, 9600)]
    assert count_calls_near_splits(rows, points) == 1


def _sam(body: str) -> str:
    return "@SQ\tSN:chrSim\tLN:2000\n" + body + "\n"


def _pair(name: str, pos: int) -> str:
    seq = "A" * 100
    qual = "I" * 100
    return "\n".join(
        [
            f"{name}\t99\tchrSim\t{pos}\t60\t100M\t=\t{pos + 200}\t400\t{seq}\t{qual}",
            f"{name}\t147\tchrSim\t{pos + 200}\t60\t100M\t=\t{pos}\t-400\t{seq}\t{qual}",
        ]
    )


def _fasta(tmp_path: Path) -> Path:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chrSim\n" + ("ACGT" * 500) + "\n", encoding="utf-8")
    return fasta


def test_region_tabs_match_call_region_and_whole_matches_one_chromosome(tmp_path: Path, monkeypatch):
    """``run`` writes the same tab bytes as ``call_sam`` with the same window."""
    sam_text = _sam(_pair("left", 100) + "\n" + _pair("right", 1200))
    fasta = _fasta(tmp_path)
    gaps = tmp_path / "gaps.bed"
    gaps.write_text("", encoding="utf-8")
    reads = tmp_path / "sample.bam"
    reads.write_bytes(b"bam")
    header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrSim\tLN:2000\n"
    monkeypatch.setattr("arcsv2.run.ensure_index", lambda _reads: None)
    monkeypatch.setattr("arcsv2.run.read_alignment_header", lambda _reads, _fasta: header)
    monkeypatch.setattr("arcsv2.run.validate_run_inputs", lambda *args, **kwargs: None)

    def fake_extract(reads_path, reference, chrom, dest_bam, **kwargs):
        dest = Path(str(dest_bam) + ".reads.sam")
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(sam_text, encoding="utf-8")
        return dest

    monkeypatch.setattr("arcsv2.run.extract_chrom_bam", fake_extract)
    region_file = tmp_path / "regions.txt"
    region_file.write_text("chrSim:1-1000\nchrSim:1001-2000\n", encoding="utf-8")
    meta = run_sample(
        reads=reads,
        reference=str(fasta),
        out_dir=tmp_path / "split",
        regions=str(region_file),
        threads=1,
        jobs=1,
        threads_per_job=1,
        gaps=gaps,
        paper_filter=False,
        keep_work=True,
    )
    sample_dir = Path(meta["paths"]["sample_dir"])
    left = sample_dir / "chrSim" / "1-1000" / "arcsv_out.tab"
    right = sample_dir / "chrSim" / "1001-2000" / "arcsv_out.tab"
    assert left.is_file() and right.is_file()
    assert meta["jobs"] == 1 and meta["threads_per_job"] == 1 and meta["n_regions"] == 2
    cfg = CallConfig(seed=204178949, threads=1, engine="rust")
    sam_path = str(tmp_path / "split" / "_work" / "chrSim.bam.reads.sam")
    direct_left = tmp_path / "direct-left" / "arcsv_out.tab"
    direct_right = tmp_path / "direct-right" / "arcsv_out.tab"
    _call_one_region("chrSim", Path(sam_path), fasta, gaps, direct_left, cfg, start=0, end=1000)
    _call_one_region("chrSim", Path(sam_path), fasta, gaps, direct_right, cfg, start=1000, end=2000)
    assert left.read_bytes() == direct_left.read_bytes()
    assert right.read_bytes() == direct_right.read_bytes()
    summary = (sample_dir / "run_summary.json").read_text(encoding="utf-8")
    assert '"n_regions": 2' in summary
    assert "mem_per_task_mb" in summary
    assert (sample_dir / "chrSim" / "1-1000" / "stage_times.json").read_text(encoding="utf-8").find("peak_rss_mb") >= 0

    whole = run_sample(
        reads=reads,
        reference=str(fasta),
        out_dir=tmp_path / "whole",
        regions="whole",
        chroms="chrSim",
        threads=1,
        jobs=1,
        threads_per_job=1,
        gaps=gaps,
        paper_filter=False,
        keep_work=True,
    )
    whole_tab = Path(whole["paths"]["sample_dir"]) / "chrSim" / "arcsv_out.tab"
    direct_whole = tmp_path / "direct-whole" / "arcsv_out.tab"
    sam_whole = str(tmp_path / "whole" / "_work" / "chrSim.bam.reads.sam")
    _call_one_region("chrSim", Path(sam_whole), fasta, gaps, direct_whole, cfg, start=None, end=None)
    assert whole_tab.read_bytes() == direct_whole.read_bytes()
    assert whole["n_regions"] == 1
    assert _apply_job_count(8, None, [2_000], threads_per_job=1, mem_available_mb=10**9)[0] == 1
