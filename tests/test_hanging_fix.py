"""Leftover hanging reads and process_aggregate_mapstats, Rust and Python."""

from __future__ import annotations

from pathlib import Path

import pytest

from arcsv2.config import CallConfig
from arcsv2.engine.caller import (
    PairRecord,
    _class_prob_line,
    _libraries_from_inserts,
    call_evidence,
)
from arcsv2.engine.library import model_from_mapstats
from arcsv2.engine.mapstats import (
    PAIR_CLASSES,
    MapAln,
    as_class_dicts,
    process_aggregate_mapstats,
)
from arcsv2.samio import _lib_id, load_region

MAX_DISTANCE = 2_000_000
MIN_MAPQ = 20


def _sam(body: str) -> str:
    header = "\n".join(
        [
            "@HD\tVN:1.6\tSO:coordinate",
            "@SQ\tSN:chr1\tLN:10000000",
            "@SQ\tSN:chr2\tLN:10000000",
        ]
    )
    return header + "\n" + body.strip() + "\n"


def _fixture_body() -> str:
    seq = "A" * 100
    qual = "I" * 100
    # Coordinate order matches a BAM fetch. PNEXT/POS are 1-based.
    rows = [
        f"c\t99\tchr1\t1000\t60\t100M\t=\t1300\t400\t{seq}\t{qual}",
        f"c\t147\tchr1\t1300\t60\t100M\t=\t1000\t-400\t{seq}\t{qual}",
        f"x\t65\tchr1\t2000\t60\t100M\tchr2\t5000\t0\t{seq}\t{qual}",
        f"u\t73\tchr1\t3000\t60\t100M\t*\t0\t0\t{seq}\t{qual}",
        f"d\t65\tchr1\t4000\t60\t100M\t=\t3004000\t0\t{seq}\t{qual}",
        f"n\t65\tchr1\t5000\t60\t100M\t=\t5500\t0\t{seq}\t{qual}",
        f"low\t65\tchr1\t6000\t10\t100M\tchr2\t8000\t0\t{seq}\t{qual}",
        f"f\t99\tchr1\t7000\t60\t100M\t=\t2507000\t0\t{seq}\t{qual}",
        f"f\t147\tchr1\t2507000\t60\t100M\t=\t7000\t0\t{seq}\t{qual}",
    ]
    return "\n".join(rows)


def _aln(
    mapq: int,
    rname: str,
    pos: int,
    *,
    mate_unmapped: bool = False,
    mrnm: str = "",
    mpos: int = 0,
) -> MapAln:
    return MapAln(
        mapq=mapq,
        is_unmapped=False,
        rname=rname,
        pos=pos,
        mate_is_unmapped=mate_unmapped,
        mrnm=mrnm or rname,
        mpos=mpos,
    )


def _direct_counts() -> dict[int, int]:
    """The original call order on the fixture, not the loader."""
    counts: dict[int, int] = {}
    # Second read of the concordant pair is aln1.
    process_aggregate_mapstats(
        (_aln(60, "chr1", 1299, mrnm="chr1", mpos=999), _aln(60, "chr1", 999, mrnm="chr1", mpos=1299)),
        counts,
        MIN_MAPQ,
        MAX_DISTANCE,
    )
    process_aggregate_mapstats(
        (_aln(60, "chr1", 1999, mrnm="chr2", mpos=4999), None),
        counts,
        MIN_MAPQ,
        MAX_DISTANCE,
    )
    process_aggregate_mapstats(
        (_aln(60, "chr1", 2999, mate_unmapped=True, mrnm="chr1", mpos=-1), None),
        counts,
        MIN_MAPQ,
        MAX_DISTANCE,
    )
    # d and n wait; low is other-chrom but MAPQ 10; f completes as a distant intra pair.
    process_aggregate_mapstats(
        (_aln(10, "chr1", 5999, mrnm="chr2", mpos=7999), None),
        counts,
        MIN_MAPQ,
        MAX_DISTANCE,
    )
    process_aggregate_mapstats(
        (
            _aln(60, "chr1", 2_506_999, mrnm="chr1", mpos=6999),
            _aln(60, "chr1", 6999, mrnm="chr1", mpos=2_506_999),
        ),
        counts,
        MIN_MAPQ,
        MAX_DISTANCE,
    )
    process_aggregate_mapstats(
        (_aln(60, "chr1", 3999, mrnm="chr1", mpos=3_003_999), None),
        counts,
        MIN_MAPQ,
        MAX_DISTANCE,
    )
    process_aggregate_mapstats(
        (_aln(60, "chr1", 4999, mrnm="chr1", mpos=5499), None),
        counts,
        MIN_MAPQ,
        MAX_DISTANCE,
    )
    return counts


def _write_sam(tmp_path: Path) -> Path:
    path = tmp_path / "reads.sam"
    path.write_bytes(_sam(_fixture_body()).encode("utf-8"))
    return path


def test_direct_port_counts_and_probabilities():
    counts = _direct_counts()
    assert counts == {0: 1, 1: 1, 3: 3, 4: 1}
    probs = model_from_mapstats(as_class_dicts({0: counts})[0])
    assert probs == pytest.approx([2 / 12, 1 / 12, 1 / 12, 4 / 12, 4 / 12])


def test_loader_matches_the_direct_port(tmp_path: Path):
    path = _write_sam(tmp_path)
    cfg = CallConfig(engine="python")
    pairs, _extras, _splits, chrom, _end, _clips, mapstats = load_region(
        str(path), "chr1", cfg
    )
    assert chrom == "chr1"
    assert [(pair.start1, pair.hanging, pair.distant, pair.mate_len, pair.mapq1, pair.mapq2) for pair in pairs] == [
        (999, False, False, 0, 60, 60),
        (6999, True, True, 100, 60, 60),
        (2_506_999, True, True, 100, 60, 60),
        (1999, True, True, 100, 60, 0),
        (2999, True, False, 100, 60, 0),
        (3999, True, True, 100, 60, 0),
        (5999, True, True, 100, 10, 0),
    ]
    cross = [pair for pair in pairs if pair.start1 == 1999][0]
    assert cross.distant and cross.mapq2 == 0 and cross.start2 == 4999 and cross.end2 == 4999
    near = [pair for pair in pairs if pair.start1 == 4999]
    assert near == []
    lib = _lib_id({})
    assert mapstats == {lib: as_class_dicts({0: _direct_counts()})[0]}
    assert set(mapstats[lib]) == set(PAIR_CLASSES)


def test_same_chrom_within_distance_is_not_a_hanging_read(tmp_path: Path):
    seq = "A" * 100
    qual = "I" * 100
    body = f"n\t65\tchr1\t5000\t60\t100M\t=\t5500\t0\t{seq}\t{qual}\n"
    path = tmp_path / "near.sam"
    path.write_bytes(_sam(body).encode("utf-8"))
    pairs, *_rest, mapstats = load_region(str(path), "chr1", CallConfig(engine="python"))
    assert list(pairs) == []
    assert mapstats == {}


def test_other_chromosome_leftover_is_distant(tmp_path: Path):
    seq = "A" * 100
    qual = "I" * 100
    body = f"x\t65\tchr1\t2000\t60\t100M\tchr2\t5000\t0\t{seq}\t{qual}\n"
    path = tmp_path / "cross.sam"
    path.write_bytes(_sam(body).encode("utf-8"))
    pairs, *_rest, mapstats = load_region(str(path), "chr1", CallConfig(engine="python"))
    got = list(pairs)
    assert len(got) == 1
    pair = got[0]
    assert pair.hanging and pair.distant
    assert pair.start1 == 1999 and pair.start2 == 4999
    assert pair.mate_len == 100 and pair.mapq2 == 0 and pair.insert == 0
    lib = _lib_id({})
    assert mapstats[lib][(1, -1)] == 1
    assert mapstats[lib][(1, 1)] == 0


def test_pooled_mapstats_reach_fit_library_and_the_call_log():
    cfg = CallConfig(pool_libraries=True)
    inserts = [300, 400, 500, 600]
    one = {(1, 1): 1, (1, 0): 0, (0, 1): 0, (1, -1): 2, (-1, 1): 0}
    two = {(1, 1): 1, (1, 0): 1, (0, 1): 0, (1, -1): 1, (-1, 1): 1}
    pooled = {(1, 1): 2, (1, 0): 1, (0, 1): 0, (1, -1): 3, (-1, 1): 1}
    libs = _libraries_from_inserts({1: inserts, 2: inserts}, cfg, {1: one, 2: two})
    assert len(libs) == 1
    assert libs[0].class_probs == pytest.approx(model_from_mapstats(pooled))
    separate = _libraries_from_inserts(
        {1: inserts, 2: inserts},
        CallConfig(pool_libraries=False),
        {1: one, 2: two},
    )
    assert separate[0].class_probs == pytest.approx(model_from_mapstats(one))
    assert separate[1].class_probs == pytest.approx(model_from_mapstats(two))
    pair = PairRecord(100, 200, 400, 500, False, True, 60, 60, 400)
    _rows, logs = call_evidence(
        [pair],
        chrom="chrT",
        chrom_len=10_000,
        mapstats={0: pooled},
    )
    assert logs[0] == _class_prob_line(libs[0])
    assert "(1,-1)=" in logs[0]
    assert "(1,1)=1.000000" not in logs[0]


@pytest.mark.io
def test_rust_and_python_pairs_and_mapstats_agree(tmp_path: Path):
    pysam = pytest.importorskip("pysam")
    pytest.importorskip("arcsv2_native")
    sam_path = _write_sam(tmp_path)
    bam_path = tmp_path / "reads.bam"
    with pysam.AlignmentFile(str(sam_path), "r") as sam, pysam.AlignmentFile(
        str(bam_path), "wb", header=sam.header
    ) as bam:
        for record in sam:
            bam.write(record)
    pysam.index(str(bam_path))

    py = CallConfig(engine="python", columnar_pairs=True, threads=1)
    rs = CallConfig(engine="rust", columnar_pairs=True, threads=1)
    pairs_py, _e1, _s1, c1, _end1, _clips1, stats_py = load_region(str(bam_path), "chr1", py)
    pairs_rs, _e2, _s2, c2, _end2, _clips2, stats_rs = load_region(str(bam_path), "chr1", rs)
    assert c1 == c2 == "chr1"
    assert len(pairs_py) == len(pairs_rs)
    assert stats_py == stats_rs
    assert stats_py[_lib_id({})][(1, -1)] == 3
    for i in range(len(pairs_py)):
        a, b = pairs_py[i], pairs_rs[i]
        assert (
            a.start1,
            a.end1,
            a.start2,
            a.end2,
            a.mate_len,
            a.mapq1,
            a.mapq2,
            a.hanging,
            a.distant,
            a.insert,
        ) == (
            b.start1,
            b.end1,
            b.start2,
            b.end2,
            b.mate_len,
            b.mapq1,
            b.mapq2,
            b.hanging,
            b.distant,
            b.insert,
        )


def test_caller_rc_scripts_build_locally_and_do_not_push():
    root = Path(__file__).resolve().parents[1]
    sh = (root / "scripts" / "test_caller_rc.sh").read_text(encoding="utf-8")
    ps1 = (root / "scripts" / "test_caller_rc.ps1").read_text(encoding="utf-8")
    for text in (sh, ps1):
        assert "docker push" not in text
        assert "--target build" in text
        assert "cargo test" in text
        assert "arcsv2-caller:1.9.0-rc1" in text
        assert "arcsv2-caller_1.9.0-rc1.tar" in text
        assert "docker save" in text
        assert "tests/test_hanging_fix.py" in text
        assert "tests/test_rust_bam_identity.py" in text
        assert "tests/test_samio.py" in text
        assert "test_rust_python_pairs_identity_small_bam" in text
        assert "smoke_caller_image" in text
        assert "bash -s" not in text
    assert "\r" not in sh
