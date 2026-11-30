"""Parallel insertions, columnar library fit, and stage timings stay identical."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

from arcsv2.config import CallConfig
from arcsv2.engine.breakpoints import Breakpoint
from arcsv2.engine.caller import (
    PairRecord,
    _fit_libs,
    _log_slow_insertion,
    call_evidence,
    place_novel_insertions,
)
from arcsv2.engine.graph import create_blocks
from arcsv2.engine.library import fit_library, pi_robust
from arcsv2.engine.pairs import Pairs
from arcsv2.pipeline import _write_stage_times
from arcsv2.progress import Progress

ROOT = Path(__file__).resolve().parents[1]


def _records():
    """Mixed pairs. Library 7 is seen before library 2."""
    rows = []
    specs = [
        (400, 7, False, False, True, 60, 60),
        (410, 7, False, False, True, 60, 60),
        (390, 7, False, False, True, 60, 60),
        (5000, 7, False, False, True, 60, 60),
        (0, 7, False, False, True, 60, 60),
        (-5, 7, False, False, True, 60, 60),
        (400, 7, True, False, True, 60, 60),
        (400, 7, False, True, True, 60, 60),
        (400, 7, False, False, True, 10, 60),
        (405, 2, False, False, True, 60, 60),
        (395, 2, False, False, True, 60, 60),
        (400, 2, True, False, True, 60, 60),
        (420, 2, False, False, True, 60, 60),
        (380, 2, False, False, True, 60, 60),
        (8000, 2, False, False, True, 60, 60),
    ]
    for i, (insert, lib_id, hanging, distant, opposite, mapq1, mapq2) in enumerate(specs):
        rows.append(
            PairRecord(
                1000 + i,
                1100 + i,
                1400 + i,
                1500 + i,
                False,
                opposite,
                mapq1,
                mapq2,
                insert,
                lib_id=lib_id,
                hanging=hanging,
                distant=distant,
                qname_hash=i,
            )
        )
    return rows


def _as_pairs(records):
    soa = Pairs(capacity=len(records))
    for rec in records:
        soa.append(
            start1=rec.start1,
            end1=rec.end1,
            start2=rec.start2,
            end2=rec.end2,
            reverse1=rec.reverse1,
            reverse2=rec.reverse2,
            mapq1=rec.mapq1,
            mapq2=rec.mapq2,
            insert=rec.insert,
            lib_id=rec.lib_id,
            hanging=rec.hanging,
            qname_hash=rec.qname_hash,
            distant=rec.distant,
            mate_len=rec.mate_len,
        )
    return soa


def _assert_models(left, right):
    assert len(left) == len(right)
    float_fields = (
        "insert_median",
        "insert_iqr",
        "insert_scale",
        "pi_robust",
    )
    list_fields = ("pmf", "cdf", "cdf_sum", "class_probs")
    exact_fields = (
        "lib_id",
        "name",
        "read_len_short",
        "read_len_long",
        "z_ins_cut",
        "z_del_cut",
        "q_low",
        "q_high",
    )
    for a, b in zip(left, right):
        for name in exact_fields:
            assert getattr(a, name) == getattr(b, name), name
        for name in float_fields:
            assert abs(getattr(a, name) - getattr(b, name)) <= 1e-12, name
        for name in list_fields:
            aa, bb = getattr(a, name), getattr(b, name)
            assert len(aa) == len(bb), name
            if aa:
                assert max(abs(x - y) for x, y in zip(aa, bb)) <= 1e-12, name


def test_columnar_fit_libs_matches_the_pair_loop():
    records = _records()
    soa = _as_pairs(records)
    for pool in (True, False):
        cfg = CallConfig(engine="python", pool_libraries=pool)
        _assert_models(_fit_libs(records, cfg), _fit_libs(soa, cfg))
    cfg = CallConfig(
        engine="python",
        pool_libraries=True,
        sample_insert_sizes=True,
        insert_sample_size=4,
    )
    _assert_models(_fit_libs(records, cfg), _fit_libs(soa, cfg))


def _clip_pairs(left, n=8):
    return [
        PairRecord(left - 200, left, 0, 0, False, False, 60, 0, 0, hanging=True, qname_hash=left + i)
        for i in range(n)
    ]


def _insertion_graph(pairs, breakpoints, lib):
    cfg = CallConfig(engine="python", min_affected_length=20)
    blocks = create_blocks([(bp.start, bp.end) for bp in breakpoints], 100_000, None)
    from arcsv2.engine.caller import build_graph

    return build_graph(blocks, pairs, lib, cfg, None), cfg


def _block_signature(graph):
    return [
        (block.is_insertion, block.insertion_len, block.length_is_lower_bound)
        for block in graph.blocks
    ]


def test_parallel_insertions_match_sequential():
    inserts = [390, 395, 400, 400, 405, 410] * 40
    lib = fit_library(inserts, read_len_short=200, read_len_long=200)
    breakpoints = [
        Breakpoint(20_000, 20_001, n_clip_left=2, n_clip_right=2),
        Breakpoint(80_000, 80_001, n_clip_left=2, n_clip_right=2),
    ]
    pairs = _clip_pairs(20_000) + _clip_pairs(80_000)
    pi = pi_robust([lib.pmf])
    graph_seq, _cfg = _insertion_graph(pairs, breakpoints, lib)
    graph_par, _cfg = _insertion_graph(pairs, breakpoints, lib)
    added_seq = place_novel_insertions(
        graph_seq, breakpoints, [lib], pi, CallConfig(engine="python", threads=1), progress=None
    )
    added_par = place_novel_insertions(
        graph_par, breakpoints, [lib], pi, CallConfig(engine="python", threads=2), progress=None
    )
    assert added_seq, "fixture placed no insertion"
    assert added_seq == added_par
    assert _block_signature(graph_seq) == _block_signature(graph_par)
    assert list(graph_seq.edges) == list(graph_par.edges)

    progress = Progress(label="perf", quiet=True)
    rows, logs = call_evidence(
        pairs,
        chrom="chrT",
        chrom_len=100_000,
        cfg=CallConfig(engine="python", threads=1, min_affected_length=20),
        libs=[lib],
        breakpoints=breakpoints,
        progress=progress,
    )
    parallel, parallel_logs = call_evidence(
        pairs,
        chrom="chrT",
        chrom_len=100_000,
        cfg=CallConfig(engine="python", threads=2, min_affected_length=20),
        libs=[lib],
        breakpoints=breakpoints,
    )
    assert [row.as_dict() for row in rows] == [row.as_dict() for row in parallel]
    assert any(row.as_dict()["svtype"] == "INS" for row in rows), (logs, parallel_logs)
    for name in ("fit_libs", "discover", "build_graph", "insertions", "genotype"):
        assert name in progress.timings


def test_slow_insertion_site_is_logged(capsys):
    progress = Progress(label="t")
    _log_slow_insertion(progress, 12345, 9, [31, 100], 9.9)
    assert capsys.readouterr().err == ""
    _log_slow_insertion(progress, 12345, 9, [31, 100], 10.1)
    err = capsys.readouterr().err
    assert "pos=12345" in err
    assert "reads=9" in err
    assert "sizes=31,100" in err
    assert "10.1s" in err


def _load_run_metrics():
    path = ROOT / "scripts" / "hpc" / "run_metrics.py"
    spec = importlib.util.spec_from_file_location("run_metrics", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_stage_times_json_and_metrics(tmp_path):
    dest = tmp_path / "chr20" / "arcsv_out.tab"
    dest.parent.mkdir()
    progress = Progress(label="t", quiet=True)
    for name, seconds in (
        ("load_bam", 1.5),
        ("load_native", 1.0),
        ("load_convert", 0.5),
        ("fit_libs", 0.25),
        ("discover", 0.5),
        ("build_graph", 0.75),
        ("insertions", 2.0),
        ("genotype", 3.25),
    ):
        progress.add_time(name, seconds)
    _write_stage_times(dest, progress, CallConfig(threads=4), "chr20")
    payload = json.loads((dest.parent / "stage_times.json").read_text(encoding="utf-8"))
    assert payload["threads"] == 4
    assert payload["chrom"] == "chr20"
    assert payload["insertions"] == 2.0
    assert payload["load_native"] == 1.0
    assert payload["load_convert"] == 0.5
    assert payload["convert_pairs"] == 0.0
    assert payload["convert_takes"] == 0.0
    assert payload["convert_clip_bps"] == 0.0
    assert payload["convert_gc"] == 0.0
    # The split is a breakdown of load_bam, not extra time in the total.
    assert abs(payload["total"] - 8.25) < 1e-6
    assert list(payload).index("load_native") == list(payload).index("load_bam") + 1

    metrics = _load_run_metrics()
    out = tmp_path / "report"
    rc = metrics.main(["--stages", str(tmp_path), "--out", str(out), "--title", "stages"])
    assert rc == 0
    text = (out / "report.md").read_text(encoding="utf-8")
    assert "load_bam" in text
    assert "load_native" in text
    assert "load_convert" in text
    assert "convert_takes" in text
    assert "chr20" in text
    assert "median" in text
    assert not (out / "jobs.tsv").exists()
