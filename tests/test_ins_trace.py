"""Insertion tracing is off unless ARCSV2_TRACE_INS is set, and then it does not change calls."""

from __future__ import annotations

import hashlib
import importlib.util
import subprocess
import sys
from pathlib import Path

from arcsv2.config import CallConfig
from arcsv2.engine.breakpoints import Breakpoint, Softclip
from arcsv2.engine.caller import call_evidence, place_novel_insertions
from arcsv2.engine.evidence import clip_breakpoints
from arcsv2.engine.ins_trace import take_clusters
from arcsv2.engine.library import fit_library, pi_robust

ROOT = Path(__file__).resolve().parents[1]
CHR21 = ROOT / "export" / "hg00733_compare" / "caller_HG00733_181" / "HG00733" / "chr21" / "arcsv_out.tab"
CHR21_MD5 = "b85d8a091f43ea38edf771bfc84a6139"


def _perf():
    path = ROOT / "tests" / "test_call_perf.py"
    spec = importlib.util.spec_from_file_location("test_call_perf_fixture", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _compare():
    path = ROOT / "scripts" / "diagnostics" / "compare_ins_trace.py"
    spec = importlib.util.spec_from_file_location("compare_ins_trace", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _fixture():
    perf = _perf()
    inserts = [390, 395, 400, 400, 405, 410] * 40
    lib = fit_library(inserts, read_len_short=200, read_len_long=200)
    breakpoints = [
        Breakpoint(20_000, 20_001, n_clip_left=2, n_clip_right=2),
        Breakpoint(80_000, 80_001, n_clip_left=2, n_clip_right=2),
    ]
    pairs = perf._clip_pairs(20_000) + perf._clip_pairs(80_000)
    return perf, lib, breakpoints, pairs, pi_robust([lib.pmf])


def _rows(rows):
    return [row.as_dict() for row in rows]


def test_stored_chr21_caller_tab_is_unchanged():
    assert CHR21.is_file(), CHR21
    digest = hashlib.md5(CHR21.read_bytes()).hexdigest()
    assert digest == CHR21_MD5


def test_softclip_clusters_are_stashed_only_when_tracing(monkeypatch, tmp_path):
    take_clusters()
    monkeypatch.delenv("ARCSV2_TRACE_INS", raising=False)
    clips = [Softclip(pos=100, side="L", mapq=60, clipped_len=20, aligned_start=80, aligned_end=100)]
    clip_breakpoints(clips, CallConfig())
    assert take_clusters() == []
    monkeypatch.setenv("ARCSV2_TRACE_INS", str(tmp_path / "not-created-by-stash"))
    clip_breakpoints(clips, CallConfig())
    found = take_clusters()
    assert len(found) == 1
    assert found[0].side == "L"
    assert found[0].pos == 100
    assert not (tmp_path / "not-created-by-stash").exists()


def test_trace_off_matches_trace_on(monkeypatch, tmp_path):
    perf, lib, breakpoints, pairs, pi = _fixture()
    cfg = CallConfig(engine="python", threads=1, min_affected_length=20)
    monkeypatch.delenv("ARCSV2_TRACE_INS", raising=False)
    monkeypatch.delenv("ARCSV2_TRACE_WINDOWS", raising=False)
    monkeypatch.delenv("ARCSV2_TRACE_READS", raising=False)
    monkeypatch.delenv("ARCSV2_TRACE_READ_SITES", raising=False)
    take_clusters()

    graph_off, _cfg = perf._insertion_graph(pairs, breakpoints, lib)
    added_off = place_novel_insertions(graph_off, breakpoints, [lib], pi, cfg, chrom="chrT")
    assert added_off
    assert not (tmp_path / "off").exists()

    graph_on, _cfg = perf._insertion_graph(pairs, breakpoints, lib)
    trace = tmp_path / "on"
    monkeypatch.setenv("ARCSV2_TRACE_INS", str(trace))
    monkeypatch.setenv("ARCSV2_TRACE_WINDOWS", "chrT:1-100000")
    added_on = place_novel_insertions(graph_on, breakpoints, [lib], pi, cfg, chrom="chrT")
    assert added_on == added_off
    assert perf._block_signature(graph_on) == perf._block_signature(graph_off)
    ins_text = (trace / "ins_test.tsv").read_text(encoding="utf-8")
    header = ins_text.splitlines()[0].split("\t")
    assert "chosen" in header
    assert header[header.index("chosen") + 1] == "chosen_logged"
    assert "chosen_q99" in header
    assert "chosen_both" in header
    assert "chosen_both_q99" in header
    chosen = {size for _after, size in added_on}
    logged = set()
    for line in ins_text.splitlines()[1:]:
        fields = dict(zip(header, line.split("\t")))
        logged.add(int(fields["chosen"]))
        assert fields["chosen"] == fields["chosen_logged"]
    assert chosen <= logged

    monkeypatch.delenv("ARCSV2_TRACE_INS", raising=False)
    rows_off, logs_off = call_evidence(
        pairs,
        chrom="chrT",
        chrom_len=100_000,
        cfg=cfg,
        libs=[lib],
        breakpoints=breakpoints,
    )
    call_trace = tmp_path / "call"
    monkeypatch.setenv("ARCSV2_TRACE_INS", str(call_trace))
    rows_on, logs_on = call_evidence(
        list(pairs),
        chrom="chrT",
        chrom_len=100_000,
        cfg=cfg,
        libs=[lib],
        breakpoints=breakpoints,
    )
    assert _rows(rows_on) == _rows(rows_off)
    assert logs_on == logs_off
    locus = (call_trace / "locus.tsv").read_text(encoding="utf-8")
    assert "written" in locus.splitlines()[0]
    assert any(line.endswith("\t1") for line in locus.splitlines()[1:])
    take_clusters()


def _tsv(path: Path, header: str, rows: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    body = "\n".join(rows)
    text = header + "\n" + (body + "\n" if body else "")
    path.write_text(text, encoding="utf-8", newline="\n")


def _pair(
    directory: Path,
    *,
    width="440",
    n_reads="8",
    chosen="316",
    chosen_logged=None,
    chosen_q99="316",
    chosen_both="316",
    chosen_both_q99="316",
    clip_right="2",
    tested=True,
    extra_clips: list[str] | None = None,
):
    logged = chosen if chosen_logged is None else chosen_logged
    _tsv(
        directory / "bp.tsv",
        "kind\tchrom\tstart\tend\tn_clip_left\tn_clip_right\tn_split\tn_softclip\t"
        "drp_types\tclip_pos\tcandidate\tafter\tblock_end\tside\tn_reads",
        (extra_clips or [])
        + [
            "clip\tchr20\t63235396\t63235396\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tL\t2",
            f"clip\tchr20\t63235396\t63235396\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tR\t{clip_right}",
            "bp\tchr20\t63235396\t63235397\t2\t"
            + clip_right
            + "\t0\t4\tNA\t63235396\t"
            + ("1" if tested else "0")
            + "\t10\t63235396\tNA\tNA",
        ],
    )
    ins_header = (
        "chrom\tbp_start\tbp_end\tafter\tblock_start\tblock_end\tfirst\tlast\t"
        "window_start\twindow_end\twidth\tq_low\tq_high\tn_reads\tn_edges\t"
        "n_edges_both_in\tn_reads_both_in\tref_ll\thom_316\thet_316\tchosen\tchosen_logged\t"
        "q99\twidth_q99\tref_ll_q99\tbest_q99\tchosen_q99\tref_ll_both\tbest_both\t"
        "chosen_both\tref_ll_both_q99\tbest_both_q99\tchosen_both_q99"
    )
    if tested:
        _tsv(
            directory / "ins_test.tsv",
            ins_header,
            [
                "chr20\t63235396\t63235397\t10\t63235000\t63235396\t8\t12\t"
                f"63230000\t63240000\t{width}\t300\t400\t{n_reads}\t4\t4\t{n_reads}\t"
                f"-1.000000\t-0.500000\t-0.250000\t{chosen}\t{logged}\t"
                f"450\t495\t-1.000000\t-0.200000\t{chosen_q99}\t-1.000000\t-0.200000\t{chosen_both}\t"
                f"-1.000000\t-0.200000\t{chosen_both_q99}"
            ],
        )
    _tsv(
        directory / "locus.tsv",
        "chrom\tstart\tend\tstart_bp\tend_bp\tdiscarded\treason\tn_paths\t"
        "chosen_path\tscore_vs_ref\twritten",
        ["chr20\t10\t11\t63235000\t63236000\t0\tNA\t2\tA_B\t204.30\t1"] if tested else [],
    )


def test_compare_reports_the_first_diverging_stage(tmp_path):
    compare = _compare()
    same_o = tmp_path / "same" / "orig"
    same_a = tmp_path / "same" / "a2"
    _pair(same_o)
    _pair(same_a)
    rows, chroms = compare.build(same_o, same_a)
    assert chroms == {"chr20"}
    assert len(rows) == 1
    assert rows[0]["first_difference"] == "same"
    assert rows[0]["hypothesis"] == "same"
    assert rows[0]["same_decision"] == "1"
    assert rows[0]["chosen_logged_differs"] == "0"
    assert rows[0]["site"] == "shared"
    assert rows[0]["gain_orig"] == "0.750000"
    assert rows[0]["gain_arcsv2"] == "0.750000"
    out = tmp_path / "same" / "out.tsv"
    compare.write_table(out, rows)
    compare.write_readme(out.parent / "README.md", rows, chroms)
    readme = (out.parent / "README.md").read_text(encoding="utf-8")
    assert "shared chr20:63235396" in readme
    assert "first difference is same" in readme
    assert "call decision matches" in readme

    width_o = tmp_path / "width" / "orig"
    width_a = tmp_path / "width" / "a2"
    _pair(width_o, width="440")
    _pair(width_a, width="800")
    width_rows, _chroms = compare.build(width_o, width_a)
    # Width differs, the q99 shadow does not flip, and both tools place 316.
    assert width_rows[0]["first_difference"] == "same"
    assert width_rows[0]["hypothesis"] == "same"
    assert width_rows[0]["same_decision"] == "1"

    q99_o = tmp_path / "q99" / "orig"
    q99_a = tmp_path / "q99" / "a2"
    _pair(q99_o, width="440")
    _pair(q99_a, width="800", chosen_q99="0")
    q99_rows, _chroms = compare.build(q99_o, q99_a)
    assert q99_rows[0]["first_difference"] == "window/width"
    assert q99_rows[0]["hypothesis"] == "H2"

    decision_o = tmp_path / "decision" / "orig"
    decision_a = tmp_path / "decision" / "a2"
    _pair(decision_o, width="440", chosen="316")
    _pair(
        decision_a,
        width="800",
        chosen="0",
        chosen_q99="0",
        chosen_both="0",
        chosen_both_q99="0",
    )
    decision_rows, _chroms = compare.build(decision_o, decision_a)
    assert decision_rows[0]["first_difference"] == "likelihoods"
    assert decision_rows[0]["hypothesis"] == "H6"
    assert decision_rows[0]["same_decision"] == "0"

    one_o = tmp_path / "oneclip" / "orig"
    one_a = tmp_path / "oneclip" / "a2"
    _pair(one_o)
    _pair(
        one_a,
        extra_clips=["clip\tchr20\t63235400\t63235400\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tR\t1"],
    )
    one_rows, _chroms = compare.build(one_o, one_a)
    assert one_rows[0]["first_difference"] == "same"

    clip_o = tmp_path / "clip" / "orig"
    clip_a = tmp_path / "clip" / "a2"
    _pair(clip_o)
    _pair(clip_a, clip_right="0", tested=False)
    clip_rows, _chroms = compare.build(clip_o, clip_a)
    assert clip_rows[0]["first_difference"] == "soft-clip cluster"
    assert clip_rows[0]["hypothesis"] == "H4"

    cand_o = tmp_path / "cand" / "orig"
    cand_a = tmp_path / "cand" / "a2"
    _pair(cand_o)
    _pair(cand_a, tested=False)
    cand_rows, _chroms = compare.build(cand_o, cand_a)
    assert cand_rows[0]["first_difference"] == "candidate"
    assert cand_rows[0]["hypothesis"] == "H1"

    log_o = tmp_path / "logged" / "orig"
    log_a = tmp_path / "logged" / "a2"
    _pair(log_o)
    _pair(log_a, chosen_logged="0")
    log_rows, log_chroms = compare.build(log_o, log_a)
    assert log_rows[0]["chosen_logged_differs"] == "1"
    assert log_rows[0]["arcsv2_chosen"] == "316"
    assert log_rows[0]["arcsv2_chosen_logged"] == "0"
    log_readme = tmp_path / "logged" / "README.md"
    compare.write_readme(log_readme, log_rows, log_chroms, {"orig": "match", "arcsv2": "mismatch"})
    text = log_readme.read_text(encoding="utf-8")
    assert "chosen_logged differs" in text
    assert "ARC-SV2: arcsv_out.tab did not match the genome run (mismatch)." in text
    assert "original: arcsv_out.tab matches the genome run." in text
    compare.write_readme(log_readme, log_rows, log_chroms, {"orig": "match", "arcsv2": "expected"})
    expected_text = log_readme.read_text(encoding="utf-8")
    assert "recorded as expected" in expected_text


def test_read_dump_sums_to_the_316_gain(monkeypatch, tmp_path):
    import csv
    from io import StringIO

    perf, lib, breakpoints, pairs, pi = _fixture()
    cfg = CallConfig(engine="python", threads=1, min_affected_length=20)
    monkeypatch.delenv("ARCSV2_TRACE_INS", raising=False)
    monkeypatch.delenv("ARCSV2_TRACE_READS", raising=False)
    monkeypatch.delenv("ARCSV2_TRACE_READ_SITES", raising=False)
    graph_off, _cfg = perf._insertion_graph(pairs, breakpoints, lib)
    added_off = place_novel_insertions(graph_off, breakpoints, [lib], pi, cfg, chrom="chrT")

    trace = tmp_path / "trace"
    monkeypatch.setenv("ARCSV2_TRACE_INS", str(trace))
    monkeypatch.setenv("ARCSV2_TRACE_WINDOWS", "chrT:1-100000")
    monkeypatch.setenv("ARCSV2_TRACE_READS", "1")
    monkeypatch.setenv("ARCSV2_TRACE_READ_SITES", "chrT:20000,chrT:80000")
    graph_on, _cfg = perf._insertion_graph(pairs, breakpoints, lib)
    added_on = place_novel_insertions(graph_on, breakpoints, [lib], pi, cfg, chrom="chrT")
    assert added_on == added_off
    assert perf._block_signature(graph_on) == perf._block_signature(graph_off)

    reads = list(csv.DictReader(StringIO((trace / "reads.tsv").read_text(encoding="utf-8")), delimiter="\t"))
    ins = list(csv.DictReader(StringIO((trace / "ins_test.tsv").read_text(encoding="utf-8")), delimiter="\t"))
    assert reads
    assert any(row["path"] == "ins316" and row["kind"] == "summary" for row in reads)
    classes = ("concordant", "discordant", "hanging-unmapped", "hanging-distant", "split")
    by_site: dict[str, dict[str, dict]] = {}
    for row in reads:
        if row["kind"] != "summary":
            continue
        by_site.setdefault(row["site"], {})[row["path"]] = row
    assert by_site
    for site, paths in by_site.items():
        ref, test = paths["ref"], paths["ins316"]
        total = 0.0
        for name in classes:
            column = "sum_" + name.replace("-", "_")
            total += float(test[column]) - float(ref[column])
        total += float(test["normalizer"]) - float(ref["normalizer"])
        path_delta = float(test["path_ll"]) - float(ref["path_ll"])
        assert abs(total - path_delta) < 1e-4
        pos = int(site.split(":")[1])
        match = None
        for row in ins:
            if abs(int(row["bp_start"]) - pos) <= 20:
                match = row
                break
        assert match is not None
        gain = float(match["hom_316"]) - float(match["ref_ll"])
        assert abs(path_delta - gain) < 1e-3

    monkeypatch.delenv("ARCSV2_TRACE_INS", raising=False)
    monkeypatch.setenv("ARCSV2_TRACE_READS", str(tmp_path / "reads-only"))
    rows_on, logs_on = call_evidence(
        list(pairs),
        chrom="chrT",
        chrom_len=100_000,
        cfg=cfg,
        libs=[lib],
        breakpoints=breakpoints,
    )
    monkeypatch.delenv("ARCSV2_TRACE_READS", raising=False)
    monkeypatch.delenv("ARCSV2_TRACE_READ_SITES", raising=False)
    rows_off, logs_off = call_evidence(
        list(pairs),
        chrom="chrT",
        chrom_len=100_000,
        cfg=cfg,
        libs=[lib],
        breakpoints=breakpoints,
    )
    assert _rows(rows_on) == _rows(rows_off)
    assert logs_on == logs_off
    assert (tmp_path / "reads-only" / "reads.tsv").is_file()


def test_compare_ins_reads_class_deltas_match_hom316(tmp_path):
    compare = _compare_reads()
    header = (
        "kind\tsite\ttool\tpath\tbp\tread_key\tread_class\tblock\tblock_start\tblock_end\t"
        "strand\torientation\tanchored\twhich0\toffset\tmate_len\toverlap_mass\t"
        "probability\tlog_probability\t"
        "sum_concordant\tsum_discordant\tsum_hanging_unmapped\tsum_hanging_distant\t"
        "sum_split\tnormalizer\tpath_ll"
    )

    def summary(tool, path, hanging, other, normalizer, path_ll):
        return (
            f"summary\tchr20:63441144\t{tool}\t{path}\t63441144\tSUMMARY\tall\t"
            f"NA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t"
            f"{other:.6f}\t0.000000\t{hanging:.6f}\t0.000000\t0.000000\t"
            f"{normalizer:.6f}\t{path_ll:.6f}"
        )

    def hang(tool, path, key, orientation, anchored, mass, log_p):
        return (
            f"read\tchr20:63441144\t{tool}\t{path}\t63441144\t{key}\thanging-unmapped\t"
            f"3\t63440000\t63441144\t{orientation}\t{orientation}\t{anchored}\t1\t"
            f"40\t150\t{mass:.6f}\t0.100000\t{log_p:.6f}\t\t\t\t\t\t\t"
        )

    orig = tmp_path / "orig"
    a2 = tmp_path / "a2"
    _tsv(
        orig / "reads.tsv",
        header,
        [
            hang("original", "ref", "e1-2:0", "1", "2", 0.0, -1.0),
            hang("original", "ins316", "e1-2:0", "1", "2", 0.8, 9.0),
            summary("original", "ref", -1.0, -2.0, -0.5, -3.5),
            summary("original", "ins316", 9.0, -2.0, -0.4, 6.6),
        ],
    )
    _tsv(
        a2 / "reads.tsv",
        header,
        [
            hang("arcsv2", "ref", "e4-5:0", "NA", "5", 0.0, -1.0),
            hang("arcsv2", "ins316", "e4-5:0", "NA", "5", 0.0, -1.2),
            summary("arcsv2", "ref", -1.0, -2.0, -0.5, -3.5),
            summary("arcsv2", "ins316", -1.2, -2.0, -0.5, -3.7),
        ],
    )
    ins_header = (
        "chrom\tbp_start\tblock_end\tref_ll\thom_316\tchosen"
    )
    # original path delta = 6.6 - (-3.5) = 10.1; hanging delta = 10; other 0; normalizer 0.1
    _tsv(orig / "ins_test.tsv", ins_header, ["chr20\t63441144\t63441144\t-3.500000\t6.600000\t316"])
    _tsv(a2 / "ins_test.tsv", ins_header, ["chr20\t63441144\t63441144\t-3.500000\t-3.700000\t0"])
    rows = compare.class_table(
        compare.load_table(orig, "reads.tsv"),
        compare.load_table(a2, "reads.tsv"),
        compare.load_table(orig, "ins_test.tsv"),
        compare.load_table(a2, "ins_test.tsv"),
    )
    by_tool = {row["tool"]: row for row in rows}
    assert by_tool["original"]["matches_hom316"] == "1"
    assert by_tool["arcsv2"]["matches_hom316"] == "1"
    assert float(by_tool["original"]["delta_hanging_unmapped"]) == 10.0
    assert compare._carrying_class(by_tool["original"]) == "hanging-unmapped"
    top = compare.hanging_differences(
        compare.load_table(orig, "reads.tsv"),
        compare.load_table(a2, "reads.tsv"),
    )
    assert len(top) == 1
    assert top[0]["orig_orientation"] == "1"
    assert top[0]["arcsv2_orientation"] == "NA"
    assert top[0]["orig_anchored"] == "2"
    assert top[0]["arcsv2_anchored"] == "5"
    assert abs(float(top[0]["delta_diff"]) - 10.2) < 1e-6


def _compare_reads():
    path = ROOT / "scripts" / "diagnostics" / "compare_ins_reads.py"
    spec = importlib.util.spec_from_file_location("compare_ins_reads", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_original_trace_patch_is_a_runtime_copy():
    patch = (ROOT / "scripts" / "diagnostics" / "orig_ins_trace" / "trace.patch").read_text(encoding="utf-8")
    assert "diff --git a/arcsv/sv_inference.py" in patch
    assert "diff --git a/arcsv/breakpoint_merge.py" in patch
    assert "ARCSV_TRACE_INS" in patch
    assert "ARCSV_TRACE_READS" in patch
    assert "call_sv.py" not in patch
    script = (ROOT / "scripts" / "diagnostics" / "orig_ins_trace" / "run_orig_trace.sh").read_text(encoding="utf-8")
    assert "trace.patch" in script
    assert "ARCSV_REAL" in script
    assert "PYTHONPATH" in script
    assert "hg38_gap.bed" in script
    assert "GAPS_IS_OVERRIDE" in script
    sbatch = (ROOT / "scripts" / "hpc" / "ins_trace.sbatch").read_text(encoding="utf-8")
    assert "--array=2-3" in sbatch
    assert "ARCSV2_TRACE_READS" in sbatch
    assert "ARCSV_TRACE_READS" in sbatch
    assert "compare_ins_reads.py" in sbatch
    assert "arcsv2-caller_1.8.1.sif" in sbatch
    assert "EXPECT_A2_MISMATCH" in sbatch
    assert "a2_baseline=expected" in sbatch
    assert "rust_available" in sbatch
    assert "/opt/arcsv2/ref_beds/GRCh38/gaps.bed" in sbatch
    assert "--threads 2" in sbatch
    assert "--seed 204178949" in sbatch
    assert "--engine rust" in sbatch
    assert sbatch.index("run_orig_trace.sh") < sbatch.index("arcsv2 call")
    assert sbatch.index("arcsv2 call") < sbatch.index("compare_ins_trace.py")
    assert sbatch.index("compare_ins_trace.py") < sbatch.index("compare_ins_reads.py")
    assert "\r" not in sbatch
    assert "\r" not in script
    assert "command -v python" not in script
    compile_at = script.index('"${PY}" -m py_compile')
    assert script.index("apply --whitespace=nowarn") < compile_at
    assert script.rfind('"${SIF}"', 0, compile_at) > script.index("apply --whitespace=nowarn")
    assert "patched file failed to compile" in script


# arcsv 0.9.7, tag v0.9.7. Blob ids are git hash-object of the unmodified files.
_ORIG_PIN = "afdd9e52952d8a23c559f6faadab3efe11c9b4eb"
_ORIG_BLOBS = {
    "arcsv/breakpoint_merge.py": "569351a29416752ccde73bfe04e666dd0cc232fa",
    "arcsv/sv_inference.py": "04afd2f419d1c153cbe345936cda251e4b5f70b8",
}


def _git(repo: Path, *args: str) -> str:
    return subprocess.check_output(
        ["git", "-c", "core.autocrlf=false", "-C", str(repo), *args],
        text=True,
    ).strip()


def test_trace_patch_applies_to_pinned_original_and_compiles(tmp_path):
    """git apply of trace.patch on arcsv afdd9e5 must leave both files compilable."""
    repo = tmp_path / "arcsv"
    subprocess.run(["git", "init", str(repo)], check=True)
    subprocess.run(
        ["git", "-C", str(repo), "remote", "add", "origin", "https://github.com/SUwonglab/arcsv.git"],
        check=True,
    )
    subprocess.run(
        ["git", "-C", str(repo), "fetch", "--depth", "1", "origin", _ORIG_PIN],
        check=True,
    )
    _git(repo, "checkout", "FETCH_HEAD")
    assert _git(repo, "rev-parse", "HEAD") == _ORIG_PIN
    for rel, digest in _ORIG_BLOBS.items():
        assert _git(repo, "rev-parse", f"HEAD:{rel}") == digest
    patch = ROOT / "scripts" / "diagnostics" / "orig_ins_trace" / "trace.patch"
    subprocess.run(
        ["git", "-c", "core.autocrlf=false", "-C", str(repo), "apply", "--whitespace=nowarn", str(patch)],
        check=True,
    )
    for rel in _ORIG_BLOBS:
        subprocess.run([sys.executable, "-m", "py_compile", str(repo / rel)], check=True)
