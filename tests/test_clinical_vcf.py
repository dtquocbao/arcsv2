"""ML-filtered VCF: sort, MLFAIL, insertions without MLCLASS."""

from __future__ import annotations

from pathlib import Path

import pytest

from arcsv2.vcf import format_record, write_vcf, write_vcf_gz


def _row(**kwargs):
    base = {
        "chrom": "chr1",
        "minbp": "1000",
        "maxbp": "1500",
        "id": "c1",
        "svtype": "DEL",
        "complextype": "NA",
        "rearrangement": "AC",
        "reference": "ABC",
        "len_affected": "500",
        "gt": "HET",
        "inslen": "NA",
        "sr_support": "1",
        "pe_support": "2",
        "sv_bp": "NA",
        "score_vs_ref": "10",
        "score_vs_next": "1",
        "bp_uncertainty": "0",
        "blocks": "NA",
    }
    base.update(kwargs)
    return base


def test_scored_table_sets_filter_and_sorts(tmp_path: Path):
    late = _row(id="late", minbp="8000", maxbp="9000", ml_pass="0", ml_prob="0.100000", sv_class="deletion")
    early = _row(id="early", minbp="100", maxbp="200", ml_pass="1", ml_prob="0.900000", sv_class="deletion")
    ins = _row(
        id="ins",
        minbp="500",
        maxbp="500",
        svtype="INS",
        inslen=">20",
        ml_pass="1",
        ml_prob="NA",
        ml_model="none",
        sv_class="insertion",
    )
    path = tmp_path / "out.vcf"
    write_vcf([late, ins, early], path, "HG1", [("chr1", 100000)], model="export/ml2/test/final")
    body = [line for line in path.read_text(encoding="utf-8").splitlines() if not line.startswith("#")]
    positions = [int(line.split("\t")[1]) for line in body]
    assert positions == sorted(positions)
    by_id = {line.split("\t")[2]: line for line in body}
    assert by_id["late"].split("\t")[6] == "MLFAIL"
    assert "MLCLASS=deletion" in by_id["late"]
    assert "MLCLASS=DEL" not in by_id["late"]
    assert by_id["early"].split("\t")[6] == "PASS"
    assert "MLCLASS=deletion" in by_id["early"]
    ins_line = by_id["ins"]
    assert ins_line.split("\t")[6] == "PASS"
    assert "MLCLASS" not in ins_line.split("\t")[7]
    assert "<INS>" in ins_line
    # The main record is what ml-predict's insertion row produces.
    plain = format_record(ins, "ins")[0]
    assert plain.split("\t")[6] == "PASS"
    assert "MLCLASS" not in plain.split("\t")[7]


def test_vcf_gz_roundtrip(tmp_path: Path):
    pysam = pytest.importorskip("pysam")
    rows = [
        _row(id="b", minbp="2000", ml_pass="0", ml_prob="0.2", sv_class="deletion"),
        _row(id="a", minbp="100", ml_pass="1", ml_prob="0.9", sv_class="deletion"),
        _row(id="i", minbp="500", maxbp="500", svtype="INS", ml_pass="1", ml_prob="NA", sv_class="insertion"),
    ]
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t100000\t0\t60\t61\n", encoding="utf-8")
    gz = write_vcf_gz(rows, tmp_path / "sample.arcsv2.vcf.gz", "HG1", [("chr1", 100000)], model="m")
    assert gz.with_suffix(gz.suffix + ".tbi").is_file() or Path(str(gz) + ".tbi").is_file()
    with pysam.VariantFile(str(gz)) as handle:
        records = list(handle.fetch())
    assert [rec.pos for rec in records] == sorted(rec.pos for rec in records)
    by_id = {rec.id: rec for rec in records}
    assert "MLFAIL" in by_id["b"].filter.keys()
    assert "PASS" in by_id["a"].filter.keys()
    assert "MLCLASS" not in by_id["i"].info
    assert "PASS" in by_id["i"].filter.keys()
