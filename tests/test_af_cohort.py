"""af_cohort keeps the value the ML filter was trained on."""

from __future__ import annotations

import csv
from pathlib import Path

from arcsv2.config import MERGED_COLUMNS, OUTPUT_COLUMNS
from arcsv2.features import featurize_row
from arcsv2.merge_filter import filter_and_merge, merged_table_text
from arcsv2.predict import predict_rows
from arcsv2.train import load_manifest

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "tests" / "golden"
TRAIN = ROOT / "tests" / "fixtures" / "train_perf"


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_old_and_new_merged_rows_featurize_the_same():
    saw = 0
    for path in sorted(GOLDEN.glob("*.merged.tab")):
        for row in _read(path):
            saw += 1
            old = featurize_row(row)
            new = dict(row)
            new["af_cohort"] = row["af"]
            new["af"] = "0.999000" if row["af"] != "0.999000" else "0.111000"
            assert featurize_row(new) == old
            assert old["af"] == float(row["af"])
    assert saw >= 1


def test_remerged_row_featurizes_like_the_old_af_column(tmp_path: Path):
    header = "\t".join(OUTPUT_COLUMNS)
    row = {col: "NA" for col in OUTPUT_COLUMNS}
    row.update(
        {
            "chrom": "chr1",
            "minbp": "100",
            "maxbp": "200",
            "len_affected": "100",
            "svtype": "DEL",
            "complextype": "NA",
            "num_sv": "1",
            "reference": "ABC",
            "rearrangement": "AC",
            "gt": "HOM",
            "af": "1.000000",
            "inslen": "NA",
            "score_vs_ref": "10",
            "score_vs_next": "2",
            "num_paths": "2",
        }
    )
    body = "\t".join(row[col] for col in OUTPUT_COLUMNS)
    tables: list[Path] = []
    for i in range(23):
        chrom = f"chr{i + 1}" if i < 22 else "chrX"
        folder = tmp_path / chrom
        folder.mkdir()
        path = folder / "arcsv_out.tab"
        text = header + ("\n" + body if i == 0 else "") + "\n"
        path.write_text(text, encoding="utf-8")
        tables.append(path)
    lines = merged_table_text(filter_and_merge(tables, sample_mode="per_table")).splitlines()
    assert lines[0].split("\t") == list(MERGED_COLUMNS)
    fresh = dict(zip(MERGED_COLUMNS, lines[1].split("\t")))
    assert fresh["af"] == "1.000000"
    assert fresh["af_cohort"] == "0.043478"
    legacy = dict(fresh)
    legacy["af"] = fresh["af_cohort"]
    del legacy["af_cohort"]
    assert featurize_row(fresh) == featurize_row(legacy)


def test_clinical_predict_is_unchanged_apart_from_af_columns():
    rows = _read(TRAIN / "rows.tsv")
    manifest = load_manifest(TRAIN / "manifest.json")
    old = next(row for row in rows if row.get("svtype") == "DEL")
    new = dict(old)
    new["af_cohort"] = old["af"]
    new["af"] = "1.000000" if old["af"] != "1.000000" else "0.500000"
    scored_old = predict_rows([old], manifest)[0]
    scored_new = predict_rows([new], manifest)[0]
    assert scored_old["ml_prob"] == scored_new["ml_prob"]
    assert scored_old["ml_pass"] == scored_new["ml_pass"]
    assert scored_new["af"] == new["af"]
    assert scored_new["af_cohort"] == old["af"]
    for key, value in scored_old.items():
        if key in ("af", "af_cohort"):
            continue
        assert scored_new[key] == value
