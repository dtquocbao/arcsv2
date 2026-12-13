"""Fixture check for the 1.9.0 scoring script and the chr20 smoke config."""

from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

from arcsv2.ml1 import fit_selected

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "train_perf" / "rows.tsv"


def _load_script():
    path = ROOT / "scripts" / "ml_190_test_score.py"
    spec = importlib.util.spec_from_file_location("ml_190_test_score", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _replicated(tmp_path: Path) -> tuple[list[dict[str, str]], list[str]]:
    with FIXTURE.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    fields = list(rows[0])
    supers = ["AFR", "AMR", "EAS", "EUR", "SAS"]
    out = []
    for k in range(12):
        for row in rows:
            copy = dict(row)
            copy["sample"] = f"S{k:02d}"
            copy["split"] = "test" if k >= 9 else "train_add"
            copy["superpopulation"] = supers[k % 5]
            out.append(copy)
    return out, fields


def _write(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def test_smoke_config_is_chr20_and_the_tsv_has_the_frozen_twenty():
    root = ROOT / "workflows" / "config"
    samples = (root / "samples.ml2_test20.tsv").read_text(encoding="utf-8")
    assert "\r" not in samples
    ids = [
        line.split("\t", 1)[0]
        for line in samples.splitlines()
        if line and not line.startswith("#") and not line.startswith("sample\t")
    ]
    assert len(ids) == 20
    assert ids[0] == "HG00280"
    assert len(set(ids)) == 20

    smoke = (root / "label.ml2test.190.smoke.yaml").read_text(encoding="utf-8")
    full = (root / "label.ml2test.190.yaml").read_text(encoding="utf-8")
    assert "\r" not in smoke and "\r" not in full
    chroms = smoke.split("chroms:", 1)[1].split("samples:", 1)[0]
    chosen = smoke.split("samples:", 1)[1].split("cram:", 1)[0]
    assert chroms.strip() == "- chr20"
    assert chosen.strip() == "- HG00280"
    assert "results_ml2test_190_chr20" in smoke
    assert "labels_ml2test_190_chr20" in smoke
    assert "results_ml2test_190\n" in full
    assert "labels_ml2test_190\n" in full
    assert "arcsv2_1.9.0.sif" in smoke
    assert full.count("\n  - HG") + full.count("\n  - NA") == 20

    workflow = (ROOT / "workflows" / "label.smk").read_text(encoding="utf-8")
    assert "rule features:" in workflow
    assert "rule all:" in workflow
    all_body = workflow.split("rule all:", 1)[1].split("rule features:", 1)[0]
    assert "coverage.tsv" not in all_body
    assert "coverage.tsv" in workflow.split("rule features:", 1)[1].split("rule fetch_region:", 1)[0]


def test_loaded_manifest_scores_and_matches(tmp_path):
    script = _load_script()
    rows, fields = _replicated(tmp_path)
    train = [row for row in rows if row["split"] != "test"]
    fitted = fit_selected(train, features="f1+context", model="xgboost")
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(fitted), encoding="utf-8")

    baseline = [row for row in rows if row["split"] == "test"]
    calls = []
    for index, row in enumerate(baseline):
        copy = dict(row)
        if index % 2 == 0:
            copy["minbp"] = str(int(float(copy["minbp"])) + 10)
            copy["maxbp"] = str(int(float(copy["maxbp"])) + 10)
        calls.append(copy)
    insertion = dict(baseline[0])
    insertion["svtype"] = "INS"
    insertion["rearrangement"] = "A"
    insertion["minbp"] = "1000"
    insertion["maxbp"] = "1100"
    insertion["label"] = "NA"
    calls.append(insertion)
    moved = dict(baseline[0])
    moved["minbp"] = str(int(float(moved["minbp"])) + 500000)
    moved["maxbp"] = str(int(float(moved["maxbp"])) + 500000)
    calls.append(moved)

    base_path = tmp_path / "v175.tsv"
    call_path = tmp_path / "v190.tsv"
    _write(base_path, baseline, fields)
    _write(call_path, calls, fields)
    report_175 = {
        "final": {"complex": "xgboost f1+context"},
        "classes": {
            "complex": {
                "models": {
                    "xgboost f1+context": {
                        "n": 3,
                        "ap": 0.5,
                        "ap_ci": [0.4, 0.6],
                        "precision_at_train_threshold": 0.7,
                        "recall_at_train_threshold": 0.9,
                    },
                    "sr>0": {"n": 3, "ap": 0.4, "ap_ci": [0.2, 0.5]},
                }
            }
        },
    }
    report_path = tmp_path / "report175.json"
    report_path.write_text(json.dumps(report_175), encoding="utf-8")
    out = tmp_path / "score"
    assert script.main(
        [
            "--baseline",
            str(base_path),
            "--calls",
            str(call_path),
            "--manifest",
            str(manifest_path),
            "--baseline-report",
            str(report_path),
            "--out",
            str(out),
            "--n-boot",
            "5",
        ]
    ) == 0

    report = json.loads((out / "report.json").read_text(encoding="utf-8"))
    assert report["source"] == "manifest"
    assert report["fit_s"] == 0
    assert report["calls"]["v190"]["insertion"] == 1
    assert report["calls"]["v175"]["insertion"] == 0
    assert report["calls"]["v190"]["complex"] == report["calls"]["v175"]["complex"] + 1
    block = report["classes"]["complex"]
    assert block["n"] > 0
    assert block["ap"] is not None
    assert "ap_ci" in block
    assert "precision" in block and "recall" in block
    assert block["sr>0"]["n"] > 0
    assert block["baseline_175"]["ap"] == 0.5
    assert block["baseline_175"]["sr_ap"] == 0.4
    stable = report["score_stability"]["complex"]
    assert stable["n_matched"] > 0
    assert stable["delta_p10"] is not None
    assert stable["delta_p50"] is not None
    assert stable["delta_p90"] is not None
    assert (out / "report.md").is_file()
    assert not (out / "manifest.json").exists()


def test_missing_classifiers_fit_on_non_test_rows(tmp_path, monkeypatch):
    script = _load_script()
    rows, fields = _replicated(tmp_path)
    seen = {}

    def fake_fit(train_rows, *, features, model):
        seen["n"] = len(train_rows)
        seen["features"] = features
        seen["model"] = model
        return {"classifiers": {}, "thresholds": {}, "pca": {}, "decisions": {}}

    monkeypatch.setattr(script, "fit_selected", fake_fit)
    manifest, fit_s = script.fit_like_ml2([row for row in rows if row["split"] != "test"])
    assert seen["features"] == "f1+context"
    assert seen["model"] == "xgboost"
    assert seen["n"] == sum(1 for row in rows if row["split"] != "test")
    assert manifest["fitted"] is False
    assert fit_s >= 0
    assert list(script.ml2.CONFIGS) == [
        ("logistic", "f1+context"),
        ("xgboost", "f1"),
        ("xgboost", "f1+context"),
    ]
    assert script.ml2.FINAL["inversion"] == "logistic f1+context"
    assert script.ml2.FINAL["complex"] == "xgboost f1+context"
