"""End-to-end check for scripts/ml2_test_score.py on a replicated fixture."""

from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "train_perf" / "rows.tsv"


def _load_script():
    path = ROOT / "scripts" / "ml2_test_score.py"
    spec = importlib.util.spec_from_file_location("ml2_test_score", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _replicated(tmp_path: Path) -> Path:
    with FIXTURE.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    fields = list(rows[0]) + [c for c in ("split", "superpopulation") if c not in rows[0]]
    out = tmp_path / "v1.tsv"
    supers = ["AFR", "AMR", "EAS", "EUR", "SAS"]
    with out.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for k in range(12):
            for row in rows:
                copy = dict(row)
                copy["sample"] = f"S{k:02d}"
                copy["split"] = "test" if k >= 9 else "train_add"
                copy["superpopulation"] = supers[k % 5]
                writer.writerow(copy)
    return out


def test_test_split_is_scored_and_final_manifest_mixes_models(tmp_path):
    script = _load_script()
    labels = _replicated(tmp_path)
    out = tmp_path / "out"
    assert script.main(["--labels", str(labels), "--out", str(out), "--n-boot", "20"]) == 0

    report = json.loads((out / "report.json").read_text(encoding="utf-8"))
    assert report["test_samples"] == 3
    assert report["train_samples"] == 9
    for kind in ("deletion", "duplication", "inversion", "complex"):
        models = report["classes"][kind]["models"]
        assert "sr>0" in models
        assert script.FINAL[kind] in models

    manifest = json.loads((out / "final" / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["feature_schema"] == "arcsv2-f2"
    assert manifest["models"]["inversion"] == "logistic"
    for kind in ("deletion", "duplication", "complex"):
        assert manifest["models"][kind] == "xgboost-json"
    assert set(manifest["thresholds"]) == {"deletion", "duplication", "inversion", "complex"}
