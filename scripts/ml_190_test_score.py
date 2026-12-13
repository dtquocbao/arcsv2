#!/usr/bin/env python3
"""Score 1.9.0 calls of the frozen ML2 test genomes with the saved ML2 models.

Loads ``export/ml2/test/final/manifest.json`` when that file holds fitted
classifiers and records fit time as zero. Otherwise fits the same three
configs as ``scripts/ml2_test_score.py`` on the non-test rows of the 1.7.5
dataset, writes the new manifest under ``--out``, and records the wall time.
The existing manifest is not rewritten.

Rows with a ``split`` column contribute only ``split == test``. Insertions
are counted and matched, and they are not scored.

    python scripts/ml_190_test_score.py \
      --baseline export/ml2/dataset_v1.tsv.gz \
      --calls $SCRATCH/arcsv2/data/ml2test_190_dataset/dataset_v1.tsv.gz \
      --manifest export/ml2/test/final/manifest.json \
      --baseline-report export/ml2/test/report.json \
      --out $SCRATCH/arcsv2/data/ml2test_190_score
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

from arcsv2.merge_filter import reciprocal_overlap
from arcsv2.ml1 import fit_selected, library_versions, load_table, score_rows, sr_score
from arcsv2.train import class_of_row, write_manifest

_SCRIPTS = Path(__file__).resolve().parent
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))

import ml2_test_score as ml2  # noqa: E402

CLASSES = ml2.CLASSES
CALL_KEYS = ("deletion", "duplication", "inversion", "complex", "insertion", "other")
INSERTION_BP = 200
OVERLAP = 0.5


def _log(message: str) -> None:
    print(message, file=sys.stderr, flush=True)


def test_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """Keep the frozen test split when the table has one."""
    if rows and "split" in rows[0]:
        return [row for row in rows if row.get("split") == "test"]
    return list(rows)


def call_bucket(row: dict[str, str]) -> str:
    sv = (row.get("svtype") or "").split(",")[0]
    if sv == "INS":
        return "insertion"
    kind = class_of_row(row)
    return kind or "other"


def span(row: dict[str, str]) -> tuple[int, int]:
    def num(*keys: str) -> int:
        for key in keys:
            text = str(row.get(key) or "").strip()
            if text and text not in ("NA", "nan", "."):
                return int(float(text))
        return 0

    start = num("start", "minbp")
    end = num("end", "maxbp")
    if end < start:
        start, end = end, start
    return start, end


def match_calls(
    old_rows: list[dict[str, str]], new_rows: list[dict[str, str]]
) -> list[tuple[dict[str, str], dict[str, str]]]:
    """Greedy one-to-one match on sample, chromosome, and class.

    Insertions match within 200 bp. Every other class needs reciprocal
    overlap of at least 0.5.
    """
    buckets: dict[tuple, list[int]] = {}
    for index, row in enumerate(new_rows):
        key = (row.get("sample"), row.get("chrom"), call_bucket(row))
        buckets.setdefault(key, []).append(index)
    used: set[int] = set()
    pairs: list[tuple[dict[str, str], dict[str, str]]] = []
    order = sorted(
        range(len(old_rows)),
        key=lambda i: (old_rows[i].get("sample") or "", old_rows[i].get("chrom") or "", span(old_rows[i])[0], i),
    )
    for index in order:
        old = old_rows[index]
        key = (old.get("sample"), old.get("chrom"), call_bucket(old))
        a0, a1 = span(old)
        best_i: int | None = None
        best: float | None = None
        for candidate in buckets.get(key, []):
            if candidate in used:
                continue
            b0, b1 = span(new_rows[candidate])
            if key[2] == "insertion":
                dist = abs(a0 - b0)
                if dist <= INSERTION_BP and (best is None or dist < best):
                    best_i, best = candidate, float(dist)
            else:
                if a1 <= a0 or b1 <= b0:
                    continue
                overlap = reciprocal_overlap(a0, a1, b0, b1)
                if overlap >= OVERLAP and (best is None or overlap > best):
                    best_i, best = candidate, overlap
        if best_i is not None:
            used.add(best_i)
            pairs.append((old, new_rows[best_i]))
    return pairs


def call_counts(rows: list[dict[str, str]]) -> dict[str, int]:
    found = Counter(call_bucket(row) for row in rows)
    return {key: int(found.get(key, 0)) for key in CALL_KEYS}


def _ready(manifest: dict) -> bool:
    return bool(manifest.get("fitted")) and bool(manifest.get("classifiers"))


def fit_like_ml2(train_rows: list[dict[str, str]]) -> tuple[dict, float]:
    """Fit the ML2 final models the same way ``ml2_test_score.py`` does."""
    started = time.time()
    classifiers: dict[str, dict] = {}
    thresholds: dict[str, float] = {}
    pca: dict[str, dict] = {}
    decisions: dict[str, dict] = {}
    for family, features in ml2.CONFIGS:
        name = f"{family} {features}"
        _log(f"fit {name} on non-test rows")
        fitted = fit_selected(train_rows, features=features, model=family)
        for kind in CLASSES:
            if ml2.FINAL.get(kind) == name and kind in fitted.get("classifiers", {}):
                classifiers[kind] = fitted["classifiers"][kind]
                thresholds[kind] = fitted["thresholds"][kind]
                if kind in fitted.get("pca", {}):
                    pca[kind] = fitted["pca"][kind]
                decisions[kind] = fitted.get("decisions", {}).get(kind, {"choice": name})
    manifest = {
        "feature_schema": "arcsv2-f2",
        "fitted": bool(classifiers),
        "models": {kind: spec["format"] for kind, spec in classifiers.items()},
        "features_flag": "mixed",
        "model_flag": "ml2-final",
        "library_versions": library_versions(),
        "pca": pca,
        "classifiers": classifiers,
        "thresholds": thresholds,
        "decisions": decisions,
        "trained_on": {"splits": "non-test", "source": "fit"},
    }
    return manifest, round(time.time() - started, 1)


def _stored(report: dict, kind: str) -> dict:
    models = ((report.get("classes") or {}).get(kind) or {}).get("models") or {}
    name = (report.get("final") or ml2.FINAL).get(kind) or ml2.FINAL[kind]
    final = models.get(name) or {}
    sr = models.get("sr>0") or {}
    return {
        "model": name,
        "n": final.get("n"),
        "ap": final.get("ap"),
        "ap_ci": final.get("ap_ci"),
        "precision": final.get("precision_at_train_threshold"),
        "recall": final.get("recall_at_train_threshold"),
        "sr_n": sr.get("n"),
        "sr_ap": sr.get("ap"),
        "sr_ap_ci": sr.get("ap_ci"),
    }


def _labeled(rows: list[dict[str, str]], kind: str) -> list[dict[str, str]]:
    return [
        row
        for row in rows
        if class_of_row(row) == kind and row.get("label") in ("0", "1")
    ]


def _class_block(rows: list[dict[str, str]], scores: list[float | None], manifest: dict, kind: str, n_boot: int) -> dict | None:
    labeled = _labeled(rows, kind)
    if not labeled:
        return None
    by_id = {id(row): score for row, score in zip(rows, scores)}
    kept = [row for row in labeled if by_id[id(row)] is not None]
    y = [row["label"] for row in kept]
    samples = [row["sample"] for row in kept]
    supers = [row.get("superpopulation") or "NA" for row in kept]
    threshold = (manifest.get("thresholds") or {}).get(kind)
    model = ml2._metrics(
        y,
        [by_id[id(row)] for row in kept],
        samples,
        supers,
        threshold,
        n_boot,
        ml2.SEED,
    ) if kept else None
    sr_rows = labeled
    sr = ml2._metrics(
        [row["label"] for row in sr_rows],
        [sr_score(row) for row in sr_rows],
        [row["sample"] for row in sr_rows],
        [row.get("superpopulation") or "NA" for row in sr_rows],
        None,
        n_boot,
        ml2.SEED,
    )
    return {
        "model": ml2.FINAL[kind],
        "n": None if model is None else model["n"],
        "ap": None if model is None else model["ap"],
        "ap_ci": None if model is None else model["ap_ci"],
        "precision": None if model is None else model["precision_at_train_threshold"],
        "recall": None if model is None else model["recall_at_train_threshold"],
        "threshold": threshold,
        "sr>0": {"n": sr["n"], "ap": sr["ap"], "ap_ci": sr["ap_ci"]},
    }


def _deltas(values: list[float]) -> dict:
    if not values:
        return {"n_matched": 0, "delta_p10": None, "delta_p50": None, "delta_p90": None}
    p10, p50, p90 = np.percentile(np.asarray(values, dtype=float), [10, 50, 90])
    return {
        "n_matched": len(values),
        "delta_p10": float(p10),
        "delta_p50": float(p50),
        "delta_p90": float(p90),
    }


def score_stability(
    old_rows: list[dict[str, str]],
    new_rows: list[dict[str, str]],
    old_scores: list[float | None],
    new_scores: list[float | None],
) -> dict:
    old_at = {id(row): score for row, score in zip(old_rows, old_scores)}
    new_at = {id(row): score for row, score in zip(new_rows, new_scores)}
    deltas: dict[str, list[float]] = {}
    pairs: dict[str, int] = {}
    for old, new in match_calls(old_rows, new_rows):
        kind = call_bucket(old)
        pairs[kind] = pairs.get(kind, 0) + 1
        left = old_at[id(old)]
        right = new_at[id(new)]
        if left is None or right is None:
            continue
        deltas.setdefault(kind, []).append(float(right) - float(left))
    out = {}
    for kind in CALL_KEYS:
        block = _deltas(deltas.get(kind, []))
        block["n_pairs"] = pairs.get(kind, 0)
        out[kind] = block
    return out


def _fmt(value, digits: int = 3) -> str:
    return "NA" if value is None else f"{value:.{digits}f}"


def render(report: dict) -> str:
    lines = [
        "# ML2 models on 1.9.0 test calls",
        "",
        f"Models: {report['source']} (fit_s={report['fit_s']}).",
        f"1.7.5 test rows: {report['n_175']}. 1.9.0 test rows: {report['n_190']}.",
        "Intervals are a 95% bootstrap over test genomes. "
        "Precision and recall use the stored training threshold. "
        "Matched insertions are within 200 bp; other classes need reciprocal overlap ≥ 0.5.",
        "",
        "## Call counts",
        "",
        "| Class | 1.7.5 | 1.9.0 |",
        "|:--|---:|---:|",
    ]
    for key in CALL_KEYS:
        lines.append(f"| {key} | {report['calls']['v175'][key]} | {report['calls']['v190'][key]} |")
    lines.append("")
    for kind in CLASSES:
        block = report["classes"].get(kind)
        if not block:
            continue
        base = block["baseline_175"]
        sr = block["sr>0"]
        lines += [
            f"## {kind}",
            "",
            f"Final model `{block['model']}` threshold { _fmt(block['threshold']) }.",
            "",
            "| | n | AP | AP CI | Precision | Recall |",
            "|:--|---:|---:|:--|---:|---:|",
            f"| 1.9.0 | {block['n']} | {_fmt(block['ap'])} | "
            f"[{_fmt((block['ap_ci'] or [None, None])[0])}, {_fmt((block['ap_ci'] or [None, None])[1])}] | "
            f"{_fmt(block['precision'])} | {_fmt(block['recall'])} |",
            f"| 1.7.5 | {base['n']} | {_fmt(base['ap'])} | "
            f"[{_fmt((base['ap_ci'] or [None, None])[0])}, {_fmt((base['ap_ci'] or [None, None])[1])}] | "
            f"{_fmt(base['precision'])} | {_fmt(base['recall'])} |",
            f"| sr>0 1.9.0 | {sr['n']} | {_fmt(sr['ap'])} | "
            f"[{_fmt((sr['ap_ci'] or [None, None])[0])}, {_fmt((sr['ap_ci'] or [None, None])[1])}] | | |",
            f"| sr>0 1.7.5 | {base['sr_n']} | {_fmt(base['sr_ap'])} | "
            f"[{_fmt((base['sr_ap_ci'] or [None, None])[0])}, {_fmt((base['sr_ap_ci'] or [None, None])[1])}] | | |",
            "",
        ]
        stable = report["score_stability"][kind]
        lines.append(
            f"Matched scored calls: {stable['n_matched']} "
            f"(pairs {stable['n_pairs']}). "
            f"Score delta p10/p50/p90 = "
            f"{_fmt(stable['delta_p10'])} / {_fmt(stable['delta_p50'])} / {_fmt(stable['delta_p90'])}."
        )
        lines.append("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True, help="1.7.5 dataset_v1 TSV or TSV.GZ")
    parser.add_argument("--calls", type=Path, required=True, help="1.9.0 dataset_v1 TSV or TSV.GZ")
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--baseline-report", type=Path, default=None)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--n-boot", type=int, default=1000)
    args = parser.parse_args(argv)

    baseline_all = load_table(args.baseline)
    calls_all = load_table(args.calls)
    old = test_rows(baseline_all)
    new = test_rows(calls_all)
    loaded = json.loads(args.manifest.read_text(encoding="utf-8"))
    if _ready(loaded):
        manifest = loaded
        fit_s = 0.0
        source = "manifest"
        _log("loaded fitted manifest; fit_s=0")
    else:
        train = [row for row in baseline_all if row.get("split") != "test"]
        manifest, fit_s = fit_like_ml2(train)
        source = "fit"
        _log(f"fitted models in {fit_s}s")

    old_scores = score_rows(old, manifest)
    new_scores = score_rows(new, manifest)
    stored = {}
    if args.baseline_report is not None:
        stored = json.loads(args.baseline_report.read_text(encoding="utf-8"))

    classes = {}
    for kind in CLASSES:
        block = _class_block(new, new_scores, manifest, kind, args.n_boot)
        if block is None:
            continue
        block["baseline_175"] = _stored(stored, kind)
        classes[kind] = block

    report = {
        "source": source,
        "fit_s": fit_s,
        "n_boot": args.n_boot,
        "n_175": len(old),
        "n_190": len(new),
        "calls": {"v175": call_counts(old), "v190": call_counts(new)},
        "classes": classes,
        "score_stability": score_stability(old, new, old_scores, new_scores),
    }
    args.out.mkdir(parents=True, exist_ok=True)
    if source == "fit":
        write_manifest(args.out / "manifest.json", manifest)
    (args.out / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    (args.out / "report.md").write_text(render(report), encoding="utf-8")
    print(f"wrote {args.out / 'report.json'} source={source} fit_s={fit_s}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
