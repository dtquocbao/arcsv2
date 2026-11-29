#!/usr/bin/env python3
"""Score the frozen ML2 test split once.

Each candidate model is fit on every non-test row of dataset_v1. Hyperparameters
and the recall >= 0.90 threshold come from inner folds on those rows only. The
20 test samples are then scored once. Intervals are 95% bootstrap over test
samples.

Also writes ``final/manifest.json``, which holds the chosen model per class:
xgboost f1+context for deletion, duplication and complex; logistic f1+context
for inversion. This is the decision from the ML2 sample and chromosome holdouts.

    python scripts/ml2_test_score.py --labels export/ml2/dataset_v1.tsv.gz --out export/ml2/test
    python scripts/ml2_test_score.py ... --smoke    # 8 train + 4 test samples, minutes
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

from arcsv2.ml1 import (
    _at_threshold,
    _average_precision,
    _roc_auc,
    fit_selected,
    library_versions,
    load_table,
    score_rows,
    sr_score,
)
from arcsv2.train import class_of_row, write_manifest

CLASSES = ("deletion", "duplication", "inversion", "complex")
CONFIGS = (
    ("logistic", "f1+context"),
    ("xgboost", "f1"),
    ("xgboost", "f1+context"),
)
FINAL = {
    "deletion": "xgboost f1+context",
    "duplication": "xgboost f1+context",
    "complex": "xgboost f1+context",
    "inversion": "logistic f1+context",
}
SEED = 204178949


def _log(message: str) -> None:
    print(message, file=sys.stderr, flush=True)


def _labeled(rows):
    out = []
    for row in rows:
        if row.get("label") not in ("0", "1"):
            continue
        kind = class_of_row(row)
        if kind is None:
            continue
        out.append((kind, row))
    return out


def _smoke_subset(train, test, n_train: int, n_test: int):
    def first(rows, n):
        keep = sorted({row["sample"] for row in rows})[:n]
        return [row for row in rows if row["sample"] in keep]

    return first(train, n_train), first(test, n_test)


def _metrics(y, scores, samples, superpops, threshold, n_boot: int, seed: int) -> dict:
    y = [int(v) for v in y]
    point_p, point_r = _at_threshold(y, scores, threshold) if threshold is not None else (None, None)
    by: dict[str, list[int]] = {}
    for i, sample in enumerate(samples):
        by.setdefault(sample, []).append(i)
    keys = sorted(by)
    rng = np.random.default_rng(seed)
    aps, precs, recs = [], [], []
    for _ in range(n_boot):
        idx = [i for s in rng.choice(keys, size=len(keys), replace=True) for i in by[s]]
        yb = [y[i] for i in idx]
        sb = [scores[i] for i in idx]
        ap = _average_precision(yb, sb)
        if ap is not None:
            aps.append(ap)
        if threshold is not None:
            p, r = _at_threshold(yb, sb, threshold)
            precs.append(p)
            recs.append(r)

    def ci(values):
        if not values:
            return [None, None]
        lo, hi = np.percentile(np.asarray(values, dtype=float), [2.5, 97.5])
        return [float(lo), float(hi)]

    by_super: dict[str, dict] = {}
    if threshold is not None:
        groups: dict[str, list[int]] = {}
        for i, sp in enumerate(superpops):
            groups.setdefault(sp, []).append(i)
        for sp, idx in sorted(groups.items()):
            p, r = _at_threshold([y[i] for i in idx], [scores[i] for i in idx], threshold)
            by_super[sp] = {"precision": p, "recall": r, "n": len(idx)}
    return {
        "n": len(y),
        "n_pos": int(sum(y)),
        "n_neg": int(len(y) - sum(y)),
        "ap": _average_precision(y, scores),
        "ap_ci": ci(aps),
        "roc_auc": _roc_auc(y, scores),
        "threshold": threshold,
        "precision_at_train_threshold": point_p,
        "precision_ci": ci(precs),
        "recall_at_train_threshold": point_r,
        "recall_ci": ci(recs),
        "by_superpopulation": by_super,
    }


def _fmt(v, digits=3):
    return "NA" if v is None else f"{v:.{digits}f}"


def _render(report: dict) -> str:
    lines = [
        "# ML2 frozen test split",
        "",
        f"Train: {report['train_samples']} samples ({report['train_rows']} rows). "
        f"Test: {report['test_samples']} samples ({report['test_rows']} rows), scored once.",
        "Threshold = recall >= 0.90 point chosen on training inner folds. "
        "Intervals: 95% bootstrap over test samples.",
        "",
    ]
    for kind in CLASSES:
        block = report["classes"].get(kind)
        if not block:
            continue
        first = next(iter(block["models"].values()))
        lines += [
            f"## {kind}",
            "",
            f"Test n = {first['n']} ({first['n_pos']} positive / {first['n_neg']} negative). "
            f"Final model: `{FINAL[kind]}`.",
            "",
            "| Model | AP | AP CI | ROC AUC | Precision @ train thr | Precision CI | Recall @ train thr |",
            "|:--|---:|:--|---:|---:|:--|---:|",
        ]
        for name, m in block["models"].items():
            mark = " **(final)**" if name == FINAL[kind] else ""
            lines.append(
                f"| {name}{mark} | {_fmt(m['ap'])} | [{_fmt(m['ap_ci'][0])}, {_fmt(m['ap_ci'][1])}] | "
                f"{_fmt(m['roc_auc'])} | {_fmt(m['precision_at_train_threshold'])} | "
                f"[{_fmt(m['precision_ci'][0])}, {_fmt(m['precision_ci'][1])}] | "
                f"{_fmt(m['recall_at_train_threshold'])} |"
            )
        final = block["models"].get(FINAL[kind])
        if final and final["by_superpopulation"]:
            sps = list(final["by_superpopulation"])
            lines += [
                "",
                f"Final model precision / recall by superpopulation:",
                "",
                "| | " + " | ".join(sps) + " |",
                "|:--|" + "---:|" * len(sps),
                "| precision | " + " | ".join(_fmt(final["by_superpopulation"][s]["precision"]) for s in sps) + " |",
                "| recall | " + " | ".join(_fmt(final["by_superpopulation"][s]["recall"]) for s in sps) + " |",
            ]
        lines.append("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--labels", type=Path, required=True, help="dataset_v1 TSV or TSV.GZ")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--n-boot", type=int, default=1000)
    parser.add_argument("--smoke", action="store_true", help="8 train + 4 test samples")
    args = parser.parse_args(argv)
    started = time.time()

    rows = load_table(args.labels)
    if not rows or "split" not in rows[0]:
        raise SystemExit("labels need a split column (dataset_v1)")
    train = [r for r in rows if r.get("split") != "test"]
    test = [r for r in rows if r.get("split") == "test"]
    if args.smoke:
        train, test = _smoke_subset(train, test, 8, 4)
    _log(f"train {len({r['sample'] for r in train})} samples / {len(train)} rows; "
         f"test {len({r['sample'] for r in test})} samples / {len(test)} rows")

    test_lab = _labeled(test)
    report: dict = {
        "train_samples": len({r["sample"] for r in train}),
        "train_rows": len(train),
        "test_samples": len({r["sample"] for r in test}),
        "test_rows": len(test),
        "smoke": args.smoke,
        "final": FINAL,
        "library_versions": library_versions(),
        "classes": {},
    }

    # Rule baseline: no fitting, no threshold.
    for kind in CLASSES:
        sub = [row for k, row in test_lab if k == kind]
        if not sub:
            continue
        y = [row["label"] for row in sub]
        scores = [sr_score(row) for row in sub]
        report["classes"].setdefault(kind, {"models": {}})["models"]["sr>0"] = _metrics(
            y, scores, [r["sample"] for r in sub], [r.get("superpopulation") or "NA" for r in sub],
            None, args.n_boot, SEED,
        )

    classifiers: dict[str, dict] = {}
    thresholds: dict[str, float] = {}
    pca: dict[str, dict] = {}
    decisions: dict[str, dict] = {}
    for family, features in CONFIGS:
        name = f"{family} {features}"
        _log(f"fit {name} on all training rows")
        t0 = time.time()
        manifest = fit_selected(train, features=features, model=family)
        _log(f"  fit {name} done in {time.time() - t0:.0f}s")
        probs = score_rows([row for _, row in test_lab], manifest)
        for kind in CLASSES:
            idx = [i for i, (k, _) in enumerate(test_lab) if k == kind and probs[i] is not None]
            if not idx:
                continue
            sub = [test_lab[i][1] for i in idx]
            report["classes"].setdefault(kind, {"models": {}})["models"][name] = _metrics(
                [r["label"] for r in sub], [probs[i] for i in idx],
                [r["sample"] for r in sub], [r.get("superpopulation") or "NA" for r in sub],
                manifest["thresholds"].get(kind), args.n_boot, SEED,
            )
            if FINAL.get(kind) == name and kind in manifest["classifiers"]:
                classifiers[kind] = manifest["classifiers"][kind]
                thresholds[kind] = manifest["thresholds"][kind]
                if kind in manifest.get("pca", {}):
                    pca[kind] = manifest["pca"][kind]
                decisions[kind] = manifest["decisions"].get(kind, {"choice": name})

    args.out.mkdir(parents=True, exist_ok=True)
    final_manifest = {
        "feature_schema": "arcsv2-f2",
        "fitted": bool(classifiers),
        "models": {k: v["format"] for k, v in classifiers.items()},
        "features_flag": "mixed",
        "model_flag": "ml2-final",
        "library_versions": library_versions(),
        "pca": pca,
        "classifiers": classifiers,
        "thresholds": thresholds,
        "decisions": decisions,
        "trained_on": {"labels": str(args.labels), "splits": "ml0+train_add", "smoke": args.smoke},
        "evaluation": None,
    }
    (args.out / "final").mkdir(exist_ok=True)
    write_manifest(args.out / "final" / "manifest.json", final_manifest)
    report["wall_s"] = round(time.time() - started, 1)
    (args.out / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    (args.out / "report.md").write_text(_render(report), encoding="utf-8")
    print(f"wrote {args.out / 'report.json'} and final/manifest.json wall_s={report['wall_s']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
