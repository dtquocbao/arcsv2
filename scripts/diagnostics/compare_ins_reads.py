"""Per-read insertion likelihoods: original 0.9.7 next to ARC-SV2.

``reads.tsv`` has one row per read on the reference path and on the homozygous
316 bp path, plus one summary row per path. This script writes, per site, the
change in log-likelihood (ins316 minus ref) by read class, and the hanging
reads where the two tools disagree most.

The class deltas plus the normalizer delta equal ``hom_316 - ref_ll`` from
``ins_test.tsv`` when the dump scored the same window. The likelihood
function is not modified here.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

CLASSES = (
    "concordant",
    "discordant",
    "hanging-unmapped",
    "hanging-distant",
    "split",
)
HANGING = ("hanging-unmapped", "hanging-distant")
# 6-decimal TSV rounding, summed across classes.
_ROUND = 0.05


def load_table(directory: Path, name: str) -> list[dict[str, str]]:
    directory = Path(directory)
    direct = directory / name
    paths = [direct] if direct.is_file() else sorted(directory.glob(f"*/{name}"))
    rows: list[dict[str, str]] = []
    for path in paths:
        with path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rows.append({key: (value if value is not None else "") for key, value in row.items()})
    return rows


def _float(value):
    if value is None or value == "" or value == "NA":
        return None
    return float(value)


def _int(value):
    number = _float(value)
    if number is None:
        return None
    return int(number)


def _site_pos(site: str):
    if ":" not in site:
        return None
    return _int(site.split(":", 1)[1])


def _summaries(rows: list[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
    """One summary per (site, path): the breakpoint closest to the listed site."""
    grouped: dict[tuple[str, str], list[dict[str, str]]] = {}
    for row in rows:
        if row.get("kind") != "summary":
            continue
        key = (row.get("site", ""), row.get("path", ""))
        grouped.setdefault(key, []).append(row)
    chosen: dict[tuple[str, str], dict[str, str]] = {}
    for key, group in grouped.items():
        pos = _site_pos(key[0])

        def distance(row, pos=pos):
            bp = _int(row.get("bp"))
            if pos is None or bp is None:
                return 10**12
            return abs(bp - pos)

        chosen[key] = min(group, key=distance)
    return chosen


def _class_delta(ins: dict[str, str], ref: dict[str, str]) -> dict[str, float]:
    out = {}
    for name in CLASSES:
        column = "sum_" + name.replace("-", "_")
        ins_v = _float(ins.get(column)) or 0.0
        ref_v = _float(ref.get(column)) or 0.0
        out[name] = ins_v - ref_v
    ins_n = _float(ins.get("normalizer")) or 0.0
    ref_n = _float(ref.get("normalizer")) or 0.0
    out["normalizer"] = ins_n - ref_n
    ins_ll = _float(ins.get("path_ll"))
    ref_ll = _float(ref.get("path_ll"))
    out["path_ll"] = None if ins_ll is None or ref_ll is None else ins_ll - ref_ll
    return out


def _hom316_gain(ins_rows: list[dict[str, str]], site: str):
    pos = _site_pos(site)
    chrom = site.split(":", 1)[0] if ":" in site else ""
    best = None
    best_d = None
    for row in ins_rows:
        if row.get("chrom") != chrom:
            continue
        dists = []
        for key in ("bp_start", "block_end", "start"):
            value = _int(row.get(key))
            if value is not None and pos is not None:
                dists.append(abs(value - pos))
        if not dists:
            continue
        dist = min(dists)
        if dist > 50:
            continue
        if best_d is None or dist < best_d:
            best, best_d = row, dist
    if best is None:
        return None
    hom = _float(best.get("hom_316"))
    ref = _float(best.get("ref_ll"))
    if hom is None or ref is None:
        return None
    return hom - ref


def class_table(orig_reads, a2_reads, orig_ins, a2_ins) -> list[dict[str, str]]:
    orig_sum = _summaries(orig_reads)
    a2_sum = _summaries(a2_reads)
    sites = sorted({key[0] for key in list(orig_sum) + list(a2_sum) if key[0]})
    rows = []
    for site in sites:
        for tool, summaries, ins_rows in (
            ("original", orig_sum, orig_ins),
            ("arcsv2", a2_sum, a2_ins),
        ):
            ref = summaries.get((site, "ref"))
            ins = summaries.get((site, "ins316"))
            if ref is None or ins is None:
                continue
            delta = _class_delta(ins, ref)
            total = sum(delta[name] for name in CLASSES) + delta["normalizer"]
            hom = _hom316_gain(ins_rows, site)
            if hom is None or delta["path_ll"] is None:
                matches = "NA"
            else:
                matches = "1" if abs(total - hom) <= _ROUND and abs(delta["path_ll"] - hom) <= _ROUND else "0"
            record = {
                "site": site,
                "tool": tool,
                "delta_concordant": f"{delta['concordant']:.6f}",
                "delta_discordant": f"{delta['discordant']:.6f}",
                "delta_hanging_unmapped": f"{delta['hanging-unmapped']:.6f}",
                "delta_hanging_distant": f"{delta['hanging-distant']:.6f}",
                "delta_split": f"{delta['split']:.6f}",
                "delta_normalizer": f"{delta['normalizer']:.6f}",
                "delta_total": f"{total:.6f}",
                "path_ll_delta": f"{delta['path_ll']:.6f}" if delta["path_ll"] is not None else "NA",
                "hom316_minus_ref": "NA" if hom is None else f"{hom:.6f}",
                "matches_hom316": matches,
            }
            rows.append(record)
    return rows


def _read_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [row for row in rows if row.get("kind") == "read" and row.get("read_class") in HANGING]


def _pair_paths(rows: list[dict[str, str]]) -> dict[tuple[str, str], dict[str, dict[str, str]]]:
    """(site, read_key) -> {ref, ins316}."""
    paired: dict[tuple[str, str], dict[str, dict[str, str]]] = {}
    for row in rows:
        key = (row.get("site", ""), row.get("read_key", ""))
        paired.setdefault(key, {})[row.get("path", "")] = row
    return paired


def _delta_of(pair: dict[str, dict[str, str]]):
    ref = pair.get("ref")
    ins = pair.get("ins316")
    if ref is None or ins is None:
        return None
    ref_ll = _float(ref.get("log_probability"))
    ins_ll = _float(ins.get("log_probability"))
    if ref_ll is None or ins_ll is None:
        return None
    return ins_ll - ref_ll


def hanging_differences(orig_reads, a2_reads, limit: int = 20) -> list[dict[str, str]]:
    """Hanging reads joined on block start and offset, largest |tool difference| first."""
    orig_pairs = _pair_paths(_read_rows(orig_reads))
    a2_pairs = _pair_paths(_read_rows(a2_reads))

    def pack(pairs):
        grouped: dict[tuple[str, str, str], list[tuple[float, dict, dict]]] = {}
        for (site, _key), pair in pairs.items():
            delta = _delta_of(pair)
            if delta is None:
                continue
            ref = pair["ref"]
            grouped.setdefault(
                (site, ref.get("block_start", ""), ref.get("offset", "")),
                [],
            ).append((delta, ref, pair["ins316"]))
        for group in grouped.values():
            group.sort(key=lambda item: item[1].get("read_key", ""))
        return grouped

    orig = pack(orig_pairs)
    a2 = pack(a2_pairs)
    keys = set(orig) | set(a2)
    ranked = []
    for key in keys:
        left = orig.get(key, [])
        right = a2.get(key, [])
        for index in range(max(len(left), len(right))):
            o = left[index] if index < len(left) else None
            a = right[index] if index < len(right) else None
            if o is None or a is None:
                continue
            diff = o[0] - a[0]
            ranked.append((abs(diff), key, o, a, diff))
    ranked.sort(key=lambda item: item[0], reverse=True)
    rows = []
    for _abs, key, o, a, diff in ranked[:limit]:
        _od, oref, oins = o
        _ad, aref, ains = a
        rows.append(
            {
                "site": key[0],
                "block_start": key[1],
                "offset": key[2],
                "orig_orientation": oref.get("orientation", "NA"),
                "arcsv2_orientation": aref.get("orientation", "NA"),
                "orig_anchored": oref.get("anchored", "NA"),
                "arcsv2_anchored": aref.get("anchored", "NA"),
                "orig_which0": oref.get("which0", "NA"),
                "arcsv2_which0": aref.get("which0", "NA"),
                "orig_mass_ref": oref.get("overlap_mass", "NA"),
                "orig_mass_ins": oins.get("overlap_mass", "NA"),
                "arcsv2_mass_ref": aref.get("overlap_mass", "NA"),
                "arcsv2_mass_ins": ains.get("overlap_mass", "NA"),
                "orig_delta": f"{o[0]:.6f}",
                "arcsv2_delta": f"{a[0]:.6f}",
                "delta_diff": f"{diff:.6f}",
            }
        )
    return rows


def _carrying_class(row: dict[str, str]) -> str:
    """The read class with the largest (most positive) delta, ignoring the normalizer."""
    best_name = ""
    best = None
    for name in CLASSES:
        column = "delta_" + name.replace("-", "_")
        value = _float(row.get(column)) or 0.0
        if best is None or value > best:
            best = value
            best_name = name
    return best_name


def write_readme(path: Path, classes: list[dict[str, str]], hanging: list[dict[str, str]]) -> None:
    lines = [
        "# Per-read breakdown",
        "",
        "Delta is the homozygous 316 bp path minus the reference path.",
        "Class deltas plus the normalizer delta are `delta_total`.",
        "`hom316_minus_ref` is that same difference in `ins_test.tsv`.",
        "`matches_hom316` is 1 when those two agree within 0.05.",
        "Hanging reads are joined on block start and offset.",
        "ARC-SV2 stores hanging orientation: 1 at the out-vertex, 0 at the in-vertex.",
        "The anchored vertex is the one the scorer used.",
        "Overlap mass uses that vertex.",
        "",
    ]
    if not classes:
        lines.append("No `reads.tsv` summary rows.")
    else:
        lines.append("| site | tool | class with the gain | delta_total | hom316 - ref | match |")
        lines.append("|---|---|---|---|---|---|")
        for row in classes:
            lines.append(
                "| {site} | {tool} | {klass} | {total} | {hom} | {match} |".format(
                    site=row["site"],
                    tool=row["tool"],
                    klass=_carrying_class(row),
                    total=row["delta_total"],
                    hom=row["hom316_minus_ref"],
                    match=row["matches_hom316"],
                )
            )
        lines.append("")
        orig = [row for row in classes if row["tool"] == "original"]
        if orig and all(row["matches_hom316"] == "1" for row in classes):
            names = {_carrying_class(row) for row in orig}
            if names == {"hanging-unmapped"} or names <= {"hanging-unmapped", "hanging-distant"}:
                lines.append(
                    "The original's gain is carried by hanging reads. "
                    "That is the insertion-overlap term. "
                    "H6 (the anchored vertex) explains it when those reads "
                    "also differ in orientation and anchored vertex below."
                )
            else:
                lines.append(
                    "The original's gain is not only in hanging reads "
                    f"({', '.join(sorted(names))}). H6 does not by itself explain it."
                )
        elif classes and any(row["matches_hom316"] == "0" for row in classes):
            lines.append(
                "A class-delta total does not match hom_316 - ref_ll. "
                "The dump and the insertion test did not score the same window."
            )
    lines.append("")
    if hanging:
        lines.append("Largest hanging-read differences (original delta minus ARC-SV2 delta):")
        lines.append("")
        for row in hanging[:5]:
            lines.append(
                "- {site} block {block} offset {offset}: orig orientation {oo} anchored {oa}, "
                "ARC-SV2 orientation {ao} anchored {aa}, delta {diff}".format(
                    site=row["site"],
                    block=row["block_start"],
                    offset=row["offset"],
                    oo=row["orig_orientation"],
                    oa=row["orig_anchored"],
                    ao=row["arcsv2_orientation"],
                    aa=row["arcsv2_anchored"],
                    diff=row["delta_diff"],
                )
            )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def _write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8", newline="\n")
        return
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orig_dir", type=Path)
    parser.add_argument("arcsv2_dir", type=Path)
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args(argv)
    orig_reads = load_table(args.orig_dir, "reads.tsv")
    a2_reads = load_table(args.arcsv2_dir, "reads.tsv")
    if not orig_reads and not a2_reads:
        print(f"no reads.tsv under {args.orig_dir} or {args.arcsv2_dir}")
        return 2
    classes = class_table(
        orig_reads,
        a2_reads,
        load_table(args.orig_dir, "ins_test.tsv"),
        load_table(args.arcsv2_dir, "ins_test.tsv"),
    )
    hanging = hanging_differences(orig_reads, a2_reads)
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    _write_tsv(out / "class_delta.tsv", classes)
    _write_tsv(out / "hanging_top.tsv", hanging)
    write_readme(out / "reads_README.md", classes, hanging)
    for row in classes:
        print(
            f"{row['site']} {row['tool']}: total {row['delta_total']} "
            f"hom316-ref {row['hom316_minus_ref']} match {row['matches_hom316']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
