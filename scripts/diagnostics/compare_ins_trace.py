"""Join an original 0.9.7 insertion trace with an ARC-SV2 trace.

One row per original-tested candidate, plus ARC-SV2 candidates the original
did not test. Match chromosome and position within 50 bp. ``first_difference``
is the earliest stage that diverges. Soft-clip clusters below
``min_softclip_support`` are ignored. A width difference is that stage only
when the q99 shadow changes the place/skip decision; otherwise the stage is
the first later one where the decision changes. Float noise in the
likelihoods is not a stage; a likelihood difference is a place/skip flip or
a missing ref_ll. ``gain_orig`` and ``gain_arcsv2`` are best minus ``ref_ll``.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

# Call position and the trace window used on Grace (call +/- 50 kb).
SITES = (
    ("orig_only", "chr13", 60_888_205, 1000, "HOM", 249.4),
    ("orig_only", "chr6", 24_683_767, 316, "HOM", 236.7),
    ("orig_only", "chr22", 49_029_650, 1000, "HOM", 227.4),
    ("orig_only", "chr2", 26_714_468, 1000, "HET", 216.2),
    ("orig_only", "chr20", 63_441_144, 316, "HOM", 216.1),
    ("shared", "chr20", 63_235_396, 316, "HOM", 204.3),
)

COLUMNS = [
    "chrom",
    "pos_orig",
    "pos_arcsv2",
    "site",
    "orig_n_clip_left",
    "orig_n_clip_right",
    "arcsv2_n_clip_left",
    "arcsv2_n_clip_right",
    "orig_tested",
    "arcsv2_tested",
    "orig_width",
    "arcsv2_width",
    "orig_n_reads",
    "arcsv2_n_reads",
    "orig_n_edges",
    "arcsv2_n_edges",
    "orig_n_edges_both_in",
    "arcsv2_n_edges_both_in",
    "orig_n_reads_both_in",
    "arcsv2_n_reads_both_in",
    "orig_ref_ll",
    "arcsv2_ref_ll",
    "orig_best",
    "arcsv2_best",
    "gain_orig",
    "gain_arcsv2",
    "orig_chosen",
    "orig_chosen_logged",
    "arcsv2_chosen",
    "arcsv2_chosen_logged",
    "orig_block_end",
    "arcsv2_block_end",
    "orig_discarded",
    "arcsv2_discarded",
    "orig_reason",
    "arcsv2_reason",
    "orig_n_paths",
    "arcsv2_n_paths",
    "orig_score_vs_ref",
    "arcsv2_score_vs_ref",
    "orig_written",
    "arcsv2_written",
    "arcsv2_q99",
    "arcsv2_width_q99",
    "arcsv2_ref_ll_q99",
    "arcsv2_best_q99",
    "arcsv2_chosen_q99",
    "arcsv2_ref_ll_both",
    "arcsv2_best_both",
    "arcsv2_chosen_both",
    "arcsv2_ref_ll_both_q99",
    "arcsv2_best_both_q99",
    "arcsv2_chosen_both_q99",
    "shadow_flip",
    "chosen_logged_differs",
    "same_decision",
    "first_difference",
    "hypothesis",
]

_MATCH_BP = 50
_MATCH_CLIP = 10
_SITE_BP = 1000
# CallConfig.min_softclip_support. Clusters below this do not enter a breakpoint.
_MIN_SOFTCLIP_SUPPORT = 2


def load_table(directory: Path, name: str) -> list[dict[str, str]]:
    """Read ``name`` in ``directory``, or in each immediate subdirectory."""
    directory = Path(directory)
    direct = directory / name
    paths = [direct] if direct.is_file() else sorted(directory.glob(f"*/{name}"))
    rows: list[dict[str, str]] = []
    for path in paths:
        with path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rows.append({key: (value if value is not None else "") for key, value in row.items()})
    return rows


def _na(value) -> str:
    if value is None or value == "":
        return "NA"
    return str(value)


def _int(value):
    if value is None or value == "" or value == "NA":
        return None
    return int(float(value))


def _float(value):
    if value is None or value == "" or value == "NA":
        return None
    return float(value)


def _best(row: dict | None):
    if not row:
        return None
    scores = []
    for key, value in row.items():
        if key.startswith("hom_") or key.startswith("het_"):
            number = _float(value)
            if number is not None:
                scores.append(number)
    return max(scores) if scores else None


def _fmt_best(value) -> str:
    if value is None:
        return "NA"
    return f"{value:.6f}"


def _pos(row: dict | None):
    if not row:
        return None
    for key in ("bp_start", "block_end", "start"):
        number = _int(row.get(key))
        if number is not None:
            return number
    return None


def _distance(left: dict, right: dict):
    dists = []
    for key in ("bp_start", "block_end", "start"):
        a, b = _int(left.get(key)), _int(right.get(key))
        if a is not None and b is not None:
            dists.append(abs(a - b))
    if not dists:
        return None
    return min(dists)


def _kind(row: dict, expected: str) -> bool:
    kind = row.get("kind") or ""
    if kind:
        return kind == expected
    if expected == "clip":
        return row.get("side") in ("L", "R") and row.get("start") == row.get("end")
    return row.get("candidate") in ("0", "1")


def _nearest_bp(rows, chrom: str, pos: int, limit: int = _MATCH_BP):
    best = None
    best_d = None
    for row in rows:
        if row.get("chrom") != chrom or not _kind(row, "bp"):
            continue
        start = _int(row.get("start"))
        if start is None:
            continue
        dist = abs(start - pos)
        end = _int(row.get("end"))
        if end is not None and start <= pos <= end:
            dist = 0
        if dist <= limit and (best_d is None or dist < best_d):
            best, best_d = row, dist
    return best


def _clips_near(rows, chrom: str, pos: int, radius: int = _MATCH_BP):
    found = []
    for row in rows:
        if row.get("chrom") != chrom or not _kind(row, "clip"):
            continue
        start = _int(row.get("start"))
        count = _int(row.get("n_reads"))
        if start is None or abs(start - pos) > radius:
            continue
        if count is None or count < _MIN_SOFTCLIP_SUPPORT:
            continue
        found.append(row)
    return found


def _clips_differ(left, right) -> bool:
    if not left and not right:
        return False

    def unmatched(src, dst) -> bool:
        used: set[int] = set()
        for row in src:
            pos = _int(row.get("start"))
            count = _int(row.get("n_reads")) or 0
            found = None
            for index, other in enumerate(dst):
                if index in used or other.get("side") != row.get("side"):
                    continue
                other_pos = _int(other.get("start"))
                if other_pos is not None and pos is not None and abs(other_pos - pos) <= _MATCH_CLIP:
                    found = index
                    break
            if found is None:
                return True
            used.add(found)
            if (_int(dst[found].get("n_reads")) or 0) != count:
                return True
        return False

    return unmatched(left, right) or unmatched(right, left)


def _locus_for(rows, chrom: str, pos: int):
    covering = []
    for row in rows:
        if row.get("chrom") != chrom:
            continue
        start, end = _int(row.get("start_bp")), _int(row.get("end_bp"))
        if start is None or end is None:
            continue
        if end < start:
            start, end = end, start
        if start <= pos <= end:
            covering.append((end - start, row))
    if not covering:
        return None
    written = [item for item in covering if item[1].get("written") == "1"]
    pool = written or covering
    pool.sort(key=lambda item: item[0])
    return pool[0][1]


def _placed(value):
    number = _int(value)
    if number is None:
        return None
    return number > 0


def _shadow_flip(real, q99, both, both_q99) -> str:
    real_placed = _placed(real)
    if real_placed is None:
        return "NA"
    names = []
    for name, value in (("q99", q99), ("both", both), ("both_q99", both_q99)):
        flag = _placed(value)
        if flag is not None and flag != real_placed:
            names.append(name)
    return ",".join(names) if names else "NA"


def _hypothesis(stage: str, clip_counts_differ: bool, shadow: str) -> str:
    if stage == "breakpoint":
        return "H4" if clip_counts_differ else "H1"
    if stage == "likelihoods":
        parts = set() if shadow in ("", "NA") else set(shadow.split(","))
        q99 = "q99" in parts or "both_q99" in parts
        both = "both" in parts
        if q99 and both:
            return "H2+H3"
        if q99:
            return "H2"
        if both:
            return "H3"
        # Neither shadow flips the call. The remaining suspect is the
        # hanging-read anchor (H6). The likelihood itself is not changed.
        return "H6"
    return {
        "soft-clip cluster": "H4",
        "candidate": "H1",
        "boundary": "H1",
        "window/width": "H2",
        "reads": "H3",
        "chosen size": "H2",
        "locus": "H5",
        "output row": "H5",
        "same": "same",
    }[stage]


def _q99_changes_decision(record: dict) -> bool:
    """True when the q99-width shadow places an insertion the applied score does not, or the reverse."""
    shadow = record.get("shadow_flip") or ""
    if shadow in ("", "NA"):
        return False
    parts = set(shadow.split(","))
    # The width-only shadow. both_q99 also changes which reads are scored.
    return "q99" in parts


def _gain(best: str, ref: str) -> str:
    best_n, ref_n = _float(best), _float(ref)
    if best_n is None or ref_n is None:
        return "NA"
    return f"{best_n - ref_n:.6f}"


def _differs(left, right) -> bool:
    if left == "NA" and right == "NA":
        return False
    return left != right


def _first_difference(record: dict, clips_differ: bool, bp_missing: bool, clip_counts_differ: bool) -> str:
    if clips_differ:
        return "soft-clip cluster"
    if bp_missing or clip_counts_differ:
        return "breakpoint"
    if _differs(record["orig_tested"], record["arcsv2_tested"]):
        return "candidate"
    orig_end, a2_end = _int(record["orig_block_end"]), _int(record["arcsv2_block_end"])
    if orig_end is None or a2_end is None or abs(orig_end - a2_end) > _MATCH_BP:
        if record["orig_tested"] == "1" and record["arcsv2_tested"] == "1":
            return "boundary"
    orig_width, a2_width = _int(record["orig_width"]), _int(record["arcsv2_width"])
    if orig_width != a2_width and _q99_changes_decision(record):
        return "window/width"
    # Read count and width are not the decision. The next stages are the
    # place/skip call and the chosen size.
    orig_chosen, a2_chosen = _placed(record["orig_chosen"]), _placed(record["arcsv2_chosen"])
    orig_ref, a2_ref = record["orig_ref_ll"], record["arcsv2_ref_ll"]
    if orig_chosen != a2_chosen or (orig_ref == "NA") != (a2_ref == "NA"):
        return "likelihoods"
    if orig_chosen and a2_chosen and _int(record["orig_chosen"]) != _int(record["arcsv2_chosen"]):
        return "chosen size"
    if _differs(record["orig_discarded"], record["arcsv2_discarded"]):
        return "locus"
    if _differs(record["orig_written"], record["arcsv2_written"]):
        return "output row"
    return "same"


def _blank() -> dict[str, str]:
    return {column: "NA" for column in COLUMNS}


def _fill_tool(record, prefix: str, ins: dict | None, bp: dict | None, locus: dict | None) -> None:
    record[f"{prefix}_tested"] = "1" if ins else "0"
    record[f"{prefix}_n_clip_left"] = _na(None if bp is None else bp.get("n_clip_left"))
    record[f"{prefix}_n_clip_right"] = _na(None if bp is None else bp.get("n_clip_right"))
    record[f"{prefix}_width"] = _na(None if ins is None else ins.get("width"))
    record[f"{prefix}_n_reads"] = _na(None if ins is None else ins.get("n_reads"))
    record[f"{prefix}_n_edges"] = _na(None if ins is None else ins.get("n_edges"))
    record[f"{prefix}_n_edges_both_in"] = _na(None if ins is None else ins.get("n_edges_both_in"))
    record[f"{prefix}_n_reads_both_in"] = _na(None if ins is None else ins.get("n_reads_both_in"))
    record[f"{prefix}_ref_ll"] = _na(None if ins is None else ins.get("ref_ll"))
    record[f"{prefix}_best"] = _fmt_best(_best(ins))
    record[f"{prefix}_chosen"] = _na(None if ins is None else ins.get("chosen"))
    record[f"{prefix}_chosen_logged"] = _na(None if ins is None else ins.get("chosen_logged"))
    block_end = None if ins is None else ins.get("block_end")
    if block_end in (None, "", "NA") and bp is not None:
        block_end = bp.get("block_end")
    record[f"{prefix}_block_end"] = _na(block_end)
    record[f"{prefix}_discarded"] = _na(None if locus is None else locus.get("discarded"))
    record[f"{prefix}_reason"] = _na(None if locus is None else locus.get("reason"))
    record[f"{prefix}_n_paths"] = _na(None if locus is None else locus.get("n_paths"))
    record[f"{prefix}_score_vs_ref"] = _na(None if locus is None else locus.get("score_vs_ref"))
    record[f"{prefix}_written"] = _na(None if locus is None else locus.get("written"))


def _chosen_logged_differs(record: dict) -> str:
    """1 when a tool's re-score size differs from the size it applied."""
    flags = []
    for prefix in ("orig", "arcsv2"):
        applied = _int(record.get(f"{prefix}_chosen"))
        logged = _int(record.get(f"{prefix}_chosen_logged"))
        if applied is None or logged is None:
            continue
        flags.append(applied != logged)
    if not flags:
        return "NA"
    return "1" if any(flags) else "0"


def _same_decision(record: dict) -> str:
    if _int(record["orig_chosen"]) != _int(record["arcsv2_chosen"]):
        return "0"
    if record["orig_written"] == "NA" and record["arcsv2_written"] == "NA":
        return "1"
    return "1" if record["orig_written"] == record["arcsv2_written"] else "0"


def _row_for(orig_ins, a2_ins, orig_rows, a2_rows) -> dict[str, str]:
    chrom = (orig_ins or a2_ins)["chrom"]
    orig_pos = _pos(orig_ins)
    a2_pos = _pos(a2_ins)
    anchor = orig_pos if orig_pos is not None else a2_pos
    record = _blank()
    record["chrom"] = chrom
    record["pos_orig"] = _na(orig_pos)
    record["pos_arcsv2"] = _na(a2_pos)
    record["site"] = ""
    orig_bp = None if anchor is None else _nearest_bp(orig_rows, chrom, anchor)
    a2_bp = None if anchor is None else _nearest_bp(a2_rows, chrom, anchor)
    orig_locus = None if anchor is None else _locus_for(orig_rows, chrom, anchor)
    a2_locus = None if anchor is None else _locus_for(a2_rows, chrom, anchor)
    _fill_tool(record, "orig", orig_ins, orig_bp, orig_locus)
    _fill_tool(record, "arcsv2", a2_ins, a2_bp, a2_locus)
    record["gain_orig"] = _gain(record["orig_best"], record["orig_ref_ll"])
    record["gain_arcsv2"] = _gain(record["arcsv2_best"], record["arcsv2_ref_ll"])
    if a2_ins:
        record["arcsv2_q99"] = _na(a2_ins.get("q99"))
        record["arcsv2_width_q99"] = _na(a2_ins.get("width_q99"))
        record["arcsv2_ref_ll_q99"] = _na(a2_ins.get("ref_ll_q99"))
        record["arcsv2_best_q99"] = _na(a2_ins.get("best_q99"))
        record["arcsv2_chosen_q99"] = _na(a2_ins.get("chosen_q99"))
        record["arcsv2_ref_ll_both"] = _na(a2_ins.get("ref_ll_both"))
        record["arcsv2_best_both"] = _na(a2_ins.get("best_both"))
        record["arcsv2_chosen_both"] = _na(a2_ins.get("chosen_both"))
        record["arcsv2_ref_ll_both_q99"] = _na(a2_ins.get("ref_ll_both_q99"))
        record["arcsv2_best_both_q99"] = _na(a2_ins.get("best_both_q99"))
        record["arcsv2_chosen_both_q99"] = _na(a2_ins.get("chosen_both_q99"))
    record["shadow_flip"] = _shadow_flip(
        record["arcsv2_chosen"],
        record["arcsv2_chosen_q99"],
        record["arcsv2_chosen_both"],
        record["arcsv2_chosen_both_q99"],
    )
    record["chosen_logged_differs"] = _chosen_logged_differs(record)
    clips_differ = False
    if anchor is not None:
        clips_differ = _clips_differ(
            _clips_near(orig_rows, chrom, anchor),
            _clips_near(a2_rows, chrom, anchor),
        )
    bp_missing = orig_bp is None or a2_bp is None
    clip_counts_differ = False
    if orig_bp is not None and a2_bp is not None:
        clip_counts_differ = (
            _int(orig_bp.get("n_clip_left")) != _int(a2_bp.get("n_clip_left"))
            or _int(orig_bp.get("n_clip_right")) != _int(a2_bp.get("n_clip_right"))
        )
    stage = _first_difference(record, clips_differ, bp_missing, clip_counts_differ)
    record["first_difference"] = stage
    record["hypothesis"] = _hypothesis(stage, clip_counts_differ, record["shadow_flip"])
    record["same_decision"] = _same_decision(record)
    return record


def _ins_rows(rows):
    return [row for row in rows if row.get("bp_start") or row.get("chosen")]


def build(orig_dir, arcsv2_dir) -> tuple[list[dict[str, str]], set[str]]:
    orig_rows = []
    a2_rows = []
    for name in ("bp.tsv", "ins_test.tsv", "locus.tsv"):
        orig_rows.extend(load_table(orig_dir, name))
        a2_rows.extend(load_table(arcsv2_dir, name))
    chroms = {row.get("chrom", "") for row in orig_rows + a2_rows if row.get("chrom")}
    orig_ins = _ins_rows(load_table(orig_dir, "ins_test.tsv"))
    a2_ins = _ins_rows(load_table(arcsv2_dir, "ins_test.tsv"))
    used: set[int] = set()
    table = []
    for left in sorted(orig_ins, key=lambda row: (_pos(row) or 0, row.get("chrom", ""))):
        best_i = None
        best_d = None
        for index, right in enumerate(a2_ins):
            if index in used or right.get("chrom") != left.get("chrom"):
                continue
            dist = _distance(left, right)
            if dist is None or dist > _MATCH_BP:
                continue
            if best_d is None or dist < best_d:
                best_i, best_d = index, dist
        right = None
        if best_i is not None:
            used.add(best_i)
            right = a2_ins[best_i]
        table.append(_row_for(left, right, orig_rows, a2_rows))
    for index, right in enumerate(a2_ins):
        if index in used:
            continue
        table.append(_row_for(None, right, orig_rows, a2_rows))
    _label_sites(table)
    table.sort(key=lambda row: (row["chrom"], _int(row["pos_orig"]) or _int(row["pos_arcsv2"]) or 0))
    return table, chroms


def _label_sites(rows) -> None:
    used: set[int] = set()
    for role, chrom, pos, *_rest in SITES:
        best_i = None
        best_d = None
        for index, row in enumerate(rows):
            if index in used or row["chrom"] != chrom:
                continue
            dists = []
            for key in ("pos_orig", "pos_arcsv2"):
                value = _int(row.get(key))
                if value is not None:
                    dists.append(abs(value - pos))
            if not dists or min(dists) > _SITE_BP:
                continue
            dist = min(dists)
            if best_d is None or dist < best_d:
                best_i, best_d = index, dist
        if best_i is not None:
            rows[best_i]["site"] = role
            used.add(best_i)


def _site_row(rows, chrom: str, pos: int):
    best = None
    best_d = None
    for row in rows:
        if row["chrom"] != chrom:
            continue
        dists = []
        for key in ("pos_orig", "pos_arcsv2"):
            value = _int(row.get(key))
            if value is not None:
                dists.append(abs(value - pos))
        if not dists or min(dists) > _SITE_BP:
            continue
        dist = min(dists)
        if best_d is None or dist < best_d:
            best, best_d = row, dist
    return best, best_d


def write_readme(path: Path, rows, chroms: set[str], baselines: dict[str, str] | None = None) -> None:
    lines = [
        "# Insertion trace comparison",
        "",
        "Per-site verdict from this run's `bp.tsv`, `ins_test.tsv`, and `locus.tsv`.",
        "The first difference is the earliest stage that diverges.",
        "Soft-clip clusters below min_softclip_support (2) are ignored.",
        "Width is the first difference only when the q99 shadow changes the decision.",
        "gain_orig and gain_arcsv2 are the winning score minus ref_ll.",
        "H1 sites tested, H2 search width, H3 which reads enter the test,",
        "H4 soft-clip counts, H5 locus outcome after the test,",
        "H6 the hanging-read anchor when the call differs and no shadow flips.",
        "A shadow flip is an ARC-SV2 rescore (q99 width, both-ends reads, or both)",
        "that places an insertion when the applied score did not, or the reverse.",
        "The shadow is logged and not applied.",
        "`chosen` is the size the caller applied. `chosen_logged` is the size",
        "the trace re-score picked. `chosen_logged_differs` is 1 when those two differ.",
        "",
    ]
    if baselines:
        lines.append("## Genome-run arcsv_out.tab")
        lines.append("")
        for key, label in (("orig", "original"), ("arcsv2", "ARC-SV2")):
            status = baselines.get(key)
            if not status:
                continue
            if status == "match":
                lines.append(f"- {label}: arcsv_out.tab matches the genome run.")
            elif status == "expected":
                lines.append(
                    f"- {label}: arcsv_out.tab differs from the genome run; "
                    "recorded as expected."
                )
            else:
                lines.append(f"- {label}: arcsv_out.tab did not match the genome run ({status}).")
        lines.append("")
    n_logged = sum(1 for row in rows if row.get("chosen_logged_differs") == "1")
    if n_logged:
        lines.append(f"{n_logged} row(s) have chosen_logged different from chosen.")
        lines.append("")
    present = [site for site in SITES if site[1] in chroms]
    if not present:
        lines.append("None of the six trace sites fall on a chromosome in these directories.")
        lines.append("")
    for role, chrom, pos, inslen, gt, score in present:
        row, dist = _site_row(rows, chrom, pos)
        if row is None:
            lines.append(
                f"- {role} {chrom}:{pos} ({inslen} bp {gt}, score {score}): "
                "no traced candidate within 1 kb."
            )
            continue
        decision = "the call decision matches" if row["same_decision"] == "1" else "the call decision differs"
        extra = ""
        if row.get("chosen_logged_differs") == "1":
            extra = (
                f" chosen_logged differs"
                f" (original {row['orig_chosen']}/{row['orig_chosen_logged']},"
                f" ARC-SV2 {row['arcsv2_chosen']}/{row['arcsv2_chosen_logged']})."
            )
        lines.append(
            f"- {role} {chrom}:{pos} ({inslen} bp {gt}, score {score}): "
            f"first difference is {row['first_difference']} ({row['hypothesis']}). "
            f"{decision} "
            f"(original chosen {row['orig_chosen']}, ARC-SV2 chosen {row['arcsv2_chosen']}, "
            f"written {row['orig_written']}/{row['arcsv2_written']}, "
            f"nearest candidate {dist} bp away).{extra}"
        )
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8", newline="\n")


def write_table(path: Path, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _baselines(items: list[str]) -> dict[str, str]:
    found: dict[str, str] = {}
    for item in items:
        if "=" not in item:
            continue
        tool, status = item.split("=", 1)
        tool = tool.strip()
        if tool in ("orig", "arcsv2") and status.strip():
            found[tool] = status.strip()
    return found


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Join original and ARC-SV2 insertion traces")
    parser.add_argument("orig_dir", type=Path)
    parser.add_argument("arcsv2_dir", type=Path)
    parser.add_argument("-o", "--out", type=Path, required=True)
    parser.add_argument(
        "--baseline",
        action="append",
        default=[],
        metavar="TOOL=STATUS",
        help="orig or arcsv2, then match, mismatch, missing, error, or expected",
    )
    args = parser.parse_args(argv)
    rows, chroms = build(args.orig_dir, args.arcsv2_dir)
    write_table(args.out, rows)
    readme = args.out.parent / "README.md"
    baselines = _baselines(args.baseline)
    write_readme(readme, rows, chroms, baselines)
    print(f"wrote {len(rows)} rows to {args.out}")
    print(f"wrote {readme}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
