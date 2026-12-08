"""The shared merge-filter writer matches the pre-refactor CLI byte for byte.

The frozen loop below is the body of ``merge_filter_cmd`` before it called
``filter_and_merge``: ``sample`` is the table's parent directory, and
``n_samples`` is ``max(1, len(tables))``.
"""

from __future__ import annotations

from pathlib import Path

from typer.testing import CliRunner

from arcsv2.beds import read_bed_by_chrom
from arcsv2.cli import app
from arcsv2.config import OUTPUT_COLUMNS
from arcsv2.merge_filter import (
    filter_and_merge,
    inslen_is_lower_bound,
    merge_calls,
    passes_filter,
    write_merged_table,
)

DEMO = (
    Path(__file__).resolve().parents[1]
    / "python"
    / "arcsv2"
    / "dashboard"
    / "demo"
    / "simulated_2Mb_30x"
    / "arcsv_out.tab"
)


def _legacy_cli_bytes(
    tables: list[Path],
    *,
    simple_repeats: Path | None = None,
    segdups: Path | None = None,
    blacklist: Path | None = None,
    gaps: Path | None = None,
    min_size: int = 50,
) -> bytes:
    repeat_iv = read_bed_by_chrom(simple_repeats) if simple_repeats and simple_repeats.is_file() else {}
    segdup_iv = read_bed_by_chrom(segdups) if segdups and segdups.is_file() else {}
    black_iv = read_bed_by_chrom(blacklist) if blacklist and blacklist.is_file() else {}
    gap_iv = read_bed_by_chrom(gaps) if gaps and gaps.is_file() else {}
    records = []
    for table in tables:
        lines = table.read_text(encoding="utf-8").splitlines()
        if not lines:
            continue
        header = lines[0].split("\t")
        for line in lines[1:]:
            row = dict(zip(header, line.split("\t")))
            start = int(row["minbp"])
            end = int(row["maxbp"])
            affected = int(float(row["len_affected"]))
            chrom = row["chrom"]
            ok, _reason = passes_filter(
                start,
                end,
                affected,
                simple_repeats=repeat_iv.get(chrom, []),
                segdups=segdup_iv.get(chrom, []),
                blacklist=black_iv.get(chrom, []),
                gaps=gap_iv.get(chrom, []),
                min_affected=min_size,
                length_is_lower_bound=inslen_is_lower_bound(row.get("inslen")),
            )
            if not ok:
                continue
            records.append(
                {
                    "chrom": row["chrom"],
                    "start": start,
                    "end": end,
                    "sv_class": row.get("complextype")
                    if row.get("complextype") not in ("", "NA")
                    else row.get("svtype"),
                    "gt": row.get("gt", "HET"),
                    "sample": table.parent.name,
                    "row": row,
                }
            )
    merged = merge_calls(records, n_samples=max(1, len(tables)))
    lines_out = ["\t".join(OUTPUT_COLUMNS)]
    for rec in merged:
        row = dict(rec["row"])
        row["af"] = f"{rec['allele_frequency']:.6f}"
        lines_out.append("\t".join(row.get(col, "NA") for col in OUTPUT_COLUMNS))
    return ("\n".join(lines_out) + "\n").encode("utf-8")


def _copy_under(src: Path, dest_dir: Path) -> Path:
    dest_dir.mkdir(parents=True)
    dest = dest_dir / src.name
    dest.write_bytes(src.read_bytes())
    return dest


def test_filter_and_merge_matches_legacy_cli(tmp_path: Path):
    assert DEMO.is_file()
    tables = [_copy_under(DEMO, tmp_path / "chr20"), _copy_under(DEMO, tmp_path / "chr21")]
    out = tmp_path / "merged.tab"
    write_merged_table(filter_and_merge(tables, sample_mode="per_table"), out)
    assert out.read_bytes() == _legacy_cli_bytes(tables)
    invoked = CliRunner().invoke(app, ["merge-filter", str(tables[0]), str(tables[1]), "-o", str(tmp_path / "cli.tab")])
    assert invoked.exit_code == 0
    assert (tmp_path / "cli.tab").read_bytes() == out.read_bytes()
