"""The shared merge-filter writer matches the pre-refactor CLI except ``af``.

The frozen loop below is the body of ``merge_filter_cmd`` before it called
``filter_and_merge``: ``sample`` is the table's parent directory, and
``n_samples`` is ``max(1, len(tables))``. That loop wrote the cohort frequency
into ``af``. The writer now keeps the representative call's ``af`` and stores
that same string in ``af_cohort``.
"""

from __future__ import annotations

from pathlib import Path

from typer.testing import CliRunner

from arcsv2.beds import read_bed_by_chrom
from arcsv2.cli import app
from arcsv2.config import MERGED_COLUMNS, OUTPUT_COLUMNS
from arcsv2.merge_filter import (
    filter_and_merge,
    inslen_is_lower_bound,
    merge_calls,
    merged_table_text,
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


def _parse(text: str, columns: tuple[str, ...]) -> list[dict[str, str]]:
    lines = text.splitlines()
    assert lines[0].split("\t") == list(columns)
    return [dict(zip(columns, line.split("\t"))) for line in lines[1:]]


def test_filter_and_merge_matches_legacy_cli(tmp_path: Path):
    assert DEMO.is_file()
    tables = [_copy_under(DEMO, tmp_path / "chr20"), _copy_under(DEMO, tmp_path / "chr21")]
    merged = filter_and_merge(tables, sample_mode="per_table")
    out = tmp_path / "merged.tab"
    write_merged_table(merged, out)
    old_rows = _parse(_legacy_cli_bytes(tables).decode("utf-8"), OUTPUT_COLUMNS)
    new_rows = _parse(out.read_text(encoding="utf-8"), MERGED_COLUMNS)
    assert len(old_rows) == len(new_rows) == len(merged)
    for old, new, rec in zip(old_rows, new_rows, merged):
        for col in OUTPUT_COLUMNS:
            if col == "af":
                assert new["af"] == rec["row"].get("af", "NA")
            else:
                assert new[col] == old[col]
        assert new["af_cohort"] == old["af"]
    invoked = CliRunner().invoke(app, ["merge-filter", str(tables[0]), str(tables[1]), "-o", str(tmp_path / "cli.tab")])
    assert invoked.exit_code == 0
    assert (tmp_path / "cli.tab").read_bytes() == out.read_bytes()


def test_hom_and_het_af_with_23_tables(tmp_path: Path):
    header = "\t".join(OUTPUT_COLUMNS)

    def line(chrom: str, gt: str, af: str) -> str:
        row = {col: "NA" for col in OUTPUT_COLUMNS}
        row.update(
            {
                "chrom": chrom,
                "minbp": "100",
                "maxbp": "200",
                "len_affected": "100",
                "svtype": "DEL",
                "complextype": "NA",
                "gt": gt,
                "af": af,
                "inslen": "NA",
            }
        )
        return "\t".join(row[col] for col in OUTPUT_COLUMNS)

    tables: list[Path] = []
    for i in range(23):
        chrom = f"chr{i + 1}" if i < 22 else "chrX"
        folder = tmp_path / chrom
        folder.mkdir()
        path = folder / "arcsv_out.tab"
        if i == 0:
            body = line("chr1", "HOM", "1.000000")
        elif i == 1:
            body = line("chr2", "HET", "0.500000")
        else:
            body = ""
        path.write_text(header + ("\n" + body if body else "") + "\n", encoding="utf-8")
        tables.append(path)
    rows = _parse(merged_table_text(filter_and_merge(tables, sample_mode="per_table")), MERGED_COLUMNS)
    by_gt = {row["gt"]: row for row in rows}
    assert by_gt["HOM"]["af"] == "1.000000"
    assert by_gt["HET"]["af"] == "0.500000"
    assert by_gt["HOM"]["af_cohort"] == "0.043478"
    assert by_gt["HET"]["af_cohort"] == "0.021739"
