"""Post-load clip columns match Softclip objects. Native discovery matches Python."""

from __future__ import annotations

import random

import pytest

from arcsv2.config import CallConfig
from arcsv2.engine.breakpoints import Softclip, cluster_softclips, cluster_softclips_columns
from arcsv2.engine.evidence import (
    SplitHit,
    clip_breakpoints,
    clip_breakpoints_from_columns,
    parse_split,
    softclips_from_alignment,
)
from arcsv2.samio import _qhash


def _objects(pos, side, mapq, aligned_start, aligned_end, clipped_len):
    return [
        Softclip(
            pos=int(pos[i]),
            side="L" if side[i] in (0, "L") else "R",
            mapq=int(mapq[i]),
            clipped_len=int(clipped_len[i]),
            aligned_start=int(aligned_start[i]),
            aligned_end=int(aligned_end[i]),
        )
        for i in range(len(pos))
    ]


def test_column_clusters_match_softclip_objects():
    rng = random.Random(20261130)
    pos, side, mapq, aligned_start, aligned_end, clipped_len = [], [], [], [], [], []
    for i in range(400):
        a = rng.randint(0, 80)
        pos.append(a)
        side.append(rng.choice((0, 1)))
        mapq.append(rng.randint(0, 60))
        aligned_start.append(a - rng.randint(0, 30))
        aligned_end.append(a + rng.randint(1, 40))
        clipped_len.append(rng.randint(1, 20))
    # Equal coordinates and a tight chain, both sides.
    for i in range(30):
        pos.append(10)
        side.append(0)
        mapq.append(10 + (i % 3))
        aligned_start.append(0)
        aligned_end.append(50)
        clipped_len.append(8)
    clips = _objects(pos, side, mapq, aligned_start, aligned_end, clipped_len)
    assert cluster_softclips_columns(
        pos, side, mapq, aligned_start, aligned_end, 5
    ) == cluster_softclips(clips, 5)
    cfg = CallConfig()
    assert clip_breakpoints_from_columns(
        pos, side, mapq, aligned_start, aligned_end, cfg
    ) == clip_breakpoints(clips, cfg)


def _python_takes(rows, cfg):
    splits = []
    clips = []
    for qname, rname, start, mapq, cigar, reverse, sa, qual in rows:
        if not sa and "S" not in (cigar or ""):
            continue
        hit = parse_split(
            chrom=rname,
            start=start,
            mapq=mapq,
            cigar=cigar,
            reverse=reverse,
            sa=sa,
            cfg=cfg,
        )
        if hit is not None:
            splits.append(
                SplitHit(
                    start1=hit.start1,
                    end1=hit.end1,
                    reverse1=hit.reverse1,
                    start2=hit.start2,
                    end2=hit.end2,
                    reverse2=hit.reverse2,
                    mapq=hit.mapq,
                    split_type=hit.split_type,
                    bp1=hit.bp1,
                    bp2=hit.bp2,
                    chrom=hit.chrom,
                    primary_start=hit.primary_start,
                    primary_reverse=hit.primary_reverse,
                    qname_hash=_qhash(qname),
                )
            )
            continue
        if "S" not in (cigar or ""):
            continue
        for clip in softclips_from_alignment(
            start=start, mapq=mapq, cigar=cigar, qual=qual, cfg=cfg
        ):
            clips.append(
                (
                    clip.pos,
                    0 if clip.side == "L" else 1,
                    clip.mapq,
                    clip.clipped_len,
                    clip.aligned_start,
                    clip.aligned_end,
                )
            )
    return splits, clips


def _random_rows(rng, n):
    ops = "MIDNSHP=X"
    rows = []
    for i in range(n):
        cigar = "".join(f"{rng.randint(1, 12)}{rng.choice(ops)}" for _ in range(rng.randint(1, 6)))
        if rng.random() < 0.5:
            cigar = f"{rng.randint(0, 15)}S" + cigar
        if rng.random() < 0.3:
            cigar = cigar + f"{rng.randint(0, 15)}S"
        qual_len = 40
        qual = "".join(rng.choice("!\"#ABCDIIII") for _ in range(qual_len))
        if rng.random() < 0.1:
            qual = "*"
        sa = ""
        if rng.random() < 0.4:
            supp_cigar = "".join(
                f"{rng.randint(1, 8)}{rng.choice('MIDS')}" for _ in range(rng.randint(1, 4))
            )
            chrom = "chr1" if rng.random() < 0.7 else "chr2"
            strand = rng.choice("+ -".split())
            pos = rng.randint(1, 500)
            smq = rng.choice([0, 10, 20, 40])
            extra = "" if rng.random() < 0.8 else ";chr1,10,+,10M,20"
            sa = f"{chrom},{pos},{strand},{supp_cigar},{smq}{extra}"
            if rng.random() < 0.05:
                sa = "not-enough-fields"
        rows.append(
            (
                f"r{i}",
                "chr1",
                rng.randint(0, 400),
                rng.choice([0, 9, 10, 20, 60]),
                cigar,
                rng.random() < 0.5,
                sa,
                qual,
            )
        )
    return rows


def test_native_discover_matches_python_on_synthetic_takes():
    pytest.importorskip("arcsv2_native")
    import arcsv2_native as native

    if not hasattr(native, "discover_takes_py"):
        pytest.skip("native wheel has no discover_takes_py (needs image 1.7.2)")
    cfg = CallConfig()
    rng = random.Random(11)
    rows = _random_rows(rng, 80)
    # Forced edge rows: even clip window, equal mapq threshold, wrong chrom, two SA records.
    rows.extend(
        [
            ("edge0", "chr1", 100, 10, "8S20M6S", False, "", "####IIIIIIIIIIII######"),
            ("edge1", "chr1", 100, 9, "10S20M", False, "", "IIIIIIIIII"),
            ("edge2", "chr1", 100, 20, "20M", False, "chr2,50,+,10M,40", "I" * 20),
            ("edge3", "chr1", 100, 40, "15M5S", True, "chr1,80,-,4S10M,40", "I" * 20),
            ("edge4", "chr1", 100, 40, "12M", False, "chr1,90,+,8M,40;chr1,200,+,8M,40", "I" * 12),
        ]
    )
    cols = list(zip(*rows))
    raw = native.discover_takes_py(
        list(cols[0]),
        list(cols[1]),
        list(cols[2]),
        list(cols[3]),
        list(cols[4]),
        list(cols[5]),
        list(cols[6]),
        list(cols[7]),
        min_mapq=cfg.min_mapq,
        min_mapq_softclip=cfg.min_mapq_softclip,
        max_edge_span=cfg.max_edge_span,
        min_clipped_bases=cfg.min_clipped_bases,
        min_clipped_qual=cfg.min_clipped_qual,
        lowqual_trim_extra=cfg.lowqual_trim_extra,
    )
    expect_splits, expect_clips = _python_takes(rows, cfg)
    got_clips = [
        (
            int(raw["clip_pos"][i]),
            int(raw["clip_side"][i]),
            int(raw["clip_mapq"][i]),
            int(raw["clip_len"][i]),
            int(raw["clip_aligned_start"][i]),
            int(raw["clip_aligned_end"][i]),
        )
        for i in range(int(raw["n_clips"]))
    ]
    assert got_clips == expect_clips
    got_splits = []
    for i in range(int(raw["n_splits"])):
        got_splits.append(
            SplitHit(
                start1=int(raw["split_start1"][i]),
                end1=int(raw["split_end1"][i]),
                reverse1=bool(int(raw["split_reverse1"][i])),
                start2=int(raw["split_start2"][i]),
                end2=int(raw["split_end2"][i]),
                reverse2=bool(int(raw["split_reverse2"][i])),
                mapq=int(raw["split_mapq"][i]),
                split_type=raw["split_type"][i],
                bp1=(int(raw["split_bp1_lo"][i]), int(raw["split_bp1_hi"][i])),
                bp2=(int(raw["split_bp2_lo"][i]), int(raw["split_bp2_hi"][i])),
                chrom=raw["split_chrom"][i],
                primary_start=int(raw["split_primary_start"][i]),
                primary_reverse=bool(int(raw["split_primary_reverse"][i])),
                qname_hash=int(raw["split_qname_hash"][i]),
            )
        )
    assert got_splits == expect_splits
