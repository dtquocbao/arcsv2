"""Optional insertion-candidate trace. Off unless ``ARCSV2_TRACE_INS`` is set.

Nothing here is called from the caller when that variable is unset, and nothing
it writes is applied to the graph. Shadow scores are logged and discarded.
"""

from __future__ import annotations

import os
from pathlib import Path

_CLUSTERS: list | None = None

BP_HEADER = (
    "kind\tchrom\tstart\tend\tn_clip_left\tn_clip_right\tn_split\t"
    "n_softclip\tdrp_types\tclip_pos\tcandidate\tafter\tblock_end\tside\tn_reads"
)
LOCUS_HEADER = (
    "chrom\tstart\tend\tstart_bp\tend_bp\tdiscarded\treason\t"
    "n_paths\tchosen_path\tscore_vs_ref\twritten"
)


def remember_clusters(clusters) -> None:
    """Keep soft-clip clusters from before they are merged into breakpoints."""
    global _CLUSTERS
    if _CLUSTERS is None:
        _CLUSTERS = []
    _CLUSTERS.extend(clusters)


def take_clusters() -> list:
    global _CLUSTERS
    found = _CLUSTERS or []
    _CLUSTERS = None
    return found


def quantile_from_cdf(cdf, q: float = 0.99) -> int:
    """0.99 (or any) quantile of a library cdf. Does not change ``LibraryModel``."""
    from arcsv2.engine.library import quantile_index

    return quantile_index(list(cdf), q)


def parse_windows(text: str) -> list[tuple[str, int, int]]:
    windows: list[tuple[str, int, int]] = []
    for piece in text.split(","):
        item = piece.strip()
        if not item or ":" not in item:
            continue
        chrom, span = item.split(":", 1)
        left, right = span.split("-", 1)
        a, b = int(left), int(right)
        if b < a:
            a, b = b, a
        windows.append((chrom, a, b))
    return windows


def _na(value) -> str:
    if value is None:
        return "NA"
    return str(value)


def _fmt(value) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float):
        return f"{value:.6f}"
    return str(value)


class InsTrace:
    """TSV writer for one chromosome. Files land in ``ARCSV2_TRACE_INS``."""

    def __init__(self, directory: str, chrom: str) -> None:
        self.chrom = chrom
        self.windows = parse_windows(os.environ.get("ARCSV2_TRACE_WINDOWS", ""))
        self.root = Path(directory)
        self.root.mkdir(parents=True, exist_ok=True)
        self._bp = self._open("bp.tsv", BP_HEADER)
        self._ins = None
        self._ins_header = ""
        self._locus = self._open("locus.tsv", LOCUS_HEADER)

    def _open(self, name: str, header: str):
        path = self.root / name
        handle = path.open("w", encoding="utf-8", newline="\n")
        handle.write(header + "\n")
        return handle

    def close(self) -> None:
        for handle in (self._bp, self._ins, self._locus):
            if handle is not None:
                handle.close()
        self._bp = None
        self._ins = None
        self._locus = None

    def overlaps(self, start: int, end: int) -> bool:
        if end < start:
            start, end = end, start
        for chrom, left, right in self.windows:
            if chrom != self.chrom:
                continue
            if start <= right and end >= left:
                return True
        return False

    def write_breakpoints(self, graph, breakpoints, candidates, n_ref, clips) -> None:
        from arcsv2.engine.caller import _boundary_index, _boundary_tables

        chosen = {id(bp) for bp in candidates}
        tables = _boundary_tables(graph.blocks, n_ref)
        for bp in breakpoints:
            after = _boundary_index(graph.blocks, bp, n_ref, tables)
            block_end = None
            if after is not None and after < len(graph.blocks):
                block_end = int(graph.blocks[after].end)
            positions = [int(bp.start), int(bp.end)]
            if bp.clip_pos is not None:
                positions.append(int(bp.clip_pos))
            if block_end is not None:
                positions.append(block_end)
            if not any(self.overlaps(pos, pos) for pos in positions):
                if not self.overlaps(int(bp.start), int(bp.end)):
                    continue
            drp = ",".join(bp.drp_types) if bp.drp_types else "NA"
            self._bp.write(
                "\t".join(
                    [
                        "bp",
                        self.chrom,
                        str(int(bp.start)),
                        str(int(bp.end)),
                        str(int(bp.n_clip_left)),
                        str(int(bp.n_clip_right)),
                        str(int(bp.n_split)),
                        str(int(bp.n_softclip)),
                        drp,
                        _na(None if bp.clip_pos is None else int(bp.clip_pos)),
                        "1" if id(bp) in chosen else "0",
                        _na(after),
                        _na(block_end),
                        "NA",
                        "NA",
                    ]
                )
                + "\n"
            )
        self._write_softclips(clips)
        self._bp.flush()

    def _write_softclips(self, clips) -> None:
        clusters = take_clusters()
        if not clusters and clips:
            clusters = _clusters_from_clips(clips)
        for cluster in clusters:
            pos = int(cluster.pos)
            if not self.overlaps(pos, pos):
                continue
            side = cluster.side
            count = int(cluster.n_reads)
            self._bp.write(
                "\t".join(
                    [
                        "clip",
                        self.chrom,
                        str(pos),
                        str(pos),
                        "NA",
                        "NA",
                        "NA",
                        "NA",
                        "NA",
                        "NA",
                        "NA",
                        "NA",
                        "NA",
                        side,
                        str(count),
                    ]
                )
                + "\n"
            )

    def record_test(
        self,
        graph,
        bp,
        after,
        chosen: int,
        width: int,
        sizes: list[int],
        libs,
        pi: float,
        sorted_edges,
        by_block,
        n_ref: int,
        boundary,
    ) -> None:
        """Rescore one candidate for the log. The graph is not modified."""
        if after is None:
            if not self._bp_in_window(bp, None):
                return
            self._ensure_ins(sizes)
            self._write_ins_row(bp, None, None, None, width, libs, 0, {})
            return
        block_end = int(graph.blocks[after].end) if after < len(graph.blocks) else None
        if not self._bp_in_window(bp, block_end):
            return
        detail = _score_detail(
            graph,
            after,
            width,
            sizes,
            libs,
            pi,
            sorted_edges,
            by_block,
            n_ref,
        )
        shadows = _shadows(graph, after, width, libs, pi, sorted_edges, by_block, n_ref)
        self._ensure_ins(sizes)
        self._write_ins_row(
            bp,
            after,
            block_end,
            detail,
            width,
            libs,
            chosen,
            shadows,
        )

    def _bp_in_window(self, bp, block_end) -> bool:
        if self.overlaps(int(bp.start), max(int(bp.end) - 1, int(bp.start))):
            return True
        if bp.clip_pos is not None and self.overlaps(int(bp.clip_pos), int(bp.clip_pos)):
            return True
        return block_end is not None and self.overlaps(int(block_end), int(block_end))

    def _ensure_ins(self, sizes: list[int]) -> None:
        if self._ins is not None:
            return
        parts = [
            "chrom",
            "bp_start",
            "bp_end",
            "after",
            "block_start",
            "block_end",
            "first",
            "last",
            "window_start",
            "window_end",
            "width",
            "q_low",
            "q_high",
            "n_reads",
            "n_edges",
            "n_edges_both_in",
            "n_reads_both_in",
            "ref_ll",
        ]
        for size in sizes:
            parts.append(f"hom_{size}")
            parts.append(f"het_{size}")
        parts.append("chosen")
        parts.append("chosen_logged")
        parts.extend(
            [
                "q99",
                "width_q99",
                "ref_ll_q99",
                "best_q99",
                "chosen_q99",
                "ref_ll_both",
                "best_both",
                "chosen_both",
                "ref_ll_both_q99",
                "best_both_q99",
                "chosen_both_q99",
            ]
        )
        self._ins_header = "\t".join(parts)
        self._ins = self._open("ins_test.tsv", self._ins_header)
        self._sizes = list(sizes)

    def _write_ins_row(self, bp, after, block_end, detail, width, libs, chosen, shadows) -> None:
        q_low = int(libs[0].q_low) if libs else "NA"
        q_high = int(libs[0].q_high) if libs else "NA"
        if detail is None:
            fields = [
                self.chrom,
                str(int(bp.start)),
                str(int(bp.end)),
                _na(after),
                "NA",
                _na(block_end),
                "NA",
                "NA",
                "NA",
                "NA",
                _na(width),
                _na(q_low),
                _na(q_high),
                "0",
                "0",
                "0",
                "0",
                "NA",
            ]
            for _size in self._sizes:
                fields.extend(("NA", "NA"))
            fields.append(str(int(chosen)))
            fields.append("NA")
            fields.extend(["NA"] * 11)
        else:
            cache = detail["cache"]
            fields = [
                self.chrom,
                str(int(bp.start)),
                str(int(bp.end)),
                _na(after),
                _na(detail["block_start"]),
                _na(detail["block_end"]),
                str(detail["first"]),
                str(detail["last"]),
                str(detail["window_start"]),
                str(detail["window_end"]),
                str(int(width)),
                _na(q_low),
                _na(q_high),
                str(detail["n_reads"]),
                str(detail["n_edges"]),
                str(detail["n_edges_both_in"]),
                str(detail["n_reads_both_in"]),
                _fmt(detail["ref_ll"]),
            ]
            for size in self._sizes:
                hom, het = cache.get(size, (None, None))
                fields.append(_fmt(hom))
                fields.append(_fmt(het))
            fields.append(str(int(chosen)))
            fields.append(_na(detail.get("chosen_logged")))
            fields.extend(_shadow_fields(shadows))
        assert self._ins is not None
        self._ins.write("\t".join(fields) + "\n")
        self._ins.flush()

    def write_loci(self, graph, merged, pending, evaluated, inserted) -> None:
        pending_at = {span: i for i, span in enumerate(pending)}
        inserted_at = {after for after, _size in inserted}
        for start, end in merged:
            if start >= len(graph.blocks) or end >= len(graph.blocks):
                continue
            start_bp = int(graph.blocks[start].start)
            end_bp = int(graph.blocks[end].end)
            if not self.overlaps(start_bp, end_bp):
                continue
            # Locus ends are inclusive block indexes (expand_locus / decompose).
            covers_insert = any(start <= after <= end for after in inserted_at)
            if not covers_insert and not _locus_touches_insertion(graph, start, end):
                continue
            discarded = "0"
            reason = "NA"
            n_paths = "NA"
            chosen = "NA"
            score = "NA"
            written = "0"
            idx = pending_at.get((start, end))
            if idx is None:
                discarded = "1"
                reason = f"only {end - start + 1} reference blocks"
            else:
                notes, row = evaluated[idx]
                status, n_found = _locus_note(notes)
                if row is None:
                    discarded = "1"
                    reason = status or "no call"
                    n_paths = n_found
                else:
                    values = row.as_dict()
                    n_paths = values.get("num_paths", n_found)
                    chosen = values.get("rearrangement", "NA")
                    score = values.get("score_vs_ref", "NA")
                    written = "1"
            assert self._locus is not None
            self._locus.write(
                "\t".join(
                    [
                        self.chrom,
                        str(start),
                        str(end),
                        str(start_bp),
                        str(end_bp),
                        discarded,
                        reason,
                        _na(n_paths),
                        chosen,
                        score,
                        written,
                    ]
                )
                + "\n"
            )
        self._locus.flush()


def open_trace(chrom: str) -> InsTrace | None:
    directory = os.environ.get("ARCSV2_TRACE_INS")
    if not directory:
        return None
    return InsTrace(directory, chrom)


def _clusters_from_clips(clips) -> list:
    from arcsv2.engine.breakpoints import Softclip, cluster_softclips

    if clips is None or len(clips) == 0:
        return []
    first = clips[0]
    if not isinstance(first, Softclip):
        return []
    return cluster_softclips(list(clips))


def _locus_touches_insertion(graph, start: int, end: int) -> bool:
    from arcsv2.engine.caller import _touches_insertion

    return _touches_insertion(graph, start, end)


def _locus_note(notes: list[str]) -> tuple[str, str]:
    for note in notes:
        parts = note.split("\t")
        if parts and parts[0] == "locus" and len(parts) >= 5:
            return parts[3], parts[4]
    if notes:
        return notes[-1], "NA"
    return "NA", "NA"


def _both_in(edge, first: int, last_exclusive: int) -> bool:
    last = last_exclusive - 1
    left, right = edge.u // 2, edge.v // 2
    return first <= left <= last and first <= right <= last


def _edge_stats(reads, first: int, last: int) -> tuple[int, int, int, int]:
    edges = []
    seen = set()
    both_edges = 0
    both_reads = 0
    for edge, _ridx in reads:
        key = edge.key()
        if key not in seen:
            seen.add(key)
            edges.append(edge)
            if _both_in(edge, first, last):
                both_edges += 1
        if _both_in(edge, first, last):
            both_reads += 1
    return len(reads), len(edges), both_edges, both_reads


def _score_window(graph, after, first, last, reads, sizes, libs, pi):
    from arcsv2.engine.caller import _insertion_test_window
    from arcsv2.engine.graph import Graph
    from arcsv2.engine.likelihood import _ReadRow, log_diploid, log_haploid, score_path

    if last <= first or not reads:
        return None
    ref_blocks, test_blocks, _new, ref_path, test_path, local_reads = _insertion_test_window(
        graph, first, last, after, reads
    )
    rows = [_ReadRow.from_view(edge, edge.reads[ridx]) for edge, ridx in local_reads]
    ref_scored = score_path(ref_path, Graph(ref_blocks), libs, local_reads, rows=rows)
    ref_ll = log_haploid(ref_scored, pi)
    cache: dict[int, tuple[float, float]] = {}
    temp = Graph(test_blocks)
    ins_block = test_blocks[-1]
    best_ll = ref_ll
    best_size = 0
    best_hom = True
    for size in sizes:
        ins_block.insertion_len = size
        test_scored = score_path(test_path, temp, libs, local_reads, rows=rows)
        hom = log_haploid(test_scored, pi)
        het = log_diploid(ref_scored, test_scored, pi, 0.5)
        cache[size] = (hom, het)
        if hom >= best_ll and hom >= het:
            best_ll = hom
            best_size = size
            best_hom = True
        elif het > best_ll and het > hom:
            best_ll = het
            best_size = size
            best_hom = False
    chosen = 0
    if best_size > 0 and best_ll > ref_ll:
        winner = best_ll
        chosen = best_size
        for size in sizes:
            hom, het = cache[size]
            score = hom if best_hom else het
            if score == winner:
                chosen = size
                break
    return {
        "ref_ll": ref_ll,
        "best_ll": best_ll,
        "cache": cache,
        "chosen": chosen,
    }


def _score_detail(graph, after, width, sizes, libs, pi, sorted_edges, by_block, n_ref):
    from arcsv2.engine.caller import _blocks_near, _reads_touching_sorted

    del n_ref
    first, last = _blocks_near(graph.blocks, after, width)
    if last <= first:
        return None
    reads = _reads_touching_sorted(graph, first, last - 1, sorted_edges, by_block=by_block)
    n_reads, n_edges, n_both, n_reads_both = _edge_stats(reads, first, last)
    scored = _score_window(graph, after, first, last, reads, sizes, libs, pi)
    block_start = int(graph.blocks[after].start) if after < len(graph.blocks) else None
    block_end = int(graph.blocks[after].end)
    window_start = int(graph.blocks[first].start)
    window_end = int(graph.blocks[last - 1].end)
    detail = {
        "first": first,
        "last": last,
        "block_start": block_start,
        "block_end": block_end,
        "window_start": window_start,
        "window_end": window_end,
        "n_reads": n_reads,
        "n_edges": n_edges,
        "n_edges_both_in": n_both,
        "n_reads_both_in": n_reads_both,
        "ref_ll": None if scored is None else scored["ref_ll"],
        "cache": {} if scored is None else scored["cache"],
        "chosen_logged": 0 if scored is None else int(scored["chosen"]),
    }
    return detail


def _shadow_one(graph, after, width, both: bool, libs, pi, sorted_edges, by_block):
    from arcsv2.engine.caller import _blocks_near, _reads_touching_sorted, insertion_test_sizes

    if width <= 0:
        return {"ref_ll": None, "best_ll": None, "chosen": None, "width": width}
    first, last = _blocks_near(graph.blocks, after, width)
    sizes = insertion_test_sizes(width)
    reads = []
    if last > first:
        reads = _reads_touching_sorted(graph, first, last - 1, sorted_edges, by_block=by_block)
        if both:
            reads = [item for item in reads if _both_in(item[0], first, last)]
    scored = _score_window(graph, after, first, last, reads, sizes, libs, pi)
    if scored is None:
        return {"ref_ll": None, "best_ll": None, "chosen": 0, "width": width}
    return {
        "ref_ll": scored["ref_ll"],
        "best_ll": scored["best_ll"],
        "chosen": scored["chosen"],
        "width": width,
    }


def _shadows(graph, after, width, libs, pi, sorted_edges, by_block, n_ref):
    del n_ref
    q99 = quantile_from_cdf(libs[0].cdf, 0.99) if libs and libs[0].cdf else 0
    width_q99 = int(1.1 * q99) if q99 else 0
    return {
        "q99": q99,
        "q99_only": _shadow_one(
            graph, after, width_q99, False, libs, pi, sorted_edges, by_block
        ),
        "both": _shadow_one(graph, after, width, True, libs, pi, sorted_edges, by_block),
        "both_q99": _shadow_one(
            graph, after, width_q99, True, libs, pi, sorted_edges, by_block
        ),
    }


def _shadow_fields(shadows: dict) -> list[str]:
    if not shadows:
        return ["NA"] * 11
    q99_only = shadows["q99_only"]
    both = shadows["both"]
    both_q99 = shadows["both_q99"]
    return [
        _na(shadows.get("q99")),
        _na(q99_only.get("width")),
        _fmt(q99_only.get("ref_ll")),
        _fmt(q99_only.get("best_ll")),
        _na(q99_only.get("chosen")),
        _fmt(both.get("ref_ll")),
        _fmt(both.get("best_ll")),
        _na(both.get("chosen")),
        _fmt(both_q99.get("ref_ll")),
        _fmt(both_q99.get("best_ll")),
        _na(both_q99.get("chosen")),
    ]
