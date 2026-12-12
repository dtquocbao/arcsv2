"""Insertion-stage speedups keep the same indexes, rows, and scores."""

from __future__ import annotations

import os
import random
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from arcsv2.engine.breakpoints import Breakpoint
from arcsv2.engine.caller import (
    _boundary_index,
    _boundary_tables,
    _edges_by_block,
    _reads_touching_sorted,
    _remap_edge_for_insertion,
    _score_one_insertion,
)
from arcsv2.engine.graph import (
    ER_DISTANT,
    ER_HANGING,
    ER_IN_LIKELIHOOD,
    Block,
    Edge,
    EdgeRead,
    EdgeReadStore,
    Graph,
    in_node,
    out_node,
)
from arcsv2.engine.library import fit_library
from arcsv2.engine.likelihood import (
    _ReadRow,
    log_diploid,
    log_haploid,
    score_path,
)

ROOT = Path(__file__).resolve().parents[1]


def _old_boundary_index(blocks: list[Block], bp: Breakpoint) -> int | None:
    for b in range(len(blocks) - 1):
        if blocks[b].is_insertion or blocks[b + 1].is_insertion or blocks[b + 1].gap_left:
            continue
        if bp.start < blocks[b + 1].start and bp.end > blocks[b].end:
            return b
    return None


def _old_remap_node(node: int, lo: int) -> int:
    return in_node(node // 2 - lo) if node % 2 == 0 else out_node(node // 2 - lo)


def _old_remap_adj(adj, lo):
    if adj is None:
        return None
    return tuple(_old_remap_node(n, lo) for n in adj)


def _old_remap_edge(edge: Edge, lo: int) -> Edge:
    remapped = Edge(
        u=_old_remap_node(edge.u, lo),
        v=_old_remap_node(edge.v, lo),
        support=edge.support,
        reference=edge.reference,
        store=edge.store,
        read_start=edge.read_start,
        read_end=edge.read_end,
        _reads=None if edge.store is not None else list(edge._reads or ()),
    )
    if edge.store is not None:
        overrides = {}
        for i in range(len(remapped.reads)):
            read = edge.reads[i]
            if read.adj1 is None and read.adj2 is None:
                continue
            overrides[i] = (_old_remap_adj(read.adj1, lo), _old_remap_adj(read.adj2, lo))
        remapped._adj_override = overrides or None
    else:
        reads = []
        for read in edge._reads or ():
            if read.adj1 is None and read.adj2 is None:
                reads.append(read)
            else:
                reads.append(
                    EdgeRead(
                        offset=read.offset,
                        lib_id=read.lib_id,
                        pmapped=read.pmapped,
                        hanging=read.hanging,
                        mapq=read.mapq,
                        kind=read.kind,
                        discordant=read.discordant,
                        distant=read.distant,
                        mate_len=read.mate_len,
                        supports_adjacency=read.supports_adjacency,
                        adj1=_old_remap_adj(read.adj1, lo),
                        adj2=_old_remap_adj(read.adj2, lo),
                        in_likelihood=read.in_likelihood,
                    )
                )
        remapped._reads = reads
    return remapped


def _old_reads_touching_sorted(graph, first, last_inclusive, sorted_edges, by_block=None):
    if by_block is not None:
        seen: set[tuple[int, int]] = set()
        local = []
        for block in range(first, last_inclusive + 1):
            for edge in by_block.get(block, []):
                key = edge.key()
                if key in seen:
                    continue
                seen.add(key)
                local.append(edge)
        local.sort(key=lambda item: item.key())
        edges = local
    else:
        edges = sorted_edges
    index = []
    for edge in edges:
        if by_block is None:
            if edge.u // 2 > last_inclusive and edge.v // 2 > last_inclusive:
                continue
            if edge.u // 2 < first and edge.v // 2 < first:
                continue
        if edge.u // 2 >= len(graph.blocks) or edge.v // 2 >= len(graph.blocks):
            continue
        if graph.blocks[edge.u // 2].is_insertion or graph.blocks[edge.v // 2].is_insertion:
            continue
        if edge.u // 2 > last_inclusive and edge.v // 2 > last_inclusive:
            continue
        if edge.u // 2 < first and edge.v // 2 < first:
            continue
        for i in range(len(edge.reads)):
            if not edge.reads[i].in_likelihood:
                continue
            index.append((edge, i))
    return index


def _old_score_one_insertion(graph, bp, n_ref, width, sizes, libs, pi, sorted_edges, by_block):
    from arcsv2.engine.caller import (
        _blocks_near,
        _insertion_pos,
        _path_through,
    )

    after = _old_boundary_index(graph.blocks[:n_ref], bp)
    pos = _insertion_pos(graph.blocks, after, n_ref, bp)
    if after is None:
        return None, 0, 0, pos
    first, last = _blocks_near(graph.blocks, after, width)
    if last <= first:
        return after, 0, 0, pos
    reads = _old_reads_touching_sorted(graph, first, last - 1, sorted_edges, by_block=by_block)
    n_reads = len(reads)
    if not reads:
        return after, 0, n_reads, pos
    lo = first - 1 if first > 0 else first
    hi = last
    if last < len(graph.blocks) and not graph.blocks[last].is_insertion:
        hi = last + 1
    ref_blocks = list(graph.blocks[lo:hi])
    test_blocks = ref_blocks + [Block(0, 0, is_insertion=True, insertion_len=0)]
    new_local = len(test_blocks) - 1
    first_l, after_l, last_l = first - lo, after - lo, last - lo
    ref_path = _path_through(first_l, last_l - 1)
    test_path = (
        _path_through(first_l, after_l)
        + (in_node(new_local), out_node(new_local))
        + _path_through(after_l + 1, last_l - 1)
    )
    edge_map: dict[int, Edge] = {}
    local_reads = []
    for edge, ridx in reads:
        remapped = edge_map.get(id(edge))
        if remapped is None:
            remapped = _old_remap_edge(edge, lo)
            edge_map[id(edge)] = remapped
        local_reads.append((remapped, ridx))
    rows = [_ReadRow.from_view(edge, edge.reads[ridx]) for edge, ridx in local_reads]
    ref_scored = score_path(ref_path, Graph(ref_blocks), libs, local_reads, rows=rows)
    ref_ll = log_haploid(ref_scored, pi)
    best_ll = ref_ll
    best_size = 0
    best_hom = True
    score_cache: dict[int, tuple[float, float]] = {}
    temp = Graph(test_blocks)
    ins_block = test_blocks[-1]
    for size in sizes:
        ins_block.insertion_len = size
        test_scored = score_path(test_path, temp, libs, local_reads, rows=rows)
        hom = log_haploid(test_scored, pi)
        het = log_diploid(ref_scored, test_scored, pi, 0.5)
        score_cache[size] = (hom, het)
        if hom >= best_ll and hom >= het:
            best_ll = hom
            best_size = size
            best_hom = True
        elif het > best_ll and het > hom:
            best_ll = het
            best_size = size
            best_hom = False
    if best_size <= 0 or best_ll <= ref_ll:
        return after, 0, n_reads, pos
    winner = best_ll
    chosen = best_size
    for size in sizes:
        hom, het = score_cache[size]
        score = hom if best_hom else het
        if score == winner:
            chosen = size
            break
    return after, chosen, n_reads, pos


def _random_blocks(rng: random.Random, n: int) -> list[Block]:
    blocks = []
    cursor = 0
    for i in range(n):
        gap = 0 if rng.random() > 0.15 else rng.randint(1, 40)
        cursor += gap
        span = rng.randint(5, 200)
        blocks.append(Block(cursor, cursor + span, gap_left=gap > 0 and i > 0))
        cursor += span
    return blocks


def test_boundary_index_matches_the_linear_scan():
    rng = random.Random(5)
    blocks = _random_blocks(rng, 60)
    # An insertion inside the counted prefix makes the ends non-monotonic.
    blocks.insert(8, Block(0, 0, is_insertion=True, insertion_len=15))
    n_ref = sum(1 for block in blocks if not block.is_insertion)
    blocks.append(Block(0, 0, is_insertion=True, insertion_len=30))
    tables = _boundary_tables(blocks, n_ref)
    positions = [-5, 0]
    for block in blocks[:n_ref]:
        positions.extend((block.start - 1, block.start, block.end - 1, block.end, block.end + 1))
    positions.extend(rng.randint(-10, blocks[n_ref - 1].end + 20) for _ in range(300))
    for pos in positions:
        for end in (pos, pos + 1, pos + 17):
            bp = Breakpoint(pos, end)
            old = _old_boundary_index(blocks[:n_ref], bp)
            assert _boundary_index(blocks, bp, n_ref) == old
            assert _boundary_index(blocks, bp, n_ref, tables) == old
    assert _boundary_index(blocks, Breakpoint(0, 1), 1) is None
    assert _old_boundary_index(blocks[:1], Breakpoint(0, 1)) is None


def _store_for(rows: list[dict]) -> EdgeReadStore:
    n = len(rows)
    flat: list[int] = []
    adj1_ptr = np.full(n, -1, np.int32)
    adj1_len = np.zeros(n, np.int32)
    adj2_ptr = np.full(n, -1, np.int32)
    adj2_len = np.zeros(n, np.int32)
    flags = np.zeros(n, np.int32)
    for i, row in enumerate(rows):
        flags[i] = row["flags"]
        for key, ptr, length in (
            ("adj1", adj1_ptr, adj1_len),
            ("adj2", adj2_ptr, adj2_len),
        ):
            adj = row.get(key)
            if not adj:
                continue
            ptr[i] = len(flat)
            length[i] = len(adj)
            flat.extend(adj)
    return EdgeReadStore(
        offset=np.asarray([row["offset"] for row in rows], np.int32),
        lib_id=np.zeros(n, np.int32),
        pmapped=np.asarray([row["pmapped"] for row in rows], np.float64),
        mapq=np.full(n, 60, np.int32),
        kind=np.zeros(n, np.int8),
        flags=flags,
        mate_len=np.asarray([row.get("mate_len", 0) for row in rows], np.int32),
        adj1_ptr=adj1_ptr,
        adj1_len=adj1_len,
        adj2_ptr=adj2_ptr,
        adj2_len=adj2_len,
        adj_flat=np.asarray(flat, np.int32),
        orientation=np.ones(n, np.int8),
    )


def _window_graph() -> tuple[Graph, list, dict]:
    blocks = [Block(i * 100, (i + 1) * 100) for i in range(24)]
    blocks[6] = Block(600, 700, gap_left=True)
    rows = []
    specs = []
    for edge_i, (u, v) in enumerate(
        ((1, 2), (5, 8), (9, 10), (11, 14), (20, 40), (3, 21))
    ):
        start = len(rows)
        for r in range(8):
            flags = ER_IN_LIKELIHOOD
            adj1 = adj2 = None
            mate_len = 0
            pmapped = 0.8
            if r % 5 == 0:
                flags = 0
            elif r % 5 == 1:
                flags |= ER_HANGING
                mate_len = 100
            elif r % 5 == 2:
                flags |= ER_HANGING | ER_DISTANT
                mate_len = 90
                pmapped = 0.4
            elif r % 5 == 3:
                adj1 = (u, u + 1, v)
                adj2 = (v, v + 1)
            rows.append(
                {"offset": 10 + r, "pmapped": pmapped, "flags": flags, "mate_len": mate_len, "adj1": adj1, "adj2": adj2}
            )
        specs.append((u, v, start, len(rows)))
    store = _store_for(rows)
    graph = Graph(blocks, edge_reads=store)
    for u, v, start, end in specs:
        key = (u, v) if u < v else (v, u)
        graph.edges[key] = Edge(key[0], key[1], support=1, store=store, read_start=start, read_end=end)
    # A Python-list edge, so the non-CSR branch is covered too.
    listed = Edge(7, 15, support=1)
    listed.reads.append(EdgeRead(4, 0, 0.5, False, 60, "pe", adj1=(7, 8), adj2=(14, 15)))
    listed.reads.append(EdgeRead(6, 0, 0.2, True, 40, "pe", in_likelihood=False, mate_len=80))
    graph.edges[listed.key()] = listed
    sorted_edges = sorted(graph.edges.values(), key=lambda item: item.key())
    return graph, sorted_edges, _edges_by_block(graph)


def _row_fields(row: _ReadRow) -> tuple:
    return (
        row.offset,
        row.lib_id,
        row.pmapped,
        row.hanging,
        row.distant,
        row.mate_len,
        row.adj1,
        row.adj2,
        row.u,
        row.v,
    )


def test_reads_and_remap_match_the_view_path():
    graph, sorted_edges, by_block = _window_graph()
    old = _old_reads_touching_sorted(graph, 4, 12, sorted_edges, by_block)
    new = _reads_touching_sorted(graph, 4, 12, sorted_edges, by_block)
    assert [(edge.key(), i) for edge, i in new] == [(edge.key(), i) for edge, i in old]
    assert _reads_touching_sorted(graph, 4, 12, sorted_edges, by_block=None) == [
        (edge, i)
        for edge, i in _old_reads_touching_sorted(graph, 4, 12, sorted_edges, None)
    ]
    lo = 2
    for edge, _i in old:
        before = edge.key()
        old_edge = _old_remap_edge(edge, lo)
        new_edge = _remap_edge_for_insertion(edge, lo, {})
        assert (new_edge.u, new_edge.v) == (old_edge.u, old_edge.v)
        assert new_edge.key() == (min(new_edge.u, new_edge.v), max(new_edge.u, new_edge.v))
        assert edge.key() == before
        assert edge.shell_copy().key() == before
        for i in range(len(old_edge.reads)):
            old_row = _ReadRow.from_view(old_edge, old_edge.reads[i])
            new_row = _ReadRow.from_view(new_edge, new_edge.reads[i])
            assert _row_fields(new_row) == _row_fields(old_row)


def test_score_one_insertion_matches_the_old_pipeline():
    graph, sorted_edges, by_block = _window_graph()
    lib = fit_library([400] * 30, read_len_short=100, read_len_long=100)
    lib.class_probs = [0.7, 0.1, 0.05, 0.1, 0.05]
    n_ref = len(graph.blocks)
    tables = _boundary_tables(graph.blocks, n_ref)
    bp = Breakpoint(graph.blocks[8].end - 5, graph.blocks[8].end + 5)
    width = 800
    sizes = [32, 100, 316]
    old = _old_score_one_insertion(
        graph, bp, n_ref, width, sizes, [lib], 0.01, sorted_edges, by_block
    )
    new = _score_one_insertion(
        graph, bp, n_ref, width, sizes, [lib], 0.01, sorted_edges, by_block, tables
    )
    assert new == old
    assert _score_one_insertion(
        graph, bp, n_ref, width, sizes, [lib], 0.01, sorted_edges, by_block, None
    ) == old


def _bash() -> str | None:
    git_bash = Path(r"C:\Program Files\Git\bin\bash.exe")
    if git_bash.is_file():
        return str(git_bash)
    found = shutil.which("bash")
    if found and "system32" not in found.lower():
        return found
    return None


@pytest.mark.skipif(_bash() is None, reason="bash is not installed")
def test_publish_sh_requires_version_tag():
    text = (ROOT / "scripts" / "publish_ghcr.sh").read_text(encoding="utf-8")
    assert "VERSION_TAG:-1.6.1" not in text
    assert "VERSION_TAG is required" in text
    env = dict(os.environ)
    env.pop("VERSION_TAG", None)
    proc = subprocess.run(
        [_bash(), str(ROOT / "scripts" / "publish_ghcr.sh")],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )
    assert proc.returncode != 0
    assert "VERSION_TAG is required" in proc.stderr


def test_publish_ps1_requires_version_tag():
    text = (ROOT / "scripts" / "publish_ghcr.ps1").read_text(encoding="utf-8")
    assert '"1.6.1"' not in text
    assert "VERSION_TAG is required" in text
    exe = shutil.which("powershell") or shutil.which("pwsh")
    if exe is None:
        pytest.skip("powershell is not installed")
    env = dict(os.environ)
    env.pop("VERSION_TAG", None)
    proc = subprocess.run(
        [
            exe,
            "-NoProfile",
            "-File",
            str(ROOT / "scripts" / "publish_ghcr.ps1"),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )
    assert proc.returncode != 0
    combined = proc.stderr + proc.stdout
    assert "VERSION_TAG is required" in combined
