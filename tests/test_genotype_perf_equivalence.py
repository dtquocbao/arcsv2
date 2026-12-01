"""Genotype speedups keep the same read order and the same floats."""

from __future__ import annotations

from arcsv2.engine.caller import (
    _edge_in_locus,
    _edges_by_block,
    _locus_view,
)
from arcsv2.engine.graph import Block, EdgeRead, Graph, create_blocks
from arcsv2.engine.library import fit_library
from arcsv2.engine.likelihood import (
    _hap_blocks,
    _ReadRow,
    genotype_locus,
    reference_path,
    score_path,
)


def _lib():
    lib = fit_library([400] * 40, read_len_short=100, read_len_long=100)
    lib.class_probs = [0.7, 0.1, 0.05, 0.1, 0.05]
    return lib


def _read(**kwargs) -> EdgeRead:
    base = dict(offset=20, lib_id=0, pmapped=0.8, hanging=False, mapq=60, kind="pe")
    base.update(kwargs)
    return EdgeRead(**base)


def _graph(reverse_edges: bool = False) -> tuple[Graph, tuple[int, ...]]:
    """Five reference blocks, one novel insertion, and edges outside the locus."""
    blocks = create_blocks([(100, 101), (300, 301), (500, 501)], 800)
    blocks.append(Block(0, 0, is_insertion=True, insertion_len=40))
    graph = Graph(blocks)
    ins = len(blocks) - 1
    # Locus is blocks 0..2. Edges past block 2 must be ignored by the sort.
    specs = [
        (0, 1, [_read(offset=15, pmapped=0.9), _read(hanging=True, mate_len=100, offset=4)]),
        (
            2,
            3,
            [
                _read(offset=30, distant=True, hanging=True, mate_len=90, pmapped=0.4),
                _read(offset=8, adj1=(0, 1), adj2=(2, 3), pmapped=0.55),
            ],
        ),
        (1, 2, [_read(offset=50, in_likelihood=False), _read(offset=12, pmapped=0.2)]),
        (4, 5, [_read(offset=3)]),
        (ins * 2, 3, [_read(offset=6, hanging=True, mate_len=80)]),
        (6, 7, [_read(offset=1, pmapped=0.1)]),
    ]
    if reverse_edges:
        specs = list(reversed(specs))
    for u, v, reads in specs:
        for read in reads:
            graph.add_edge(u, v, support=1, read=read)
    return graph, reference_path(0, 2)


def test_rows_match_score_path_and_hap_is_optional():
    lib = _lib()
    graph, ref = _graph()
    paths = [ref, (0, 1, 2, 3), (0, 1, 4, 5, 2, 3)]
    locus_blocks = {node // 2 for node in ref}
    read_index = []
    for edge in sorted(graph.edges.values(), key=lambda item: item.key()):
        if edge.u // 2 not in locus_blocks or edge.v // 2 not in locus_blocks:
            continue
        for i in range(len(edge.reads)):
            if edge.reads[i].in_likelihood:
                read_index.append((edge, i))
    rows = [_ReadRow.from_view(edge, edge.reads[i]) for edge, i in read_index]
    for path in paths:
        plain = score_path(path, graph, [lib], read_index)
        cached = score_path(path, graph, [lib], read_index, rows=rows)
        assert cached.read_p == plain.read_p
        assert cached.log_g == plain.log_g
        assert cached.g == plain.g

    hap = _hap_blocks(graph.blocks)
    without = genotype_locus(paths, ref, graph, [lib], pi=0.01)
    with_hap = genotype_locus(paths, ref, graph, [lib], pi=0.01, hap=hap)
    assert without == with_hap
    assert without is not None
    # Edge insertion order must not change the floats. Keys are unique.
    other, _ = _graph(reverse_edges=True)
    again = genotype_locus(paths, ref, other, [lib], pi=0.01, hap=_hap_blocks(other.blocks))
    assert again == without


def test_locus_view_keeps_edge_order_and_shares_blocks():
    graph, _ref = _graph()
    index = _edges_by_block(graph)
    start, end = 0, 2
    chosen = []
    for block in range(start, end + 1):
        chosen.extend(index.get(block, ()))
    for block, edges in index.items():
        if block < len(graph.blocks) and graph.blocks[block].is_insertion:
            chosen.extend(edges)
    seen: set[tuple[int, int]] = set()
    expect = []
    for edge in chosen:
        key = edge.key()
        if key in seen or not _edge_in_locus(graph, edge, start, end):
            continue
        seen.add(key)
        expect.append(key)
    view = _locus_view(graph, start, end, index)
    assert list(view.edges) == expect
    assert view.blocks is graph.blocks
