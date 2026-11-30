"""cluster_drps stays identical to the pre-skip-list scan, including on a 20k component."""

from __future__ import annotations

import random
import time

from arcsv2.engine.breakpoints import (
    Drp,
    cluster_drps,
    compatible,
    fully_compatible,
    ins_cluster_ok,
    largest_cliques,
)


def _cluster_drps_reference(
    pairs: list[Drp],
    max_distance: float,
    ins_slop: int = 20,
    max_cluster_size: int = 80,
    ins_cluster_slop: int = 25,
) -> tuple[list[list[Drp]], list[str]]:
    """Previous ``cluster_drps``: full window scan and pairwise full-compatibility.

    Kept as the oracle. Member order, clusters, and logs must match the new scan.
    """
    ordered = sorted(pairs, key=lambda d: (d.a, d.b, d.insert, d.index))
    logs: list[str] = []
    n = len(ordered)
    seen = [False] * n
    clusters: list[list[Drp]] = []

    def neighbors(i: int) -> list[int]:
        out: list[int] = []
        ai = ordered[i].a
        j = i - 1
        while j >= 0 and not (ai - ordered[j].a > max_distance):
            if compatible(ordered[i], ordered[j], max_distance, ins_slop):
                out.append(j)
            j -= 1
        j = i + 1
        while j < n and not (ordered[j].a - ai > max_distance):
            if compatible(ordered[i], ordered[j], max_distance, ins_slop):
                out.append(j)
            j += 1
        return out

    for i in range(n):
        if seen[i]:
            continue
        stack = [i]
        seen[i] = True
        comp = [i]
        while stack:
            u = stack.pop()
            for v in neighbors(u):
                if not seen[v]:
                    seen[v] = True
                    stack.append(v)
                    comp.append(v)
        members = [ordered[k] for k in comp]
        if len(members) < 2:
            continue
        if len(members) > max_cluster_size:
            fully = all(
                compatible(members[a], members[b], max_distance, ins_slop)
                for a in range(len(members))
                for b in range(a + 1, len(members))
            )
            logs.append(f"component size {len(members)} exceeded cap {max_cluster_size}")
            if fully:
                clusters.append(sorted(members, key=lambda d: d.index))
            continue
        cliques, hit = largest_cliques(members, max_distance, ins_slop, node_cap=max_cluster_size)
        if hit:
            logs.append(f"clique search cap hit on component of {len(members)}")
        clusters.extend(cliques)
    if pairs and pairs[0].type == "Ins":
        clusters = [c for c in clusters if ins_cluster_ok(c, ins_cluster_slop)]
    clusters.sort(key=lambda cl: tuple(d.index for d in cl))
    return clusters, logs


def _pairwise(members: list[Drp], max_distance: float, ins_slop: int = 20) -> bool:
    n = len(members)
    return all(
        compatible(members[i], members[j], max_distance, ins_slop)
        for i in range(n)
        for j in range(i + 1, n)
    )


def test_non_ins_full_compat_matches_pairwise_including_equal_coordinates():
    rng = random.Random(20261129)
    same_ab = [Drp("Del", 10, 10, 0, i) for i in range(6)]
    assert fully_compatible(same_ab, 100) is False
    assert fully_compatible(same_ab, 100) == _pairwise(same_ab, 100)

    identical = [Drp("Dup", 10, 40, 0, i) for i in range(8)]
    assert fully_compatible(identical, 0) is True
    assert fully_compatible(identical, 0) == _pairwise(identical, 0)

    touch = [Drp("Del", 0, 10, 0, 0), Drp("Del", 10, 20, 0, 1)]
    assert fully_compatible(touch, 100) is False
    assert fully_compatible(touch, 100) == _pairwise(touch, 100)

    span = [Drp("InvL", i, 100, 0, i) for i in range(5)]
    assert fully_compatible(span, 4) is True
    assert fully_compatible(span, 3) is False
    assert fully_compatible(span, 4) == _pairwise(span, 4)
    assert fully_compatible(span, 3) == _pairwise(span, 3)

    for n in (2, 3, 5, 8, 16):
        for _ in range(40):
            kind = rng.choice(["Del", "Dup", "InvL", "InvR"])
            members = []
            for i in range(n):
                a = rng.randint(0, 30)
                b = a + rng.randint(0, 30)
                members.append(Drp(kind, a, b, rng.randint(0, 8), i))
            distance = rng.choice([0, 1, 2.5, 5, 10, 100])
            assert fully_compatible(members, distance) == _pairwise(members, distance)


def _assert_same(pairs, max_distance, **kwargs):
    new, new_logs = cluster_drps(pairs, max_distance, **kwargs)
    old, old_logs = _cluster_drps_reference(pairs, max_distance, **kwargs)
    assert new_logs == old_logs
    assert new == old


def test_cluster_drps_matches_reference_on_random_dense_sets():
    rng = random.Random(7)
    for kind in ("Del", "Dup", "InvL", "InvR", "Ins"):
        pairs = []
        for i in range(400):
            a = rng.randint(0, 1500)
            b = a + rng.randint(0, 60)
            pairs.append(Drp(kind, a, b, rng.randint(-30, 200), i))
        rng.shuffle(pairs)
        _assert_same(pairs, 50)

    dense = []
    for i in range(800):
        a = rng.randint(0, 20)
        b = 5_000 + rng.randint(0, 40)
        dense.append(Drp("Dup", a, b, rng.randint(0, 20), i))
    rng.shuffle(dense)
    _assert_same(dense, 30)

    mixed = []
    index = 0
    for kind in ("Del", "Dup", "Ins", "InvR"):
        for _ in range(40):
            a = rng.randint(0, 300)
            mixed.append(Drp(kind, a, a + rng.randint(0, 40), 15, index))
            index += 1
    rng.shuffle(mixed)
    _assert_same(mixed, 40)

    kept = [Drp("Del", 100, 500, 40, i) for i in range(500)]
    _assert_same(kept, 50, max_cluster_size=80)
    clusters, logs = cluster_drps(kept, 50, max_cluster_size=80)
    assert logs == ["component size 500 exceeded cap 80"]
    assert [d.index for d in clusters[0]] == list(range(500))

    ins = [Drp("Ins", 100, 140, 20, i) for i in range(120)]
    _assert_same(ins, 50, ins_slop=20, ins_cluster_slop=25)


def test_dense_pileup_of_thousands_matches_reference():
    """Near-identical ``a`` values, connected, not fully compatible."""
    pairs = [Drp("Dup", 1_000 + (i % 30), 20_000 + (i % 250), 500, i) for i in range(2_000)]
    started = time.perf_counter()
    _assert_same(pairs, 100, max_cluster_size=80)
    assert time.perf_counter() - started < 45
    _clusters, logs = cluster_drps(pairs, 100, max_cluster_size=80)
    assert logs == ["component size 2000 exceeded cap 80"]
    assert _clusters == []


def test_twenty_k_connected_component_matches_reference():
    """A chain of ≥20k DRPs: locally compatible, not fully compatible.

    Each step is within ``max_distance``, so the component is connected. The
    span of ``a`` is far larger than ``max_distance``, so the cap drops it.
    Windows stay local, so the reference scan finishes in seconds.
    """
    n = 20_000
    pairs = [Drp("Dup", i * 100, i * 100 + 10_000, 1_000, i) for i in range(n)]
    started = time.perf_counter()
    new, new_logs = cluster_drps(pairs, max_distance=500, max_cluster_size=80)
    old, old_logs = _cluster_drps_reference(pairs, max_distance=500, max_cluster_size=80)
    elapsed = time.perf_counter() - started
    assert new == old == []
    assert new_logs == old_logs == [f"component size {n} exceeded cap 80"]
    assert elapsed < 30
