"""merge_microhomology fast path must match the original all-pairs loop exactly."""
import random

import numpy as np

from arcsv2.engine.breakpoints import (
    SoftclipCluster,
    cluster_softclips_columns,
    merge_microhomology,
)


def _reference(clusters, max_distance=25):
    # Verbatim copy of the O(L x R) loop from before the fast path.
    left = [c for c in clusters if c.side == "L"]
    right = [c for c in clusters if c.side == "R"]
    used_l, used_r, out = set(), set(), []
    for i, lc in enumerate(left):
        for j, rc in enumerate(right):
            if i in used_l or j in used_r:
                continue
            if abs(lc.pos - rc.pos) > max_distance:
                continue
            if lc.aligned_start < rc.aligned_end and rc.aligned_start < lc.aligned_end:
                a, b = sorted((lc.pos, rc.pos))
                out.append((a, b if b > a else a + 1, lc.n_reads, rc.n_reads))
                used_l.add(i)
                used_r.add(j)
    for i, lc in enumerate(left):
        if i not in used_l:
            out.append((lc.pos, lc.pos + 1, lc.n_reads, 0))
    for j, rc in enumerate(right):
        if j not in used_r:
            out.append((rc.pos, rc.pos + 1, 0, rc.n_reads))
    out.sort()
    return out


def _clusters(rng, n, span, sort):
    cs = []
    for _ in range(n):
        pos = rng.randint(0, span)
        cs.append(
            SoftclipCluster(
                side=rng.choice("LR"),
                pos=pos,
                n_reads=rng.randint(1, 9),
                sum_mapq=60,
                aligned_start=pos - rng.randint(0, 300),
                aligned_end=pos + rng.randint(-50, 300),
            )
        )
    if sort:
        cs.sort(key=lambda c: (c.side, c.pos))
    else:
        rng.shuffle(cs)
    return cs


def test_random_cluster_sets_match_reference():
    rng = random.Random(7)
    for _ in range(300):
        cs = _clusters(rng, rng.randint(0, 150), rng.choice([30, 200, 2000, 10**6]), rng.random() < 0.8)
        d = rng.choice([0, 5, 25, 100])
        assert merge_microhomology(cs, d) == _reference(cs, d)


def test_real_cluster_output_matches_reference():
    rng = np.random.default_rng(3)
    n = 20000
    pos = rng.integers(0, 200000, n).astype(np.int64)
    side = rng.integers(0, 2, n).astype(np.int8)
    mapq = rng.integers(0, 61, n).astype(np.int64)
    ast = pos - rng.integers(0, 150, n)
    aen = pos + rng.integers(0, 150, n)
    cl = [c for c in cluster_softclips_columns(pos, side, mapq, ast, aen, 5) if c.n_reads >= 2]
    assert len(cl) > 1000
    assert merge_microhomology(cl, 25) == _reference(cl, 25)
