"""Pair-class counts. Direct port of orig:conditional_mappable_model.process_aggregate_mapstats.

Class order is (1, 1), (1, 0), (0, 1), (1, -1), (-1, 1). ``model_from_mapstats``
in ``library.py`` turns these counts into probabilities. This module only counts.
"""

from __future__ import annotations

from dataclasses import dataclass, field

# 1 = mapped, 0 = unmapped, -1 = distant. Same order as the original.
PAIR_CLASSES: tuple[tuple[int, int], ...] = ((1, 1), (1, 0), (0, 1), (1, -1), (-1, 1))
PAIR_CLASS_DICT: dict[tuple[int, int], int] = {pair: i for i, pair in enumerate(PAIR_CLASSES)}


@dataclass
class MapAln:
    """The fields ``process_aggregate_mapstats`` reads. ``rname`` / ``mrnm`` are chrom names."""

    mapq: int
    is_unmapped: bool
    rname: str
    pos: int
    mate_is_unmapped: bool = False
    mrnm: str = ""
    mpos: int = 0


def process_aggregate_mapstats(
    pair: tuple[MapAln, MapAln | None],
    mapstats: dict[int, int],
    min_mapq: int,
    max_distance: int,
) -> None:
    """orig:conditional_mappable_model.py::process_aggregate_mapstats.

    ``mapstats`` is class-index → count, the original ``defaultdict(int)``.
    ``aln2 is None`` is the unpaired branch (mate unmapped, mate on another
    chromosome, or the mate was never fetched). Intra-chromosomal distant
    pairs are mirrored so each end contributes when both reads were seen.
    """
    aln1, aln2 = pair
    aln1_pass = aln1.mapq >= min_mapq
    aln1_un = aln1.is_unmapped
    label: int | None = None
    add_mirror = False

    if aln2 is not None:
        aln2_pass = aln2.mapq >= min_mapq
        aln2_un = aln2.is_unmapped
        is_distant = (aln1.rname != aln2.rname) or abs(aln1.pos - aln2.pos) > max_distance
        is_intra = aln1.rname == aln2.rname
        if aln1_pass and aln2_pass and not (aln1_un or aln2_un or is_distant):
            label = PAIR_CLASS_DICT[(1, 1)]
        elif is_distant and not (aln1_un or aln2_un):
            if aln1_pass:
                label = PAIR_CLASS_DICT[(1, -1)]
            elif aln2_pass:
                label = PAIR_CLASS_DICT[(-1, 1)]
            if is_intra:
                add_mirror = True
        elif aln1_pass and not aln1_un and aln2_un:
            label = PAIR_CLASS_DICT[(1, 0)]
        elif aln2_pass and not aln2_un and aln1_un:
            label = PAIR_CLASS_DICT[(0, 1)]
    elif aln1_pass and not aln1_un:
        if aln1.mate_is_unmapped:
            label = PAIR_CLASS_DICT[(1, 0)]
        elif (aln1.rname != aln1.mrnm) or abs(aln1.pos - aln1.mpos) > max_distance:
            label = PAIR_CLASS_DICT[(1, -1)]
    if label is None:
        return

    mapstats[label] = mapstats.get(label, 0) + 1
    if add_mirror:
        mirrored = PAIR_CLASS_DICT[tuple(reversed(PAIR_CLASSES[label]))]
        mapstats[mirrored] = mapstats.get(mirrored, 0) + 1


def as_tuple_counts(counts) -> dict[tuple[int, int], int]:
    """Tuple keys, class-index keys, or a length-5 sequence → tuple counts.

    ``model_from_mapstats`` reads ``(1, 1)``, ``(1, 0)``, and the other three
    tuples. An index-keyed dict or a raw five-count array is the same data
    and must not collapse to an empty model.
    """
    if not counts:
        return {}
    if isinstance(counts, dict):
        sample = next(iter(counts))
        if isinstance(sample, tuple):
            return {tuple(int(part) for part in key): int(value) for key, value in counts.items()}
        return {PAIR_CLASSES[i]: int(counts.get(i, 0)) for i in range(5)}
    return {PAIR_CLASSES[i]: int(counts[i]) for i in range(5)}


def as_class_dicts(by_lib: dict[int, dict[int, int]]) -> dict[int, dict[tuple[int, int], int]]:
    """Class-index counts → the tuple keys ``model_from_mapstats`` expects.

    A library that was only touched because its mate was same-chromosome and
    within ``max_pair_distance`` has no observations and is omitted.
    """
    out: dict[int, dict[tuple[int, int], int]] = {}
    for lib, labels in by_lib.items():
        if not any(labels.values()):
            continue
        out[int(lib)] = {PAIR_CLASSES[i]: int(labels.get(i, 0)) for i in range(5)}
    return out


def counts_from_arrays(raw: dict | None) -> dict[int, dict[tuple[int, int], int]]:
    """Rust ``{lib_id: [5 counts]}`` → tuple-keyed counts. Missing key → empty."""
    if not raw:
        return {}
    out: dict[int, dict[tuple[int, int], int]] = {}
    for lib, counts in raw.items():
        if not any(int(counts[i]) for i in range(5)):
            continue
        out[int(lib)] = {PAIR_CLASSES[i]: int(counts[i]) for i in range(5)}
    return out


@dataclass
class MapstatSession:
    """orig:bamparser_streaming seen_aln, for mapstats only.

    A mapped read whose mate is unmapped, or whose mate reference differs, is
    counted immediately as ``(aln, None)`` and is not stored. Same-chromosome
    mates wait until the partner arrives (then a pair observation, with the
    intra-chromosomal mirror) or until ``finish`` (then the unpaired branch).
    The second read of a completed pair is ``aln1``, matching the original.
    """

    min_mapq: int
    max_distance: int
    by_lib: dict[int, dict[int, int]] = field(default_factory=dict)
    waiting: dict[str, tuple[MapAln, int]] = field(default_factory=dict)
    _done: bool = False

    def note(
        self,
        *,
        qname: str,
        mapq: int,
        is_unmapped: bool,
        rname: str,
        pos: int,
        mate_unmapped: bool,
        mrnm: str,
        mpos: int,
        lib_id: int,
    ) -> None:
        if is_unmapped:
            return
        aln = MapAln(
            mapq=mapq,
            is_unmapped=False,
            rname=rname,
            pos=pos,
            mate_is_unmapped=mate_unmapped,
            mrnm=mrnm,
            mpos=mpos,
        )
        if mate_unmapped or rname != mrnm:
            process_aggregate_mapstats(
                (aln, None), self._bucket(lib_id), self.min_mapq, self.max_distance
            )
            return
        earlier = self.waiting.pop(qname, None)
        if earlier is None:
            self.waiting[qname] = (aln, lib_id)
            return
        mate, _mate_lib = earlier
        process_aggregate_mapstats(
            (aln, mate), self._bucket(lib_id), self.min_mapq, self.max_distance
        )

    def finish(self) -> None:
        if self._done:
            return
        self._done = True
        pending = list(self.waiting.values())
        self.waiting.clear()
        for aln, lib_id in pending:
            process_aggregate_mapstats(
                (aln, None), self._bucket(lib_id), self.min_mapq, self.max_distance
            )

    def class_dicts(self) -> dict[int, dict[tuple[int, int], int]]:
        self.finish()
        return as_class_dicts(self.by_lib)

    def _bucket(self, lib_id: int) -> dict[int, int]:
        return self.by_lib.setdefault(int(lib_id), {})
