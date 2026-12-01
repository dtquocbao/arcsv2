"""Shell for the label workflow's ``fetch_region`` rule.

Coordinate-sorted CRAMs already yield a region slice in the order
``samtools sort`` would produce, so the sort is a second pass over the same
records. ``build_fetch_shell`` chooses the command from ``fetch_sort`` and,
in ``auto``, from the CRAM ``@HD`` line. It does not run samtools.
"""

from __future__ import annotations

import os
import shlex
import sys

_MODES = ("auto", "always", "never")


def header_sort_order(header: str) -> str | None:
    """``SO`` value from the first ``@HD`` line, or None when it has no ``SO``."""
    for line in header.splitlines():
        if not line.startswith("@HD"):
            continue
        for field in line.replace("\t", " ").split():
            if field.startswith("SO:"):
                return field.split(":", 1)[1].strip()
        return None
    return None


def fetch_uses_direct_slice(mode: str, header: str = "") -> bool:
    """True when the region BAM should be written without ``samtools sort``."""
    chosen = str(mode).strip()
    if chosen not in _MODES:
        raise ValueError(f"fetch_sort must be auto, always, or never (got {chosen!r})")
    if chosen == "always":
        return False
    if chosen == "never":
        return True
    return header_sort_order(header) == "coordinate"


def fetch_log_line(mode: str, header: str = "") -> str:
    """One stderr line naming the branch that ran."""
    chosen = str(mode).strip()
    if fetch_uses_direct_slice(chosen, header):
        if chosen == "never":
            return "fetch_region: direct slice (fetch_sort=never)"
        return "fetch_region: direct slice (SO:coordinate)"
    if chosen == "always":
        return "fetch_region: sorted (fetch_sort=always)"
    order = header_sort_order(header)
    shown = order if order else "none"
    return f"fetch_region: sorted (SO:{shown})"


def build_fetch_shell(
    mode: str,
    header: str,
    *,
    reference: str,
    cram: str,
    chrom: str,
    bam: str,
    bai: str,
) -> str:
    """Samtools commands for one region, including the index.

    ``always`` is ``view -u | sort -l 1``. ``never``, and ``auto`` when
    ``@HD`` says ``SO:coordinate``, is ``view -1 -o``. Other headers sort.
    """
    ref = shlex.quote(reference)
    src = shlex.quote(cram)
    contig = shlex.quote(chrom)
    out = shlex.quote(bam)
    index = shlex.quote(bai)
    log = shlex.quote(fetch_log_line(mode, header))
    if fetch_uses_direct_slice(mode, header):
        view = f"samtools view -1 -T {ref} -o {out} {src} {contig}"
    else:
        view = f"samtools view -u -T {ref} {src} {contig} | samtools sort -l 1 -o {out}"
    return f"echo {log} >&2\n{view}\nsamtools index {out} {index}\n"


def emit() -> None:
    """Print the shell script. The fetch job passes paths and the header in the environment."""
    sys.stdout.write(
        build_fetch_shell(
            os.environ["FETCH_SORT"],
            os.environ.get("FETCH_HEADER", ""),
            reference=os.environ["FETCH_REFERENCE"],
            cram=os.environ["FETCH_CRAM"],
            chrom=os.environ["FETCH_CHROM"],
            bam=os.environ["FETCH_BAM"],
            bai=os.environ["FETCH_BAI"],
        )
    )
