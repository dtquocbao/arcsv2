"""Re-export of :mod:`arcsv2.fetch` for the label workflow.

The Snakemake shell imports this module from the checkout (``sys.path``
starts at the repo root) while ``arcsv2`` itself may still be the image
install. Put the checkout's ``python/`` first so ``arcsv2.fetch`` is the
working tree, including on an image built before this module existed.
"""

from __future__ import annotations

import sys
from pathlib import Path

_PYTHON = Path(__file__).resolve().parents[1] / "python"
if _PYTHON.is_dir() and str(_PYTHON) not in sys.path:
    sys.path.insert(0, str(_PYTHON))

from arcsv2.fetch import (  # noqa: E402
    REQUIRED_CONTIGS,
    build_fetch_shell,
    check_reference_stdin,
    emit,
    fai_lengths,
    fetch_log_line,
    fetch_uses_direct_slice,
    header_sort_order,
    reference_mismatch,
    sq_lengths,
)

__all__ = [
    "REQUIRED_CONTIGS",
    "build_fetch_shell",
    "check_reference_stdin",
    "emit",
    "fai_lengths",
    "fetch_log_line",
    "fetch_uses_direct_slice",
    "header_sort_order",
    "reference_mismatch",
    "sq_lengths",
]
