"""Test defaults when the native extension is not installed.

CallConfig.engine stays ``rust`` in the package. The core CI job does not build
``arcsv2_native``, so a missing extension uses the Python graph builder.
"""

from __future__ import annotations


def pytest_configure(config) -> None:
    del config
    from arcsv2 import native
    from arcsv2.config import CallConfig

    if native.build_graph_available():
        return
    CallConfig.model_fields["engine"].default = "python"
    CallConfig.model_rebuild(force=True)
