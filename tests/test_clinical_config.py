"""Clinical config matches the ML2 merge-filter and feeds feature BEDs separately."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "workflows" / "config" / "label.clinical.example.yaml"


def _shell_commands(text: str) -> list[str]:
    commands: list[str] = []
    current: list[str] | None = None
    for line in text.splitlines():
        if "Shell command:" in line:
            if current is not None:
                commands.append(" ".join(current))
            current = [line.split("Shell command:", 1)[1].strip()]
            continue
        if current is None:
            continue
        stripped = line.strip()
        if not stripped or stripped.startswith("[") or stripped.startswith("rule "):
            commands.append(" ".join(current))
            current = None
            continue
        current.append(stripped)
    if current is not None:
        commands.append(" ".join(current))
    return commands


def test_example_config_matches_ml2_merge_filter_and_sets_context_beds():
    pytest.importorskip("snakemake")
    cfg = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    assert cfg["blacklist"] == ""
    assert cfg["simple_repeats"] == cfg["context_simple_repeats"]
    assert cfg["segdups"] == cfg["context_segdups"]
    assert cfg["gaps"] == cfg["context_gaps"]
    assert cfg["simple_repeats"].endswith("/simple_repeats.bed")
    assert cfg["segdups"].endswith("/segdups.bed")
    assert cfg["gaps"].endswith("/gaps.bed")
    beds = {
        "context_gaps": cfg["context_gaps"],
        "context_segdups": cfg["context_segdups"],
        "context_simple_repeats": cfg["context_simple_repeats"],
    }

    env = dict(os.environ)
    env.pop("ARCSV2_SIF", None)
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "snakemake",
            "-s",
            "workflows/label.smk",
            "-n",
            "-p",
            "clinical_all",
            "--rerun-triggers",
            "mtime",
            "--configfile",
            "workflows/config/label.clinical.example.yaml",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )
    combined = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, combined[-4000:]
    commands = _shell_commands(combined)
    merge = [cmd for cmd in commands if "merge-filter" in cmd]
    context = [cmd for cmd in commands if "ml-context" in cmd]
    assert merge and context
    for cmd in merge:
        assert f"--simple-repeats {cfg['simple_repeats']}" in cmd
        assert f"--segdups {cfg['segdups']}" in cmd
        assert f"--gaps {cfg['gaps']}" in cmd
        assert "--blacklist" not in cmd
    for cmd in context:
        for path in beds.values():
            assert path in cmd
