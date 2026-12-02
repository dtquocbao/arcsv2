"""Clinical config keeps the ML2 merge-filter off and feeds feature BEDs separately."""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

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


def test_example_config_keeps_merge_filter_off_and_sets_context_beds():
    cfg = yaml.safe_load(EXAMPLE.read_text(encoding="utf-8"))
    assert cfg["simple_repeats"] == ""
    assert cfg["segdups"] == ""
    assert cfg["blacklist"] == ""
    assert cfg["gaps"].endswith("/gaps.bed")
    beds = {
        "context_gaps": cfg["context_gaps"],
        "context_segdups": cfg["context_segdups"],
        "context_simple_repeats": cfg["context_simple_repeats"],
    }
    assert beds["context_gaps"].endswith("/gaps.bed")
    assert beds["context_segdups"].endswith("/segdups.bed")
    assert beds["context_simple_repeats"].endswith("/simple_repeats.bed")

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
        assert "--simple-repeats" not in cmd
        assert "--segdups" not in cmd
        assert "--blacklist" not in cmd
    for cmd in context:
        for path in beds.values():
            assert path in cmd
