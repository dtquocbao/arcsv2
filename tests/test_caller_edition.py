"""The caller image refuses ML, label, and dashboard commands before they import."""

from __future__ import annotations

import sys

from typer.testing import CliRunner

from arcsv2 import __version__
from arcsv2.cli import app


def _output(result) -> str:
    return (result.output or "") + (getattr(result, "stderr", None) or "")


def test_caller_edition_refuses_ml_and_dashboard(monkeypatch):
    monkeypatch.setenv("ARCSV2_EDITION", "caller")
    monkeypatch.setattr(sys, "argv", ["arcsv2", "ml-predict"])
    result = CliRunner().invoke(app, ["ml-predict"])
    assert result.exit_code == 2
    assert "ml-predict is not included in the arcsv2-caller image; use ghcr.io/dtquocbao/arcsv2" in _output(result)

    monkeypatch.setattr(sys, "argv", ["arcsv2", "dashboard"])
    dashboard = CliRunner().invoke(app, ["dashboard"])
    assert dashboard.exit_code == 2
    assert "dashboard is not included in the arcsv2-caller image" in _output(dashboard)


def test_caller_edition_still_shows_help(monkeypatch):
    monkeypatch.setenv("ARCSV2_EDITION", "caller")
    monkeypatch.setattr(sys, "argv", ["arcsv2", "ml-predict", "--help"])
    result = CliRunner().invoke(app, ["ml-predict", "--help"])
    assert result.exit_code == 0
    monkeypatch.setattr(sys, "argv", ["arcsv2", "call", "--help"])
    call = CliRunner().invoke(app, ["call", "--help"])
    assert call.exit_code == 0


def test_version_prints_image_env_when_set(monkeypatch):
    monkeypatch.setenv("ARCSV2_VERSION", "1.7.5")
    monkeypatch.setattr(sys, "argv", ["arcsv2", "--version"])
    result = CliRunner().invoke(app, ["--version"])
    assert result.exit_code == 0
    assert result.output.strip() == "1.7.5"

    monkeypatch.setenv("ARCSV2_VERSION", "  ")
    blank = CliRunner().invoke(app, ["--version"])
    assert blank.exit_code == 0
    assert blank.output.strip() == __version__

    monkeypatch.delenv("ARCSV2_VERSION", raising=False)
    fallback = CliRunner().invoke(app, ["--version"])
    assert fallback.exit_code == 0
    assert fallback.output.strip() == __version__


def test_full_edition_does_not_use_the_caller_message(monkeypatch):
    monkeypatch.delenv("ARCSV2_EDITION", raising=False)
    monkeypatch.setattr(sys, "argv", ["arcsv2", "ml-predict"])
    result = CliRunner().invoke(app, ["ml-predict"])
    assert "not included in the arcsv2-caller image" not in _output(result)
