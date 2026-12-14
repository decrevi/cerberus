"""Command line handling of bin/cerberus.py (run in-process)."""

import runpy
import sys

import pytest

from cerberus_runner import CLI
from cerberus_x import cerberus_setup


def run_cli(monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", [str(CLI), *map(str, args)])
    with pytest.raises(SystemExit) as exit_info:
        runpy.run_path(str(CLI), run_name="__main__")
    return exit_info.value.code


@pytest.mark.parametrize("args, expected", [
    ((), []),                 # --update alone: all databases
    (("COG", "CAZy"), ["COG", "CAZy"]),
])
def test_update(monkeypatch, tmp_path, args, expected):
    calls = []
    monkeypatch.setattr(cerberus_setup, "update", lambda path, names: calls.append((path, names)))
    assert run_cli(monkeypatch, "--update", *args, "--db-path", tmp_path) == 0
    assert calls == [(str(tmp_path), expected)]


def test_uninstall_removed(monkeypatch, capsys):
    assert run_cli(monkeypatch, "--uninstall") == 2  # argparse: unrecognized argument
    assert "--uninstall" in capsys.readouterr().err


def test_version(monkeypatch, capsys):
    assert run_cli(monkeypatch, "--version") == 0
    assert "1.5.1" in capsys.readouterr().out
