"""Packaging metadata consistency checks."""

import re

from conftest import REPO


def _pyproject_version():
    text = (REPO / "pyproject.toml").read_text()
    return re.search(r'^version\s*=\s*"([^"]+)"', text, re.MULTILINE).group(1)


def test_cli_version_matches_pyproject():
    cli = (REPO / "bin" / "cerberus.py").read_text()
    cli_version = re.search(r'^__version__\s*=\s*"([^"]+)"', cli, re.MULTILINE).group(1)
    assert cli_version == _pyproject_version()


def test_changelog_top_entry_matches_pyproject():
    changelog = (REPO / "CHANGELOG.md").read_text()
    top = re.search(r"^## Version (\S+)", changelog, re.MULTILINE).group(1)
    assert top == _pyproject_version()


def test_conda_recipe_version_matches_pyproject():
    recipe = (REPO / "src" / "meta.yaml").read_text()
    version = re.search(r'set version = "([^"]+)"', recipe).group(1)
    assert version == _pyproject_version()


def test_no_pkg_resources():
    """pkg_resources was removed from setuptools; it must not be imported."""
    offenders = [
        str(p.relative_to(REPO))
        for p in [*REPO.glob("lib/*.py"), *REPO.glob("bin/*.py")]
        if re.search(r"^\s*(import|from)\s+pkg_resources", p.read_text(), re.MULTILINE)
    ]
    assert offenders == []
