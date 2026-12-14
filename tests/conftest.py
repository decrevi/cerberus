"""Shared pytest setup for Cerberus.

The modules in ``lib/`` are imported as the ``cerberus_x`` package (the name
they use for each other, see setup.py ``package_dir``).  We load them straight
from the working tree so the tests exercise the code being edited, not a stale
copy that may be installed in site-packages.

Conventions used in this suite
------------------------------
* Functions decorated with ``@hydraMPP.remote`` are wrapped in a ``Worker``;
  tests call the plain function through ``.func`` so no scheduler is needed.
* Tests marked ``xfail(strict=True)`` document a *known bug*.  They pass
  today because the bug is present.  When the bug is fixed the test will
  XPASS, which ``strict=True`` turns into a failure, which is the cue to delete
  the ``xfail`` marker and keep the test as a regression guard.
"""

import importlib.util
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
LIB = REPO / "lib"
DATA = REPO / "data"


def _load_lib_as_cerberus_x():
    spec = importlib.util.spec_from_file_location(
        "cerberus_x", LIB / "__init__.py", submodule_search_locations=[str(LIB)]
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["cerberus_x"] = module
    spec.loader.exec_module(module)


_load_lib_as_cerberus_x()


def known_bug(reason, **kwargs):
    """Mark a test that demonstrates a bug which has not been fixed yet."""
    return pytest.mark.xfail(strict=True, reason=f"KNOWN BUG: {reason}", **kwargs)


@pytest.fixture
def data_dir():
    return DATA


@pytest.fixture
def lookup_db(tmp_path):
    """A minimal COG-style database: ``COG.hmm.gz`` placeholder + ``COG.tsv`` lookup.

    Columns mirror the real COG.tsv (L1..L4, ID, Function, EC).
    """
    db = tmp_path / "db"
    db.mkdir()
    (db / "COG.hmm.gz").write_bytes(b"")
    (db / "COG.tsv").write_text(
        "L1\tL2\tL3\tL4\tID\tFunction\tEC\n"
        "Metabolism\tHeme biosynthesis\tHemL\t2CFB\tCOG0001\tGlutamate aminotransferase\t\n"
        "Metabolism\tArginine biosynthesis\tArgC\t3DR3\tCOG0002\tN-acetyl reductase\t1.2.1.38\n"
        "Information\t\t\t\tCOG0003\tUnclassified-level protein\t\n"
    )
    return db / "COG.hmm.gz"
