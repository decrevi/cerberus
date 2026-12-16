"""Load the working-tree ``lib/`` as the ``cerberus_x`` package.

Used by conftest.py (unit tests) and as a script by the end-to-end tests:

    python tests/cerberus_runner.py [cerberus.py arguments...]

runs ``bin/cerberus.py`` against the working tree instead of any copy of
cerberus_x installed in site-packages.

HydraMPP workers started with the "spawn" method (always before HydraMPP 0.1.0,
optional since) are fresh interpreters that re-import ``bin/cerberus.py``
and never run this loader. So the script also puts a ``cerberus_x`` symlink
to ``lib/`` first on sys.path and PYTHONPATH, which those workers inherit;
otherwise they would silently run the installed copy.
"""

import atexit
import importlib.util
import os
import runpy
import shutil
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
LIB = REPO / "lib"
CLI = REPO / "bin" / "cerberus.py"


def load_lib_as_cerberus_x():
    if "cerberus_x" in sys.modules and Path(sys.modules["cerberus_x"].__file__).parent == LIB:
        return sys.modules["cerberus_x"]
    spec = importlib.util.spec_from_file_location(
        "cerberus_x", LIB / "__init__.py", submodule_search_locations=[str(LIB)]
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["cerberus_x"] = module
    spec.loader.exec_module(module)
    return module


def export_lib_to_subprocesses():
    """Make child interpreters (spawned workers) import lib/ as cerberus_x."""
    path_dir = tempfile.mkdtemp(prefix="cerberus_runner-")
    atexit.register(shutil.rmtree, path_dir, ignore_errors=True)
    os.symlink(LIB, Path(path_dir, "cerberus_x"))
    # multiprocessing "spawn" copies the parent's sys.path to the worker;
    # PYTHONPATH covers any other child interpreter
    sys.path.insert(0, path_dir)
    os.environ["PYTHONPATH"] = os.pathsep.join(filter(None, [path_dir, os.environ.get("PYTHONPATH")]))


if __name__ == "__main__":
    export_lib_to_subprocesses()
    load_lib_as_cerberus_x()
    sys.argv = [str(CLI), *sys.argv[1:]]
    runpy.run_path(str(CLI), run_name="__main__")
