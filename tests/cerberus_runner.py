"""Load the working-tree ``lib/`` as the ``cerberus_x`` package.

Used by conftest.py (unit tests) and as a script by the end-to-end tests:

    python tests/cerberus_runner.py [cerberus.py arguments...]

runs ``bin/cerberus.py`` against the working tree instead of any copy of
cerberus_x installed in site-packages.
"""

import importlib.util
import runpy
import sys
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


if __name__ == "__main__":
    load_lib_as_cerberus_x()
    sys.argv = [str(CLI), *sys.argv[1:]]
    runpy.run_path(str(CLI), run_name="__main__")
