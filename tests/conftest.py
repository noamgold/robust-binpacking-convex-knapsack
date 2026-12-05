"""Shared test setup: make ``src/`` importable, check array bounds, skip solver tests when Gurobi cannot be used."""
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

# Compiled kernels do not check array bounds: an index outside a table writes to unrelated memory and the
# process may fail much later. The tests therefore compile with bounds checking (set NUMBA_BOUNDSCHECK=0 to
# turn it off). Numba's on-disk cache does not record the setting, so the checked code gets its own cache.
# Both variables must be set before numba is imported.
BOUNDS_CHECKED = os.environ.setdefault("NUMBA_BOUNDSCHECK", "1") == "1"
if BOUNDS_CHECKED:
    os.environ["NUMBA_CACHE_DIR"] = str(ROOT / ".pytest_cache" / "numba-boundscheck")


def pytest_report_header(config):
    return f"numba bounds checking: {'on' if BOUNDS_CHECKED else 'off'}"


def _gurobi_available():
    try:
        import gurobipy

        model = gurobipy.Model()
        model.dispose()
        return True
    except Exception:
        return False


GUROBI = _gurobi_available()


def pytest_collection_modifyitems(config, items):
    if GUROBI:
        return
    skip = pytest.mark.skip(reason="Gurobi is not available")
    for item in items:
        if "gurobi" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(scope="session")
def root():
    return ROOT
