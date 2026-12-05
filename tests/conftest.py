"""Shared test setup: make ``src/`` importable and skip solver tests when Gurobi cannot be used."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))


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
