"""Quick checks that the environment, the data and the entry points are in place."""
import subprocess
import sys

import numpy as np
import pytest


def test_modules_import():
    import knapsack  # noqa: F401
    import rebpp  # noqa: F401
    import reproduce_common  # noqa: F401
    import sos2  # noqa: F401


@pytest.mark.gurobi
def test_gurobi_solves_a_model():
    import gurobipy as gp

    model = gp.Model()
    model.Params.OutputFlag = 0
    x = model.addVar(ub=2.0)
    model.setObjective(x, gp.GRB.MAXIMIZE)
    model.optimize()
    assert model.Status == gp.GRB.OPTIMAL and abs(model.ObjVal - 2.0) < 1e-9


def test_benchmark_files(root):
    for m in (30, 60, 90):
        for amax in (20, 100):
            for k in range(10):
                lines = (root / "data" / str(m) / ("%d_(1,%d)_%d.txt" % (m, amax, k))).read_text().splitlines()
                assert lines[0] == str(m) and lines[1] == "" and len(lines) == m + 2
                sizes = [int(x) for x in lines[2:]]
                assert min(sizes) >= 1 and max(sizes) <= amax


def test_instance_construction():
    import reproduce_common as rc

    a_bar, fname = rc.read_instance(0, 20, 20)
    full, _ = rc.read_instance(0, 30, 20)
    assert fname.endswith("30_(1,20)_0.txt") and len(a_bar) == 20 and len(full) == 30
    assert list(a_bar) == sorted(a_bar)
    # Sizes 10 and 15: deviations ceil(0.4 a) = 4 and 6, Omega = ceil(0.1 * 10) = 1, V = floor(35 / 8) = 4,
    # bins = ceil(2 * (25 + 1) / 4) = 13, cost 1.5 / 4 for every bin.
    a_bar, a_hat, V, c, Omega = rc.build_instance(np.array([10, 15]))
    assert list(a_hat) == [4, 6] and Omega == 1 and V == 4 and len(c) == 13 and np.allclose(c, 0.375)


def test_reproduction_settings_reach_rebpp(monkeypatch):
    import rebpp
    import reproduce_common as rc

    before = dict(vars(rebpp))
    for name, value in before.items():
        if name.isupper():
            monkeypatch.setattr(rebpp, name, value)  # restore the switches after the test
    rc.configure_rebpp(0.4, 0.05, True, False, paper_version=True)
    assert set(vars(rebpp)) == set(before), "configure_rebpp set a name that rebpp does not define"
    assert (rebpp.TAU0, rebpp.TAU1, rebpp.SYMBREAK, rebpp.VALIDINEQ) == (0.4, 0.05, True, False)
    assert rebpp.PAPER_VERSION_FORMULATION is True and rebpp.SOS_SOLVE is False


@pytest.mark.parametrize("script", ["reproduce_table_2.py", "reproduce_table_3.py"])
def test_reproduction_scripts_list_fifteen_rows(root, script):
    out = subprocess.run([sys.executable, script, "--dry-run"], cwd=root / "src", capture_output=True, text=True,
                         check=True).stdout
    assert sum(line.startswith("{'m':") for line in out.splitlines()) == 15


def test_runner_covers_every_row_of_the_tables():
    import reproduce_table_1 as t1
    import reproduce_table_2 as t2
    import reproduce_table_3 as t3
    import reproduce_table_4 as t4
    import run_paper_tables as runner

    counts = {table: len(runner.tasks(table)) for table in (1, 2, 3, 4)}
    assert counts == {1: 30 * len(t1.PAPER), 2: 10 * len(t2.PAPER), 3: 10 * len(t3.PAPER),
                      4: len(t4.SHIFT_HOURS) * 2 * len(t4.OMEGAS)}
    for table in (1, 2, 3, 4):
        ids = [task["id"] for task in runner.tasks(table)]
        assert len(set(ids)) == len(ids)
    # The Table 2 rows with tau1 = 0.01 use the master with variables f[j], as reproduce_table_2.py does by default.
    assert all(task["paper_version"] == (task["tau1"] == 0.01) for task in runner.tasks(2))
    assert not any(task["paper_version"] for task in runner.tasks(3))


def test_runner_worst_case_equals_reference():
    import reference as ref
    import run_paper_tables as runner

    rng = np.random.default_rng(50)
    for _ in range(200):
        m, V = int(rng.integers(1, 5)), int(rng.integers(3, 12))
        load, dev = rng.integers(0, 2 * V, m), rng.integers(0, 6, m)
        c, Omega = rng.choice([0.5, 1.0, 1.5 / V], m), int(rng.integers(0, 10))
        assert abs(runner.worst_case_overtime(load, dev, V, c, Omega)
                   - ref.worst_case_overtime_enumeration(load, dev, V, c, Omega)) < 1e-9


def test_table4_actual_rows_equal_the_published_ones():
    import reproduce_table_4 as t4

    for week in t4.SHIFT_HOURS:
        for model in (1, 2):
            assert t4.actual_metrics(week, model) == list(t4.PAPER[(week, "Actual")][model - 1])
