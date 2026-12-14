"""Algorithm 1 (``rebpp.solve_instance``) on instances small enough to enumerate every assignment.

With both master gaps set to zero the algorithm must return the optimal value of robust extensible bin packing,
up to the tolerance ``VIOL_TOL`` of its stopping test, and this must hold for every switch of ``rebpp.py`` that is
meant to leave the optimum unchanged.
"""
import numpy as np
import pytest

import reference as ref
from instances import packing_instance

pytestmark = pytest.mark.gurobi

SETTINGS = dict(TAU0=0.0, TAU1=0.0, SYMBREAK=False, VALIDINEQ=False, ITEMSYMBREAK=False, MONOTONICITY_CUT=False,
                VALIDINEQ2=False, BRANCH_AND_CUT=False, NO_VAR_GEN=False, SOS_SOLVE=False, MIP_START_OR_HINT=2,
                PAPER_VERSION_FORMULATION=False, TIME_LIMIT=7200)


@pytest.fixture(scope="module")
def rebpp():
    import rebpp as module  # prints the conda environment and changes the working directory to src/

    module.opt.options["Threads"] = 1
    yield module
    del module.opt.options["Threads"]


def solve(rebpp, monkeypatch, instance, **switches):
    for name, value in dict(SETTINGS, **switches).items():
        monkeypatch.setattr(rebpp, name, value)
    a_bar, a_hat, V, c, Omega = instance
    assign, timeL, _, _, bins, iterations, theta, obj, _ = rebpp.solve_instance(a_bar, a_hat, V, c, Omega, 600)
    Z = np.zeros((len(a_bar), len(c)))
    for i, j in assign.to_numpy(dtype=int):
        Z[i, j] = 1
    return dict(Z=Z, time_limit=timeL, bins=bins, iterations=iterations, theta=theta, obj=obj)


def problems(rebpp, instance, result):
    """Ways in which a result differs from the optimum found by enumeration (empty if it is correct)."""
    a_bar, a_hat, V, c, Omega = instance
    optimum = ref.robust_optimum(a_bar, a_hat, V, c, Omega)
    Z = result["Z"]
    found = []
    if result["time_limit"]:
        return ["time limit"]
    if not np.array_equal(Z.sum(axis=1), np.ones(len(a_bar))):
        return ["not every item is assigned exactly once"]
    load, dev = ref.bin_loads(Z, a_bar, a_hat)
    true_cost = int((Z.sum(axis=0) > 0).sum()) + ref.worst_case_overtime(load, dev, V, c, Omega)
    if not optimum - rebpp.VIOL_TOL - 1e-6 <= result["obj"] <= optimum + 1e-6:
        found.append("objective %.6f, optimum %.6f" % (result["obj"], optimum))
    if true_cost > optimum + rebpp.VIOL_TOL + 1e-6:
        found.append("the returned assignment costs %.6f, optimum %.6f" % (true_cost, optimum))
    if abs(result["bins"] - (Z.sum(axis=0) > 0).sum()) > 1e-6:
        found.append("reported bins %s, bins used %d" % (result["bins"], (Z.sum(axis=0) > 0).sum()))
    return found


def run_cases(rebpp, monkeypatch, seed, cases=12, instance=packing_instance, **switches):
    rng = np.random.default_rng(seed)
    failed = []
    for case in range(cases):
        inst = instance(rng)
        found = problems(rebpp, inst, solve(rebpp, monkeypatch, inst, **switches))
        if found:
            failed.append((case, [np.asarray(x).tolist() for x in inst], found))
    assert not failed, "%d of %d wrong, first: %s" % (len(failed), cases, failed[0])


VARIANTS = {
    "default": {},
    "ordering (4)": dict(SYMBREAK=True),
    "ordering and lower bound (4),(5)": dict(SYMBREAK=True, VALIDINEQ=True),
    "paper formulation": dict(PAPER_VERSION_FORMULATION=True),
    "paper formulation with (4),(5)": dict(PAPER_VERSION_FORMULATION=True, SYMBREAK=True, VALIDINEQ=True),
    "monotonicity cut": dict(SYMBREAK=True, MONOTONICITY_CUT=True),
    "item symmetry breaking": dict(SYMBREAK=True, ITEMSYMBREAK=True),
    "SOS2 separation": dict(SOS_SOLVE=True),
    "MIP start": dict(MIP_START_OR_HINT=1),
    "no warm start": dict(MIP_START_OR_HINT=0),
    "cuts without new variables": dict(NO_VAR_GEN=True),
    "branch and cut": dict(BRANCH_AND_CUT=True),
}


@pytest.mark.parametrize("name", list(VARIANTS))
def test_optimum_is_found(rebpp, monkeypatch, name):
    run_cases(rebpp, monkeypatch, seed=30, **VARIANTS[name])


def test_cuts_without_new_variables_are_used(rebpp, monkeypatch):
    calls = []
    add_cut = rebpp.add_cut
    monkeypatch.setattr(rebpp, "add_cut", lambda *args: (calls.append(1), add_cut(*args))[1])
    instance = (np.array([2, 5, 6, 7]), np.array([1, 2, 3, 3]), 11, np.ones(3) * (1.5 / 11), 4)
    result = solve(rebpp, monkeypatch, instance, NO_VAR_GEN=True)
    assert not problems(rebpp, instance, result)
    assert result["iterations"] > 0 and len(calls) == result["iterations"]


@pytest.mark.xfail(strict=True, reason="MONOTONICITY_CUT is not valid when a master is accepted with a positive gap")
def test_monotonicity_cut_with_a_positive_first_gap(rebpp, monkeypatch):
    instance = (np.array([2, 5, 6, 7]), np.array([1, 2, 3, 3]), 11, np.ones(3) * (1.5 / 11), 4)
    result = solve(rebpp, monkeypatch, instance, SYMBREAK=True, MONOTONICITY_CUT=True, TAU0=0.4, TAU1=0.0)
    assert not problems(rebpp, instance, result)


def test_two_phase_gaps_reach_the_final_gap(rebpp, monkeypatch):
    # tau0 = 0.4 followed by tau1 = 0: the second phase must still end at the optimum.
    run_cases(rebpp, monkeypatch, seed=31, TAU0=0.4, TAU1=0.0)


def test_equal_item_sizes(rebpp, monkeypatch):
    instance = (np.array([4, 4, 4, 4]), np.array([2, 2, 2, 2]), 9, np.ones(3) * (1.5 / 9), 3)
    assert not problems(rebpp, instance, solve(rebpp, monkeypatch, instance))


def test_single_item(rebpp, monkeypatch):
    instance = (np.array([7]), np.array([3]), 8, np.ones(2) * (1.5 / 8), 2)
    assert not problems(rebpp, instance, solve(rebpp, monkeypatch, instance))


def test_different_costs_per_bin(rebpp, monkeypatch):
    def instance(rng):
        a_bar, a_hat, V, c, Omega = packing_instance(rng)
        return a_bar, a_hat, V, rng.integers(1, 6, len(c)) / (2.0 * V), Omega

    run_cases(rebpp, monkeypatch, seed=32, instance=instance)


def test_time_limit_before_the_first_master_solve(rebpp, monkeypatch):
    instance = (np.array([3, 4, 5]), np.array([2, 2, 2]), 8, np.ones(2) * (1.5 / 8), 2)
    for name, value in SETTINGS.items():
        monkeypatch.setattr(rebpp, name, value)
    assign, timeL, _, _, bins, iterations, theta, obj, _ = rebpp.solve_instance(*instance, 0)
    assert timeL and len(assign) == 0 and iterations == 0 and bins == 0
    assert np.isnan(theta) and np.isnan(obj)


def test_failed_master_solve_is_reported(rebpp, monkeypatch):
    from types import SimpleNamespace

    from pyomo.opt import SolverStatus, TerminationCondition

    solver = SimpleNamespace(status=SolverStatus.warning, termination_condition=TerminationCondition.infeasible)
    monkeypatch.setattr(rebpp.opt, "solve", lambda *args, **kwargs: SimpleNamespace(
        Solution=None, Solver=solver, solver=solver))
    instance = (np.array([3, 4, 5]), np.array([2, 2, 2]), 8, np.ones(2) * (1.5 / 8), 2)
    for name, value in SETTINGS.items():
        monkeypatch.setattr(rebpp, name, value)
    with pytest.raises(RuntimeError, match="master problem was not solved"):
        rebpp.solve_instance(*instance, 600)


def test_inequalities_need_equal_costs(rebpp, monkeypatch):
    instance = (np.array([3, 4, 5]), np.array([2, 2, 2]), 8, np.array([0.1, 0.2]), 2)
    for name, value in dict(SETTINGS, SYMBREAK=True).items():
        monkeypatch.setattr(rebpp, name, value)
    with pytest.raises(ValueError, match="same overtime cost"):
        rebpp.solve_instance(*instance, 600)


@pytest.mark.slow
def test_time_limit_during_a_run(rebpp, monkeypatch, root):
    import reproduce_common as rc

    a_bar, _ = rc.read_instance(0, 20, 20)
    a_bar, a_hat, V, c, Omega = rc.build_instance(a_bar)
    for name, value in SETTINGS.items():
        monkeypatch.setattr(rebpp, name, value)
    assign, timeL, runTime, _, bins, _, theta, _, _ = rebpp.solve_instance(a_bar, a_hat, V, c, Omega, 3)
    assert timeL and runTime < 30
    assert len(assign) == len(a_bar) and bins >= 1 and theta >= 0
