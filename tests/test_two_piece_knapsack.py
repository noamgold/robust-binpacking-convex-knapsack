"""The 2PCK solvers of ``sos2.py`` against the reference recursion on small instances."""
import numpy as np
import pytest

import reference as ref
import sos2
from instances import two_piece_instance

CASES = 400


def failures(kind, solver, seed, integer_profits=False):
    """Instances on which the solver's value is not optimal, or its solution does not attain its value."""
    rng = np.random.default_rng(seed)
    wrong_value, wrong_solution = [], []
    for case in range(CASES):
        p, b, W = two_piece_instance(rng, kind)
        if integer_profits:
            p = np.floor(p)
        optimum = ref.two_piece_knapsack_optimum(p, b, W)
        value, items, pivot = solver(p.copy(), b.copy(), W)[:3]
        if abs(value - optimum) > 1e-9:
            wrong_value.append((case, p.tolist(), b.tolist(), W, float(value), optimum))
        used, attained = ref.solution_value(p, b, W, list(items), int(pivot))
        if used > W or attained < value - 1e-9 or len(set(int(j) for j in items)) != len(items) or pivot in items:
            wrong_solution.append((case, p.tolist(), b.tolist(), W, float(value), [int(j) for j in items], int(pivot),
                                   used, attained))
    return wrong_value, wrong_solution


@pytest.mark.parametrize("kind", ["general", "equal", "table1"])
def test_omega_dp_value_is_optimal(kind):
    wrong_value, _ = failures(kind, sos2.convex_pw_knapsack_omega_dp, seed=10)
    assert not wrong_value, "%d of %d wrong, first: %s" % (len(wrong_value), CASES, wrong_value[0])


@pytest.mark.parametrize("kind", ["general", "equal", "table1"])
def test_omega_dp_solution_attains_its_value(kind):
    _, wrong_solution = failures(kind, sos2.convex_pw_knapsack_omega_dp, seed=11)
    assert not wrong_solution, "%d of %d wrong, first: %s" % (len(wrong_solution), CASES, wrong_solution[0])


@pytest.mark.parametrize("kind", ["general", "table1"])
def test_profit_dp_value_is_optimal(kind):
    wrong_value, _ = failures(kind, sos2.convex_pw_knapsack_profit_dp, seed=12, integer_profits=True)
    assert not wrong_value, "%d of %d wrong, first: %s" % (len(wrong_value), CASES, wrong_value[0])


@pytest.mark.parametrize("kind", ["general", "table1"])
def test_profit_dp_solution_attains_its_value(kind):
    _, wrong_solution = failures(kind, sos2.convex_pw_knapsack_profit_dp, seed=13, integer_profits=True)
    assert not wrong_solution, "%d of %d wrong, first: %s" % (len(wrong_solution), CASES, wrong_solution[0])


@pytest.mark.gurobi
@pytest.mark.parametrize("kind", ["general", "equal", "table1"])
def test_sos2_model_value_and_solution(kind):
    rng = np.random.default_rng(14)
    for case in range(40):
        p, b, W = two_piece_instance(rng, kind)
        optimum = ref.two_piece_knapsack_optimum(p, b, W)
        value, items, pivot, _, _ = sos2.sos2_gurobi(p, b, W, 1)
        # Gurobi satisfies the budget and the SOS2 conditions only up to its tolerances (1e-6 and 1e-5).
        tolerance = 1e-4 * max(1.0, abs(optimum))
        assert abs(value - optimum) <= tolerance, (case, p.tolist(), b.tolist(), W, value, optimum)
        used, attained = ref.solution_value(p, b, W, list(items), int(pivot))
        assert used <= W and attained >= value - tolerance, (case, p.tolist(), b.tolist(), W, value, items, pivot)
