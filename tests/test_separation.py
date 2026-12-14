"""The separation step of Algorithm 1: its value must be the exact worst case and its scenario must attain it."""
import numpy as np
import pytest

import reference as ref
from instances import packing_instance


@pytest.fixture(scope="module")
def rebpp():
    import rebpp as module  # prints the conda environment and changes the working directory to src/

    return module


def random_assignment(rng, n, m):
    """Every item in one of the first k bins, k drawn at random; bins may stay empty or be overfilled."""
    Z = np.zeros((n, m))
    Z[np.arange(n), rng.integers(0, int(rng.integers(1, m + 1)), n)] = 1
    return Z


def check(rebpp, a_bar, a_hat, V, c, Omega, Z):
    p, b, _ = rebpp.create_sos_instance(a_bar, a_hat, V, c, None, Z)
    eta, a, _ = rebpp.convex_pw_knapsack_wrapper(p, b, Omega, Z, a_hat, False)
    load, dev = ref.bin_loads(Z, a_bar, a_hat)
    exact = ref.worst_case_overtime(load, dev, V, c, Omega)
    a = np.asarray(a)
    problems = []
    if abs(eta - exact) > 1e-9:
        problems.append("value %.6f, exact %.6f" % (eta, exact))
    if (a < 0).any() or (a > a_hat).any() or a.sum() > Omega:
        problems.append("scenario outside the uncertainty set: %s" % a.tolist())
    elif abs(ref.scenario_cost(Z, a_bar, a, V, c) - eta) > 1e-9:
        problems.append("scenario costs %.6f, value %.6f" % (ref.scenario_cost(Z, a_bar, a, V, c), eta))
    return problems


def run_cases(rebpp, seed, cost=None, budget=None, cases=300):
    rng = np.random.default_rng(seed)
    failed = []
    for case in range(cases):
        a_bar, a_hat, V, c, Omega = packing_instance(rng)
        if cost is not None:
            c = cost(rng, len(c), V)
        if budget is not None:
            Omega = budget(a_hat)
        Z = random_assignment(rng, len(a_bar), len(c))
        problems = check(rebpp, a_bar, a_hat, V, c, Omega, Z)
        if problems:
            failed.append((case, a_bar.tolist(), a_hat.tolist(), V, c.tolist(), Omega, Z.argmax(axis=1).tolist(),
                           problems))
    assert not failed, "%d of %d wrong, first: %s" % (len(failed), cases, failed[0])


@pytest.mark.parametrize("paper_version", [False, True])
def test_benchmark_costs(rebpp, paper_version, monkeypatch):
    monkeypatch.setattr(rebpp, "PAPER_VERSION_FORMULATION", paper_version)
    run_cases(rebpp, seed=20)


def test_small_costs(rebpp):
    # With c = 0.002 a bin that is one unit over capacity has a nominal overtime cost of 0.002.
    run_cases(rebpp, seed=21, cost=lambda rng, m, V: np.full(m, 0.002))


def test_different_costs_per_bin(rebpp):
    run_cases(rebpp, seed=22, cost=lambda rng, m, V: rng.integers(1, 6, m) / (4.0 * V))


def test_tiny_and_mixed_costs(rebpp):
    # Costs down to 1e-7: a gain below 1e-6 is still a gain.
    run_cases(rebpp, seed=25, cost=lambda rng, m, V: rng.choice([1e-7, 0.003, 1.0, 7.0], m))


def test_no_budget(rebpp):
    run_cases(rebpp, seed=23, budget=lambda a_hat: 0)


def test_budget_above_total_deviation(rebpp):
    run_cases(rebpp, seed=24, budget=lambda a_hat: int(a_hat.sum()) + 3)
