"""The reference computations are checked against each other before they are used to judge the code."""
import numpy as np

import reference as ref


def test_two_piece_recursion_equals_enumeration():
    rng = np.random.default_rng(1)
    for _ in range(200):
        n = int(rng.integers(1, 5))
        u = rng.integers(1, 7, n)
        kink = (rng.random(n) * (u + 1)).astype(int).clip(0, u)
        p = np.zeros((n, 3))
        p[:, 2] = rng.integers(0, 9, n) * (u > kink)
        b = np.stack([np.zeros(n, int), kink, u], axis=1)
        W = int(rng.integers(0, u.sum() + 3))
        assert abs(ref.two_piece_knapsack_optimum(p, b, W) - ref.two_piece_knapsack_enumeration(p, b, W)) < 1e-9


def test_worst_case_recursion_equals_enumeration():
    rng = np.random.default_rng(2)
    for _ in range(200):
        m = int(rng.integers(1, 5))
        V = int(rng.integers(3, 12))
        load = rng.integers(0, 2 * V, m)
        dev = rng.integers(0, 6, m)
        c = rng.choice([0.5, 1.0, 1.5 / V], m)
        Omega = int(rng.integers(0, 10))
        assert abs(ref.worst_case_overtime(load, dev, V, c, Omega)
                   - ref.worst_case_overtime_enumeration(load, dev, V, c, Omega)) < 1e-9


def test_hand_computed_cases():
    # One function, flat until 2, slope 1 up to 12: with budget 12 the value is 10, with budget 5 it is 3.
    p, b = np.array([[0.0, 0.0, 10.0]]), np.array([[0, 2, 12]])
    assert ref.two_piece_knapsack_optimum(p, b, 12) == 10.0
    assert ref.two_piece_knapsack_optimum(p, b, 5) == 3.0
    # Two bins of capacity 10 with loads 9 and 12, deviations 4 and 1, cost 1 per unit, budget 3:
    # bin 0 gains (9 + 3 - 10) = 2, bin 1 has 2 already and gains 1 more with one unit; best is 2 + max(2, 1 + 1) = 4.
    assert ref.worst_case_overtime([9, 12], [4, 1], 10, [1.0, 1.0], 3) == 4.0
    # Robust optimum of two items of size 6 with deviation 2, capacity 10, cost 1, budget 2:
    # one bin costs 1 + (12 + 2 - 10) = 5, two bins cost 2 + 0 = 2.
    assert ref.robust_optimum([6, 6], [2, 2], 10, [1.0, 1.0], 2) == 2.0
