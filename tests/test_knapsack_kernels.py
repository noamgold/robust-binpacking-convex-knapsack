"""The binary-knapsack kernels of ``knapsack.py`` against enumeration of all item subsets."""
import itertools
import sys

import numpy as np

import pytest

import knapsack
from conftest import BOUNDS_CHECKED


def instances(seed, cases=200):
    rng = np.random.default_rng(seed)
    for _ in range(cases):
        n = int(rng.integers(1, 7))
        yield rng.integers(0, 9, n).astype(np.int64), rng.integers(1, 8, n).astype(np.int64), int(rng.integers(0, 20))


def subsets(n):
    return itertools.chain.from_iterable(itertools.combinations(range(n), k) for k in range(n + 1))


def test_weight_indexed_table():
    for p, w, W in instances(40):
        B, items = knapsack.for_loop_method_all_w(p.astype(float), w, W)
        for capacity in range(W + 1):
            best = max(sum(p[list(s)]) for s in subsets(len(p)) if sum(w[list(s)]) <= capacity)
            assert B[capacity] == best
            chosen = [int(k) for k in items[capacity]]
            assert sum(w[chosen]) <= capacity and sum(p[chosen]) == best and len(set(chosen)) == len(chosen)


def test_profit_indexed_table():
    for p, w, _ in instances(41):
        P = int(p.sum())
        B, items = knapsack.for_loop_method_all_p(p, w, P)
        for profit in range(P + 1):
            weights = [sum(w[list(s)]) for s in subsets(len(p)) if sum(p[list(s)]) == profit and all(p[k] > 0 for k in s)]
            if weights:
                chosen = [int(k) for k in items[profit]]
                assert B[profit] == min(weights)
                assert sum(p[chosen]) == profit and sum(w[chosen]) == min(weights)
            else:
                assert B[profit] == sys.maxsize


def test_weight_indexed_prefix_tables():
    """Row k holds the best profit of the first k+1 items for every capacity."""
    for p, w, W in instances(43):
        n = len(p)
        table = np.zeros((n, W + 1))
        knapsack.for_loop_method_all_w_save_all(p.astype(float), w, W, table)
        for k in range(n):
            for capacity in range(W + 1):
                assert table[k, capacity] == max(sum(p[list(s)]) for s in subsets(k + 1) if sum(w[list(s)]) <= capacity)


def test_profit_indexed_prefix_tables():
    """Row k holds the least weight of the first k+1 items for every profit up to Pmax.

    Pmax is drawn below as well as above the profits, so the first item often has no column in the table.
    """
    first_item_has_no_column = 0
    for p, w, _ in instances(44):
        n = len(p)
        Pmax = int(np.random.default_rng(int(p.sum()) + n).integers(0, int(p.sum()) + 2))
        first_item_has_no_column += int(p[0] > Pmax)
        table = np.full((n, Pmax + 1), sys.maxsize)
        knapsack.for_loop_method_all_p_save_all(p, w, Pmax, table)
        for k in range(n):
            for profit in range(Pmax + 1):
                weights = [sum(w[list(s)]) for s in subsets(k + 1) if sum(p[list(s)]) == profit and all(p[j] > 0 for j in s)]
                assert table[k, profit] == (min(weights) if weights else sys.maxsize)
    assert first_item_has_no_column > 20


def test_profit_indexed_prefix_table_stays_inside_the_table():
    """Pure Python, where numpy always checks the index: a first profit above Pmax must not be written."""
    p, w = np.array([7, 2, 1], dtype=np.int64), np.array([5, 1, 1], dtype=np.int64)
    table = np.full((3, 4), sys.maxsize)
    knapsack.for_loop_method_all_p_save_all.py_func(p, w, 3, table)
    assert table.tolist() == [
        [0, sys.maxsize, sys.maxsize, sys.maxsize],
        [0, sys.maxsize, 1, sys.maxsize],
        [0, 1, 1, 2],
    ]


def test_compiled_kernels_check_array_bounds():
    """The other tests rely on this to detect an index outside a table."""
    if not BOUNDS_CHECKED:
        pytest.skip("bounds checking was turned off with NUMBA_BOUNDSCHECK")
    from numba import jit

    @jit(nopython=True)
    def read(values, index):
        return values[index]

    with pytest.raises(IndexError):
        read(np.arange(4), 9)


def test_profit_upper_bound_is_valid():
    rng = np.random.default_rng(42)
    for _ in range(300):
        n = int(rng.integers(1, 7))
        p = rng.integers(0, 9, n).astype(np.int64)
        w = rng.integers(0, 8, n).astype(np.int64)  # weights of zero occur for functions that cannot gain
        W = int(rng.integers(0, 20))  # includes no capacity, and items without weight that still have profit
        best = max(sum(p[list(s)]) for s in subsets(n) if sum(w[list(s)]) <= W)
        assert knapsack.P_upper_bound(w, p, W) >= best
