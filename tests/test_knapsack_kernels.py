"""The binary-knapsack kernels of ``knapsack.py`` against enumeration of all item subsets."""
import itertools
import sys

import numpy as np

import knapsack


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


def test_profit_upper_bound_is_valid():
    rng = np.random.default_rng(42)
    for _ in range(300):
        n = int(rng.integers(1, 7))
        p = rng.integers(0, 9, n).astype(np.int64)
        w = rng.integers(0, 8, n).astype(np.int64)  # weights of zero occur for functions that cannot gain
        p[w == 0] = 0
        W = int(rng.integers(1, 20))
        best = max(sum(p[list(s)]) for s in subsets(n) if sum(w[list(s)]) <= W)
        assert knapsack.P_upper_bound(w, p, W) >= best
