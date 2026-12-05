"""Reference computations for the tests: plain enumeration and textbook recursions, no code from ``src/``.

Notation as in the paper: a two-piece function ``j`` is given by breakpoints ``b[j] = (0, kink, u)`` and values
``p[j] = (p0, p1, p2)``; the two-piece convex knapsack problem (2PCK) maximises ``sum_j p_j(x_j)`` subject to
``sum_j x_j <= W`` and ``0 <= x_j <= u_j``. All breakpoints and budgets are integers, so an optimal solution with
integer ``x`` exists (the objective is convex and the vertices of the feasible set are integral).
"""
import itertools

import numpy as np


def piece_value(p_row, b_row, x):
    """Value of one two-piece function at ``x`` in ``[0, u]``."""
    kink, u = float(b_row[1]), float(b_row[2])
    if x <= kink:
        return float(p_row[0]) + (float(p_row[1]) - float(p_row[0])) * (x / kink if kink > 0 else 0.0)
    return float(p_row[1]) + (float(p_row[2]) - float(p_row[1])) * (x - kink) / (u - kink)


def two_piece_knapsack_optimum(p, b, W):
    """Optimal 2PCK value by a recursion over the functions and the integer budget."""
    best = [0.0] * (W + 1)
    for p_row, b_row in zip(p, b):
        u = int(b_row[2])
        values = [piece_value(p_row, b_row, x) for x in range(u + 1)]
        best = [max(best[w - x] + values[x] for x in range(min(u, w) + 1)) for w in range(W + 1)]
    return best[W]


def two_piece_knapsack_enumeration(p, b, W):
    """Optimal 2PCK value by enumerating every integer allocation (small instances only)."""
    best = float("-inf")
    for xs in itertools.product(*[range(int(row[2]) + 1) for row in b]):
        if sum(xs) <= W:
            best = max(best, sum(piece_value(pr, br, x) for pr, br, x in zip(p, b, xs)))
    return best


def solution_value(p, b, W, items, pivot):
    """Budget used and value of the solution 'functions in ``items`` at ``u``, ``pivot`` gets the rest of ``W``'."""
    items = [int(j) for j in items]
    used = sum(int(b[j, 2]) for j in items)
    value = sum(piece_value(p[j], b[j], int(b[j, 2])) for j in items)
    value += sum(piece_value(p[j], b[j], 0) for j in range(len(p)) if j not in items and j != pivot)
    if pivot != -1:
        value += piece_value(p[pivot], b[pivot], min(max(W - used, 0), int(b[pivot, 2])))
    return used, value


def bin_loads(Z, a_bar, a_hat):
    """Nominal load and total deviation of every bin for the assignment matrix ``Z`` (items x bins)."""
    Z = np.asarray(Z)
    return np.asarray(a_bar) @ Z, np.asarray(a_hat) @ Z


def worst_case_overtime(load, dev, V, c, Omega):
    """max sum_j c_j (load_j + x_j - V)_+ over integers 0 <= x_j <= dev_j with sum_j x_j <= Omega."""
    best = [0.0] * (Omega + 1)
    for lj, uj, cj in zip(load, dev, c):
        best = [max(best[w - x] + cj * max(lj + x - V, 0) for x in range(min(int(uj), w) + 1))
                for w in range(Omega + 1)]
    return best[Omega]


def worst_case_overtime_enumeration(load, dev, V, c, Omega):
    """The same maximum by enumerating every integer allocation of the budget to the bins."""
    best = 0.0
    for xs in itertools.product(*[range(min(int(u), Omega) + 1) for u in dev]):
        if sum(xs) <= Omega:
            best = max(best, sum(cj * max(lj + x - V, 0) for lj, x, cj in zip(load, xs, c)))
    return best


def scenario_cost(Z, a_bar, a, V, c):
    """Overtime cost of the assignment ``Z`` when the deviations are ``a``."""
    load = (np.asarray(a_bar) + np.asarray(a)) @ np.asarray(Z)
    return float(sum(cj * max(lj - V, 0) for lj, cj in zip(load, c)))


def robust_optimum(a_bar, a_hat, V, c, Omega):
    """Optimal value of robust extensible bin packing by enumerating every assignment of items to bins."""
    n, m = len(a_bar), len(c)
    best = float("inf")
    for assignment in itertools.product(range(m), repeat=n):
        Z = np.zeros((n, m))
        Z[np.arange(n), assignment] = 1
        load, dev = bin_loads(Z, a_bar, a_hat)
        value = len(set(assignment)) + worst_case_overtime(load, dev, V, c, Omega)
        best = min(best, value)
    return best
