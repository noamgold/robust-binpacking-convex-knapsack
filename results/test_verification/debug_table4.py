"""Diagnose the Week 3 V1, Omega=477 case-study run of TEST's rebpp.solve_instance (cycling)."""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

CODE = Path(__file__).resolve().parent / "code" / "TEST"
sys.path.insert(0, str(CODE / "src"))
import rebpp  # noqa: E402

week, model, omega = (int(x) for x in sys.argv[1:4]) if len(sys.argv) > 3 else (3, 1, 477)
V = 60 * {3: 8, 7: 10, 8: 7}[week]
d = pd.read_csv(CODE / "data" / ("Dep13300_Week%d_V%d.csv" % (week, model)))
a_bar = np.asarray(np.round(d["a"].to_numpy()), dtype="int")
a_hat = np.asarray(np.round(d["ahat"].to_numpy()), dtype="int")
c = [4 / V] * 5
print("n", len(a_bar), "sum a_bar", a_bar.sum(), "sum a_hat", a_hat.sum(), "Omega", omega, "5V", 5 * V)

rebpp.TIME_LIMIT = 20
orig = rebpp.convex_pw_knapsack_wrapper
calls = []


def wrapped(p, b, Omega, Z, a_hat_, sos=True):
    res = orig(p, b, Omega, Z, a_hat_, sos)
    calls.append((p.copy(), b.copy(), Z.copy(), res))
    return res


rebpp.convex_pw_knapsack_wrapper = wrapped
rebpp.solve_instance(a_bar, a_hat, V, c, omega)

p, b, Z, (p_star, a, const) = calls[-1]
a = np.array(a, dtype=float)
print("last call: p_star", p_star, "constant", const, "sum a", a.sum())
print("p\n", p, "\nb\n", b)
bins = [j for j in range(5) if Z[:, j].max() > 0.9]
f = {j: a_bar[Z[:, j] > 0.9].sum() for j in bins}
u = {j: a_hat[Z[:, j] > 0.9].sum() for j in bins}
print("f", f, "u", u)
cost_a = sum(c[j] * max(f[j] + a[Z[:, j] > 0.9].sum() - V, 0) for j in bins)
print("overtime cost of returned scenario a:", cost_a)


def best(omega_):
    """Exact eta*: per bin, deviation d_j in [0, u_j]; cost convex piecewise linear -> at most one partial bin."""
    best_v = 0
    for full in itertools.chain.from_iterable(itertools.combinations(bins, k) for k in range(len(bins) + 1)):
        used = sum(u[j] for j in full)
        if used > omega_:
            continue
        rest = omega_ - used
        base = sum(c[j] * max(f[j] + u[j] - V, 0) for j in full)
        others = [j for j in bins if j not in full]
        v = base + sum(c[j] * max(f[j] - V, 0) for j in others)
        for j in others:
            add = c[j] * (max(f[j] + min(rest, u[j]) - V, 0) - max(f[j] - V, 0))
            v = max(v, base + sum(c[k] * max(f[k] - V, 0) for k in others) + add)
        best_v = max(best_v, v)
    return best_v


print("exact eta* of the final assignment:", best(omega))
print("iterations", len(calls), "distinct p_star", sorted(set(round(x[3][0], 6) for x in calls))[-5:])
