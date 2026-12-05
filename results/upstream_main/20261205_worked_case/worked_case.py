"""One early-stop run of main in detail: Table 2, m = 20, tau0 = 0.4, tau1 = 0.05, instance 4.

    python worked_case.py <export of origin/main>

Runs Algorithm 1 with the code of main and the settings of its reproduce_common.configure_rebpp, then shows, for the
assignment it returns, what the weight DP of main reports as worst case and what the worst case is.
"""
import itertools
import sys

import numpy as np

sys.path.insert(0, sys.argv[1] + "/src")
import rebpp  # noqa: E402  (changes the working directory to <export>/src)
import reproduce_common as rc  # noqa: E402

rc.configure_rebpp(0.4, 0.05, False, False)
a_bar, fname = rc.read_instance(4, 20, 20)
a_bar, a_hat, V, c, Omega = rc.build_instance(a_bar)
assign, timeL, runTime, _, bins, iterations, theta, obj, _ = rebpp.solve_instance(a_bar, a_hat, V, c, Omega, 7200)
Z = np.zeros((len(a_bar), len(c)))
for i, j in assign.to_numpy(dtype=int):
    Z[i, j] = 1
load, dev = a_bar @ Z, a_hat @ Z
print("\n=== WORKED CASE ===")
print("items a_bar:", a_bar.tolist())
print("deviations a_hat:", a_hat.tolist())
print("V = %d, Omega = %d, cost per unit of overtime c = 1.5/V = %.6f, bins available %d" % (V, Omega, c[0], len(c)))
print("Algorithm 1 (main): iterations %d, bins %d, theta* = %.6f, objective %.6f" % (iterations, bins, theta, obj))
used = [j for j in range(len(c)) if load[j] > 0]
print("bin  load  free=V-load  deviation u  overtime if it gets x units")
for j in used:
    print("%3d  %4d  %4d         %4d         c*max(x-%d,0), x<=%d" % (j, load[j], V - load[j], dev[j], max(V - load[j], 0), dev[j]))
p, b, _ = rebpp.create_sos_instance(a_bar, a_hat, V, c, None, Z)
eta_main, a_main, _ = rebpp.convex_pw_knapsack_wrapper(p, b, Omega, Z, a_hat, False)
print("weight DP of main: eta = %.6f = %.1f units of overtime" % (eta_main, eta_main / c[0]))
best, best_x = -1.0, None
for xs in itertools.product(*[range(min(int(dev[j]), Omega) + 1) for j in used]):
    if sum(xs) <= Omega:
        val = sum(c[j] * max(load[j] + x - V, 0) for j, x in zip(used, xs))
        if val > best + 1e-12:
            best, best_x = val, xs
print("exact worst case by enumeration: eta* = %.6f = %.1f units of overtime, budget per bin %s" % (
    best, best / c[0], dict(zip(used, best_x))))
print("stopping test of Algorithm 1: eta <= theta* + 0.001:  main's eta %.6f -> %s;  exact eta* %.6f -> %s" % (
    eta_main, eta_main <= theta + 1e-3, best, best <= theta + 1e-3))
print("reported objective %.6f; true cost of this assignment %d + %.6f = %.6f (difference %.6f = %.2f%%)" % (
    obj, bins, best, bins + best, bins + best - obj, 100 * (bins + best - obj) / (bins + best)))
