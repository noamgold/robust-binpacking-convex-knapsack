"""Values of the two DPs against exhaustive enumeration on small 2PCK instances (integer data)."""
import itertools, random, sys
import numpy as np
src = sys.argv[1]
sys.path.insert(0, src)
import sos2

def exact(p, b, W):
    best = 0.0
    for xs in itertools.product(*[range(int(row[2]) + 1) for row in b]):
        if sum(xs) <= W:
            best = max(best, sum(float(np.interp(x, br, pr)) for x, br, pr in zip(xs, b, p)))
    return best

random.seed(7)
stats = {"omega": [0, 0, 0.0], "profit": [0, 0, 0.0]}
for trial in range(300):
    n = random.randint(2, 4)
    u = [random.randint(1, 7) for _ in range(n)]
    kink = [random.randint(0, ui - 1) for ui in u]
    pbar = [random.randint(1, 9) for _ in range(n)]
    p = np.array([[0.0, 0.0, float(v)] for v in pbar]); b = np.array([[0, k, ui] for k, ui in zip(kink, u)])
    W = random.randint(1, sum(u) + 2)
    ex = exact(p, b, W)
    for name, fn in (("omega", sos2.convex_pw_knapsack_omega_dp), ("profit", sos2.convex_pw_knapsack_profit_dp)):
        try:
            val = float(fn(p.copy(), b.copy(), W)[0])
        except Exception as exc:
            val = float("nan")
        stats[name][0] += 1
        wrong = not abs(val - ex) < 1e-9
        stats[name][1] += wrong
        if wrong and val == val:
            stats[name][2] = max(stats[name][2], abs(val - ex))
for name, (n, wrong, worst) in stats.items():
    print("%s: %-7s DP differs from exhaustive enumeration in %3d of %d instances (largest difference %.2f)" % (src.split("/")[-1], name, wrong, n, worst))
