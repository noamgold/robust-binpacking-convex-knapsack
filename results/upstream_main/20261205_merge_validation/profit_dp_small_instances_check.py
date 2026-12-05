import itertools, random, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
import sos2
fn = getattr(sos2, "convex_pw_knapsack_profit_dp", None) or sos2.convex_pw_knapsack_dp_profit
def exact(p, b, W):
    best = 0.0
    for xs in itertools.product(*[range(int(row[2]) + 1) for row in b]):
        if sum(xs) <= W:
            best = max(best, sum(float(np.interp(x, br, pr)) for x, br, pr in zip(xs, b, p)))
    return best
random.seed(7)
cls = {"budget >= total length (W >= sum u)": [0, 0], "budget < total length, general kinks": [0, 0]}
vals = []
for trial in range(300):
    n = random.randint(2, 4)
    u = [random.randint(1, 7) for _ in range(n)]
    kink = [random.randint(0, ui - 1) for ui in u]
    pbar = [random.randint(1, 9) for _ in range(n)]
    p = np.array([[0.0, 0.0, float(v)] for v in pbar]); b = np.array([[0, k, ui] for k, ui in zip(kink, u)])
    W = random.randint(1, sum(u) + 2)
    key = "budget >= total length (W >= sum u)" if W >= sum(u) else "budget < total length, general kinks"
    try: val = float(fn(p.copy(), b.copy(), W)[0])
    except Exception: val = float("nan")
    vals.append(val)
    cls[key][0] += 1; cls[key][1] += not abs(val - exact(p, b, W)) < 1e-9
for k, (n, w) in cls.items(): print("  %-40s wrong in %3d of %3d" % (k, w, n))
# Table 1 style: kink = u - 1, u = pbar + r, budget below the total length
random.seed(11); n1 = w1 = 0
for trial in range(300):
    n = random.randint(2, 5); r = random.randint(1, 3)
    pbar = [random.randint(1, 9) for _ in range(n)]; u = [v + r for v in pbar]
    p = np.array([[0.0, 0.0, float(v)] for v in pbar]); b = np.array([[0, ui - 1, ui] for ui in u])
    W = random.randint(1, sum(u) - 1)
    try: val = float(fn(p.copy(), b.copy(), W)[0])
    except Exception: val = float("nan")
    n1 += 1; w1 += not abs(val - exact(p, b, W)) < 1e-9
print("  %-40s wrong in %3d of %3d" % ("Table 1 structure (kink = u - 1, W < sum u)", w1, n1))
import json; json.dump(vals, open(sys.argv[2], "w"))
