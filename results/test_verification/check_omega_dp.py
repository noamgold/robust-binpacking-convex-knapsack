"""Check the Omega-DP's returned scenario against its value, for TEST and for TEST + fix (code/, see setup_code.sh)."""
import importlib.util
import os
import sys
import tempfile
from pathlib import Path

os.environ["NUMBA_CACHE_DIR"] = tempfile.mkdtemp()  # a second copy of sos2 must not overwrite TEST's Numba cache
import numpy as np  # noqa: E402

CODE = Path(__file__).resolve().parent / "code"
sys.path.insert(0, str(CODE / "TEST" / "src"))
import sos2  # noqa: E402

s = importlib.util.spec_from_file_location("sos2_fixed", CODE / "TEST_fix" / "src" / "sos2.py")
sos2_fixed = importlib.util.module_from_spec(s)
s.loader.exec_module(sos2_fixed)


def scenario_value(p, b, W, items, i_max):
    """Value of the scenario the wrapper builds: full deviation on items, the rest of W on i_max."""
    def f(j, x):
        return float(np.interp(x, b[j], p[j]))
    used = sum(b[j, 2] for j in items)
    rest = W - used
    v = sum(p[j, 2] for j in items)
    for j in range(len(p)):
        if j in items:
            continue
        x = min(rest, b[j, 2]) if j == i_max else 0
        v += f(j, x)
    return v, used


p = np.array([[0, 0, 3.83333333], [0, 0, 2.125], [0, 0, 2.86666667], [0, 0, 2.90833333], [0, 0, 2.525]])
b = np.array([[0, 59, 519], [0, 60, 315], [0, 42, 386], [0, 82, 431], [0, 115, 418]])
for name, mod in (("TEST", sos2), ("patched", sos2_fixed)):
    val, items, i_max = mod.convex_pw_knapsack_omega_dp(p.copy(), b.copy(), 477)
    print(name, "value %.4f" % val, "items", list(items), "i_max", i_max,
          "scenario value %.4f (budget used by full items %d)" % scenario_value(p, b, 477, list(items), i_max))

# random 2PCK instances of the Table 1 type and of the Algorithm 1 type (positive intercepts removed as in the wrapper)
rng = np.random.default_rng(0)
bad = {"TEST": 0, "patched": 0}
diffval = 0
N = 3000
for t in range(N):
    n = int(rng.integers(2, 9))
    u = rng.integers(1, 60, n)
    mid = (rng.random(n) * u).astype(int)
    slope = rng.random(n)
    pp = np.zeros((n, 3))
    pp[:, 2] = slope * (u - mid)
    bb = np.stack([np.zeros(n, int), mid, u], axis=1)
    W = int(rng.integers(1, u.sum() + 5))
    vals = []
    for name, mod in (("TEST", sos2), ("patched", sos2_fixed)):
        val, items, i_max = mod.convex_pw_knapsack_omega_dp(pp.copy(), bb.copy(), W)
        sv, used = scenario_value(pp, bb, W, list(items), i_max)
        vals.append(val)
        if used > W or sv < val - 1e-6:
            bad[name] += 1
    diffval += abs(vals[0] - vals[1]) > 1e-9
print("random instances:", N, "scenario worse than returned value:", bad, "value differs TEST vs patched:", diffval)
