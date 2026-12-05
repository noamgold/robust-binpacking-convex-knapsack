"""Random small instances for the tests, drawn from fixed seeds."""
import numpy as np


def two_piece_instance(rng, kind):
    """A 2PCK instance ``(p, b, W)`` with integer breakpoints.

    kind:
      "general"  kinks anywhere in [0, u), different slopes, some rows without gain (all zeros, as rebpp passes
                 closed bins)
      "equal"    the same slope for every function, as in the separation problem of Algorithm 1
      "table1"   integer profits and kink = u - 1, as in the instances of Table 1
    """
    n = int(rng.integers(1, 7))
    u = rng.integers(1, 10, n)
    if kind == "table1":
        kink = u - 1
        gain = rng.integers(1, 10, n).astype(float)
    else:
        kink = (rng.random(n) * u).astype(int)
        slope = np.full(n, 0.25) if kind == "equal" else rng.integers(1, 9, n) / 4.0
        gain = slope * (u - kink)
    p = np.zeros((n, 3))
    p[:, 2] = gain
    b = np.stack([np.zeros(n, dtype=np.int64), kink.astype(np.int64), u.astype(np.int64)], axis=1)
    if kind != "table1":
        closed = rng.random(n) < 0.2
        p[closed] = 0.0
        b[closed] = 0
    # Budgets from 0 to beyond the total length, so that both ends are exercised.
    W = int(rng.integers(0, int(b[:, 2].sum()) + 4))
    return p, b, W


def packing_instance(rng, n_items=None, n_bins=None):
    """A small robust extensible bin packing instance ``(a_bar, a_hat, V, c, Omega)`` with equal costs."""
    n = int(rng.integers(2, 6)) if n_items is None else n_items
    m = int(rng.integers(2, 4)) if n_bins is None else n_bins
    a_bar = np.sort(rng.integers(1, 9, n))
    if len(set(a_bar.tolist())) == 1:  # rebppinit_pyomo needs two different sizes
        a_bar[-1] += 1
    a_hat = np.ceil(0.4 * a_bar).astype(int)
    V = int(max(a_bar.max(), rng.integers(4, 12)))
    Omega = int(rng.integers(0, a_hat.sum() + 2))
    c = np.ones(m) * (1.5 / V)
    return a_bar.astype(int), a_hat, V, c, Omega
