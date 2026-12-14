"""Algorithm 1 on benchmark instances with the settings of the reproduction scripts: it must stop at the worst case."""
import numpy as np
import pytest

import reference as ref

pytestmark = [pytest.mark.gurobi, pytest.mark.slow]

# (items, a_max, tau0, inequality (4), inequality (5), instance): rows of Tables 2 and 3 that take seconds.
RUNS = [(20, 20, 0.1, False, False, 2), (20, 20, 0.4, False, False, 9), (20, 100, 0.2, True, False, 0),
        (20, 100, 0.2, True, True, 0), (20, 100, 0.2, True, True, 5), (30, 100, 0.2, True, True, 1)]


@pytest.mark.parametrize("m, amax, tau0, symbreak, validineq, k", RUNS)
def test_stops_at_the_worst_case(monkeypatch, m, amax, tau0, symbreak, validineq, k):
    import rebpp
    import reproduce_common as rc

    for name, value in dict(vars(rebpp)).items():
        if name.isupper():
            monkeypatch.setattr(rebpp, name, value)  # restore the switches after the test
    rc.configure_rebpp(tau0, 0.05, symbreak, validineq)
    a_bar, _ = rc.read_instance(k, m, amax)
    a_bar, a_hat, V, c, Omega = rc.build_instance(a_bar)
    assign, timeL, _, _, bins, _, theta, obj, _ = rebpp.solve_instance(a_bar, a_hat, V, c, Omega, 600)
    assert not timeL
    Z = np.zeros((len(a_bar), len(c)))
    for i, j in assign.to_numpy(dtype=int):
        Z[i, j] = 1
    assert np.array_equal(Z.sum(axis=1), np.ones(len(a_bar)))
    load, dev = ref.bin_loads(Z, a_bar, a_hat)
    eta = ref.worst_case_overtime(load, dev, V, c, Omega)
    assert eta <= theta + rebpp.VIOL_TOL + 1e-9, "stopped with theta %.6f below the worst case %.6f" % (theta, eta)
    assert abs(obj - (bins + theta)) < 1e-6
