"""Run Algorithm 1 on the cheap rows of Tables 2 and 3 with the code in --src and record what it does.

Rows: tau1 = 0.05 and m = 20, 30; Table 2 without inequalities for tau0 = 0.1, 0.2, 0.4; Table 3 (tau0 = 0.2) with
none, (4) and (4),(5). Settings as in reproduce_common.configure_rebpp of origin/main: Omega-DP separation,
VarHintVal warm start, no branch-and-cut, 7200 s limit, Gurobi's default thread count.

For every run the record holds the iterations, theta*, the objective and the exact worst-case overtime cost eta* of
the returned assignment (computed as in ../20261205_exactness_check/check_exactness.py).

    python validate_merge.py --src <repo>/src --table 2 --m 20 --label merged --out DIR
    python validate_merge.py --src <repo>/src --upstream-dp <export of origin/main>/src ...   # original weight DP
"""
import argparse
import json
import math
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "20261205_exactness_check"))
from check_exactness import bin_data, eta_dp, eta_enumeration  # noqa: E402

DATA = os.path.abspath(os.path.join(HERE, "..", "..", "..", "data"))
FLAGS = {"none": (False, False), "4": (True, False), "4,5": (True, True)}


def load_upstream_dp(upstream_src):
    """convex_pw_knapsack_dp of the sos2.py in ``upstream_src``, bound to the knapsack.py next to it."""
    saved = {name: sys.modules.pop(name, None) for name in ("knapsack", "sos2")}
    sys.path.insert(0, upstream_src)
    try:
        import sos2 as upstream
    finally:
        sys.path.remove(upstream_src)
        for name in ("knapsack", "sos2"):
            sys.modules.pop(name, None)
        for name, module in saved.items():
            if module is not None:
                sys.modules[name] = module
    assert os.path.dirname(os.path.abspath(upstream.__file__)) == os.path.abspath(upstream_src)
    return upstream.convex_pw_knapsack_dp


def configure(rebpp, tau0, tau1, symbreak, validineq):
    """Same values as reproduce_common.configure_rebpp; sets the gap under both names used in the branches."""
    settings = dict(TAU0=tau0, TAU1=tau1, GAPVAL1=tau0, GAPVAL2=tau1, SYMBREAK=symbreak, VALIDINEQ=validineq,
                    ITEMSYMBREAK=False, MONOTONICITY_CUT=False, VALIDINEQ2=False, BRANCH_AND_CUT=False,
                    NO_VAR_GEN=False, SOS_SOLVE=False, MIP_START_OR_HINT=2, TIME_LIMIT=7200,
                    PAPER_VERSION_FORMULATION=False)
    for name, value in settings.items():
        setattr(rebpp, name, value)


def instance(k, m, amax):
    family = max(m, 30)  # m = 20 uses the first 20 items of the 30-item file
    data = pd.read_csv(os.path.join(DATA, str(family), "%d_(1,%d)_%d.txt" % (family, amax, k)), skiprows=[1])
    a_bar = np.sort(data.iloc[range(m), 0])
    a_hat = (np.ceil(0.4 * a_bar)).astype(int)
    a_bar = np.asarray(a_bar, dtype="int")
    Omega = int(math.ceil(0.1 * sum(a_hat)))
    V = int((sum(a_hat) + sum(a_bar)) / 8)
    n_bins = int(math.ceil(2 * (sum(a_bar) + Omega) / V))
    return a_bar, a_hat, V, np.ones(n_bins) * (1.5 / V), Omega


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--src", required=True, help="directory with rebpp.py, sos2.py, knapsack.py under test")
    parser.add_argument("--upstream-dp", default=None, help="directory with the sos2.py whose weight DP is used")
    parser.add_argument("--use-reproduce-common", action="store_true",
                        help="configure through reproduce_common.configure_rebpp of --src")
    parser.add_argument("--table", type=int, choices=[2, 3], required=True)
    parser.add_argument("--m", type=int, required=True)
    parser.add_argument("--label", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    out = os.path.abspath(args.out)
    src = os.path.abspath(args.src)
    upstream_dp = load_upstream_dp(os.path.abspath(args.upstream_dp)) if args.upstream_dp else None
    sys.path.insert(0, src)
    import rebpp  # changes the working directory to --src
    assert os.path.dirname(os.path.abspath(rebpp.__file__)) == src
    if upstream_dp is not None:
        rebpp.convex_pw_knapsack_omega_dp = upstream_dp
    rc = None
    if args.use_reproduce_common:
        import reproduce_common as rc

    if args.table == 2:
        amax, rows = 20, [dict(tau0=t0, ineq="none") for t0 in (0.1, 0.2, 0.4)]
    else:
        amax, rows = 100, [dict(tau0=0.2, ineq=q) for q in ("none", "4", "4,5")]
    path = os.path.join(out, "%s_t%d_m%d.jsonl" % (args.label, args.table, args.m))
    with open(path, "w") as fh:
        for row in rows:
            symbreak, validineq = FLAGS[row["ineq"]]
            if rc is not None:
                rc.configure_rebpp(row["tau0"], 0.05, symbreak, validineq)
            else:
                configure(rebpp, row["tau0"], 0.05, symbreak, validineq)
            for k in range(10):
                a_bar, a_hat, V, c, Omega = instance(k, args.m, amax)
                assign, timeL, runTime, _, numBins, iterations, theta, obj, _ = rebpp.solve_instance(
                    a_bar, a_hat, V, c, Omega, 7200)
                load, dev = bin_data(a_bar, a_hat, V, assign, len(c))
                eta = eta_dp(load, dev, V, c, Omega)
                assert abs(eta - eta_enumeration(load, dev, V, c, Omega)) < 1e-9
                rec = dict(label=args.label, table=args.table, m=args.m, amax=amax, tau0=row["tau0"], tau1=0.05,
                           ineq=row["ineq"], instance=k, V=int(V), Omega=int(Omega), iterations=int(iterations),
                           time_limit=bool(timeL), run_time=float(runTime), theta=float(theta), obj=float(obj),
                           bins_used=int((load > 0).sum()), eta_exact=float(eta), eta_minus_theta=float(eta - theta),
                           stops_early=bool(eta - theta > 1e-3))
                fh.write(json.dumps(rec) + "\n")
                fh.flush()
                print("RUN %s t%d m=%d tau0=%s ineq=%s inst=%d: iterations=%d theta=%.6f obj=%.6f eta_exact=%.6f %s"
                      % (args.label, args.table, args.m, row["tau0"], row["ineq"], k, iterations, theta, obj, eta,
                         "STOPS EARLY" if rec["stops_early"] else "ok"), flush=True)
    print("written", path, time.strftime("%H:%M:%S"))


if __name__ == "__main__":
    main()
