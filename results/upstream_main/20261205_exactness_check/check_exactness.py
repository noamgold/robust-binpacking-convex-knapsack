"""Does Algorithm 1, as run by the authors' reproduction scripts, stop at the true worst case?

For every instance of the selected rows of Tables 2 and 3 (tau1 = 0.05), run rebpp.solve_instance with the settings
of reproduce_common.configure_rebpp, then compute the exact worst-case overtime cost eta* of the returned assignment
without using any separation code of the repository, and compare it with the theta* at which Algorithm 1 stopped.
A run "stops early" if eta* > theta* + 1e-3 (rebpp.VIOL_TOL, the tolerance of the stopping test).

    python check_exactness.py --snapshot /tmp/upstream_main_25ef433 --table 2 --m 20 --out DIR

eta* is computed twice, by an integer dynamic program over the bins and by enumerating the sets of bins pushed into
overtime; the two values must agree.
"""
import argparse
import itertools
import json
import os
import sys
import time

import numpy as np


def bin_data(a_bar, a_hat, V, assign, n_bins):
    """Nominal load and total deviation of every bin for the assignment (rows: item, bin)."""
    load, dev = np.zeros(n_bins, dtype=np.int64), np.zeros(n_bins, dtype=np.int64)
    seen = set()
    for i, j in assign.to_numpy(dtype=int):
        assert i not in seen, "item assigned twice"
        seen.add(i)
        load[j] += a_bar[i]
        dev[j] += a_hat[i]
    assert seen == set(range(len(a_bar))), "not every item is assigned"
    return load, dev


def eta_dp(load, dev, V, c, Omega):
    """max sum_j c_j (load_j + x_j - V)_+ over integers 0 <= x_j <= dev_j with sum_j x_j <= Omega."""
    best = [0.0] * (Omega + 1)
    for lj, uj, cj in zip(load, dev, c):
        best = [max(best[w - x] + cj * max(lj + x - V, 0) for x in range(min(int(uj), w) + 1))
                for w in range(Omega + 1)]
    return best[Omega]


def eta_enumeration(load, dev, V, c, Omega):
    """The same maximum: choose the bins pushed past V, pay their free capacity, spend the rest greedily."""
    free = np.maximum(V - load, 0)
    base = float(sum(cj * max(lj - V, 0) for lj, cj in zip(load, c)))
    can = [j for j in range(len(load)) if dev[j] > free[j]]
    best = base
    for mask in itertools.product((0, 1), repeat=len(can)):
        chosen = [j for j, take in zip(can, mask) if take]
        rest = Omega - sum(free[j] for j in chosen)
        if rest < 0:
            continue
        value = base
        for j in sorted(chosen, key=lambda j: -c[j]):
            x = min(rest, dev[j] - free[j])
            value += c[j] * x
            rest -= x
        best = max(best, value)
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--snapshot", required=True, help="directory with an export of the commit under test")
    parser.add_argument("--table", type=int, choices=[2, 3], required=True)
    parser.add_argument("--m", type=int, required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    out = os.path.abspath(args.out)
    sys.path.insert(0, os.path.join(args.snapshot, "src"))
    import rebpp                       # changes the working directory to <snapshot>/src
    import reproduce_common as rc

    if args.table == 2:
        amax, rows = 20, [dict(tau0=t0, ineq="none") for t0 in (0.1, 0.2, 0.4)]
    else:
        amax, rows = 100, [dict(tau0=0.2, ineq=q) for q in ("none", "4", "4,5")]
    flags = {"none": (False, False), "4": (True, False), "4,5": (True, True)}
    path = os.path.join(out, "records_t%d_m%d.jsonl" % (args.table, args.m))
    with open(path, "w") as fh:
        for row in rows:
            symbreak, validineq = flags[row["ineq"]]
            rc.configure_rebpp(row["tau0"], 0.05, symbreak, validineq)
            for k in range(rc.NUM_TESTS):
                a_bar, fname = rc.read_instance(k, args.m, amax)
                a_bar, a_hat, V, c, Omega = rc.build_instance(a_bar)
                start = time.time()
                assign, timeL, runTime, _, numBins, iterations, theta, obj, _ = rebpp.solve_instance(
                    a_bar, a_hat, V, c, Omega, rc.TIME_LIMIT)
                load, dev = bin_data(a_bar, a_hat, V, assign, len(c))
                eta = eta_dp(load, dev, V, c, Omega)
                eta2 = eta_enumeration(load, dev, V, c, Omega)
                assert abs(eta - eta2) < 1e-9, (eta, eta2)
                rec = dict(table=args.table, m=args.m, amax=amax, tau0=row["tau0"], tau1=0.05, ineq=row["ineq"],
                           instance=k, data_file=os.path.basename(fname), V=int(V), Omega=int(Omega),
                           bins_available=len(c), bins_used=int((load > 0).sum()), iterations=int(iterations),
                           time_limit=bool(timeL), run_time=float(runTime), theta=float(theta), obj=float(obj),
                           eta_exact=float(eta), eta_minus_theta=float(eta - theta),
                           stops_early=bool(eta - theta > rebpp.VIOL_TOL), wall=time.time() - start)
                fh.write(json.dumps(rec) + "\n")
                fh.flush()
                print("CHECK t%d m=%d tau0=%s ineq=%s inst=%d: iterations=%d theta=%.6f eta_exact=%.6f diff=%.6f %s"
                      % (args.table, args.m, row["tau0"], row["ineq"], k, iterations, theta, eta, eta - theta,
                         "STOPS EARLY" if rec["stops_early"] else "ok"), flush=True)
    print("written", path)


if __name__ == "__main__":
    main()
