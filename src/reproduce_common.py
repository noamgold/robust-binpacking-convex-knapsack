"""Shared driver for reproduce_table_2.py and reproduce_table_3.py.

Re-implements the experiment loop of rbptest_grb.py, but instead of relying on
hand-edited constants in rbptest_grb.py / rebpp.py, every parameter is set
explicitly per table row (module globals of rebpp are overridden before each run).

Settings recovered from the logs and code snapshots saved next to them
(out_0.01*, out_0.05*, out_0.0*_cuts):
  * instances: Song et al. (2018) files ../data/<m>/<m>_(1,<amax>)_<k>.txt, k=0..9;
    m=20 uses the first 20 items of the m=30 file (then sorted).
  * a_hat = ceil(0.4 a_bar), Omega = ceil(0.1 sum a_hat), V = floor((sum a_bar + sum a_hat)/8),
    c = 1.5/V, n_bins = ceil(2 (sum a_bar + Omega) / V).
  * separation by the weight-based (Omega) DP, i.e. rebpp.SOS_SOLVE = False.
  * warm start by VarHintVal (MIP_START_OR_HINT = 2).
  * no branch-and-cut, no item symmetry breaking, no monotonicity cut
    (ITEMSYMBREAK and MONOTONICITY_CUT were added to rebpp.py after these runs).
  * time limit 7200 s per instance, Gurobi default threads.
"""
import csv
import math
import os
import statistics as stat
import sys
import time

import numpy as np
import pandas as pd

import rebpp  # note: importing rebpp chdirs into this (src) directory

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "reproduce_out")

DEV_PROP = 0.4
ROB_LEVEL_MULT = 0.1
V_MULT = 1 / 8
C_CONST = 1.5
NUM_TESTS = 10
TIME_LIMIT = 7200


def read_instance(k, m, amax):
    """Items of instance k with m items and sizes in (1, amax) (as in rbptest_grb.read_instance)."""
    src = max(m, 30)  # m=20 is taken from the m=30 file
    fname = os.path.join(DATA_DIR, str(src), f"{src}_(1,{amax})_{k}.txt")
    data = pd.read_csv(fname, skiprows=[1])
    return np.sort(data.iloc[range(m), 0]), fname


def build_instance(a_bar):
    a_hat = (np.ceil(DEV_PROP * a_bar)).astype(int)
    a_bar = np.asarray(a_bar, dtype="int")
    Omega = int(math.ceil(ROB_LEVEL_MULT * sum(a_hat)))
    V = int(V_MULT * (sum(a_hat) + sum(a_bar)))
    n_bins = int(math.ceil(2 * (sum(a_bar) + Omega) / V))
    c = np.ones(n_bins) * (C_CONST / V)
    return a_bar, a_hat, V, c, Omega


def configure_rebpp(tau0, tau1, symbreak, validineq, warm_start=2, time_limit=TIME_LIMIT, paper_version=False):
    rebpp.GAPVAL1 = tau0
    rebpp.GAPVAL2 = tau1
    rebpp.SYMBREAK = symbreak          # inequalities (4)
    rebpp.VALIDINEQ = validineq        # inequalities (5) (also adds (4) inside rebpp)
    rebpp.ITEMSYMBREAK = False
    rebpp.MONOTONICITY_CUT = False
    rebpp.VALIDINEQ2 = False
    rebpp.BRANCH_AND_CUT = False
    rebpp.NO_VAR_GEN = False
    rebpp.SOS_SOLVE = False            # weight-based DP (Appendix A) for the separation
    rebpp.MIP_START_OR_HINT = warm_start
    rebpp.TIME_LIMIT = time_limit
    rebpp.PAPER_VERSION_FORMULATION = paper_version


def run_row(m, amax, tau0, tau1, symbreak=False, validineq=False, warm_start=2,
            instances=range(NUM_TESTS), time_limit=TIME_LIMIT, label="", paper_version=False):
    """Run one table row; returns a dict with the table columns plus per-instance details."""
    configure_rebpp(tau0, tau1, symbreak, validineq, warm_start, time_limit, paper_version)
    per_inst = []
    for k in instances:
        a_bar, fname = read_instance(k, m, amax)
        a_bar, a_hat, V, c, Omega = build_instance(a_bar)
        print(f"[{label}] m={m} instance {k} ({os.path.basename(fname)}): V={V} Omega={Omega} bins={len(c)}",
              flush=True)
        _, timeL, runTime, masterTime, numBins, scen, theta, obj, _ = rebpp.solve_instance(
            a_bar, a_hat, V, c, Omega, time_limit)
        hit = bool(timeL) or runTime >= time_limit - 1e-6
        per_inst.append(dict(instance=k, time=runTime, master_time=masterTime, iterations=scen,
                             bins=numBins, theta=theta, obj=obj, time_limit=hit))
        print(f"[{label}] m={m} instance {k}: time={runTime:.2f} iterations={scen} obj={obj} "
              f"limit={hit}", flush=True)

    times = [r["time"] for r in per_inst]
    times_wo = [r["time"] for r in per_inst if not r["time_limit"]]
    iters = [r["iterations"] for r in per_inst]
    return dict(
        m=m, tau0=tau0, tau1=tau1,
        avg=stat.mean(times_wo) if times_wo else float("nan"),
        max=max(times_wo) if times_wo else float("nan"),
        avg_wlim=stat.mean(times),
        it_avg=stat.mean(iters), it_max=max(iters),
        limit=len(times) - len(times_wo),
        details=per_inst,
    )


def write_outputs(table_name, rows, extra_cols):
    """Write a summary CSV, a per-instance CSV and print LaTeX-style rows."""
    os.makedirs(OUT_DIR, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    summ = os.path.join(OUT_DIR, f"{table_name}_{stamp}.csv")
    det = os.path.join(OUT_DIR, f"{table_name}_{stamp}_instances.csv")
    cols = ["m"] + extra_cols + ["tau1", "avg", "max", "avg_wlim", "it_avg", "it_max", "limit"]
    with open(summ, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with open(det, "w", newline="") as f:
        w = None
        for r in rows:
            for d in r["details"]:
                rec = {"m": r["m"], **{c: r[c] for c in extra_cols}, "tau1": r["tau1"], **d}
                if w is None:
                    w = csv.DictWriter(f, fieldnames=list(rec.keys()))
                    w.writeheader()
                w.writerow(rec)
    print(f"\n{table_name}: " + " & ".join(cols))
    for r in rows:
        print(" & ".join(_fmt(r[c]) for c in cols) + " \\\\")
    print(f"\nwritten: {summ}\n         {det}")


def _fmt(v):
    if isinstance(v, float):
        return f"{v:.2f}"
    return str(v)


def parse_common(parser):
    parser.add_argument("--m", type=int, nargs="*", help="only these m values")
    parser.add_argument("--tau1", type=float, nargs="*", help="only these tau1 values")
    parser.add_argument("--instances", type=int, nargs="*", default=list(range(NUM_TESTS)),
                        help="instance indices (default 0..9)")
    parser.add_argument("--time-limit", type=float, default=TIME_LIMIT)
    parser.add_argument("--dry-run", action="store_true", help="list the rows and exit")
    return parser


def select(rows, args):
    out = []
    for r in rows:
        if args.m and r["m"] not in args.m:
            continue
        if args.tau1 and not any(abs(r["tau1"] - t) < 1e-12 for t in args.tau1):
            continue
        out.append(r)
    return out


if __name__ == "__main__":
    sys.exit("run reproduce_table_2.py or reproduce_table_3.py")
