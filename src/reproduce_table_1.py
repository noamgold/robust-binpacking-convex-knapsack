"""Reproduce Table 1 of Goldberg, Poss & Marmor (EJOR 2027):
SOS-2 formulation (16) solved by Gurobi vs. the profit-based DP (Algorithm 2) and the
weight-based Omega-DP (Appendix A) on random inversely strongly correlated (2PCK) instances,
n in {100, 250, 500}, R in {1e2, 1e3, 1e4}, 30 capacities Omega = ceil((5+3i)/101 * sum u), i=1..30.

This re-implements the __main__ block of sos2.py, which produced the original log
test_newdpPvsOm2.out. The instances are generated with numpy's global RNG (seed 0, set when
knapsack.py is imported) in the order n = 50, 100, 250, 500 and R = 1e2, 1e3, 1e4. To get the
same instances, all of these are always generated, including n = 50 (not in the paper's table),
and the solvers are run only for the selected n / R.

SOS time limit: 1800 s (sos2.TIMELIMIT). Gurobi threads: Gurobi's default (as in the original
run: the logged CPU time is about 32x the elapsed time), unless --threads is given
(the paper text says single thread: use --threads 1 for that).

Usage (from src/):
  python3 reproduce_table_1.py                         # whole table (about a day)
  python3 reproduce_table_1.py --n 100 --R 100 1000    # a subset
  python3 reproduce_table_1.py --check-only            # only check instances vs instances/
"""
import argparse
import csv
import math
import os
import random
import time

import numpy as np

import sos2
from sos2 import sos2_gurobi, convex_pw_knapsack_omega_dp, convex_pw_knapsack_profit_dp
from knapsack import generate_random_instance

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(HERE, "reproduce_out")
GEN_ORDER_N = [50, 100, 250, 500]
GEN_ORDER_R = [100, 1000, 10000]
NUM_CAP = 30

# (n, R) -> SOS avg, max, avg w/l, limit | DP avg, max, limit | Omega-DP avg, max, limit
PAPER = {
    (100, 100): (0.52, 6.61, 0.52, 0, 0.03, 0.05, 0, 0.04, 0.08, 0),
    (100, 1000): (31.79, 799.80, 31.79, 0, 0.25, 0.46, 0, 0.35, 0.74, 0),
    (100, 10000): (9.75, 239.23, 129.11, 2, 2.76, 5.18, 0, 4.11, 9.00, 0),
    (250, 100): (8.82, 184.42, 187.94, 3, 0.19, 0.33, 0, 0.25, 0.51, 0),
    (250, 1000): (3.53, 50.67, 422.72, 7, 1.69, 2.95, 0, 2.45, 5.77, 0),
    (250, 10000): (19.49, 353.96, 256.90, 4, 17.53, 30.12, 0, 27.12, 56.83, 0),
    (500, 100): (31.89, 757.16, 326.58, 5, 0.71, 1.46, 0, 0.93, 2.07, 0),
    (500, 1000): (83.58, 1234.66, 369.66, 5, 6.55, 12.81, 0, 11.00, 28.26, 0),
    (500, 10000): (2.65, 19.65, 721.61, 12, 72.49, 124.25, 0, 118.49, 265.55, 0),
}


def make_pb(p_random, b_random):
    """Breakpoint matrices as in sos2.py: p = [0, 0, p_j], b = [0, u_j - 1, u_j]."""
    p = np.array([[0, 0, pv] for pv in p_random]).reshape(-1, 3)
    b = np.array([[0, bv - 1, bv] for bv in b_random], dtype=int).reshape(-1, 3)
    return p, b


def generate_all():
    """Generate every instance in the original order. Returns {(n, R): [(p, b, W, p_raw, b_raw), ...]}."""
    random.seed(101)
    np.random.seed(0)
    inst = {}
    for n in GEN_ORDER_N:
        for R in GEN_ORDER_R:
            lst = []
            for i in range(1, NUM_CAP + 1):
                p_random, b_random = generate_random_instance(n, R, True)
                p, b = make_pb(p_random, b_random)
                W = int(math.ceil((5 + i * 3) / 101 * sum(b_random)))
                lst.append((p, b, W, p_random, b_random))
            inst[(n, R)] = lst
    return inst


def check_instances(inst):
    """Compare with the files the original run left in instances/ (the last R per n, i.e. R=1e4)."""
    ok = bad = 0
    for n in GEN_ORDER_N:
        for i in range(1, NUM_CAP + 1):
            fn = os.path.join(HERE, "instances", f"data{n}_{n}_{i}.txt")
            if not os.path.exists(fn):
                continue
            saved = np.loadtxt(fn, delimiter=",", skiprows=1)[:, 1:]
            _, _, _, p_raw, b_raw = inst[(n, 10000)][i - 1]
            if np.array_equal(saved, np.column_stack((b_raw, p_raw))):
                ok += 1
            else:
                bad += 1
    print(f"instance check against instances/: {ok} identical, {bad} different")
    return bad == 0


def jit_warmup():
    """Compile the numba DPs on a tiny instance (in the original run this happened on n=50)."""
    p, b = make_pb(np.array([5.0, 7.0, 3.0]), np.array([15, 17, 13]))
    convex_pw_knapsack_profit_dp(p, b, 20)
    convex_pw_knapsack_omega_dp(p, b, 20)


def timed(fn, *a):
    t = time.time()
    r = fn(*a)
    return r, time.time() - t


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n", type=int, nargs="*", default=[100, 250, 500], help="item counts to solve")
    ap.add_argument("--R", type=int, nargs="*", default=GEN_ORDER_R, help="R values to solve")
    ap.add_argument("--caps", type=int, nargs="*", help="only these capacity indices i (1..30)")
    ap.add_argument("--threads", type=int, default=None, help="Gurobi threads for SOS (default: Gurobi default)")
    ap.add_argument("--time-limit", type=float, default=1800, help="SOS time limit (s)")
    ap.add_argument("--no-sos", action="store_true", help="skip the Gurobi SOS runs (DP columns only)")
    ap.add_argument("--check-only", action="store_true")
    args = ap.parse_args()

    sos2.TIMELIMIT = args.time_limit
    inst = generate_all()
    check_instances(inst)
    if args.check_only:
        return
    jit_warmup()

    os.makedirs(OUT_DIR, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    det_path = os.path.join(OUT_DIR, f"table1_{stamp}_instances.csv")
    sum_path = os.path.join(OUT_DIR, f"table1_{stamp}.csv")
    det_f = open(det_path, "w", newline="")
    det = csv.writer(det_f)
    det.writerow(["n", "R", "i", "W", "sos_val", "sos_time", "dp_val", "dp_time", "omdp_val", "omdp_time", "mismatch"])
    summary = []
    lim = args.time_limit - 1

    for n in GEN_ORDER_N:
        if n not in args.n:
            continue
        for R in GEN_ORDER_R:
            if R not in args.R:
                continue
            sos_t, dp_t, om_t = [], [], []
            mism = 0
            for i, (p, b, W, _, _) in enumerate(inst[(n, R)], start=1):
                if args.caps and i not in args.caps:
                    continue
                if args.no_sos:
                    sos_val, st = float("nan"), float("nan")
                else:
                    (sos_val, _, _, st, _) = sos2_gurobi(p, b, W, args.threads)
                (dp_val, _, _), dt = timed(convex_pw_knapsack_profit_dp, p, b, W)
                (om_val, _, _), ot = timed(convex_pw_knapsack_omega_dp, p, b, W)
                bad = (not args.no_sos and st <= lim and
                       (abs(sos_val - dp_val) / sos_val > 1e-4 or abs(sos_val - om_val) / sos_val > 1e-4))
                mism += bad
                print(f"n={n} R={R} i={i} W={W}: sos {sos_val:.2f} ({st:.2f}s)  DP {dp_val:.2f} ({dt:.2f}s)"
                      f"  Omega-DP {om_val:.2f} ({ot:.2f}s){'  MISMATCH' if bad else ''}", flush=True)
                det.writerow([n, R, i, W, sos_val, st, dp_val, dt, om_val, ot, int(bad)])
                det_f.flush()
                sos_t.append(st)
                dp_t.append(dt)
                om_t.append(ot)

            sos_wo = [t for t in sos_t if t <= lim]
            row = dict(
                n=n, R=R,
                sos_avg=np.mean(sos_wo) if sos_wo else float("nan"),
                sos_max=max(sos_wo) if sos_wo else float("nan"),
                sos_avg_wl=np.mean(sos_t), sos_limit=len(sos_t) - len(sos_wo) if not args.no_sos else 0,
                dp_avg=np.mean(dp_t), dp_max=max(dp_t), dp_limit=sum(t > lim for t in dp_t),
                omdp_avg=np.mean(om_t), omdp_max=max(om_t), omdp_limit=sum(t > lim for t in om_t),
                mismatches=mism,
            )
            summary.append(row)
            vals = [row[k] for k in list(row)[2:12]]
            print(f"ROW {n} & {R} & " + " & ".join(f"{v:.2f}" if isinstance(v, float) else str(v) for v in vals)
                  + f"   | paper {PAPER.get((n, R))}  | value mismatches {mism}", flush=True)

    det_f.close()
    with open(sum_path, "w", newline="") as f:
        if summary:
            w = csv.DictWriter(f, fieldnames=list(summary[0]))
            w.writeheader()
            w.writerows(summary)
    print("\nTable 1: n & R & SOS avg & max & avg w/l & limit & DP avg & max & limit & Omega-DP avg & max & limit")
    for row in summary:
        vals = list(row.values())[:12]
        print(" & ".join(f"{v:.2f}" if isinstance(v, float) else str(v) for v in vals) + " \\\\")
    print(f"\nwritten: {sum_path}\n         {det_path}")


if __name__ == "__main__":
    main()
