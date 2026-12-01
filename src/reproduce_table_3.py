"""Reproduce Table 3 of Goldberg, Poss & Marmor (EJOR 2027):
Algorithm 1 on the harder Song et al. (2018) instances with a_max = 100, tau0 = 0.2,
time limit 2 h, with no inequalities, symmetry breaking (4), and (4)+(5);
tau1 = 0.01 (m = 20) and tau1 = 0.05 (m = 20, 30, 60, 90).
Same settings as Table 2 otherwise (c = 1.5/V, VarHintVal warm start, weight-based DP).

Original logs: out_0.01_cuts/test_bp_20_100_0.2_0.01_{none,symonly,cuts}_newdp.out,
out_0.05_cuts/test_bp_all_100_0.2_0.05_{none,symonly,cuts}_newdp.out.

Usage (from src/):
  python3 reproduce_table_3.py                          # whole table (many hours)
  python3 reproduce_table_3.py --ineq 4,5 --tau1 0.05   # a subset of the rows
"""
import argparse

from reproduce_common import parse_common, run_row, select, write_outputs

AMAX = 100
TAU0 = 0.2

# inequality option -> (SYMBREAK, VALIDINEQ)
INEQ = {"none": (False, False), "4": (True, False), "4,5": (True, True)}

# (m, tau1, ineq) -> (avg, max, avg w/lim, it avg, it max, limit) as printed in the paper
PAPER = {
    (20, 0.01, "none"): (4064.1, 5571.8, 4691.3, 148.1, 217, 2),
    (20, 0.01, "4"): (1389.7, 3514.7, 1389.7, 154.3, 243, 0),
    (20, 0.01, "4,5"): (840.1, 1514.9, 840.1, 135.5, 202, 0),
    (20, 0.05, "none"): (17.57, 36.62, 17.57, 29.20, 40, 0),
    (20, 0.05, "4"): (2.77, 6.63, 2.77, 20.10, 34, 0),
    (20, 0.05, "4,5"): (1.68, 6.33, 1.68, 16.80, 28, 0),
    (30, 0.05, "none"): (19.56, 48.46, 19.56, 33.70, 50, 0),
    (30, 0.05, "4"): (9.73, 27.10, 9.73, 31.70, 56, 0),
    (30, 0.05, "4,5"): (3.89, 6.79, 3.89, 27.50, 39, 0),
    (60, 0.05, "none"): (264.52, 451.83, 264.52, 66.10, 80, 0),
    (60, 0.05, "4"): (108.52, 442.89, 108.52, 60.00, 116, 0),
    (60, 0.05, "4,5"): (39.03, 58.90, 39.03, 69.10, 86, 0),
    (90, 0.05, "none"): (1916.10, 5344.67, 5614.55, 132.10, 161, 7),
    (90, 0.05, "4"): (349.05, 1710.05, 349.05, 69.30, 136, 0),
    (90, 0.05, "4,5"): (103.56, 377.89, 103.56, 79.50, 162, 0),
}


def main():
    p = parse_common(argparse.ArgumentParser(description=__doc__,
                                             formatter_class=argparse.RawDescriptionHelpFormatter))
    p.add_argument("--ineq", nargs="*", choices=list(INEQ), help="only these inequality settings")
    args = p.parse_args()

    rows = [dict(m=m, tau1=t1, ineq=q) for (m, t1, q) in PAPER]
    rows = select(rows, args)
    if args.ineq:
        rows = [r for r in rows if r["ineq"] in args.ineq]
    if args.dry_run:
        for r in rows:
            print(r)
        return

    results = []
    for r in rows:
        sym, valid = INEQ[r["ineq"]]
        res = run_row(r["m"], AMAX, TAU0, r["tau1"], symbreak=sym, validineq=valid,
                      warm_start=2, instances=args.instances, time_limit=args.time_limit,
                      label=f"T3 tau1={r['tau1']} ineq={r['ineq']}")
        res["ineq"] = r["ineq"]
        pa = PAPER[(r["m"], r["tau1"], r["ineq"])]
        print(f"ROW m={r['m']} tau1={r['tau1']} ineq={r['ineq']}: "
              f"avg {res['avg']:.2f} max {res['max']:.2f} avg_wlim {res['avg_wlim']:.2f} "
              f"it {res['it_avg']:.1f}/{res['it_max']} limit {res['limit']}   | paper {pa}", flush=True)
        results.append(res)
    write_outputs("table3", results, ["ineq"])


if __name__ == "__main__":
    main()
