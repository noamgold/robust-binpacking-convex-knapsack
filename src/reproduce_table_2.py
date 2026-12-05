"""Reproduce Table 2 of Goldberg, Poss & Marmor (EJOR 2027):
Algorithm 1 on the Song et al. (2018) instances with a_max = 20, c = 1.5/V,
for tau0 in {0.1, 0.2, 0.4}; tau1 = 0.01 (m = 20) and tau1 = 0.05 (m = 20, 30, 60, 90).
No symmetry-breaking inequalities, VarHintVal warm start, weight-based DP separation.

Original logs: out_0.01/test_bp_20_20_0.2_0.01_newdp_2.out,
out_0.01b/test_bp_20_20_{0.1,0.4}_0.01_newdp_2.out,
out_0.05/test_bp_all_20_{0.1,0.2,0.4}_0.05_nocuts_newdp.out.

The tau1 = 0.01 rows of the paper were produced by a slightly different (equivalent) master
formulation, saved in out_0.01b/rebpp.py: extra variables f[j] and a different constant shift
in the separation. With the current formulation these rows instead reproduce the earlier logs
out_0.01/test_bp_20_20_*_0.01_nocuts_newdp.out. By default (--formulation paper) the tau1 = 0.01
rows use this paper version of the formulation (rebpp.PAPER_VERSION_FORMULATION) and the
tau1 = 0.05 rows the current one (which is what the paper used for those rows).

Usage (from src/):
  python3 reproduce_table_2.py                       # whole table (many hours)
  python3 reproduce_table_2.py --tau1 0.05 --m 20 30 # a subset of the rows
  python3 reproduce_table_2.py --tau0 0.2 --instances 0 1 2
"""
import argparse

from reproduce_common import parse_common, run_row, select, write_outputs

AMAX = 20

# (m, tau0, tau1) -> (avg, max, avg w/lim, it avg, it max, limit) as printed in the paper
PAPER = {
    (20, 0.1, 0.01): (1190.4, 2507.0, 1791.3, 91.6, 121, 1),
    (20, 0.2, 0.01): (1040.2, 2277.9, 1656.1, 87.9, 131, 1),
    (20, 0.4, 0.01): (1196.2, 2447.6, 1796.6, 96.8, 170, 1),
    (20, 0.1, 0.05): (11.58, 31.53, 11.58, 22.10, 32, 0),
    (20, 0.2, 0.05): (9.87, 33.55, 9.87, 21.00, 31, 0),
    (20, 0.4, 0.05): (11.75, 40.70, 11.75, 24.20, 38, 0),
    (30, 0.1, 0.05): (25.35, 87.48, 25.35, 34.60, 49, 0),
    (30, 0.2, 0.05): (22.69, 61.17, 22.69, 34.80, 62, 0),
    (30, 0.4, 0.05): (16.32, 34.49, 16.32, 37.50, 73, 0),
    (60, 0.1, 0.05): (255.69, 1821.64, 255.69, 59.30, 160, 0),
    (60, 0.2, 0.05): (162.72, 832.15, 162.72, 57.30, 109, 0),
    (60, 0.4, 0.05): (1433.96, 4576.05, 1433.96, 232.10, 521, 0),
    (90, 0.1, 0.05): (451.02, 677.95, 451.02, 77.50, 93, 0),
    (90, 0.2, 0.05): (898.81, 2073.63, 898.81, 98.00, 114, 0),
    (90, 0.4, 0.05): (1504.26, 5757.40, 2073.79, 139.30, 207, 1),
}


def main():
    p = parse_common(argparse.ArgumentParser(description=__doc__,
                                             formatter_class=argparse.RawDescriptionHelpFormatter))
    p.add_argument("--tau0", type=float, nargs="*", help="only these tau0 values")
    p.add_argument("--formulation", choices=["paper", "current", "f_variable"], default="paper",
                   help="paper: per row as in the paper (f-variable version for tau1=0.01, current for 0.05); "
                        "current / f_variable: that formulation for all rows")
    args = p.parse_args()

    rows = [dict(m=m, tau0=t0, tau1=t1) for (m, t0, t1) in PAPER]
    rows = select(rows, args)
    if args.tau0:
        rows = [r for r in rows if any(abs(r["tau0"] - t) < 1e-12 for t in args.tau0)]
    if args.dry_run:
        for r in rows:
            print(r)
        return

    results = []
    for r in rows:
        paper_version = (args.formulation == "f_variable" or
                         (args.formulation == "paper" and abs(r["tau1"] - 0.01) < 1e-12))
        res = run_row(r["m"], AMAX, r["tau0"], r["tau1"], symbreak=False, validineq=False,
                      warm_start=2, instances=args.instances, time_limit=args.time_limit,
                      label=f"T2 tau0={r['tau0']} tau1={r['tau1']} paper_version={paper_version}", paper_version=paper_version)
        pa = PAPER[(r["m"], r["tau0"], r["tau1"])]
        print(f"ROW m={r['m']} tau0={r['tau0']} tau1={r['tau1']}: "
              f"avg {res['avg']:.2f} max {res['max']:.2f} avg_wlim {res['avg_wlim']:.2f} "
              f"it {res['it_avg']:.1f}/{res['it_max']} limit {res['limit']}   | paper {pa}", flush=True)
        results.append(res)
    write_outputs("table2", results, ["tau0"])


if __name__ == "__main__":
    main()
