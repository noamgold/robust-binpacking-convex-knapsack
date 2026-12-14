"""Run the experiments of Tables 1-4 one instance at a time, resumably, and keep a record and a log of every run.

    python run_paper_tables.py --table 2 --out DIR --label candidate [--src SRC] [--tau1 0.05] [--m 20 30]
    python run_paper_tables.py --list --table 3            # the runs of a table, in the order they are made

Every run is made in a fresh process, with the code in SRC (default: this directory; an export of another commit
can be given), and writes DIR/LABEL/records/<run>.json and DIR/LABEL/logs/<run>.log. A run whose record exists is
skipped, so the same command continues after an interruption. The rows are run from the cheapest to the most
expensive one by the published times.

Settings: Tables 2 and 3 use reproduce_common.configure_rebpp of SRC, exactly as reproduce_table_2.py and
reproduce_table_3.py (including the master with variables f[j] for the Table 2 rows with tau1 = 0.01); Table 1 follows
reproduce_table_1.py (with --threads 1 for the protocol of the manuscript); Table 4 follows reproduce_table_4.py. Differences to those scripts, none of which is timed:
the Numba code is compiled before the run, Gurobi's log of every master solve is written to the log, and after a
run of Algorithm 1 the exact worst-case overtime cost of the returned assignment is computed and recorded.
"""
import argparse
import datetime
import json
import math
import os
import platform
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
INEQ = {"none": (False, False), "4": (True, False), "4,5": (True, True)}


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


# ------------------------------------------------------------------------------------------------ list of runs

def tasks(table):
    """The runs of a table as dictionaries, cheapest rows first."""
    sys.path.insert(0, HERE)
    if table == 1:
        import reproduce_table_1 as t1
        rows = sorted(t1.PAPER, key=lambda k: t1.PAPER[k][2] + t1.PAPER[k][4] + t1.PAPER[k][7])
        return [dict(table=1, n=n, R=R, i=i, id="t1_n%d_R%d_i%02d" % (n, R, i))
                for n, R in rows for i in range(1, t1.NUM_CAP + 1)]
    if table == 2:
        import reproduce_table_2 as t2
        rows = sorted(t2.PAPER, key=lambda k: t2.PAPER[k][2])
        return [dict(table=2, m=m, amax=20, tau0=tau0, tau1=tau1, ineq="none", k=k,
                     paper_version=abs(tau1 - 0.01) < 1e-12, id="t2_m%d_tau0-%s_tau1-%s_k%d" % (m, tau0, tau1, k))
                for m, tau0, tau1 in rows for k in range(10)]
    if table == 3:
        import reproduce_table_3 as t3
        rows = sorted(t3.PAPER, key=lambda k: t3.PAPER[k][2])
        return [dict(table=3, m=m, amax=100, tau0=t3.TAU0, tau1=tau1, ineq=ineq, k=k, paper_version=False,
                     id="t3_m%d_tau1-%s_ineq-%s_k%d" % (m, tau1, ineq.replace(",", "-"), k))
                for m, tau1, ineq in rows for k in range(10)]
    import reproduce_table_4 as t4
    return [dict(table=4, week=w, model=v, omega=omega, schedule=name, id="t4_w%d_V%d_omega%d" % (w, v, omega))
            for w in sorted(t4.SHIFT_HOURS) for v in (1, 2) for name, omega in t4.OMEGAS]


# ------------------------------------------------------------------------------------------------ one run

def worst_case_overtime(load, dev, V, c, Omega):
    """max sum_j c_j (load_j + x_j - V)+ over integers 0 <= x_j <= dev_j with sum_j x_j <= Omega."""
    best = [0.0] * (Omega + 1)
    for lj, uj, cj in zip(load, dev, c):
        best = [max(best[w - x] + cj * max(lj + x - V, 0) for x in range(min(int(uj), w) + 1))
                for w in range(Omega + 1)]
    return best[Omega]


def exactness(a_bar, a_hat, V, c, Omega, assign, theta, tolerance):
    """Bins used and exact worst case of the returned assignment, and whether Algorithm 1 stopped below it."""
    import numpy as np

    Z = np.zeros((len(a_bar), len(c)))
    for i, j in assign.to_numpy(dtype=int):
        Z[i, j] = 1
    if not np.array_equal(Z.sum(axis=1), np.ones(len(a_bar))):
        return dict(assignment_complete=False)
    load, dev = np.asarray(a_bar) @ Z, np.asarray(a_hat) @ Z
    eta = worst_case_overtime(load, dev, V, c, int(Omega))
    return dict(assignment_complete=True, bins_used=int((Z.sum(axis=0) > 0).sum()), eta_exact=float(eta),
                eta_minus_theta=float(eta - theta), stops_early=bool(eta - theta > tolerance))


def warm_up(sos2):
    """Compile the Numba code on a tiny instance with the argument types that the runs use."""
    import numpy as np

    p = np.array([[0.0, 0.0, 5.0], [0.0, 0.0, 7.0], [0.0, 0.0, 3.0]])
    b = np.array([[0, 14, 15], [0, 16, 17], [0, 12, 13]])
    for name in ("convex_pw_knapsack_omega_dp", "convex_pw_knapsack_dp", "convex_pw_knapsack_profit_dp",
                 "convex_pw_knapsack_dp_profit"):
        if hasattr(sos2, name):
            getattr(sos2, name)(p.copy(), b.copy(), 20)


def run_algorithm1(task):
    import numpy as np
    import rebpp  # changes the working directory to SRC
    import sos2

    rebpp.GUROBI_OUTPUT = True  # Gurobi's log of every master solve goes to the log of the run
    warm_up(sos2)
    if task["table"] == 4:
        sys.path.append(HERE)
        import reproduce_table_4 as t4

        t4.configure(rebpp)
        rebpp.GUROBI_OUTPUT = True
        a_bar, a_hat, V, c, actual = t4.build_instance(task["week"], task["model"])
        Omega, limit = task["omega"], t4.TIME_LIMIT
    else:
        import reproduce_common as rc

        symbreak, validineq = INEQ[task["ineq"]]
        rc.configure_rebpp(task["tau0"], task["tau1"], symbreak, validineq, paper_version=task["paper_version"])
        a_bar, _ = rc.read_instance(task["k"], task["m"], task["amax"])
        a_bar, a_hat, V, c, Omega = rc.build_instance(a_bar)
        limit = rc.TIME_LIMIT
    assign, timeL, runTime, masterTime, numBins, iterations, theta, obj, _ = rebpp.solve_instance(
        a_bar, a_hat, V, c, Omega, limit)
    hit = bool(timeL) or runTime >= limit - 1e-6
    rec = dict(items=len(a_bar), bins_available=len(c), V=int(V), Omega=int(Omega), time_limit=hit,
               run_time=float(runTime), master_time=float(masterTime), iterations=int(iterations),
               bins=float(numBins), theta=float(theta), obj=float(obj))
    if not hit:
        rec.update(exactness(a_bar, a_hat, V, c, Omega, assign, theta, rebpp.VIOL_TOL))
    if task["table"] == 4:
        day = np.full(len(a_bar), -1)
        for i, j in assign.to_numpy(dtype=int):
            day[i] = j
        loads = [float(actual[day == j].sum()) for j in range(t4.NUM_DAYS)]
        rec.update(day=day.tolist(), actual_loads=loads, metrics=t4.evaluate(loads, V))
    return rec


def run_table1(task):
    import reproduce_table_1 as t1
    import sos2

    profit_dp = getattr(sos2, "convex_pw_knapsack_profit_dp", None) or sos2.convex_pw_knapsack_dp_profit
    omega_dp = getattr(sos2, "convex_pw_knapsack_omega_dp", None) or sos2.convex_pw_knapsack_dp
    sos2.TIMELIMIT = 1800
    p, b, W, _, _ = t1.generate_all()[(task["n"], task["R"])][task["i"] - 1]
    warm_up(sos2)
    (dp_val, _, _), dp_time = t1.timed(profit_dp, p, b, W)
    (om_val, _, _), om_time = t1.timed(omega_dp, p, b, W)
    rec = dict(W=int(W), dp_val=float(dp_val), dp_time=float(dp_time), omdp_val=float(om_val),
               omdp_time=float(om_time), dp_equal_omdp=bool(abs(dp_val - om_val) <= 1e-6 * max(1.0, abs(om_val))),
               sos_threads=task.get("threads"), mismatch=False)
    if task.get("skip_sos"):
        return rec
    # threads None keeps Gurobi's default, as the authors' script does; the manuscript states one thread.
    sos_val, _, _, sos_time, sos_cpu = sos2.sos2_gurobi(p, b, W, task.get("threads"))
    limit = sos_time > 1799
    rec.update(sos_val=float(sos_val), sos_time=float(sos_time), sos_cpu=float(sos_cpu), sos_limit=bool(limit),
               mismatch=bool(not limit and (abs(sos_val - dp_val) / sos_val > 1e-4
                                            or abs(sos_val - om_val) / sos_val > 1e-4)))
    return rec


def worker(args):
    task = json.loads(args.worker)
    sys.path.insert(0, args.src)
    rec = dict(task, label=args.label, src=args.src, host=platform.node(), started=now(),
               load_start=os.getloadavg()[0])
    try:
        rec.update(run_table1(task) if task["table"] == 1 else run_algorithm1(task))
        rec["status"] = "ok"
    except Exception as exc:  # the record says what failed; the traceback is in the log
        import traceback

        traceback.print_exc()
        rec.update(status="error", error="%s: %s" % (type(exc).__name__, exc))
    rec.update(finished=now(), load_end=os.getloadavg()[0])
    tmp = args.record + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(rec, fh, indent=1)
    os.replace(tmp, args.record)
    print("RECORD", json.dumps({k: rec.get(k) for k in ("id", "status", "iterations", "run_time", "time_limit",
                                                         "obj", "stops_early", "sos_time", "mismatch")}), flush=True)


# ------------------------------------------------------------------------------------------------ driver

def environment(src):
    import gurobipy
    import numba
    import numpy
    import pandas
    import pyomo

    def git(*cmd):
        try:
            return subprocess.check_output(["git", "-C", HERE, *cmd], text=True, stderr=subprocess.DEVNULL).strip()
        except Exception:
            return None

    cpu = next((line.split(":", 1)[1].strip() for line in open("/proc/cpuinfo") if line.startswith("model name")),
               platform.processor())
    commit_file = os.path.join(src, "..", "COMMIT")
    return dict(started=now(), host=platform.node(), cpu=cpu, logical_cpus=os.cpu_count(),
                memory_gb=round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2 ** 30),
                os=platform.platform(), python=sys.version.split()[0],
                gurobi=".".join(map(str, gurobipy.gurobi.version())), pyomo=pyomo.version.version,
                numpy=numpy.__version__, numba=numba.__version__, pandas=pandas.__version__,
                src=src, src_commit=open(commit_file).read().strip() if os.path.exists(commit_file) else None,
                runner_commit=git("rev-parse", "HEAD"), runner_dirty=bool(git("status", "--porcelain", "--", "src")),
                load_average=os.getloadavg(), argv=sys.argv)


def selected(args):
    out = []
    for task in tasks(args.table):
        if args.m and task.get("m") not in args.m:
            continue
        if args.n and task.get("n") not in args.n:
            continue
        if args.tau1 and not any(abs(task.get("tau1", -1) - t) < 1e-12 for t in args.tau1):
            continue
        out.append(task)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--table", type=int, choices=[1, 2, 3, 4], required=True)
    parser.add_argument("--out", help="directory of this set of runs")
    parser.add_argument("--label", default="candidate", help="name of the code version, a sub-directory of --out")
    parser.add_argument("--src", default=HERE, help="directory with the code to run (default: this directory)")
    parser.add_argument("--m", type=int, nargs="*", help="Tables 2 and 3: only these numbers of items")
    parser.add_argument("--n", type=int, nargs="*", help="Table 1: only these numbers of functions")
    parser.add_argument("--tau1", type=float, nargs="*", help="Tables 2 and 3: only these final gaps")
    parser.add_argument("--threads", type=int, default=None,
                        help="Table 1: Gurobi threads of the SOS2 runs (default: Gurobi's default, as the authors' "
                             "script; the manuscript states 1)")
    parser.add_argument("--skip-sos", action="store_true", help="Table 1: run only the two DPs")
    parser.add_argument("--list", action="store_true", help="print the selected runs and stop")
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    parser.add_argument("--record", help=argparse.SUPPRESS)
    args = parser.parse_args()
    args.src = os.path.abspath(args.src)
    if args.out:  # importing rebpp for the list of runs changes the working directory
        args.out = os.path.abspath(args.out)
    if args.worker:
        return worker(args)
    todo = selected(args)
    if args.list:
        for task in todo:
            print(task["id"])
        return
    if not args.out:
        parser.error("--out is required")
    base = os.path.join(os.path.abspath(args.out), args.label)
    for sub in ("records", "logs"):
        os.makedirs(os.path.join(base, sub), exist_ok=True)
    with open(os.path.join(base, "environment.jsonl"), "a") as fh:
        fh.write(json.dumps(environment(args.src)) + "\n")
    env = dict(os.environ, PYTHONUNBUFFERED="1")
    for number, task in enumerate(todo, start=1):
        if args.table == 1:
            task.update(threads=args.threads, skip_sos=args.skip_sos)
        record = os.path.join(base, "records", task["id"] + ".json")
        if os.path.exists(record):
            continue
        log = os.path.join(base, "logs", task["id"] + ".log")
        start = time.time()
        with open(log, "w") as fh:
            code = subprocess.call([sys.executable, os.path.abspath(__file__), "--table", str(args.table),
                                    "--label", args.label, "--src", args.src, "--worker", json.dumps(task),
                                    "--record", record], stdout=fh, stderr=subprocess.STDOUT, env=env, cwd=args.src)
        text = open(log, errors="replace").read()
        with open(log, "w") as fh:  # the license number is not kept
            fh.write(re.sub(r"(?m)^Set parameter LicenseID to value \d+", "Set parameter LicenseID", text))
        summary = next((line[7:] for line in reversed(text.splitlines()) if line.startswith("RECORD ")), "no record")
        print("%s [%d/%d] %s exit=%d %.0f s %s" % (now(), number, len(todo), task["id"], code, time.time() - start,
                                                 summary), flush=True)
    print(now(), "table %d, label %s: all selected runs have a record" % (args.table, args.label), flush=True)


if __name__ == "__main__":
    main()
