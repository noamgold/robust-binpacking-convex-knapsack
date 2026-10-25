"""Reproduce the Section 5 tables (Tables 1-3) for the three Gurobi 2PCK formulations.

    python src/section5_experiments.py run [--tables 1 2 3] [--out DIR]
    python src/section5_experiments.py status [--out DIR]
    python src/section5_experiments.py render [--out DIR]
    python src/section5_experiments.py pack [--out DIR]

While running, each finished run is saved as one JSON file in DIR/raw (and its output in DIR/logs), so a
restarted ``run`` skips it; the tables in DIR/tables are rewritten after every finished run. ``pack`` moves
DIR/raw into DIR/runs/runs.jsonl.gz and DIR/logs into DIR/runs/logs.tar.gz; all commands read both forms.
"""

import argparse
import csv
import datetime
import gzip
import hashlib
import io
import json
import math
import os
import platform
import shutil
import signal
import socket
import statistics
import subprocess
import sys
import tarfile
import time
import traceback
from pathlib import Path

import numpy as np

SRC = Path(__file__).resolve().parent
ROOT = SRC.parent
DEFAULT_OUT = ROOT / "results" / "section5"
SMOKE_OUT = Path("/tmp/section5_smoke")
ALGORITHMS = ("sos2_gurobi", "bigm_gurobi", "bigm_gurobi_three_constraints")

# Layout of an output directory.
RAW, LOGS = "raw", "logs"                          # one file per run while the experiment runs
PACKED_RUNS = Path("runs") / "runs.jsonl.gz"        # all run records, written by ``pack``
PACKED_LOGS = Path("runs") / "logs.tar.gz"          # all run logs, written by ``pack``
METADATA = Path("runs") / "runs_metadata.jsonl"
TABLES = Path("tables")
INSTANCES = Path("instances")

# Earlier runs on this machine, used only to verify the instances and to order the SOS2 runs.
HISTORICAL_SOS2 = Path("/tmp/sos2_table1_after_fix")
REFERENCE_BUDGETS = Path("/tmp/bigm_table1/bigm_instances.csv")
REFERENCE_OBJECTIVES = Path("/tmp/bigm_table1/exactness_check.csv")
REFERENCE_HASHES = Path("/tmp/bigm_three_constraints_eb5qwg1n/instances.csv")

T1_N = (100, 250, 500)
T1_R = (100, 1000, 10000)
T1_INSTANCES = tuple(range(1, 31))
T1_TIME_LIMIT = 1800
T1_OPTIONS = {"Threads": 1}

# Song et al. instance parameters, as in rbptest_grb.py.
DEV_PROP = 0.4
ROB_LEVEL = 0.1
V_MULT = 1 / 8
C_CONST = 1.5
T23_TIME_LIMIT = 7200
T23_INSTANCES = tuple(range(10))
T23_SIZES = (20, 30, 60, 90)
MASTER_THREADS = 32
SEP_OPTIONS = {"Threads": MASTER_THREADS, "MIPGap": 0.0}
INEQS = ("None", "(4)", "(4),(5)")
INEQ_FLAGS = {"None": (False, False), "(4)": (True, False), "(4),(5)": (True, True)}  # (SYMBREAK, VALIDINEQ)
T2_INEQ = "(4),(5)"
T3_TAU0 = 0.2
T2_ROWS = [(20, tau0, 0.01) for tau0 in (0.1, 0.2, 0.4)] + [
    (m, tau0, 0.05) for m in T23_SIZES for tau0 in (0.1, 0.2, 0.4)]
T3_ROWS = [(20, 0.01, q) for q in INEQS] + [(m, 0.05, q) for m in T23_SIZES for q in INEQS]

ASSUMPTIONS = [
    "Table 1: instances from the repository generator (numpy seed 0, n=50 draws consumed), "
    "Gurobi defaults except Threads=1 and TimeLimit=1800; one subprocess per run.",
    "Table 1: Avg/Max over runs with elapsed <= 1799 s, Avg w/l over all 30, Limit = runs with elapsed > 1799 s "
    "(same rule as the sos2.py main).",
    "Tables 2-3: rebpp.solve_instance with VarHintVal warm start and Threads=32 on the master; "
    "the separation calls the tested function with Threads=32 and MIPGap=0.",
    "Tables 2-3: intercepts are removed before the tested function is called and added back to eta; "
    "the scenario is rebuilt exactly as in rebpp.convex_pw_knapsack_wrapper.",
    "Table 2: time limit 7200 s and inequalities (4),(5) (rebpp defaults); data with a_max=20.",
    "Table 3: data with a_max=100, tau0=0.2, time limit 7200 s.",
    "Tables 2-3: Avg/Max over runs that end before the limit, Avg w/lim and Iterations over all 10, "
    "Limit = 10 - solved (same rule as rbptest_grb.py).",
]


# ---------------------------------------------------------------- task list

def task_id(task):
    if task["table"] == 1:
        return "t1__%s__n%d_R%d_i%02d" % (task["alg"], task["n"], task["R"], task["i"])
    ineq = task["ineq"].replace("(", "").replace(")", "").replace(",", "-")
    return "t%d__%s__m%d_tau0-%s_tau1-%s_ineq-%s__inst%d" % (
        task["table"], task["alg"], task["m"], task["tau0"], task["tau1"], ineq, task["inst"])


def historical_sos2_seconds():
    est = {}
    for n in T1_N:
        for R in T1_R:
            path = HISTORICAL_SOS2 / ("times_%d_%d.csv" % (n, R))
            if path.exists():
                for i, t in zip(T1_INSTANCES, np.loadtxt(path, delimiter=",", ndmin=2)[:, 0]):
                    est[(n, R, i)] = float(t)
    return est


def build_tasks(tables, smoke):
    tasks = []
    if 1 in tables:
        keys = [(n, R, i) for n in T1_N for R in T1_R for i in T1_INSTANCES]
        if smoke:
            keys = [(100, 100, 1), (100, 100, 2)]
        est = historical_sos2_seconds()
        for alg in ("bigm_gurobi", "bigm_gurobi_three_constraints"):
            tasks += [dict(table=1, alg=alg, n=n, R=R, i=i, threads=1) for n, R, i in keys]
        # Longest SOS2 runs first so the 1800 s time-outs overlap.
        for n, R, i in sorted(keys, key=lambda k: -est.get(k, 0.0)):
            tasks.append(dict(table=1, alg="sos2_gurobi", n=n, R=R, i=i, threads=1))
    rows = []
    if 2 in tables:
        rows += [(m, 2, dict(m=m, tau0=tau0, tau1=tau1, ineq=T2_INEQ, amax=20)) for m, tau0, tau1 in T2_ROWS]
    if 3 in tables:
        rows += [(m, 3, dict(m=m, tau0=T3_TAU0, tau1=tau1, ineq=q, amax=100)) for m, tau1, q in T3_ROWS]
    if smoke:
        rows = [r for r in rows if (r[1] == 2 and r[2]["tau0"] == 0.4 and r[2]["tau1"] == 0.05 and r[0] == 20)
                or (r[1] == 3 and r[2]["tau1"] == 0.05 and r[2]["ineq"] == "(4)" and r[0] == 20)]
    # Small m first; the three algorithms of one instance are queued together.
    for _, table, row in sorted(rows, key=lambda r: (r[0], r[1])):
        for inst in (T23_INSTANCES[:1] if smoke else T23_INSTANCES):
            for alg in ALGORITHMS:
                tasks.append(dict(table=table, alg=alg, inst=inst, threads=MASTER_THREADS, **row))
    return tasks


# ---------------------------------------------------------------- instances

def table1_instance(p_bar, u, i):
    p = np.zeros((len(p_bar), 3), dtype=np.float64)
    b = np.zeros((len(p_bar), 3), dtype=np.int64)
    p[:, 2] = p_bar
    b[:, 1], b[:, 2] = u - 1, u
    W = int(math.ceil((5 + 3 * i) / 101 * sum(u)))
    return p, b, W


def instance_hash(p, b, W):
    return hashlib.sha256(p.tobytes() + b.tobytes() + str(W).encode()).hexdigest()


def _read_reference(path, column):
    if not path.exists():
        return {}
    with path.open() as fh:
        return {(int(r["n"]), int(r["R"]), int(r["i"])): r[column] for r in csv.DictReader(fh)}


def ensure_table1_instances(out):
    """Draw the Table 1 instances in the order of the sos2.py main and check them against earlier runs."""
    folder = out / INSTANCES
    npz = folder / "table1_instances.npz"
    if npz.exists():
        return
    folder.mkdir(parents=True, exist_ok=True)
    import random
    import knapsack

    random.seed(101)
    np.random.seed(0)
    arrays, rows = {}, []
    budgets = _read_reference(REFERENCE_BUDGETS, "W")
    objectives = _read_reference(REFERENCE_OBJECTIVES, "omega_dp_obj")
    hashes = _read_reference(REFERENCE_HASHES, "instance_sha256")
    for n in (50,) + T1_N:
        for R in T1_R:
            for i in T1_INSTANCES:
                p_bar, u = knapsack.generate_random_instance(n, R, True)
                if n == 50:
                    continue
                p_bar, u = np.asarray(p_bar, dtype=np.float64), np.asarray(u, dtype=np.int64)
                p, b, W = table1_instance(p_bar, u, i)
                key, digest = (n, R, i), instance_hash(p, b, W)
                if key in budgets and int(budgets[key]) != W:
                    raise RuntimeError("Table 1 instance %s does not match %s" % (key, REFERENCE_BUDGETS))
                if key in hashes and hashes[key] != digest:
                    raise RuntimeError("Table 1 instance %s does not match %s" % (key, REFERENCE_HASHES))
                arrays["pbar_%d_%d_%d" % key] = p_bar
                arrays["u_%d_%d_%d" % key] = u
                rows.append(dict(n=n, R=R, i=i, W=W, sha256=digest, omega_dp_obj=objectives.get(key, ""),
                                 checked_budget=key in budgets, checked_hash=key in hashes))
    np.savez(folder / "table1_instances.tmp.npz", **arrays)
    write_csv(folder / "table1_instances.csv", rows)
    os.replace(folder / "table1_instances.tmp.npz", npz)


def song_instance(amax, size, inst):
    import pandas as pd

    family = 30 if size < 30 else size
    path = ROOT / "data" / str(family) / ("%d_(1,%d)_%d.txt" % (family, amax, inst))
    data = pd.read_csv(path, skiprows=[1])
    a_bar = np.sort(data.iloc[range(size), 0])
    a_hat = (np.ceil(DEV_PROP * a_bar)).astype(int)
    a_bar = np.asarray(a_bar, dtype="int")
    Omega = int(math.ceil(ROB_LEVEL * sum(a_hat)))
    V = int(V_MULT * (sum(a_hat) + sum(a_bar)))
    n_bins = int(math.ceil(2 * (sum(a_bar) + Omega) / V))
    c = np.ones(n_bins) * (C_CONST / V)
    return a_bar, a_hat, V, c, Omega, str(path.relative_to(ROOT))


# ---------------------------------------------------------------- worker

class PyomoWithOptions:
    """Stands in for ``pyomo.environ`` inside sos2: adds Gurobi options and logs every solve."""

    def __init__(self, base, options, log):
        self._base, self._options, self._log = base, dict(options), log

    def __getattr__(self, name):
        return getattr(self._base, name)

    def SolverFactory(self, *args, **kwargs):
        solver = self._base.SolverFactory(*args, **kwargs)
        for key, value in self._options.items():
            solver.options[key] = value
        solve = solver.solve

        def logged_solve(*a, **k):
            results = solve(*a, **k)
            self._log.append(solve_info(solver, results))
            return results

        solver.solve = logged_solve
        return solver


def solve_info(solver, results):
    info = {"status": str(results.solver.status), "termination": str(results.solver.termination_condition)}
    model = getattr(solver, "_solver_model", None)
    for key, attr in (("grb_runtime", "Runtime"), ("grb_status", "Status"), ("grb_nodes", "NodeCount"),
                      ("grb_objval", "ObjVal"), ("grb_objbound", "ObjBound"), ("grb_mipgap", "MIPGap")):
        try:
            info[key] = getattr(model, attr)
        except Exception:
            info[key] = None
    for key, param in (("param_threads", "Threads"), ("param_mipgap", "MIPGap"), ("param_timelimit", "TimeLimit")):
        try:
            info[key] = model.getParamInfo(param)[2]
        except Exception:
            info[key] = None
    return info


def tiny_2pck():
    return (np.array([[0.0, 0.0, 3.0], [0.0, 0.0, 4.0]]), np.array([[0, 1, 2], [0, 2, 4]], dtype=np.int64), 3)


def run_table1(task, out):
    import sos2

    data = np.load(out / INSTANCES / "table1_instances.npz")
    key = "%d_%d_%d" % (task["n"], task["R"], task["i"])
    p, b, W = table1_instance(data["pbar_" + key], data["u_" + key], task["i"])
    log = []
    sos2.pe = PyomoWithOptions(sos2.pe, T1_OPTIONS, log)
    solve = getattr(sos2, task["alg"])
    solve(*tiny_2pck())  # start the Gurobi environment outside the timed solve
    log.clear()
    objective, fin, i_max, elapsed, cpu = solve(p, b, W)
    rec = dict(W=W, sha256=instance_hash(p, b, W), objective=objective, elapsed=elapsed, cpu=cpu,
               full_items=len(fin), i_max=int(i_max), **log[-1])
    try:
        used, profit = sos2.check_solution(p, b, W, fin, int(i_max))
        rec.update(check_ok=True, used=used, recomputed_profit=profit)
    except ValueError as exc:
        rec.update(check_ok=False, check_error=str(exc))
    return rec


def make_separation(solve, stats, rebpp, reference=None):
    """Same contract as rebpp.convex_pw_knapsack_wrapper, with ``solve`` as the 2PCK solver."""

    def separation(p, b, Omega, z, a_hat, sos=True):
        n = len(a_hat)
        p = np.asarray(p, dtype=np.float64)
        if np.any(np.diff(p, axis=1) < 0) or np.any(np.diff(b, axis=1) < 0):
            raise ValueError("nonconvex p or b")
        if np.any(np.abs(p[:, 1] - p[:, 0]) > 1e-9):
            raise ValueError("expected a flat first piece")
        constant = float(p[:, 0].sum())
        pp = np.zeros_like(p)
        bb = np.array(b)
        pp[:, 2] = p[:, 2] - p[:, 0]
        pp[(pp[:, 2] <= rebpp.EPS) | (bb[:, 2] <= bb[:, 1]), 2] = 0.0

        p_star, items, i_max, sep_time = 0.0, [], -1, 0.0
        if Omega > 0 and np.any(pp[:, 2] > 0):
            p_star, items, i_max, sep_time, _ = solve(pp, bb, Omega)
            if not math.isfinite(p_star):
                raise RuntimeError("separation solver returned no solution")
        stats["sep_calls"] += 1
        stats["sep_time_total"] += sep_time
        stats["sep_time_max"] = max(stats["sep_time_max"], sep_time)

        # Scenario reconstruction copied from rebpp.convex_pw_knapsack_wrapper.
        a = [0] * n
        fullDevSum = 0
        for item in items:
            for i in range(n):
                if z[i, item] >= 1 - rebpp.INT_TOL:
                    a[i] = a_hat[i]
                    fullDevSum += a_hat[i]
        remDev = Omega - fullDevSum
        if remDev < 0:
            raise ValueError("scenario exceeds Omega: %s %s %s" % (Omega, items, i_max))
        if i_max != -1:
            for i in range(n):
                if z[i, i_max] >= 1 - rebpp.INT_TOL:
                    a[i] = min(a_hat[i], remDev)
                    remDev -= a[i]

        eta = p_star + constant
        dev = np.asarray(a, dtype=np.float64) @ np.asarray(z, dtype=np.float64)
        scenario_value = sum(float(np.interp(dev[j], b[j], p[j])) for j in range(len(p)))
        shortfall = eta - scenario_value
        stats["sep_max_shortfall"] = max(stats["sep_max_shortfall"], shortfall)
        stats["sep_shortfall_calls"] += int(shortfall > 1e-6)
        if reference is not None:
            ref_eta, _, _ = reference(p, b, Omega, z, a_hat, False)
            stats["dp_max_abs_diff"] = max(stats.get("dp_max_abs_diff", 0.0), abs(ref_eta - eta))
        return eta, a, constant

    return separation


def run_table23(task, verify_dp):
    import pyomo.environ as pe
    import sos2
    import rebpp

    symbreak, validineq = INEQ_FLAGS[task["ineq"]]
    rebpp.TAU0, rebpp.TAU1 = task["tau0"], task["tau1"]
    rebpp.SYMBREAK, rebpp.VALIDINEQ = symbreak, validineq
    rebpp.TIME_LIMIT = T23_TIME_LIMIT
    rebpp.opt.options["Threads"] = MASTER_THREADS

    sep_log = []
    sos2.pe = PyomoWithOptions(sos2.pe, SEP_OPTIONS, sep_log)
    solve = getattr(sos2, task["alg"])
    stats = dict(sep_calls=0, sep_time_total=0.0, sep_time_max=0.0, sep_max_shortfall=0.0, sep_shortfall_calls=0)
    reference = rebpp.convex_pw_knapsack_wrapper if verify_dp else None
    rebpp.convex_pw_knapsack_wrapper = make_separation(solve, stats, rebpp, reference)

    a_bar, a_hat, V, c, Omega, path = song_instance(task["amax"], task["m"], task["inst"])

    # Start the Gurobi environments outside the timed run.
    solve(*tiny_2pck())
    warm = pe.ConcreteModel()
    warm.x = pe.Var(domain=pe.Binary)
    warm.obj = pe.Objective(expr=warm.x, sense=pe.maximize)
    rebpp.opt.set_instance(warm)
    rebpp.opt.solve(warm)
    sep_log.clear()

    master_log = []
    master_solve = rebpp.opt.solve

    def logged_master_solve(*a, **k):
        results = master_solve(*a, **k)
        master_log.append(solve_info(rebpp.opt, results))
        return results

    rebpp.opt.solve = logged_master_solve

    assign, timeL, runTime, masterTime, numBins, scenario_num, theta, obj, cuts = rebpp.solve_instance(
        a_bar, a_hat, V, c, Omega, T23_TIME_LIMIT)
    try:
        master_threads = rebpp.opt._solver_model.getParamInfo("Threads")[2]
    except Exception:
        master_threads = None
    master_nodes = [e["grb_nodes"] or 0 for e in master_log]
    sep_nodes = [e["grb_nodes"] or 0 for e in sep_log]
    return dict(data_file=path, items=len(a_bar), bins=len(c), V=V, Omega=Omega,
                symbreak=symbreak, validineq=validineq, timeL=bool(timeL), runTime=runTime,
                masterTime=masterTime, numBins=numBins, iterations=int(scenario_num), theta=theta, obj=obj,
                master_threads=master_threads, master_solves=len(master_log),
                master_nodes_total=sum(master_nodes), master_nodes_max=max(master_nodes, default=0),
                sep_nodes_total=sum(sep_nodes), sep_nodes_max=max(sep_nodes, default=0),
                sep_nonoptimal=sum(1 for e in sep_log if e["termination"] != "optimal"),
                sep_threads=sorted({e["param_threads"] for e in sep_log if e["param_threads"] is not None}),
                sep_mipgap=sorted({e["param_mipgap"] for e in sep_log if e["param_mipgap"] is not None}),
                **stats)


def json_default(value):
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    return str(value)


def write_text_atomic(path, text):
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w") as fh:
        fh.write(text)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def now():
    return datetime.datetime.now().isoformat(timespec="seconds")


def worker_main(args):
    task = json.loads(args.task)
    out = Path(args.out)
    rec = dict(task, task_id=task_id(task), host=socket.gethostname(), pid=os.getpid(), started=now(),
               load_start=os.getloadavg())
    try:
        rec.update(run_table1(task, out) if task["table"] == 1 else run_table23(task, args.verify_dp))
        rec["status"] = "ok"
    except Exception:
        rec["status"] = "error"
        rec["error"] = traceback.format_exc()
        print(rec["error"], flush=True)
    rec["finished"] = now()
    rec["load_end"] = os.getloadavg()
    write_text_atomic(out / RAW / (rec["task_id"] + ".json"), json.dumps(rec, default=json_default, indent=1))
    return 0 if rec["status"] == "ok" else 1


# ---------------------------------------------------------------- statistics

def read_packed(out):
    results = {}
    if (out / PACKED_RUNS).exists():
        with gzip.open(out / PACKED_RUNS, "rt") as fh:
            for line in fh:
                rec = json.loads(line)
                results[rec["task_id"]] = rec
    return results


def load_results(out):
    results = read_packed(out)
    for path in (out / RAW).glob("*.json"):
        try:
            rec = json.loads(path.read_text())
        except ValueError:
            continue
        results[rec["task_id"]] = rec
    return results


def mean(values):
    return statistics.fmean(values) if values else None


def node_stats(values):
    values = [v for v in values if v is not None]
    return dict(nodes_avg=mean(values), nodes_max=max(values) if values else None, nodes_runs=len(values))


def table1_stats(results):
    groups = {}
    for rec in results.values():
        if rec["table"] == 1 and rec["status"] == "ok":
            groups.setdefault((rec["alg"], rec["n"], rec["R"]), []).append(rec)
    stats = {}
    for key, runs in groups.items():
        times = [r["elapsed"] for r in runs]
        solved = [t for t in times if t <= T1_TIME_LIMIT - 1]
        rel_obj, rel_recomputed = [], []
        for r in runs:
            ref = r.get("omega_dp_obj")
            if ref in (None, "") or r["elapsed"] > T1_TIME_LIMIT - 1:
                continue
            ref = float(ref)
            if math.isfinite(r["objective"]):
                rel_obj.append(abs(r["objective"] - ref) / max(1.0, abs(ref)))
            if r.get("check_ok"):
                rel_recomputed.append((ref - r["recomputed_profit"]) / max(1.0, abs(ref)))
        stats[key] = dict(done=len(runs), avg=mean(solved), max=max(solved) if solved else None,
                          avg_wl=mean(times), limit=sum(t > T1_TIME_LIMIT - 1 for t in times),
                          max_rel_obj_diff=max(rel_obj) if rel_obj else None,
                          max_rel_recomputed_shortfall=max(rel_recomputed) if rel_recomputed else None,
                          check_failures=sum(not r.get("check_ok", False) for r in runs),
                          threads=sorted({r.get("param_threads") for r in runs}, key=str),
                          **node_stats([r.get("grb_nodes") for r in runs]))
    return stats


def row_key(table, rec):
    return (rec["m"], rec["tau0"], rec["tau1"]) if table == 2 else (rec["m"], rec["tau1"], rec["ineq"])


def table23_stats(results):
    groups = {}
    for rec in results.values():
        if rec["table"] in (2, 3) and rec["status"] == "ok":
            groups.setdefault((rec["table"], rec["alg"], row_key(rec["table"], rec)), []).append(rec)
    stats = {}
    for key, runs in groups.items():
        solved = [r["runTime"] for r in runs if not r["timeL"] and r["runTime"] < T23_TIME_LIMIT - 1e-6]
        iters = [r["iterations"] for r in runs]
        stats[key] = dict(done=len(runs), avg=mean(solved), max=max(solved) if solved else None,
                          avg_wl=mean([r["runTime"] for r in runs]), it_avg=mean(iters), it_max=max(iters),
                          limit=len(runs) - len(solved),
                          sep_calls=sum(r["sep_calls"] for r in runs),
                          sep_time_total=sum(r["sep_time_total"] for r in runs),
                          sep_max_shortfall=max(r["sep_max_shortfall"] for r in runs),
                          sep_shortfall_calls=sum(r["sep_shortfall_calls"] for r in runs),
                          sep_nonoptimal=sum(r["sep_nonoptimal"] for r in runs),
                          **node_stats([r.get("sep_nodes_total") for r in runs]))
    return stats


# ---------------------------------------------------------------- LaTeX

PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=1in]{geometry}
\usepackage{booktabs}
\usepackage{multirow}
\usepackage{amsmath}
\usepackage{caption}
\usepackage{graphicx}

\begin{document}
"""
PARTIAL_NODES_NOTE = (r"\par\smallskip\footnotesize $^{*}$Nodes over the runs that recorded them "
                      r"(runs started before node logging was added have none).")
R_TEX = {100: "$10^2$", 1000: "$10^3$", 10000: "$10^4$"}


def tex_name(alg):
    return alg.replace("_", r"\_")


def fmt(value, digits=2):
    return "--" if value is None else "%.*f" % (digits, value)


def node_cells(s):
    mark = "$^{*}$" if 0 < s["nodes_runs"] < s["done"] else ""
    return [("%.0f" % s[key]) + mark if s[key] is not None else "--" for key in ("nodes_avg", "nodes_max")]


def t1_cells(s):
    if s is None or s["done"] < len(T1_INSTANCES):
        return " & ".join(["--"] * 6), "  %% %d/%d runs finished" % (0 if s is None else s["done"], len(T1_INSTANCES))
    return " & ".join([fmt(s["avg"]), fmt(s["max"]), fmt(s["avg_wl"]), str(s["limit"])] + node_cells(s)), ""


def t23_cells(s):
    if s is None or s["done"] < len(T23_INSTANCES):
        return " & ".join(["--"] * 8), "  %% %d/%d runs finished" % (0 if s is None else s["done"], len(T23_INSTANCES))
    return " & ".join([fmt(s["avg"]), fmt(s["max"]), fmt(s["avg_wl"]), fmt(s["it_avg"]), str(s["it_max"])]
                      + node_cells(s) + [str(s["limit"])]), ""


def partial_nodes(stats):
    return any(s is not None and s["done"] >= 1 and 0 < s["nodes_runs"] < s["done"] for s in stats)


def banner(title):
    return ["% ==========================================", "% " + title,
            "% =========================================="]


def tex_table1(alg, s1):
    a = tex_name(alg)
    lines = banner("TABLE 1 (Single Algorithm + Comparison)") + [
        r"\begin{table}[htbp]", r"\centering",
        r"\caption{Elapsed time in seconds for \texttt{%s} on the separation problem (2PCK) with "
        r"$R = 10^2, 10^3, 10^4$ (1800 sec.\ time limit). Nodes: Gurobi branch-and-bound nodes.}" % a,
        r"\begin{tabular}{ll rrrr rr}", r"\toprule",
        r"$n$ & $R$ & \multicolumn{4}{c}{\texttt{%s}} & \multicolumn{2}{c}{Nodes} \\" % a,
        r"\cmidrule(lr){3-6} \cmidrule(lr){7-8}", r" & & Avg & Max & Avg w/l & Limit & Avg & Max \\", r"\midrule"]
    for k, n in enumerate(T1_N):
        if k:
            lines.append(r"\midrule")
        for j, R in enumerate(T1_R):
            lead = r"\multirow{3}{*}{%d}" % n if j == 0 else ""
            cells, note = t1_cells(s1.get((alg, n, R)))
            lines.append("%s & %s & %s \\\\%s" % (lead, R_TEX[R], cells, note))
    lines += [r"\bottomrule", r"\end{tabular}"]
    if partial_nodes(s1.get((alg, n, R)) for n in T1_N for R in T1_R):
        lines.append(PARTIAL_NODES_NOTE)
    return lines + [r"\end{table}"]


def tex_table1_comparison(s1):
    names = [tex_name(alg) for alg in ALGORITHMS]
    lines = banner("TABLE 1 COMPARISON") + [
        r"\begin{table}[htbp]", r"\centering", r"\scriptsize",
        r"\caption{Comparison of \texttt{%s}, \texttt{%s}, and \texttt{%s} on the separation problem (2PCK) with "
        r"$R = 10^2, 10^3, 10^4$ (1800 sec.\ time limit). Nodes: Gurobi branch-and-bound nodes.}" % tuple(names),
        r"\resizebox{\textwidth}{!}{%",
        r"\begin{tabular}{ll rrrrrr rrrrrr rrrrrr}", r"\toprule",
        "$n$ & $R$ & " + " & ".join(r"\multicolumn{6}{c}{\texttt{%s}}" % a for a in names) + r" \\",
        r"\cmidrule(lr){3-8} \cmidrule(lr){9-14} \cmidrule(lr){15-20}",
        " & & " + " & ".join([r"\multicolumn{4}{c}{Time (s)} & \multicolumn{2}{c}{Nodes}"] * 3) + r" \\",
        " ".join(r"\cmidrule(lr){%d-%d} \cmidrule(lr){%d-%d}" % (c, c + 3, c + 4, c + 5) for c in (3, 9, 15)),
        " & & " + " & ".join(["Avg & Max & Avg w/l & Limit & Avg & Max"] * 3) + r" \\",
        r"\midrule"]
    for k, n in enumerate(T1_N):
        if k:
            lines.append(r"\midrule")
        for j, R in enumerate(T1_R):
            lead = r"\multirow{3}{*}{%d}" % n if j == 0 else ""
            parts = [t1_cells(s1.get((alg, n, R))) for alg in ALGORITHMS]
            done = [s1.get((alg, n, R), {}).get("done", 0) for alg in ALGORITHMS]
            note = "" if min(done) == len(T1_INSTANCES) else "  % finished runs: " + ", ".join(
                "%s %d/%d" % (alg, d, len(T1_INSTANCES)) for alg, d in zip(ALGORITHMS, done))
            lines.append("%s & %s & %s \\\\%s" % (lead, R_TEX[R], " & ".join(p[0] for p in parts), note))
    lines += [r"\bottomrule", r"\end{tabular}%", "}"]
    if partial_nodes(s1.get((alg, n, R)) for alg in ALGORITHMS for n in T1_N for R in T1_R):
        lines.append(PARTIAL_NODES_NOTE)
    return lines + [r"\end{table}"]


def tex_table23(table, alg, s23):
    a = tex_name(alg)
    if table == 2:
        caption = (r"\caption{Elapsed time seconds for Algorithm 1 using \texttt{%s} (Song et al.\ (2018) data) "
                   r"with $a_{\max} = 20$, and objective coefficient $c = 1.5/V$. Nodes: Gurobi branch-and-bound "
                   r"nodes of the separation problem, summed over the iterations of a run.}" % a)
        head = r"$m$ & $\tau_0$ & $\tau_1$ & "
        rows = T2_ROWS
    else:
        caption = (r"\caption{Elapsed time seconds for Algorithm 1 using \texttt{%s} on harder benchmark instances "
                   r"(from Song et al.\ (2018)) with $a_{\max} = 100$. A time limit of two hours is imposed and "
                   r"$\tau_0 = 0.2$. Nodes: Gurobi branch-and-bound nodes of the separation problem, summed over "
                   r"the iterations of a run.}" % a)
        head = r"$m$ & $\tau_1$ & Ineq. & "
        rows = T3_ROWS
    lines = banner("TABLE %d (a_max = %d)" % (table, 20 if table == 2 else 100)) + [
        r"\begin{table}[htbp]", r"\centering", r"\small", r"\setlength{\tabcolsep}{4pt}", caption,
        r"\begin{tabular}{lll rrr rr rr r}", r"\toprule",
        head + r"\multicolumn{3}{c}{Elapsed Time} & \multicolumn{2}{c}{Iterations} & \multicolumn{2}{c}{Nodes} "
        r"& Limit \\",
        r"\cmidrule(lr){4-6} \cmidrule(lr){7-8} \cmidrule(lr){9-10}",
        r" & & & Avg & Max & Avg w/lim & Avg & Max & Avg & Max & \\", r"\midrule"]
    for k, row in enumerate(rows):
        if k and k % 3 == 0:
            lines.append(r"\midrule")
        lead = r"\multirow{3}{*}{%d}" % row[0] if k % 3 == 0 else ""
        cells, note = t23_cells(s23.get((table, alg, row)))
        lines.append("%s & %s & %s & %s \\\\%s" % (lead, row[1], row[2], cells, note))
    lines += [r"\bottomrule", r"\end{tabular}"]
    if partial_nodes(s23.get((table, alg, row)) for row in rows):
        lines.append(PARTIAL_NODES_NOTE)
    return lines + [r"\end{table}"]


def header_comments(results):
    done = sum(r["status"] == "ok" for r in results.values())
    return ["% Generated by src/section5_experiments.py at " + now() + "; finished runs: %d" % done] + [
        "% " + a for a in ASSUMPTIONS]


def render(out, total=None):
    results = load_results(out)
    s1, s23 = table1_stats(results), table23_stats(results)
    head = header_comments(results)
    tables = out / TABLES
    tables.mkdir(parents=True, exist_ok=True)
    for alg in ALGORITHMS:
        body = head + [PREAMBLE, r"\section*{Computational Results for \texttt{%s}}" % tex_name(alg), ""]
        body += tex_table1(alg, s1) + [""] + tex_table23(2, alg, s23) + [""] + tex_table23(3, alg, s23)
        write_text_atomic(tables / ("results_%s.tex" % alg), "\n".join(body + ["", r"\end{document}", ""]))
    body = head + [PREAMBLE, r"\section*{Computational Results: Comparison of the Three 2PCK Formulations}", ""]
    body += tex_table1_comparison(s1)
    for alg in ALGORITHMS:
        body += ["", r"\clearpage", r"\section*{Computational Results for \texttt{%s}}" % tex_name(alg), ""]
        body += tex_table1(alg, s1) + [""] + tex_table23(2, alg, s23) + [""] + tex_table23(3, alg, s23)
    write_text_atomic(tables / "results_comparison_all.tex", "\n".join(body + ["", r"\end{document}", ""]))

    write_csv(tables / "table1_runs.csv", sorted((r for r in results.values() if r["table"] == 1),
                                                 key=lambda r: r["task_id"]))
    write_csv(tables / "table23_runs.csv", sorted((r for r in results.values() if r["table"] in (2, 3)),
                                                  key=lambda r: r["task_id"]))
    write_csv(tables / "table1_summary.csv", [dict(alg=k[0], n=k[1], R=k[2], **v) for k, v in sorted(s1.items())])
    write_csv(tables / "table23_summary.csv", [dict(table=k[0], alg=k[1], row=" ".join(map(str, k[2])), **v)
                                              for k, v in sorted(s23.items(), key=lambda kv: str(kv[0]))])
    return results


def pack(out):
    """Move DIR/raw into DIR/runs/runs.jsonl.gz and DIR/logs (plus orchestrator logs) into DIR/runs/logs.tar.gz."""
    results = load_results(out)
    (out / PACKED_RUNS).parent.mkdir(parents=True, exist_ok=True)
    tmp = out / PACKED_RUNS.with_suffix(".tmp")
    with gzip.open(tmp, "wt") as fh:
        for tid in sorted(results):
            fh.write(json.dumps(results[tid], default=json_default, sort_keys=True) + "\n")
    os.replace(tmp, out / PACKED_RUNS)

    old_logs = {}
    if (out / PACKED_LOGS).exists():
        with tarfile.open(out / PACKED_LOGS) as tar:
            old_logs = {m.name: tar.extractfile(m).read() for m in tar.getmembers() if m.isfile()}
    new_logs = {"logs/" + p.name: p.read_bytes() for p in sorted((out / LOGS).glob("*.log"))}
    new_logs.update({p.name: p.read_bytes() for p in sorted(out.glob("orchestrator*.log"))})
    logs = dict(old_logs, **new_logs)
    tmp = out / PACKED_LOGS.with_suffix(".tmp")
    with tarfile.open(tmp, "w:gz") as tar:
        for name in sorted(logs):
            info = tarfile.TarInfo(name)
            info.size = len(logs[name])
            tar.addfile(info, io.BytesIO(logs[name]))
    os.replace(tmp, out / PACKED_LOGS)

    # Remove the loose files only after both archives were read back and found complete.
    if read_packed(out) != results:
        raise RuntimeError("packed run records differ from the loose files")
    with tarfile.open(out / PACKED_LOGS) as tar:
        if {m.name for m in tar.getmembers()} != set(logs):
            raise RuntimeError("packed logs are incomplete")
    shutil.rmtree(out / RAW, ignore_errors=True)
    shutil.rmtree(out / LOGS, ignore_errors=True)
    for p in out.glob("orchestrator*.log"):
        p.unlink()
    print("packed %d run records and %d logs into %s" % (len(results), len(logs), (out / PACKED_RUNS).parent))


def write_csv(path, rows):
    fields = []
    for row in rows:
        fields += [k for k in row if k not in fields]
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v, default=json_default) if isinstance(v, (list, dict)) else v
                             for k, v in row.items()})
    os.replace(tmp, path)


# ---------------------------------------------------------------- orchestrator

class AdoptedWorker:
    """A worker started by an earlier orchestrator that is still running."""

    def __init__(self, pid):
        self.pid, self.returncode = pid, None

    def poll(self):
        if self.returncode is None:
            try:
                alive = bool(Path("/proc/%d/cmdline" % self.pid).read_bytes())
            except OSError:
                alive = False
            if not alive:
                self.returncode = "adopted"
        return self.returncode

    def _signal(self, sig):
        try:
            os.kill(self.pid, sig)
        except ProcessLookupError:
            pass

    def terminate(self):
        self._signal(signal.SIGTERM)

    def kill(self):
        self._signal(signal.SIGKILL)

    def wait(self, timeout):
        end = time.time() + timeout
        while self.poll() is None:
            if time.time() > end:
                raise subprocess.TimeoutExpired("worker %d" % self.pid, timeout)
            time.sleep(0.5)


def running_workers(out):
    found = {}
    for proc in Path("/proc").iterdir():
        if not proc.name.isdigit():
            continue
        try:
            args = [a.decode() for a in (proc / "cmdline").read_bytes().split(b"\0") if a]
        except OSError:
            continue
        if (len(args) > 2 and args[1].endswith("section5_experiments.py") and args[2] == "worker"
                and Path(args[args.index("--out") + 1]).resolve() == out.resolve()):
            task = json.loads(args[args.index("--task") + 1])
            found[task_id(task)] = (AdoptedWorker(int(proc.name)), task)
    return found


class CpuMonitor:
    """Busy logical CPUs of the whole machine (all users) over the last ``window`` seconds."""

    def __init__(self, window=30):
        self.window, self.samples = window, []

    def sample(self):
        with open("/proc/stat") as fh:
            v = [int(x) for x in fh.readline().split()[1:]]
        t = time.time()
        self.samples = [s for s in self.samples if s[0] >= t - self.window] + [(t, sum(v), v[3] + v[4])]

    def busy(self):
        (t0, total0, idle0), (t1, total1, idle1) = self.samples[0], self.samples[-1]
        if t1 - t0 < self.window / 2:
            return None
        return (1 - (idle1 - idle0) / max(1, total1 - total0)) * os.cpu_count()


def run_metadata(args):
    def git(*cmd):
        try:
            return subprocess.check_output(["git", "-C", str(ROOT)] + list(cmd), text=True).strip()
        except Exception:
            return None

    import gurobipy

    cpu = next((line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                if line.startswith("model name")), platform.processor())
    return dict(started=now(), host=socket.gethostname(), cpu=cpu, logical_cpus=os.cpu_count(),
                python=sys.version, gurobi=".".join(map(str, gurobipy.gurobi.version())),
                git_branch=git("rev-parse", "--abbrev-ref", "HEAD"), git_head=git("rev-parse", "HEAD"),
                git_status=git("status", "--short"),
                source_sha256={f: hashlib.sha256((SRC / f).read_bytes()).hexdigest()
                               for f in ("sos2.py", "rebpp.py", "knapsack.py", Path(__file__).name)},
                args=vars(args), assumptions=ASSUMPTIONS)


def run_main(args):
    out = Path(args.out)
    for sub in (RAW, LOGS, METADATA.parent):
        (out / sub).mkdir(parents=True, exist_ok=True)
    with (out / METADATA).open("a") as fh:
        fh.write(json.dumps(run_metadata(args), default=json_default) + "\n")
    if 1 in args.tables:
        ensure_table1_instances(out)
    reference = {}
    if (out / INSTANCES / "table1_instances.csv").exists():
        with (out / INSTANCES / "table1_instances.csv").open() as fh:
            reference = {(int(r["n"]), int(r["R"]), int(r["i"])): r["omega_dp_obj"] for r in csv.DictReader(fh)}

    tasks = build_tasks(args.tables, args.smoke)
    for task in tasks:
        if task["table"] == 1:
            task["omega_dp_obj"] = reference.get((task["n"], task["R"], task["i"]), "")
    finished = {tid for tid, r in load_results(out).items() if r["status"] == "ok"}
    adopted = running_workers(out)
    pending = [t for t in tasks if task_id(t) not in finished and task_id(t) not in adopted]
    render(out)
    print("%s %d tasks, %d already finished, %d still running from before, %d to run" % (
        now(), len(tasks), len(finished), len(adopted), len(pending)), flush=True)

    running = {tid: (proc, task, None) for tid, (proc, task) in adopted.items()}

    def stop(signum, frame):
        for proc, _, fh in running.values():
            proc.terminate()
        for proc, _, fh in running.values():
            try:
                proc.wait(timeout=20)
            except subprocess.TimeoutExpired:
                proc.kill()
            if fh:
                fh.close()
        render(out)
        print("%s stopped by signal %d; restart to resume" % (now(), signum), flush=True)
        sys.exit(130)

    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)
    env = dict(os.environ, PYTHONUNBUFFERED="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1")
    failures = 0
    monitor = CpuMonitor()
    next_extra = 0.0
    while pending or running:
        monitor.sample()
        busy = monitor.busy()
        used = sum(t["threads"] for _, t, _ in running.values())
        t1_running = sum(t["table"] == 1 for _, t, _ in running.values())
        alg1_running = sum(t["table"] in (2, 3) for _, t, _ in running.values())
        for task in list(pending):
            if used + task["threads"] > args.thread_budget:
                continue
            if task["table"] == 1 and t1_running >= args.t1_workers:
                continue
            extra = task["table"] in (2, 3) and alg1_running >= args.min_jobs
            if extra:
                if time.time() < next_extra or busy is None or busy + task["threads"] > args.max_busy_cpus:
                    continue
                # Let the new run's load show up before deciding on another one.
                next_extra = time.time() + 60
            tid = task_id(task)
            fh = (out / LOGS / (tid + ".log")).open("w")
            launched = dict(task, parallel_runs=alg1_running + 1 if task["table"] in (2, 3) else t1_running + 1,
                            busy_cpus_at_start=None if busy is None else round(busy, 1))
            cmd = [sys.executable, str(Path(__file__).resolve()), "worker", "--out", str(out),
                   "--task", json.dumps(launched)] + (["--verify-dp"] if args.smoke else [])
            running[tid] = (subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env, cwd=str(SRC)),
                            task, fh)
            pending.remove(task)
            used += task["threads"]
            t1_running += task["table"] == 1
            alg1_running += task["table"] in (2, 3)
            if extra:
                print("%s started %s as parallel run %d (busy CPUs %.0f)" % (now(), tid, alg1_running, busy),
                      flush=True)
        time.sleep(1)
        done_now = [tid for tid, (proc, _, _) in running.items() if proc.poll() is not None]
        if not done_now:
            continue
        results = render(out)
        finished_now = sum(r["status"] == "ok" for r in results.values())
        for tid in done_now:
            proc, task, fh = running.pop(tid)
            if fh:
                fh.close()
            rec = results.get(tid)
            if rec is None or rec["status"] != "ok":
                failures += 1
            detail = ""
            if rec is not None and rec["status"] == "ok":
                detail = ("elapsed=%.2f" % rec["elapsed"]) if task["table"] == 1 else (
                    "runTime=%.1f iterations=%d timeL=%s" % (rec["runTime"], rec["iterations"], rec["timeL"]))
            print("%s finished %s exit=%s %s [%d ok, %d failed, %d running, %d pending]" % (
                now(), tid, proc.returncode, detail, finished_now, failures, len(running), len(pending)), flush=True)
    render(out)
    print("%s all tasks processed, %d failed" % (now(), failures), flush=True)
    return 1 if failures else 0


def status_main(out):
    results = load_results(out)
    ok = {tid for tid, r in results.items() if r["status"] == "ok"}
    failed = [tid for tid, r in results.items() if r["status"] != "ok"]
    running = running_workers(out)
    orchestrator = any(
        b"section5_experiments.py\0run" in (p / "cmdline").read_bytes()
        for p in Path("/proc").iterdir() if p.name.isdigit() and (p / "cmdline").exists())
    print("%s | orchestrator running: %s | finished %d | failed %d | load %.0f" % (
        now(), orchestrator, len(ok), len(failed), os.getloadavg()[0]))
    tasks = build_tasks([1, 2, 3], False)
    print("\n%-8s" % "" + "".join("%-32s" % alg for alg in ALGORITHMS))
    for table in (1, 2, 3):
        cells = []
        for alg in ALGORITHMS:
            ids = [task_id(t) for t in tasks if t["table"] == table and t["alg"] == alg]
            cells.append("%d/%d done, %d running" % (sum(t in ok for t in ids), len(ids),
                                                    sum(t in running for t in ids)))
        print("%-8s" % ("Table %d" % table) + "".join("%-32s" % c for c in cells))
    s23 = table23_stats(results)
    if s23:
        print("\nTables 2-3 rows with finished runs (Avg / Max / Avg w/lim | iterations avg/max | limit):")
    for (table, alg, row), s in sorted(s23.items(), key=lambda kv: (kv[0][0], kv[0][2][0], str(kv[0][2]))):
        print("  T%d %-30s %-18s %2d/10 | %s / %s / %s | %s/%d | %d" % (
            table, alg, " ".join(map(str, row)), s["done"], fmt(s["avg"]), fmt(s["max"]), fmt(s["avg_wl"]),
            fmt(s["it_avg"], 1), s["it_max"], s["limit"]))
    if running:
        print("\nRunning now:")
    for tid, (proc, _) in sorted(running.items()):
        log = out / LOGS / (tid + ".log")
        minutes = (time.time() - (Path("/proc/%d" % proc.pid).stat().st_ctime)) / 60
        line = "  %s | %.0f min" % (tid, minutes)
        if not tid.startswith("t1") and log.exists():
            line += " | %d iterations" % sum(1 for x in log.open() if x.startswith("iteration"))
        print(line)
    for tid in failed:
        print("FAILED:", tid)
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("run")
    run.add_argument("--tables", type=int, nargs="+", default=[1, 2, 3], choices=[1, 2, 3])
    run.add_argument("--out", default=None)
    run.add_argument("--thread-budget", type=int, default=96)
    run.add_argument("--t1-workers", type=int, default=48)
    run.add_argument("--min-jobs", type=int, default=3,
                     help="Algorithm 1 runs always allowed; more start only while the machine has spare CPU")
    run.add_argument("--max-busy-cpus", type=float, default=88,
                     help="an extra run starts only if busy logical CPUs + its threads stay below this")
    run.add_argument("--smoke", action="store_true", help="a few runs per table, written to %s" % SMOKE_OUT)
    rend = sub.add_parser("render")
    rend.add_argument("--out", default=str(DEFAULT_OUT))
    pck = sub.add_parser("pack")
    pck.add_argument("--out", default=str(DEFAULT_OUT))
    stat = sub.add_parser("status")
    stat.add_argument("--out", default=str(DEFAULT_OUT))
    work = sub.add_parser("worker")
    work.add_argument("--out", required=True)
    work.add_argument("--task", required=True)
    work.add_argument("--verify-dp", action="store_true")
    args = parser.parse_args()
    if args.command == "worker":
        return worker_main(args)
    if args.command == "render":
        render(Path(args.out))
        return 0
    if args.command == "pack":
        pack(Path(args.out))
        return 0
    if args.command == "status":
        return status_main(Path(args.out))
    if args.out is None:
        args.out = str(SMOKE_OUT if args.smoke else DEFAULT_OUT)
    return run_main(args)


if __name__ == "__main__":
    sys.exit(main())
