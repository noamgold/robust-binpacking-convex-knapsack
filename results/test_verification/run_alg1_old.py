"""Run paper Tables 2 and 3 with the TEST branch's own code (rebpp.solve_instance with its Omega-DP).

    python run_alg1.py --jobs 2          # all 300 runs, resumable; results in alg1/<run>.json
    python run_alg1.py --summary         # tables in the layout of the paper, next to the published values

Instances are built exactly as in TEST's src/rbptest_grb.py; Gurobi keeps its default parameters.
"""
import argparse
import itertools
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

SRC = Path(__file__).resolve().parent / "code" / "v9430211" / "src"  # commit 9430211, unchanged; import shims in run_one
OUT = Path(__file__).resolve().parent / "alg1_old"
INEQ = {"None": (False, False), "(4)": (True, False), "(4),(5)": (True, True)}  # (SYMBREAK, VALIDINEQ)
T2 = [(20, t0, 0.01) for t0 in (0.1, 0.2, 0.4)] + [(m, t0, 0.05) for m in (20, 30, 60, 90) for t0 in (0.1, 0.2, 0.4)]
T3 = [(20, 0.01, q) for q in INEQ] + [(m, 0.05, q) for m in (20, 30, 60, 90) for q in INEQ]
PAPER = {  # (Avg, Max, Avg w/lim, It. Avg, It. Max, Limit), transcribed from the paper
    (2, (20, 0.1, 0.01)): (1190.4, 2507.0, 1791.3, 91.6, 121, 1), (2, (20, 0.2, 0.01)): (1040.2, 2277.9, 1656.1, 87.9, 131, 1),
    (2, (20, 0.4, 0.01)): (1196.2, 2447.6, 1796.6, 96.8, 170, 1), (2, (20, 0.1, 0.05)): (11.58, 31.53, 11.58, 22.10, 32, 0),
    (2, (20, 0.2, 0.05)): (9.87, 33.55, 9.87, 21.00, 31, 0), (2, (20, 0.4, 0.05)): (11.75, 40.70, 11.75, 24.20, 38, 0),
    (2, (30, 0.1, 0.05)): (25.35, 87.48, 25.35, 34.60, 49, 0), (2, (30, 0.2, 0.05)): (22.69, 61.17, 22.69, 34.80, 62, 0),
    (2, (30, 0.4, 0.05)): (16.32, 34.49, 16.32, 37.50, 73, 0), (2, (60, 0.1, 0.05)): (255.69, 1821.64, 255.69, 59.30, 160, 0),
    (2, (60, 0.2, 0.05)): (162.72, 832.15, 162.72, 57.30, 109, 0), (2, (60, 0.4, 0.05)): (1433.96, 4576.05, 1433.96, 232.10, 521, 0),
    (2, (90, 0.1, 0.05)): (451.02, 677.95, 451.02, 77.50, 93, 0), (2, (90, 0.2, 0.05)): (898.81, 2073.63, 898.81, 98.00, 114, 0),
    (2, (90, 0.4, 0.05)): (1504.26, 5757.40, 2073.79, 139.30, 207, 1),
    (3, (20, 0.01, "None")): (4064.1, 5571.8, 4691.3, 148.1, 217, 2), (3, (20, 0.01, "(4)")): (1389.7, 3514.7, 1389.7, 154.3, 243, 0),
    (3, (20, 0.01, "(4),(5)")): (840.1, 1514.9, 840.1, 135.5, 202, 0), (3, (20, 0.05, "None")): (17.57, 36.62, 17.57, 29.20, 40, 0),
    (3, (20, 0.05, "(4)")): (2.77, 6.63, 2.77, 20.10, 34, 0), (3, (20, 0.05, "(4),(5)")): (1.68, 6.33, 1.68, 16.80, 28, 0),
    (3, (30, 0.05, "None")): (19.56, 48.46, 19.56, 33.70, 50, 0), (3, (30, 0.05, "(4)")): (9.73, 27.10, 9.73, 31.70, 56, 0),
    (3, (30, 0.05, "(4),(5)")): (3.89, 6.79, 3.89, 27.50, 39, 0), (3, (60, 0.05, "None")): (264.52, 451.83, 264.52, 66.10, 80, 0),
    (3, (60, 0.05, "(4)")): (108.52, 442.89, 108.52, 60.00, 116, 0), (3, (60, 0.05, "(4),(5)")): (39.03, 58.90, 39.03, 69.10, 86, 0),
    (3, (90, 0.05, "None")): (1916.10, 5344.67, 5614.55, 132.10, 161, 7), (3, (90, 0.05, "(4)")): (349.05, 1710.05, 349.05, 69.30, 136, 0),
    (3, (90, 0.05, "(4),(5)")): (103.56, 377.89, 103.56, 79.50, 162, 0),
}


def tasks():
    rows = [(2, r) for r in T2] + [(3, r) for r in T3]
    # Cheap rows first, so that the comparison with the paper fills in early.
    rows.sort(key=lambda tr: (tr[1][0] == 90, tr[1][1] == 0.01 or tr[1][2] == 0.01, tr[1][0]))
    if os.environ.get("ALG1_CHEAP") == "1":  # the 12 rows with m <= 30 and tau1 = 0.05
        rows = [(t, r) for t, r in rows if r[0] <= 30 and 0.01 not in r]
    return [dict(table=t, row=list(r), inst=i) for t, r in rows for i in range(10)]


def task_id(t):
    return "t%d_%s_inst%d" % (t["table"], "_".join(str(x).replace("(", "").replace(")", "").replace(",", "-")
                                               for x in t["row"]), t["inst"])


def song_instance(amax, sz, i):
    # Copied from TEST's rbptest_grb.py (read_instance and the loop body).
    fam = 30 if sz < 30 else sz
    data = pd.read_csv(SRC.parent / "data" / str(fam) / ("%d_(1,%d)_%d.txt" % (fam, amax, i)), skiprows=[1])
    a_bar = np.sort(data.iloc[range(min(90, sz)), 0])
    a_hat = (np.ceil(0.4 * a_bar)).astype(int)
    a_bar = np.asarray(a_bar, dtype="int")
    Omega = int(math.ceil(0.1 * sum(a_hat)))
    V = int(1 / 8 * (sum(a_hat) + sum(a_bar)))
    m = int(math.ceil(2 * (sum(a_bar) + Omega) / V))
    return a_bar, a_hat, V, np.ones(m) * (1.5 / V), Omega


def exact_eta(a_bar, a_hat, V, c, Omega, Z):
    """Worst-case overtime cost of assignment Z by enumerating the completely filled bins (equal slopes)."""
    load, dev = a_bar @ Z, a_hat @ Z
    kappa = c * np.maximum(load - V, 0)
    kink = np.minimum(np.maximum(V - load, 0), dev)
    best = 0.0
    used = [j for j in range(len(c)) if dev[j] > 0]
    for mask in itertools.product((0, 1), repeat=len(used)):
        full = [j for j, k in zip(used, mask) if k]
        rest = Omega - sum(kink[j] for j in full)
        if rest < 0:
            continue
        value = 0.0
        for j in sorted(full, key=lambda j: -c[j]):
            take = min(rest, dev[j] - kink[j])
            value += c[j] * take
            rest -= take
        best = max(best, value)
    return float(kappa.sum()) + best


def run_one(t):
    # Import-only shims for NumPy 2 / missing sympy; both names are imported but never used by 9430211.
    import types
    import numpy.core.numeric as ncn
    import pyomo.environ  # noqa: F401
    from pyomo.core.expr.sympy_tools import sympy_available
    bool(sympy_available)  # resolve Pyomo's optional sympy import before the stub is installed
    ncn.Infinity = float("inf")
    stub = types.ModuleType("sympy")
    stub.false = False
    sys.modules["sympy"] = stub
    sys.path.insert(0, str(SRC))
    import rebpp
    del sys.modules["sympy"]

    table, row = t["table"], t["row"]
    if table == 2:
        m, tau0, tau1, ineq, amax = row[0], row[1], row[2], "(4),(5)", 20
    else:
        m, tau0, tau1, ineq, amax = row[0], 0.2, row[1], row[2], 100
    rebpp.GAPVAL1, rebpp.GAPVAL2 = tau0, tau1
    rebpp.SYMBREAK, rebpp.VALIDINEQ = INEQ[ineq]
    a_bar, a_hat, V, c, Omega = song_instance(amax, m, t["inst"])
    started, load = time.strftime("%Y-%m-%dT%H:%M:%S"), os.getloadavg()
    assign, timeL, runTime, masterTime, numBins, it, theta, obj, _ = rebpp.solve_instance(a_bar, a_hat, V, c, Omega, 7200)
    Z = np.zeros((len(a_bar), len(c)))
    for i, j in assign.to_numpy(dtype=int):
        Z[i, j] = 1
    return dict(t, task_id=task_id(t), started=started, load_start=load, timeL=bool(timeL), runTime=runTime,
                masterTime=masterTime, iterations=int(it), numBins=numBins, theta=theta, obj=obj,
                exact_eta=exact_eta(a_bar, a_hat, V, c, Omega, Z), tau0=tau0, tau1=tau1, ineq=ineq, amax=amax)


def orchestrate(jobs):
    OUT.mkdir(parents=True, exist_ok=True)
    todo = [t for t in tasks() if not (OUT / (task_id(t) + ".json")).exists()]
    running = []
    while todo or running:
        while todo and len(running) < jobs:
            t = todo.pop(0)
            log = open(OUT / (task_id(t) + ".log"), "w")
            running.append((subprocess.Popen([sys.executable, __file__, "--one", json.dumps(t)], stdout=log,
                                             stderr=subprocess.STDOUT, cwd=str(SRC)), t, log))
        time.sleep(2)
        for item in [x for x in running if x[0].poll() is not None]:
            running.remove(item)
            item[2].close()
            print(time.strftime("%H:%M:%S"), task_id(item[1]), "exit", item[0].returncode, flush=True)


def summary():
    recs = {}
    for p in OUT.glob("*.json"):
        r = json.loads(p.read_text())
        recs.setdefault((r["table"], tuple(r["row"])), []).append(r)
    for table, rows in ((2, T2), (3, T3)):
        print("\nTable %d   Avg     Max   Avg w/lim  It.avg It.max Lim | paper: Avg w/lim  It.avg Lim | under" % table)
        for row in rows:
            rs = recs.get((table, row), [])
            p = PAPER[(table, row)]
            if not rs:
                print("%-22s  --" % (row,))
                continue
            solved = [r["runTime"] for r in rs if not r["timeL"] and r["runTime"] < 7200 - 1e-6]
            under = sum(r["exact_eta"] - r["theta"] > 1e-3 for r in rs)
            print("%-22s %7s %7s %9.2f %7.1f %6d %3d | %9.2f %7.1f %3d | %d   (%d/10)" % (
                row, "%.2f" % (sum(solved) / len(solved)) if solved else "--", "%.2f" % max(solved) if solved else "--",
                sum(r["runTime"] for r in rs) / len(rs), sum(r["iterations"] for r in rs) / len(rs),
                max(r["iterations"] for r in rs), len(rs) - len(solved), p[2], p[3], p[5], under, len(rs)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--one")
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args()
    if a.one:
        t = json.loads(a.one)
        rec = run_one(t)
        (OUT / (task_id(t) + ".json")).write_text(json.dumps(rec, indent=1, default=float))
    elif a.summary:
        summary()
    else:
        orchestrate(a.jobs)
