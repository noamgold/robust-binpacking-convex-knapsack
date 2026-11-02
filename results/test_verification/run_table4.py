"""Paper Table 4 (case study) with the TEST branch's own code.

    python run_table4.py --jobs 4   # 24 runs (3 weeks x 2 models x 4 Omega), results in table4/<run>.json
    python run_table4.py --summary  # Table 4 in the layout of the paper, next to the published values
    T4_SRC=$PWD/code/TEST_fix/src T4_OUT=table4_fixed python run_table4.py ...   # another code version (absolute path)

Inputs as in the __main__ block of TEST's src/rebpp.py: a_bar = round(a), a_hat = round(ahat), 5 bins (days),
V = shift length, c = 4/V. A schedule is evaluated on the actual durations (SurgeryLength): utilization of a day is
min(L, V)/V and its overtime (L - V)+; Avg and Min/Max are over the 5 days.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

SRC = Path(os.environ.get("T4_SRC", Path(__file__).resolve().parent / "code" / "TEST" / "src"))
OUT = Path(__file__).resolve().parent / os.environ.get("T4_OUT", "table4")
WEEKS = {3: 8, 7: 10, 8: 7}  # shift length in hours
OMEGAS = (("Nominal (0)", 0), ("Robust (80%)", 477), ("Robust (90%)", 721), ("Robust (95%)", 971))
PAPER = {  # (week, schedule): V1 (Util Avg, Min, OT Avg, Max), V2 (...)
    (3, "Actual"): ((81, 24, 131, 625), (81, 24, 131, 625)),
    (3, "Nominal (0)"): ((90, 68, 87, 410), (96, 81, 61, 200)),
    (3, "Robust (80%)"): ((96, 86, 61, 170), (97, 86, 53, 160)),
    (3, "Robust (90%)"): ((95, 84, 62, 310), (97, 86, 53, 160)),
    (3, "Robust (95%)"): ((95, 86, 62, 310), (97, 86, 53, 125)),
    (7, "Actual"): ((75, 10, 66, 210), (75, 10, 66, 210)),
    (7, "Nominal (0)"): ((79, 48, 38, 105), (79, 44, 38, 105)),
    (7, "Robust (80%)"): ((83, 67, 16, 80), (86, 78, 0, 0)),
    (7, "Robust (90%)"): ((82, 52, 22, 105), (86, 73, 1, 5)),
    (7, "Robust (95%)"): ((86, 67, 0, 0), (81, 38, 30, 85)),
    (8, "Actual"): ((57, 10, 399, 1640), (57, 10, 399, 1640)),
    (8, "Nominal (0)"): ((83, 57, 290, 1225), (91, 76, 254, 1000)),
    (8, "Robust (80%)"): ((90, 56, 260, 1225), (91, 54, 256, 1075)),
    (8, "Robust (90%)"): ((88, 57, 267, 1230), (97, 93, 230, 1030)),
    (8, "Robust (95%)"): ((82, 46, 294, 1055), (89, 65, 261, 1205)),
}


def evaluate(loads, V):
    util = np.minimum(loads, V) / V
    ot = np.maximum(loads - V, 0)
    return [round(100 * util.mean()), round(100 * util.min()), round(ot.mean()), round(ot.max())]


def data(week, model):
    return pd.read_csv(SRC.parent / "data" / ("Dep13300_Week%d_V%d.csv" % (week, model)))


def run_one(week, model, omega):
    sys.path.insert(0, str(SRC))
    import rebpp

    d = data(week, model)
    V = 60 * WEEKS[week]
    a_bar = np.asarray(np.round(d["a"].to_numpy()), dtype="int")
    a_hat = np.asarray(np.round(d["ahat"].to_numpy()), dtype="int")
    c = [4 / V] * 5
    assign, timeL, runTime, _, numBins, it, theta, obj, _ = rebpp.solve_instance(a_bar, a_hat, V, c, omega)
    shift = np.full(len(d), -1)
    for i, j in assign.to_numpy(dtype=int):
        shift[i] = j
    loads = np.array([d["SurgeryLength"].to_numpy()[shift == j].sum() for j in range(5)], dtype=float)
    return dict(week=week, model=model, omega=omega, V=V, timeL=bool(timeL), runTime=runTime, iterations=int(it),
                numBins=numBins, theta=theta, obj=obj, shift=shift.tolist(), actual_loads=loads.tolist(),
                metrics=evaluate(loads, V))


def run_all(jobs):
    OUT.mkdir(parents=True, exist_ok=True)
    todo = [(w, m, o) for w in WEEKS for m in (1, 2) for _, o in OMEGAS
            if not (OUT / ("w%d_V%d_omega%d.json" % (w, m, o))).exists()]
    running = []
    while todo or running:
        while todo and len(running) < jobs:
            w, m, o = todo.pop(0)
            path = OUT / ("w%d_V%d_omega%d.json" % (w, m, o))
            log = open(path.with_suffix(".log"), "w")
            running.append((subprocess.Popen([sys.executable, __file__, "--one", str(w), str(m), str(o)], stdout=log,
                                             stderr=subprocess.STDOUT, cwd=str(SRC)), path, log))
        time.sleep(2)
        for item in [x for x in running if x[0].poll() is not None]:
            running.remove(item)
            item[2].close()
            res = json.loads(item[1].read_text())["metrics"] if item[1].exists() else "no result"
            print(time.strftime("%H:%M:%S"), item[1].name, "exit", item[0].returncode, res, flush=True)


def summary():
    print("%-6s %-14s | %-36s %-20s | %-36s %-20s" % ("Week", "Schedule", "V1 this run", "V1 paper", "V2 this run",
                                                       "V2 paper"))
    for week in WEEKS:
        for name, omega in (("Actual", None),) + OMEGAS:
            cells = []
            for model in (1, 2):
                if omega is None:
                    d = data(week, model)
                    loads = d.groupby("OperationDOW")["SurgeryLength"].sum().reindex(range(1, 6), fill_value=0)
                    mine = evaluate(loads.to_numpy(dtype=float), 60 * WEEKS[week])
                else:
                    p = OUT / ("w%d_V%d_omega%d.json" % (week, model, omega))
                    r = json.loads(p.read_text()) if p.exists() else None
                    mine = None if r is None else "%s%s it=%d" % (r["metrics"], " TL" if r["timeL"] else "",
                                                                  r["iterations"])
                cells += [str(mine), str(list(PAPER[(week, name)][model - 1]))]
            print("%-6s %-14s | %-36s %-20s | %-36s %-20s" % (week, name, *cells))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--one", nargs=3, type=int)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args()
    if a.one:
        w, m, o = a.one
        rec = run_one(w, m, o)
        (OUT / ("w%d_V%d_omega%d.json" % (w, m, o))).write_text(json.dumps(rec, indent=1, default=float))
    elif a.summary:
        summary()
    else:
        run_all(a.jobs)
