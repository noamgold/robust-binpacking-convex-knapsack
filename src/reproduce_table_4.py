"""Reproduce Table 4 of the paper: the surgery case study (Weeks 3, 7, 8; prediction models V1, V2).

For each week and model, Algorithm 1 schedules the surgeries of ``data/Dep13300_Week<w>_V<model>.csv`` into 5 days
with budget Omega = 0 (nominal), 477, 721 and 971 (the paper's 80%, 90% and 95% levels). A schedule is evaluated on
the actual durations: the utilization of a day is min(L, V)/V and its overtime (L - V)+ for the actual load L; the
table reports the average and minimum utilization and the average and maximum overtime over the 5 days. The row
"Actual" evaluates the schedule that was carried out (column ``OperationDOW``).

Inputs, as in the ``__main__`` block of rebpp.py: a_bar = round(a), a_hat = round(ahat), 5 bins, cost c = 4/V.

Settings that the manuscript and the repository do not state (see reports/reproduction.md):
  * shift length V per week: 8, 10 and 7 hours for Weeks 3, 7 and 8. With these values the "Actual" rows computed
    here equal the published ones;
  * master gaps tau0 = 0.2 and tau1 = 0.01, inequalities (4) and (5), time limit 7200 s: the defaults of rebpp.py.

Usage (from src/):
  python3 reproduce_table_4.py                 # all 24 runs, a few minutes each at most
  python3 reproduce_table_4.py --weeks 8       # one week
  python3 reproduce_table_4.py --actual-only   # only the "Actual" rows (no solver)
"""
import argparse
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
SHIFT_HOURS = {3: 8, 7: 10, 8: 7}
OMEGAS = (("Nominal (0)", 0), ("Robust (80%)", 477), ("Robust (90%)", 721), ("Robust (95%)", 971))
NUM_DAYS = 5
TAU0, TAU1 = 0.2, 0.01
TIME_LIMIT = 7200

# (week, schedule) -> for V1 and for V2: utilization Avg and Min (%), overtime Avg and Max (minutes), as published.
PAPER = {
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


def read_week(week, model):
    return pd.read_csv(os.path.join(DATA_DIR, "Dep13300_Week%d_V%d.csv" % (week, model)))


def build_instance(week, model):
    """(a_bar, a_hat, V, c, actual durations) of one week and prediction model."""
    data = read_week(week, model)
    V = 60 * SHIFT_HOURS[week]
    a_bar = np.asarray(np.round(data["a"].to_numpy()), dtype="int")
    a_hat = np.asarray(np.round(data["ahat"].to_numpy()), dtype="int")
    return a_bar, a_hat, V, [4 / V] * NUM_DAYS, data["SurgeryLength"].to_numpy()


def evaluate(loads, V):
    """Utilization Avg and Min (%) and overtime Avg and Max (minutes) of the actual daily loads."""
    loads = np.asarray(loads, dtype=float)
    util = np.minimum(loads, V) / V
    overtime = np.maximum(loads - V, 0)
    return [round(100 * util.mean()), round(100 * util.min()), round(overtime.mean()), round(overtime.max())]


def actual_metrics(week, model):
    data = read_week(week, model)
    loads = data.groupby("OperationDOW")["SurgeryLength"].sum().reindex(range(1, NUM_DAYS + 1), fill_value=0)
    return evaluate(loads.to_numpy(), 60 * SHIFT_HOURS[week])


def configure(rebpp):
    """The defaults of rebpp.py, set explicitly; the gap names of both code versions are set."""
    settings = dict(TAU0=TAU0, TAU1=TAU1, GAPVAL1=TAU0, GAPVAL2=TAU1, SYMBREAK=True, VALIDINEQ=True,
                    ITEMSYMBREAK=False, MONOTONICITY_CUT=False, VALIDINEQ2=False, BRANCH_AND_CUT=False,
                    NO_VAR_GEN=False, SOS_SOLVE=False, MIP_START_OR_HINT=2, TIME_LIMIT=TIME_LIMIT,
                    PAPER_VERSION_FORMULATION=False)
    for name, value in settings.items():
        setattr(rebpp, name, value)


def run(week, model, omega, rebpp):
    """One schedule: Algorithm 1, then the evaluation on the actual durations."""
    configure(rebpp)
    a_bar, a_hat, V, c, actual = build_instance(week, model)
    assign, timeL, runTime, _, numBins, iterations, theta, obj, _ = rebpp.solve_instance(
        a_bar, a_hat, V, c, omega, TIME_LIMIT)
    day = np.full(len(a_bar), -1)
    for i, j in assign.to_numpy(dtype=int):
        day[i] = j
    loads = [float(actual[day == j].sum()) for j in range(NUM_DAYS)]
    return dict(week=week, model=model, omega=omega, V=V, time_limit=bool(timeL), run_time=float(runTime),
                iterations=int(iterations), bins=float(numBins), theta=float(theta), obj=float(obj),
                day=day.tolist(), actual_loads=loads, metrics=evaluate(loads, V))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--weeks", type=int, nargs="*", default=sorted(SHIFT_HOURS))
    parser.add_argument("--models", type=int, nargs="*", default=[1, 2])
    parser.add_argument("--actual-only", action="store_true")
    args = parser.parse_args()
    rebpp = None
    if not args.actual_only:
        import rebpp
    for week in args.weeks:
        for model in args.models:
            print("ROW week %d V%d Actual: %s | paper %s" % (week, model, actual_metrics(week, model),
                                                              list(PAPER[(week, "Actual")][model - 1])), flush=True)
            for name, omega in ([] if args.actual_only else OMEGAS):
                rec = run(week, model, omega, rebpp)
                print("ROW week %d V%d %s: %s iterations %d time %.1f limit %s | paper %s" % (
                    week, model, name, rec["metrics"], rec["iterations"], rec["run_time"], rec["time_limit"],
                    list(PAPER[(week, name)][model - 1])), flush=True)


if __name__ == "__main__":
    main()
