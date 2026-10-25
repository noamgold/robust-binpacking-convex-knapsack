"""Post-run checks for the Section 5 experiment; results go to <out>/validation.

    python src/section5_validation.py models   # Gurobi models built by the code vs the formulas
    python src/section5_validation.py eta      # eta* of each formulation vs SOS2 on raw data and brute force
    python src/section5_validation.py repeat   # repeat one Table 2 instance per formulation and compare
    python src/section5_validation.py paper    # Algorithm 1 with the paper's own Omega-DP separation, cheap rows
    python src/section5_validation.py paper --src DIR   # the same with the code in DIR (e.g. the authors' version)
    python src/section5_validation.py threads  # (F1) on two Table 1 instances: Threads=1 vs Gurobi's default

Run eta and repeat after the experiment, so they do not compete with timed runs.
"""

import argparse
import itertools
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import section5_experiments as s5

ETA_CASES = [dict(table=2, m=20, tau0=0.4, tau1=0.05, ineq="(4),(5)", amax=20, inst=0),
             dict(table=3, m=20, tau0=0.2, tau1=0.05, ineq="(4)", amax=100, inst=0)]
REPEAT_TASK = dict(table=2, inst=7, threads=s5.MASTER_THREADS, m=20, tau0=0.4, tau1=0.05, ineq="(4),(5)", amax=20)
# Rows of Tables 2 and 3 that take seconds to minutes; rerun with the unmodified repository code.
PAPER_ROWS = ([dict(table=2, m=m, tau0=t0, tau1=0.05, ineq=s5.T2_INEQ, amax=20) for m in (20, 30) for t0 in (0.1, 0.2, 0.4)]
              + [dict(table=3, m=m, tau0=s5.T3_TAU0, tau1=0.05, ineq=q, amax=100) for m in (20, 30) for q in s5.INEQS])
THREADS_CASES = [(250, 10000, 28), (500, 10000, 24)]


def brute_force_eta(p, b, Omega):
    # Partly filling a flat part never helps: enumerate which flat parts are filled, then spend the rest greedily.
    rows = [j for j in range(len(p)) if b[j, 2] > 0]
    best = float(p[:, 0].sum())
    for mask in itertools.product((0, 1), repeat=len(rows)):
        chosen = [j for j, take in zip(rows, mask) if take]
        rest = Omega - sum(b[j, 1] for j in chosen)
        if rest < 0:
            continue
        value = float(p[:, 0].sum())
        for slope, length in sorted((((p[j, 2] - p[j, 1]) / (b[j, 2] - b[j, 1]), b[j, 2] - b[j, 1])
                                     for j in chosen if b[j, 2] > b[j, 1]), reverse=True):
            take = min(rest, length)
            value += slope * take
            rest -= take
        best = max(best, value)
    return best


def eta_check(alg, case):
    import sos2
    import rebpp

    rebpp.TAU0, rebpp.TAU1 = case["tau0"], case["tau1"]
    rebpp.SYMBREAK, rebpp.VALIDINEQ = s5.INEQ_FLAGS[case["ineq"]]
    rebpp.opt.options["Threads"] = s5.MASTER_THREADS
    sos2.pe = s5.PyomoWithOptions(sos2.pe, s5.SEP_OPTIONS, [])
    original = rebpp.convex_pw_knapsack_wrapper
    stats = dict(sep_calls=0, sep_time_total=0.0, sep_time_max=0.0, sep_max_shortfall=0.0, sep_shortfall_calls=0)
    oracle = s5.make_separation(getattr(sos2, alg), stats, rebpp)
    log = dict(calls=0, brute_mismatches=0, sos2_raw_mismatches=0, dp_mismatches=0, max_abs_diff=0.0, dp_max_diff=0.0)

    def checked(p, b, Omega, z, a_hat, sos=True):
        eta, a, constant = oracle(p, b, Omega, z, a_hat)
        exact = brute_force_eta(np.asarray(p, float), np.asarray(b), Omega)
        raw = sos2.sos2_gurobi(np.asarray(p, float), np.asarray(b), Omega)[0]
        dp = original(p, b, Omega, z, a_hat, False)[0]
        log["calls"] += 1
        log["brute_mismatches"] += abs(eta - exact) > 1e-6
        log["sos2_raw_mismatches"] += abs(eta - raw) > 1e-6
        log["dp_mismatches"] += abs(dp - exact) > 1e-6
        log["max_abs_diff"] = max(log["max_abs_diff"], abs(eta - exact))
        log["dp_max_diff"] = max(log["dp_max_diff"], abs(dp - exact))
        return eta, a, constant

    rebpp.convex_pw_knapsack_wrapper = checked
    a_bar, a_hat, V, c, Omega, path = s5.song_instance(case["amax"], case["m"], case["inst"])
    rebpp.solve_instance(a_bar, a_hat, V, c, Omega, s5.T23_TIME_LIMIT)
    return dict(alg=alg, data_file=path, **case, **log)


def run_eta(out, one):
    if one:
        print("RESULT " + json.dumps(eta_check(one[0], ETA_CASES[int(one[1])]), default=s5.json_default))
        return
    cases = []
    for k in range(len(ETA_CASES)):
        for alg in s5.ALGORITHMS:
            # A fresh process per case keeps the persistent master solver clean.
            text = subprocess.run([sys.executable, __file__, "eta", "--one", alg, str(k)], capture_output=True,
                                  text=True, check=True, cwd=str(s5.SRC)).stdout
            cases.append(json.loads(next(l for l in text.splitlines() if l.startswith("RESULT "))[7:]))
            print(cases[-1])
    summary = dict(cases=cases, calls=sum(c["calls"] for c in cases),
                   mismatches=sum(c["brute_mismatches"] + c["sos2_raw_mismatches"] for c in cases),
                   dp_mismatches=sum(c["dp_mismatches"] for c in cases),
                   dp_max_diff=max(c["dp_max_diff"] for c in cases))
    s5.write_text_atomic(out / "validation" / "eta_check.json", json.dumps(summary, indent=1, default=s5.json_default))
    print({k: v for k, v in summary.items() if k != "cases"})


def run_repeat(out):
    rep = out / "validation" / "repeat"
    (rep / "raw").mkdir(parents=True, exist_ok=True)
    rows = []
    for alg in s5.ALGORITHMS:
        task = dict(REPEAT_TASK, alg=alg)
        tid = s5.task_id(task)
        with (rep / (tid + ".log")).open("w") as fh:
            subprocess.run([sys.executable, str(s5.SRC / "section5_experiments.py"), "worker", "--out", str(rep),
                            "--task", json.dumps(task)], stdout=fh, stderr=subprocess.STDOUT, check=True,
                           cwd=str(s5.SRC))
        a = s5.load_results(out)[tid]
        b = s5.load_results(rep)[tid]
        keys = ("iterations", "master_nodes_total", "sep_nodes_total", "obj", "theta", "numBins")
        rows.append(dict(task_id=tid, identical=all(a.get(k) == b.get(k) for k in keys),
                         original_time=a["runTime"], repeat_time=b["runTime"],
                         **{k: [a.get(k), b.get(k)] for k in keys}))
        print(rows[-1])
    s5.write_text_atomic(out / "validation" / "repeat_runs.json", json.dumps(rows, indent=1, default=s5.json_default))


def paper_run(case, src):
    if src:
        sys.path.insert(0, src)
    import rebpp

    # The authors' version (48d3cea) calls the gaps GAPVAL1 and GAPVAL2.
    rebpp.TAU0 = rebpp.GAPVAL1 = case["tau0"]
    rebpp.TAU1 = rebpp.GAPVAL2 = case["tau1"]
    rebpp.SYMBREAK, rebpp.VALIDINEQ = s5.INEQ_FLAGS[case["ineq"]]
    rebpp.TIME_LIMIT = s5.T23_TIME_LIMIT
    rebpp.opt.options["Threads"] = s5.MASTER_THREADS
    a_bar, a_hat, V, c, Omega, path = s5.song_instance(case["amax"], case["m"], case["inst"])
    assign, timeL, runTime, _, _, iterations, theta, obj, _ = rebpp.solve_instance(
        a_bar, a_hat, V, c, Omega, s5.T23_TIME_LIMIT)
    # Exact worst-case overtime cost of the final assignment, independent of the code version under test.
    Z = np.zeros((len(a_bar), len(c)))
    for i, j in assign.to_numpy(dtype=int):
        Z[i, j] = 1
    b, u, pbar, kappa = normal_form(a_bar, a_hat, V, c, Z)
    eta = float(kappa.sum()) + brute_force_eta(np.column_stack([np.zeros_like(pbar)] * 2 + [pbar]),
                                               np.column_stack([np.zeros_like(b), b, u]), Omega)
    return dict(case, data_file=path, rebpp=rebpp.__file__, timeL=bool(timeL), runTime=runTime,
                iterations=int(iterations), theta=theta, obj=obj, bins_used=int(Z.any(axis=0).sum()),
                exact_eta=eta, robust_cost=int(Z.any(axis=0).sum()) + eta)


def run_paper(out, one, jobs, src):
    if one:
        print("RESULT " + json.dumps(paper_run(json.loads(one[1]), src), default=s5.json_default))
        return
    cases = [dict(row, inst=inst) for row in PAPER_ROWS for inst in s5.T23_INSTANCES]
    extra = ["--src", src] if src else []
    running, rows = [], []
    while cases or running:
        while cases and len(running) < jobs:
            # A fresh process per run keeps the persistent master solver clean.
            running.append(subprocess.Popen([sys.executable, __file__, "paper", "--one", "dp", json.dumps(cases.pop(0))]
                                            + extra, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
                                            cwd=str(s5.SRC)))
        time.sleep(0.5)
        for proc in [p for p in running if p.poll() is not None]:
            running.remove(proc)
            text = proc.communicate()[0]
            rows.append(json.loads(next(l for l in text.splitlines() if l.startswith("RESULT "))[7:]))
            print(rows[-1], flush=True)
    name = "paper_config_runs%s.json" % ("_" + Path(src).resolve().parent.name if src else "")
    s5.write_text_atomic(out / "validation" / name, json.dumps(rows, indent=1, default=s5.json_default))


def run_threads(out):
    import sos2

    data = np.load(out / s5.INSTANCES / "table1_instances.npz")
    base = sos2.pe
    rows = []
    for n, R, i in THREADS_CASES:
        key = "%d_%d_%d" % (n, R, i)
        p, b, W = s5.table1_instance(data["pbar_" + key], data["u_" + key], i)
        for label, options in (("default", {}), ("Threads=1", {"Threads": 1})):
            log = []
            sos2.pe = s5.PyomoWithOptions(base, options, log)
            sos2.sos2_gurobi(*s5.tiny_2pck())
            log.clear()
            obj, _, _, elapsed, cpu = sos2.sos2_gurobi(p, b, W)
            rows.append(dict(n=n, R=R, i=i, setting=label, elapsed=elapsed, cpu=cpu, objective=obj,
                             nodes=log[-1]["grb_nodes"], threads_param=log[-1]["param_threads"]))
            print(rows[-1], flush=True)
    s5.write_text_atomic(out / "validation" / "table1_threads_check.json",
                         json.dumps(rows, indent=1, default=s5.json_default))


# ---------------------------------------------------------------- models built by the code vs the formulas

INF = float("inf")


def canonical_row(coefs, sense, rhs):
    if sense == ">":
        coefs, sense, rhs = {k: -v for k, v in coefs.items()}, "<", -rhs
    return (tuple(sorted((k, round(v, 6)) for k, v in coefs.items() if v != 0)), sense, round(rhs, 6))


def built_model(solver):
    """Variables, objective, rows and SOS sets of the Gurobi model that Pyomo built, by Pyomo variable name."""
    gm = solver._solver_model
    name = {solver._pyomo_var_to_solver_var_map[v].index: v.name for v in solver._pyomo_var_to_solver_var_map}
    big = lambda x: INF if x >= 1e30 else -INF if x <= -1e30 else x
    variables = {name[v.index]: (big(v.LB), big(v.UB), v.VType) for v in gm.getVars()}
    objective = {name[v.index]: round(v.Obj, 6) for v in gm.getVars() if v.Obj != 0}
    rows = []
    for c in gm.getConstrs():
        r = gm.getRow(c)
        rows.append(canonical_row({name[r.getVar(k).index]: r.getCoeff(k) for k in range(r.size())}, c.Sense, c.RHS))
    sos = [(gm.getSOS(s)[0], tuple(name[v.index] for v in gm.getSOS(s)[1])) for s in gm.getSOSs()]
    return dict(sense="max" if gm.ModelSense == -1 else "min", variables=variables, objective=objective,
                rows=sorted(rows), sos=sorted(sos))


def expected_model(alg, b, u, pbar, Omega):
    """The model of the report, written from the formulas (b_j kink, u_j end, pbar_j value at u_j)."""
    n = len(b)
    variables, objective, rows, sos = {}, {}, [], []
    if alg == "sos2_gurobi":
        for j in range(n):
            for k in range(3):
                variables["t[%d,%d]" % (j, k)] = (0.0, INF, "C")
            if pbar[j] != 0:
                objective["t[%d,2]" % j] = round(pbar[j], 6)
            rows.append(canonical_row({"t[%d,%d]" % (j, k): 1.0 for k in range(3)}, "=", 1.0))
            sos.append((2, tuple("t[%d,%d]" % (j, k) for k in range(3))))
        budget = {}
        for j in range(n):
            budget["t[%d,1]" % j], budget["t[%d,2]" % j] = b[j], u[j]
        rows.append(canonical_row(budget, "<", Omega))
    else:
        J = [j for j in range(n) if pbar[j] > 0]
        budget = {}
        for j in J:
            beta, M, Mhat = pbar[j] / (u[j] - b[j]), b[j], u[j] - b[j]
            variables["x[%d]" % j] = (0.0, float(M), "C")
            variables["xh[%d]" % j] = (0.0, float(Mhat), "C")
            variables["z[%d]" % j] = (0.0, 1.0, "B")
            objective["xh[%d]" % j] = round(beta, 6)
            budget["x[%d]" % j], budget["xh[%d]" % j] = 1.0, 1.0
            rows.append(canonical_row({"x[%d]" % j: -1.0, "z[%d]" % j: -M}, "<", -M))         # b_j - x_j <= M_j z_j
            rows.append(canonical_row({"xh[%d]" % j: 1.0, "z[%d]" % j: Mhat}, "<", Mhat))    # xh_j <= Mhat_j (1 - z_j)
            if alg == "bigm_gurobi_three_constraints":
                variables["pi[%d]" % j] = (0.0, 1.0, "B")
                variables["y[%d]" % j] = (0.0, 1.0, "B")
                rows.append(canonical_row({"xh[%d]" % j: -1.0, "pi[%d]" % j: -Mhat}, "<", -Mhat))  # Mhat - xh <= Mhat pi
                rows.append(canonical_row({"x[%d]" % j: 1.0, "y[%d]" % j: -b[j]}, "<", 0.0))      # x_j <= b_j y_j
        rows.append(canonical_row(budget, "<", Omega))
        if alg == "bigm_gurobi_three_constraints":
            limit = {}
            for j in J:
                limit["pi[%d]" % j], limit["z[%d]" % j], limit["y[%d]" % j] = 1.0, 1.0, 2.0
            rows.append(canonical_row(limit, "<", 2 * len(J) + 1))   # sum(pi + z) <= 2(|J| - sum y) + 1
    return dict(sense="max", variables=variables, objective=objective, rows=sorted(rows), sos=sorted(sos))


def compare_models(got, want):
    problems = []
    if got["sense"] != want["sense"]:
        problems.append("sense")
    if set(got["variables"]) != set(want["variables"]):
        problems.append("variable names")
    else:
        for v, (lb, ub, vt) in want["variables"].items():
            glb, gub, gvt = got["variables"][v]
            if abs(glb - lb) > 1e-9 or not (gub == ub or abs(gub - ub) <= 1e-9) or gvt != vt:
                problems.append("variable %s" % v)
    for key in ("objective", "rows", "sos"):
        if got[key] != want[key]:
            problems.append(key)
    return problems


def normal_form(a_bar, a_hat, V, c, Z):
    """(b, u, pbar, kappa) of the report, computed directly from an assignment matrix Z (items x bins)."""
    load, dev = a_bar @ Z, a_hat @ Z
    b = np.minimum(np.maximum(V - load, 0), dev)
    kappa = c * np.maximum(load - V, 0)
    pbar = c * (dev - b)
    return b, dev, pbar, kappa


def exact_eta(sos2, b, u, pbar, kappa, Omega):
    """Brute force for up to 16 functions, otherwise the paper's Omega-DP on the normal form."""
    J = np.flatnonzero(pbar > 1e-12)
    p = np.zeros((len(J), 3))
    p[:, 2] = pbar[J]
    bb = np.zeros((len(J), 3), dtype=np.int64)
    bb[:, 1], bb[:, 2] = b[J], u[J]
    if len(J) == 0:
        return float(kappa.sum())
    if len(J) <= 16:
        return float(kappa.sum()) + brute_force_eta(p, bb, Omega)
    return float(kappa.sum()) + float(sos2.convex_pw_knapsack_omega_dp(p, bb, int(Omega))[0])


def run_models(out):
    import sos2
    import rebpp

    log = []
    sos2.pe = s5.PyomoWithOptions(sos2.pe, {"Threads": 1, "MIPGap": 0.0}, log)
    sos2.TIMELIMIT = 5  # only the model structure is compared here; the eta comparisons solve small models
    captured = []
    original_factory = sos2.pe.SolverFactory

    def capturing_factory(*a, **k):
        solver = original_factory(*a, **k)
        captured.append(solver)
        return solver

    sos2.pe.SolverFactory = capturing_factory
    summary = {alg: dict(models=0, mismatches=[]) for alg in s5.ALGORITHMS}

    def check(alg, b, u, pbar, Omega, label):
        captured.clear()
        p_in = np.zeros((len(b), 3))
        p_in[:, 2] = pbar
        b_in = np.zeros((len(b), 3), dtype=np.int64)
        b_in[:, 1], b_in[:, 2] = b, u
        getattr(sos2, alg)(p_in, b_in, Omega)
        if not captured:
            return
        problems = compare_models(built_model(captured[-1]), expected_model(alg, b, u, pbar, Omega))
        summary[alg]["models"] += 1
        if problems:
            summary[alg]["mismatches"].append((label, problems))

    # Table 1: the first instance of every (n, R).
    data = np.load(out / s5.INSTANCES / "table1_instances.npz")
    for n in s5.T1_N:
        for R in s5.T1_R:
            pbar, u = data["pbar_%d_%d_1" % (n, R)], data["u_%d_%d_1" % (n, R)]
            p, bmat, W = s5.table1_instance(pbar, u, 1)
            for alg in s5.ALGORITHMS:
                check(alg, bmat[:, 1], bmat[:, 2], p[:, 2], W, "table1 n=%d R=%d" % (n, R))

    # Algorithm 1: separation instances from random assignments, through the same code path as the experiment.
    rng = np.random.default_rng(0)
    normal = dict(instances=0, mismatches=[], eta_mismatches=0, eta_max_abs_diff=0.0)
    for amax in (20, 100):
        for size in s5.T23_SIZES:
            a_bar, a_hat, V, c, Omega, path = s5.song_instance(amax, size, 0)
            for trial in range(10):
                opened = rng.integers(1, len(c) + 1)
                Z = np.zeros((len(a_bar), len(c)))
                Z[np.arange(len(a_bar)), rng.integers(0, opened, len(a_bar))] = 1
                p, b, _ = rebpp.create_sos_instance(a_bar, a_hat, V, c, None, Z)
                b_ref, u_ref, pbar_ref, kappa_ref = normal_form(a_bar, a_hat, V, c[0], Z)
                passed = []
                for alg in s5.ALGORITHMS:
                    def spy(pp, bb, Om, alg=alg):
                        passed.append((alg, pp.copy(), bb.copy(), Om))
                        return getattr(sos2, alg)(pp, bb, Om)
                    stats = dict(sep_calls=0, sep_time_total=0.0, sep_time_max=0.0, sep_max_shortfall=0.0,
                                 sep_shortfall_calls=0)
                    eta, _, constant = s5.make_separation(spy, stats, rebpp)(p, b, Omega, Z, a_hat)
                    exact = exact_eta(sos2, b_ref, u_ref, pbar_ref, kappa_ref, Omega)
                    normal["eta_mismatches"] += abs(eta - exact) > 1e-6
                    normal["eta_max_abs_diff"] = max(normal["eta_max_abs_diff"], abs(eta - exact))
                    if abs(constant - kappa_ref.sum()) > 1e-9:
                        normal["mismatches"].append((path, trial, alg, "constant"))
                normal["instances"] += 1
                J = pbar_ref > 1e-9
                for alg, pp, bb, Om in passed:
                    if not (np.allclose(pp[J, 2], pbar_ref[J]) and np.array_equal(bb[J, 1], b_ref[J])
                            and np.array_equal(bb[J, 2], u_ref[J]) and np.all(pp[~J, 2] == 0)
                            and np.all(pp[:, :2] == 0) and Om == Omega):
                        normal["mismatches"].append((path, trial, alg, "normal form"))
                for alg in s5.ALGORITHMS:
                    check(alg, np.where(J, b_ref, 0), np.where(J, u_ref, 0), np.where(J, pbar_ref, 0), Omega,
                          "%s trial %d" % (path, trial))
    result = dict(formulations=summary, rebp_separation=normal)
    s5.write_text_atomic(out / "validation" / "model_check.json", json.dumps(result, indent=1, default=s5.json_default))
    print(json.dumps(result, indent=1, default=s5.json_default))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("check", choices=["models", "eta", "repeat", "paper", "threads"])
    parser.add_argument("--one", nargs=2, metavar=("ALG", "CASE"), help=argparse.SUPPRESS)
    parser.add_argument("--jobs", type=int, default=4, help="parallel runs of the paper check")
    parser.add_argument("--src", default=None, help="directory with another version of rebpp.py (paper check)")
    parser.add_argument("--out", default=str(s5.DEFAULT_OUT))
    args = parser.parse_args()
    out = Path(args.out)
    (out / "validation").mkdir(exist_ok=True)
    {"models": lambda: run_models(out), "eta": lambda: run_eta(out, args.one), "repeat": lambda: run_repeat(out),
     "paper": lambda: run_paper(out, args.one, args.jobs, args.src), "threads": lambda: run_threads(out)}[args.check]()


if __name__ == "__main__":
    main()
