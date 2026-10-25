"""Write the Section 5 report (LaTeX) from the saved results.

    python src/section5_report.py [--out results/section5]

Every number in the report is computed from ``<out>``; rerun to update it.
"""

import argparse
import datetime
import json
import math
import re
import statistics
from pathlib import Path

import numpy as np

import section5_experiments as s5

ALG_TEX = {alg: r"\texttt{%s}" % s5.tex_name(alg) for alg in s5.ALGORITHMS}
SHORT = {"sos2_gurobi": "(F1) SOS2", "bigm_gurobi": "(F2) Big-M", "bigm_gurobi_three_constraints": "(F3) Big-M+3"}
SLOW_ROW = 600  # Avg w/lim in seconds above which a row counts as expensive
TOTAL_RUNS = 1710
EPS = 1e-3  # violation tolerance of Algorithm 1 (rebpp.VIOL_TOL)
AUTHORS_COMMIT = "48d3cea"
BRANCH = "section5-2pck-formulations"

# Tables 1-3 of the paper (manuscript of August 10, 2026), transcribed from the PDF.
# Table 1, (n, R): SOS (Avg, Max, Avg w/l, Limit), DP of Algorithm 2 (Avg, Max), Omega-DP (Avg, Max).
PAPER_T1 = {
    (100, 100): ((0.52, 6.61, 0.52, 0), (0.03, 0.05), (0.04, 0.08)),
    (100, 1000): ((31.79, 799.80, 31.79, 0), (0.25, 0.46), (0.35, 0.74)),
    (100, 10000): ((9.75, 239.23, 129.11, 2), (2.76, 5.18), (4.11, 9.00)),
    (250, 100): ((8.82, 184.42, 187.94, 3), (0.19, 0.33), (0.25, 0.51)),
    (250, 1000): ((3.53, 50.67, 422.72, 7), (1.69, 2.95), (2.45, 5.77)),
    (250, 10000): ((19.49, 353.96, 256.90, 4), (17.53, 30.12), (27.12, 56.83)),
    (500, 100): ((31.89, 757.16, 326.58, 5), (0.71, 1.46), (0.93, 2.07)),
    (500, 1000): ((83.58, 1234.66, 369.66, 5), (6.55, 12.81), (11.00, 28.26)),
    (500, 10000): ((2.65, 19.65, 721.61, 12), (72.49, 124.25), (118.49, 265.55)),
}
# Tables 2 and 3, keyed like s5.T2_ROWS / s5.T3_ROWS: (Avg, Max, Avg w/lim, Iterations Avg, Iterations Max, Limit).
PAPER_T23 = {
    (2, (20, 0.1, 0.01)): (1190.4, 2507.0, 1791.3, 91.6, 121, 1),
    (2, (20, 0.2, 0.01)): (1040.2, 2277.9, 1656.1, 87.9, 131, 1),
    (2, (20, 0.4, 0.01)): (1196.2, 2447.6, 1796.6, 96.8, 170, 1),
    (2, (20, 0.1, 0.05)): (11.58, 31.53, 11.58, 22.10, 32, 0),
    (2, (20, 0.2, 0.05)): (9.87, 33.55, 9.87, 21.00, 31, 0),
    (2, (20, 0.4, 0.05)): (11.75, 40.70, 11.75, 24.20, 38, 0),
    (2, (30, 0.1, 0.05)): (25.35, 87.48, 25.35, 34.60, 49, 0),
    (2, (30, 0.2, 0.05)): (22.69, 61.17, 22.69, 34.80, 62, 0),
    (2, (30, 0.4, 0.05)): (16.32, 34.49, 16.32, 37.50, 73, 0),
    (2, (60, 0.1, 0.05)): (255.69, 1821.64, 255.69, 59.30, 160, 0),
    (2, (60, 0.2, 0.05)): (162.72, 832.15, 162.72, 57.30, 109, 0),
    (2, (60, 0.4, 0.05)): (1433.96, 4576.05, 1433.96, 232.10, 521, 0),
    (2, (90, 0.1, 0.05)): (451.02, 677.95, 451.02, 77.50, 93, 0),
    (2, (90, 0.2, 0.05)): (898.81, 2073.63, 898.81, 98.00, 114, 0),
    (2, (90, 0.4, 0.05)): (1504.26, 5757.40, 2073.79, 139.30, 207, 1),
    (3, (20, 0.01, "None")): (4064.1, 5571.8, 4691.3, 148.1, 217, 2),
    (3, (20, 0.01, "(4)")): (1389.7, 3514.7, 1389.7, 154.3, 243, 0),
    (3, (20, 0.01, "(4),(5)")): (840.1, 1514.9, 840.1, 135.5, 202, 0),
    (3, (20, 0.05, "None")): (17.57, 36.62, 17.57, 29.20, 40, 0),
    (3, (20, 0.05, "(4)")): (2.77, 6.63, 2.77, 20.10, 34, 0),
    (3, (20, 0.05, "(4),(5)")): (1.68, 6.33, 1.68, 16.80, 28, 0),
    (3, (30, 0.05, "None")): (19.56, 48.46, 19.56, 33.70, 50, 0),
    (3, (30, 0.05, "(4)")): (9.73, 27.10, 9.73, 31.70, 56, 0),
    (3, (30, 0.05, "(4),(5)")): (3.89, 6.79, 3.89, 27.50, 39, 0),
    (3, (60, 0.05, "None")): (264.52, 451.83, 264.52, 66.10, 80, 0),
    (3, (60, 0.05, "(4)")): (108.52, 442.89, 108.52, 60.00, 116, 0),
    (3, (60, 0.05, "(4),(5)")): (39.03, 58.90, 39.03, 69.10, 86, 0),
    (3, (90, 0.05, "None")): (1916.10, 5344.67, 5614.55, 132.10, 161, 7),
    (3, (90, 0.05, "(4)")): (349.05, 1710.05, 349.05, 69.30, 136, 0),
    (3, (90, 0.05, "(4),(5)")): (103.56, 377.89, 103.56, 79.50, 162, 0),
}


def fill(template, **values):
    for key, value in values.items():
        template = template.replace("<<%s>>" % key, str(value))
    if "<<" in template:
        raise ValueError("unfilled placeholder near: " + template[template.index("<<"):][:40])
    return template


def num(value, digits=2):
    return s5.fmt(value, digits)


def big(value):
    return "{:,.0f}".format(value).replace(",", "{,}")


def span(values):
    return big(min(values)) if round(min(values)) == round(max(values)) else "%s--%s" % (big(min(values)),
                                                                                      big(max(values)))


def complete(s, runs):
    return s is not None and s["done"] == runs


# ---------------------------------------------------------------- facts from the data

def collect(out):
    results = s5.load_results(out)
    ok = [r for r in results.values() if r["status"] == "ok"]
    t1 = [r for r in ok if r["table"] == 1]
    t23 = [r for r in ok if r["table"] in (2, 3)]
    s1, s23 = s5.table1_stats(results), s5.table23_stats(results)
    meta = [json.loads(line) for line in (out / s5.METADATA).read_text().splitlines() if line.strip()]
    f = dict(ok=ok, t1=t1, t23=t23, s1=s1, s23=s23, meta=meta[0], failed=len(results) - len(ok),
             started=min(r["started"] for r in ok), finished=max(r["finished"] for r in ok))

    f["t1_limits"] = {a: sum(s1[(a, n, R)]["limit"] for n in s5.T1_N for R in s5.T1_R) for a in s5.ALGORITHMS}
    f["t1_max_solved"] = {a: max(r["elapsed"] for r in t1 if r["alg"] == a and r["elapsed"] <= s5.T1_TIME_LIMIT - 1)
                          for a in s5.ALGORITHMS}
    f["t1_check_fail"] = sum(not r.get("check_ok", False) for r in t1)
    f["t1_threads"] = sorted({r.get("param_threads") for r in t1}, key=str)
    f["t1_max_rel_gap"] = max(v["max_rel_obj_diff"] or 0.0 for v in s1.values())
    f["t1_speedup"] = {a: [s1[("sos2_gurobi", n, R)]["avg_wl"] / s1[(a, n, R)]["avg_wl"]
                           for n in s5.T1_N for R in s5.T1_R] for a in s5.ALGORITHMS[1:]}
    f["t1_bigm3_vs_bigm"] = [s1[("bigm_gurobi_three_constraints", n, R)]["avg_wl"] / s1[("bigm_gurobi", n, R)]["avg_wl"]
                             for n in s5.T1_N for R in s5.T1_R]
    f["t1_sos_nodes_max"] = max(r["grb_nodes"] for r in t1 if r["alg"] == "sos2_gurobi")
    f["t1_bigm_nodes_max"] = {a: max(r["grb_nodes"] for r in t1 if r["alg"] == a) for a in s5.ALGORITHMS[1:]}

    f["t23_limits"] = {(t, a): sum(r["timeL"] or r["runTime"] >= s5.T23_TIME_LIMIT - 1e-6 for r in t23
                                   if r["table"] == t and r["alg"] == a) for t in (2, 3) for a in s5.ALGORITHMS}
    f["t23_done"] = {(t, a): sum(1 for r in t23 if r["table"] == t and r["alg"] == a)
                     for t in (2, 3) for a in s5.ALGORITHMS}
    f["t23_hours"] = {(t, a): sum(r["runTime"] for r in t23 if r["table"] == t and r["alg"] == a) / 3600
                      for t in (2, 3) for a in s5.ALGORITHMS}
    f["sep_share"] = 100 * sum(r["sep_time_total"] for r in t23) / sum(r["runTime"] for r in t23)
    f["sep_calls"] = sum(r["sep_calls"] for r in t23)
    f["sep_ms"] = 1000 * sum(r["sep_time_total"] for r in t23) / f["sep_calls"]
    f["sep_max_shortfall"] = max(r["sep_max_shortfall"] for r in t23)
    f["sep_nonoptimal"] = sum(r["sep_nonoptimal"] for r in t23)
    f["master_threads"] = sorted({r.get("master_threads") for r in t23}, key=str)
    f["sep_threads"] = sorted({t for r in t23 for t in r.get("sep_threads", [])})
    f["no_nodes"] = sorted(r["task_id"] for r in t23 if r.get("sep_nodes_total") is None)
    f["extra_parallel"] = sum((r.get("parallel_runs") or 0) > 3 for r in t23)
    f["max_parallel"] = max([r.get("parallel_runs") or 3 for r in t23] + [6])
    f["extra_from"] = min([r["started"] for r in t23 if (r.get("parallel_runs") or 0) > 3] or ["2026-10-24T14:00:45"])

    spreads, cheap = [], []
    for table, rows in ((2, s5.T2_ROWS), (3, s5.T3_ROWS)):
        for row in rows:
            ss = [s23.get((table, a, row)) for a in s5.ALGORITHMS]
            if all(complete(s, 10) for s in ss):
                vals = [s["avg_wl"] for s in ss]
                (spreads if min(vals) >= SLOW_ROW else cheap).append(max(vals) / min(vals))
    f["slow_rows"], f["cheap_rows"] = len(spreads), len(cheap)
    f["slow_spread_max"] = max(spreads) if spreads else None
    f["cheap_spread_max"] = max(cheap) if cheap else None

    ineq = {}
    for q in s5.INEQS:
        ss = [s23.get((3, a, (20, 0.01, q))) for a in s5.ALGORITHMS]
        if all(complete(s, 10) for s in ss):
            ineq[q] = (statistics.fmean(s["avg_wl"] for s in ss), sum(s["limit"] for s in ss))
    f["ineq"] = ineq

    f["breakdown"] = []
    for table in (2, 3):
        for m in s5.T23_SIZES:
            g = [r for r in t23 if r["table"] == table and r["m"] == m]
            if g:
                run = sum(r["runTime"] for r in g)
                f["breakdown"].append((table, m, len(g), sum(r["iterations"] for r in g) / len(g),
                                       100 * sum(r["masterTime"] for r in g) / run,
                                       100 * sum(r["sep_time_total"] for r in g) / run))

    prof = out / "validation" / "profile_m90.txt"
    f["profile"] = None
    if prof.exists():
        text = prof.read_text()
        cum = lambda pat: float(re.search(r"^\s*\S+\s+\S+\s+\S+\s+([\d.]+)\s+\S+\s+.*" + pat, text, re.M).group(1))
        total = cum(r"\(solve_instance\)")
        f["profile"] = dict(iterations=int(re.search(r"^iterations (\d+)", text, re.M).group(1)), total=total,
                            deepcopy=100 * cum(r"copy\.py:\d+\(deepcopy\)") / total,
                            set_instance=100 * cum(r"\(_set_instance\)") / total,
                            gurobi=100 * cum(r"\(_apply_solver\)") / total)

    rep = out / "validation" / "repeat_runs.json"
    f["repeat"] = json.loads(rep.read_text()) if rep.exists() else None
    eta = out / "validation" / "eta_check.json"
    f["eta"] = json.loads(eta.read_text()) if eta.exists() else None
    mc = out / "validation" / "model_check.json"
    f["models"] = json.loads(mc.read_text()) if mc.exists() else None
    f["paired"] = paired_stats(t23)
    f["alg1_hours"] = {a: f["t23_hours"][(2, a)] + f["t23_hours"][(3, a)] for a in s5.ALGORITHMS}
    f["alg1_limits"] = {a: f["t23_limits"][(2, a)] + f["t23_limits"][(3, a)] for a in s5.ALGORITHMS}
    diffs = [(10 * (s23[(t, s5.ALGORITHMS[0], row)]["avg_wl"] - s23[(t, s5.ALGORITHMS[1], row)]["avg_wl"]), t, row)
             for t, rows in ((2, s5.T2_ROWS), (3, s5.T3_ROWS)) for row in rows
             if all(complete(s23.get((t, a, row)), 10) for a in s5.ALGORITHMS)]
    f["top_diff"] = max(diffs) if diffs else None
    f["m90_t2_diff_h"] = sum(d for d, t, row in diffs if t == 2 and row[0] == 90) / 3600
    f["total_diff_h"] = sum(d for d, _, _ in diffs) / 3600
    collect_paper(out, f)
    return f


def collect_paper(out, f):
    """Facts for the comparison with the published Tables 1-3."""
    val = out / "validation"
    lim = s5.T1_TIME_LIMIT - 1
    f["script"] = {}
    for n in s5.T1_N:
        for R in s5.T1_R:
            t = np.loadtxt(val / "paper_script_table1" / ("times_%d_%d.csv" % (n, R)), delimiter=",", ndmin=2)
            f["script"][(n, R)] = dict(avg_wl=t[:, 0].mean(), limit=int((t[:, 0] > lim).sum()), dp=t[:, 1].mean(),
                                       odp=t[:, 2].mean(), sos=t[:, 0])
    keys = [(n, R) for n in s5.T1_N for R in s5.T1_R]
    s1 = f["s1"]
    f["t1_paper_limits"] = sum(PAPER_T1[k][0][3] for k in keys)
    f["t1_script_limits"] = sum(f["script"][k]["limit"] for k in keys)
    f["t1_same_limit_rows"] = sum(f["script"][k]["limit"] == PAPER_T1[k][0][3] for k in keys)
    f["t1_script_dev"] = max(abs(f["script"][k]["avg_wl"] / PAPER_T1[k][0][2] - 1) for k in keys)
    f["t1_script_dp_dev"] = max(abs(f["script"][k]["dp"] / PAPER_T1[k][1][0] - 1) for k in keys)
    f["t1_bigm_below_dp"] = sum(s1[("bigm_gurobi", n, R)]["avg_wl"] < min(PAPER_T1[(n, R)][1][0],
                                                                         f["script"][(n, R)]["dp"]) for n, R in keys)

    # Instance by instance: (F1) with Threads=1 against the paper's script (default threads).
    f1 = {(r["n"], r["R"], r["i"]): r["elapsed"] for r in f["t1"] if r["alg"] == "sos2_gurobi"}
    script_lim = {(n, R, i + 1) for n, R in keys for i, t in enumerate(f["script"][(n, R)]["sos"]) if t > lim}
    f1_lim = {k for k, t in f1.items() if t > lim}
    f["t1_lim_subset"] = script_lim <= f1_lim
    ratios = {}
    for n, R in keys:
        both = [(f1[(n, R, i + 1)], t) for i, t in enumerate(f["script"][(n, R)]["sos"])
                if t <= lim and f1[(n, R, i + 1)] <= lim]
        ratios[(n, R)] = statistics.median(a / max(b, 1e-3) for a, b in both)
    f["t1_ratio_min"], f["t1_ratio_max"] = min(ratios.values()), max(ratios.values())

    threads = json.loads((val / "table1_threads_check.json").read_text())
    for row in threads:
        exp = next(r for r in f["t1"] if r["alg"] == "sos2_gurobi" and (r["n"], r["R"], r["i"]) == (row["n"], row["R"], row["i"]))
        row["experiment_elapsed"], row["experiment_nodes"] = exp["elapsed"], exp["grb_nodes"]
        row["script_elapsed"] = f["script"][(row["n"], row["R"])]["sos"][row["i"] - 1]
    f["threads"] = threads

    # Algorithm 1 with the Omega-DP: the current code and the authors' version.
    f["dp_runs"] = {}
    for label, name in (("current", "paper_config_runs.json"),
                        ("authors", "paper_config_runs_authors_%s.json" % AUTHORS_COMMIT)):
        runs = json.loads((val / name).read_text())
        for r in runs:
            r["under"] = r["exact_eta"] - r["theta"] > EPS
        f["dp_runs"][label] = runs
    f["dp_under"] = {k: sum(r["under"] for r in v) for k, v in f["dp_runs"].items()}
    f["dp_under_max"] = {k: max(r["exact_eta"] - r["theta"] for r in v) for k, v in f["dp_runs"].items()}
    f["dp_n"] = {k: len(v) for k, v in f["dp_runs"].items()}


def dp_row_key(r):
    return (2, (r["m"], r["tau0"], r["tau1"])) if r["table"] == 2 else (3, (r["m"], r["tau1"], r["ineq"]))


def sign_test(k, n):
    """Two-sided exact sign test: P(|X - n/2| >= |k - n/2|) for X ~ Bin(n, 1/2)."""
    if n == 0:
        return 1.0
    d = abs(k - n / 2)
    return min(1.0, sum(math.comb(n, i) for i in range(n + 1) if abs(i - n / 2) >= d - 1e-12) / 2 ** n)


def paired_stats(t23):
    runs = {}
    for r in t23:
        runs.setdefault((r["table"], r["m"], r["tau0"], r["tau1"], r["ineq"], r["inst"]), {})[r["alg"]] = r
    pairs = [v for v in runs.values() if len(v) == len(s5.ALGORITHMS)]
    out = []
    for a, b in ((0, 1), (0, 2), (1, 2)):
        A, B = s5.ALGORITHMS[a], s5.ALGORITHMS[b]
        more = sum(p[A]["iterations"] > p[B]["iterations"] for p in pairs)
        fewer = sum(p[A]["iterations"] < p[B]["iterations"] for p in pairs)
        slower = sum(p[A]["runTime"] > p[B]["runTime"] for p in pairs)
        ratios = [p[A]["runTime"] / p[B]["runTime"] for p in pairs]
        out.append(dict(a=a + 1, b=b + 1, n=len(pairs), more=more, fewer=fewer, equal=len(pairs) - more - fewer,
                        p_it=sign_test(more, more + fewer), slower=slower, p_time=sign_test(slower, len(pairs)),
                        median=statistics.median(ratios) if ratios else None,
                        geomean=math.exp(statistics.fmean(math.log(x) for x in ratios)) if ratios else None))
    return out


# ---------------------------------------------------------------- tables

def compare_table23(table, s23):
    rows = s5.T2_ROWS if table == 2 else s5.T3_ROWS
    head = r"$m$ & $\tau_0$ & $\tau_1$" if table == 2 else r"$m$ & $\tau_1$ & Ineq."
    groups = ["Paper ($\\Omega$-DP)"] + [SHORT[a] for a in s5.ALGORITHMS]
    lines = [r"\begin{table}[htbp]", r"\centering",
             r"\caption{Algorithm~1 with the three separation formulations side by side, and the published values of "
             r"Table~%d of the paper, which uses the $\Omega$-DP as separation (%s): Avg w/lim in seconds, average "
             r"number of iterations, and number of runs stopped by the time limit (out of 10).}"
             % (table, "$a_{\\max}=20$" if table == 2 else "$a_{\\max}=100$, $\\tau_0=0.2$"),
             r"\label{tab:compare%d}" % table, r"\resizebox{\textwidth}{!}{%",
             r"\begin{tabular}{lll rrr rrr rrr rrr}", r"\toprule",
             head + " & " + " & ".join(r"\multicolumn{3}{c}{%s}" % g for g in groups) + r" \\",
             r"\cmidrule(lr){4-6} \cmidrule(lr){7-9} \cmidrule(lr){10-12} \cmidrule(lr){13-15}",
             " & & & " + " & ".join(["Avg w/lim & It. & Lim."] * 4) + r" \\", r"\midrule"]
    for k, row in enumerate(rows):
        if k and k % 3 == 0:
            lines.append(r"\midrule")
        lead = r"\multirow{3}{*}{%d}" % row[0] if k % 3 == 0 else ""
        paper = PAPER_T23[(table, row)]
        cells = [num(paper[2]), num(paper[3], 1), str(paper[5])]
        for a in s5.ALGORITHMS:
            s = s23.get((table, a, row))
            cells += [num(s["avg_wl"]), num(s["it_avg"], 1), str(s["limit"])] if complete(s, 10) else ["--"] * 3
        lines.append("%s & %s & %s & %s \\\\" % (lead, row[1], row[2], " & ".join(cells)))
    return lines + [r"\bottomrule", r"\end{tabular}%", r"}", r"\end{table}"]


def paper_table1(f):
    lines = [r"\begin{table}[htbp]", r"\centering", r"\small", r"\setlength{\tabcolsep}{4pt}",
             r"\caption{Table~1: published values against two runs on this machine. SOS, paper: SOS column of the "
             r"paper. SOS, script: the unmodified script \texttt{sos2.py} of the paper (Gurobi's default number of "
             r"threads, one run at a time). (F1): this study (\texttt{Threads=1}). DP: Algorithm~2 of the paper, "
             r"from the paper and from the same script run. (F2): this study (\texttt{Threads=1}). Avg w/l and Avg in "
             r"seconds; Lim.: runs at the 1800~s limit (out of 30).}",
             r"\label{tab:paper1}", r"\begin{tabular}{ll rr rr rr rr r}", r"\toprule",
             r"$n$ & $R$ & \multicolumn{2}{c}{SOS, paper} & \multicolumn{2}{c}{SOS, script} & "
             r"\multicolumn{2}{c}{(F1)} & \multicolumn{2}{c}{DP Avg} & (F2) \\",
             r"\cmidrule(lr){3-4} \cmidrule(lr){5-6} \cmidrule(lr){7-8} \cmidrule(lr){9-10}",
             r" & & Avg w/l & Lim. & Avg w/l & Lim. & Avg w/l & Lim. & paper & script & Avg w/l \\", r"\midrule"]
    for k, (n, R) in enumerate((n, R) for n in s5.T1_N for R in s5.T1_R):
        if k and k % 3 == 0:
            lines.append(r"\midrule")
        sos, dp, _ = PAPER_T1[(n, R)]
        sc, f1, f2 = f["script"][(n, R)], f["s1"][("sos2_gurobi", n, R)], f["s1"][("bigm_gurobi", n, R)]
        lead = r"\multirow{3}{*}{%d}" % n if k % 3 == 0 else ""
        lines.append(r"%s & $10^{%d}$ & %s & %d & %s & %d & %s & %d & %s & %s & %s \\" % (
            lead, round(math.log10(R)), num(sos[2]), sos[3], num(sc["avg_wl"]), sc["limit"], num(f1["avg_wl"]),
            f1["limit"], num(dp[0]), num(sc["dp"]), num(f2["avg_wl"])))
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{2}{l}{Total Lim.} & & %d & & %d & & %d & & & \\" % (
        f["t1_paper_limits"], f["t1_script_limits"], f["t1_limits"]["sos2_gurobi"]))
    return lines + [r"\bottomrule", r"\end{tabular}", r"\end{table}"]


def dp_table(f):
    groups = {}
    for label, runs in f["dp_runs"].items():
        for r in runs:
            groups.setdefault(dp_row_key(r), {}).setdefault(label, []).append(r)
    lines = [r"\begin{table}[htbp]", r"\centering",
             r"\caption{Algorithm~1 with the $\Omega$-DP of the repository as separation, as in the paper, on the 12 "
             r"rows of Tables~2 and~3 with $m\le30$ and $\tau_1=0.05$ (10 runs per row and code version). "
             r"\texttt{%s}: the authors' last version of the code; current: the version used for this study. "
             r"Avg w/lim in seconds; It.: average number of iterations; Under: runs that stopped with "
             r"$\theta^*<\eta^*-\varepsilon$, where $\eta^*$ is the exact worst-case overtime cost of the final "
             r"assignment. Last columns: average number of iterations of (F1)--(F3) (Tables~\ref{tab:compare2} "
             r"and~\ref{tab:compare3}).}" % AUTHORS_COMMIT,
             r"\label{tab:paper23}", r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{lll rr rrr rrr rrr}",
             r"\toprule",
             r"Table & $m$ & Setting & \multicolumn{2}{c}{Paper} & \multicolumn{3}{c}{\texttt{%s}} & "
             r"\multicolumn{3}{c}{current} & \multicolumn{3}{c}{It.} \\" % AUTHORS_COMMIT,
             r"\cmidrule(lr){4-5} \cmidrule(lr){6-8} \cmidrule(lr){9-11} \cmidrule(lr){12-14}",
             r" & & & Avg w/lim & It. & Avg w/lim & It. & Under & Avg w/lim & It. & Under & (F1) & (F2) & (F3) \\",
             r"\midrule"]
    order = [(2, row) for row in s5.T2_ROWS] + [(3, row) for row in s5.T3_ROWS]
    keys = [k for k in order if k in groups]
    for k, key in enumerate(keys):
        table, row = key
        if k and (k % 3 == 0):
            lines.append(r"\midrule")
        setting = (r"$\tau_0=%s$" % row[1]) if table == 2 else row[2]
        paper = PAPER_T23[key]
        cells = [num(paper[2]), num(paper[3], 1)]
        for label in ("authors", "current"):
            runs = groups[key].get(label, [])
            cells += ([num(statistics.fmean(r["runTime"] for r in runs)),
                       num(statistics.fmean(r["iterations"] for r in runs), 1), str(sum(r["under"] for r in runs))]
                      if len(runs) == 10 else ["--"] * 3)
        cells += [num(f["s23"][(table, a, row)]["it_avg"], 1) for a in s5.ALGORITHMS]
        lead = ("%d & %d" % (table, row[0])) if k % 3 == 0 else " & "
        lines.append("%s & %s & %s \\\\" % (lead, setting, " & ".join(cells)))
    return lines + [r"\bottomrule", r"\end{tabular}%", r"}", r"\end{table}"]


def breakdown_table(f):
    lines = [r"\begin{table}[htbp]", r"\centering", r"\small",
             r"\caption{Where the running time of Algorithm~1 goes, over all finished runs of the three formulations. "
             r"Master: Gurobi solve calls of the master problem; separation: calls of the tested 2PCK formulation; "
             r"other: model updates and bookkeeping in \texttt{rebpp.solve\_instance}.}",
             r"\label{tab:breakdown}", r"\begin{tabular}{ll rr rrr}", r"\toprule",
             r"Table & $m$ & Runs & Avg it. & Master (\%) & Separation (\%) & Other (\%) \\", r"\midrule"]
    for table, m, runs, it, master, sep in f["breakdown"]:
        lines.append(r"%d & %d & %d & %.0f & %.1f & %.2f & %.1f \\" % (table, m, runs, it, master, sep,
                                                                      100 - master - sep))
    return lines + [r"\bottomrule", r"\end{tabular}", r"\end{table}"]


def paired_table(f):
    lines = [r"\begin{table}[htbp]", r"\centering", r"\small",
             r"\caption{Paired comparison of the formulations over the %d instances of Tables~2 and~3 (each instance "
             r"solved with both formulations). Iterations: number of instances where A needs more / fewer / the "
             r"same number of iterations than B, and the sign test $p$. Time: number of instances where A is slower "
             r"than B, the sign test $p$, and the median and geometric mean of $t^A/t^B$.}" % f["paired"][0]["n"],
             r"\label{tab:paired}", r"\begin{tabular}{l rrrr rrrr}", r"\toprule",
             r" & \multicolumn{4}{c}{Iterations} & \multicolumn{4}{c}{Time} \\",
             r"\cmidrule(lr){2-5} \cmidrule(lr){6-9}",
             r"A vs B & More & Fewer & Equal & $p$ & Slower & $p$ & Median & Geo.\ mean \\", r"\midrule"]
    for c in f["paired"]:
        lines.append(r"(F%d) vs (F%d) & %d & %d & %d & %.2f & %d & %.2f & %.2f & %.2f \\" % (
            c["a"], c["b"], c["more"], c["fewer"], c["equal"], c["p_it"], c["slower"], c["p_time"], c["median"],
            c["geomean"]))
    return lines + [r"\bottomrule", r"\end{tabular}", r"\end{table}"]


def budget_table(f):
    lines = [r"\begin{table}[htbp]", r"\centering",
             r"\caption{Total measured running time in hours (sum over the finished runs) and number of runs stopped "
             r"by the time limit.}",
             r"\label{tab:budget}", r"\begin{tabular}{l rr rr rr}", r"\toprule",
             r" & \multicolumn{2}{c}{Table 1} & \multicolumn{2}{c}{Table 2} & \multicolumn{2}{c}{Table 3} \\",
             r"\cmidrule(lr){2-3} \cmidrule(lr){4-5} \cmidrule(lr){6-7}",
             r"Formulation & Hours & Limit & Hours & Limit & Hours & Limit \\", r"\midrule"]
    for a in s5.ALGORITHMS:
        lines.append(r"%s & %.2f & %d & %.1f & %d & %.1f & %d \\" % (
            ALG_TEX[a], sum(r["elapsed"] for r in f["t1"] if r["alg"] == a) / 3600, f["t1_limits"][a],
            f["t23_hours"][(2, a)], f["t23_limits"][(2, a)], f["t23_hours"][(3, a)], f["t23_limits"][(3, a)]))
    return lines + [r"\bottomrule", r"\end{tabular}", r"\end{table}"]


# ---------------------------------------------------------------- text
# ---------------------------------------------------------------- text

PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=1in]{geometry}
\usepackage{booktabs}
\usepackage{multirow}
\usepackage{amsmath}
\usepackage{amssymb}
\usepackage{amsthm}
\usepackage{graphicx}
\usepackage{caption}
\usepackage[section]{placeins}
\usepackage{underscore}
\usepackage{xurl}
\usepackage[hidelinks]{hyperref}

\theoremstyle{plain}
\newtheorem{lemma}{Lemma}[section]
\newtheorem{proposition}[lemma]{Proposition}
\theoremstyle{definition}
\newtheorem{definition}[lemma]{Definition}
\newtheorem{remark}[lemma]{Remark}

\title{Three Gurobi Formulations of the Two-Piece Convex Knapsack Separation Problem:\\
A Re-run of the Computational Study of Goldberg, Poss and Marmor (2026)}
\author{Daniel Rokach}
\date{<<DATE>>}

\begin{document}
\maketitle
"""

ABSTRACT = r"""
\begin{abstract}
We re-run the computational study of Section~5 of Goldberg, Poss and Marmor~\cite{GPM2026} with three
mixed-integer formulations of the two-piece convex knapsack problem (2PCK), all solved by Gurobi: the SOS2
formulation~(16) of the paper and two big-M formulations developed in this project. We state the formulations
precisely and prove that all three are exact. Table~1 compares the formulations on the paper's 270 random 2PCK
instances; Tables~2 and~3 use each of them as the separation oracle of Algorithm~1 for robust extensible bin packing
(REBP) on the instances of Song et al.~\cite{SKL2018}. On the 2PCK instances both big-M formulations solve every
instance in at most <<BIGM_MAX>>~s, whereas the SOS2 formulation reaches the 1800~s limit on <<SOS_LIMITS>> of the 270
instances. Inside Algorithm~1, however, the separation problems are small (12 functions) and take only
<<SEP_SHARE>>\% of the running time; the running time is determined by the master problem. The formulation affects it
only through which of several optimal scenarios it returns: run by run, (F1) is not significantly slower than (F2)
or (F3) (exact sign test, <<P_TEXT>>), although summed over all <<NPAIRS>> instances it took <<H1>>~h against
<<H2>>~h and <<H3>>~h. A comparison with the published tables shows that the paper's SOS times in Table~1 were measured
with Gurobi's default number of threads rather than with one thread, and that the published Tables~2 and~3 are not
reproduced by the repository's code, whose last version by the authors lets Algorithm~1 stop early.
<<STATUS>>
\end{abstract}
"""

INTRO = r"""
\section{Introduction}
Goldberg, Poss and Marmor~\cite{GPM2026} study robust extensible bin packing (REBP): items with uncertain durations are
assigned to bins (shifts) of nominal capacity $V$, a bin may be filled beyond $V$ at a cost per unit of overtime, and
the deviations of the durations are chosen adversarially from a budgeted uncertainty set. They solve REBP by
row-and-column generation (Algorithm~1). For an integral assignment, the separation problem of Algorithm~1 is a
two-piece convex knapsack problem (2PCK), which the paper solves by dynamic programming and, for comparison, by an
SOS2 formulation in Gurobi.

This report asks whether a better mixed-integer formulation of the 2PCK changes this picture. We compare three
formulations, all solved by Gurobi: the SOS2 formulation~(16) of the paper (implemented as \texttt{sos2\_gurobi}),
a big-M formulation (\texttt{bigm\_gurobi}), and the big-M formulation with three additional constraint families
(\texttt{bigm\_gurobi\_three\_constraints}). We re-run the experimental design of Section~5 of the paper with each
formulation: the 2PCK on its own (Table~1) and Algorithm~1 with the formulation as separation oracle (Tables~2
and~3).

Section~\ref{sec:notation} fixes the notation. Section~\ref{sec:problem} recalls REBP and Algorithm~1,
Section~\ref{sec:separation} derives the 2PCK solved in every iteration, and Section~\ref{sec:formulations} states the
three formulations and proves that they are exact. Section~\ref{sec:setup} describes the experiments,
Section~\ref{sec:validation} the checks of the implementation and of the results, and Section~\ref{sec:results} the
results. Section~\ref{sec:paper} compares them with the published tables and with reference runs of the paper's code,
and Section~\ref{sec:issues} lists all deviations from the paper and the problems found.
"""

NOTATION = r"""
\section{Notation and conventions}\label{sec:notation}
\begin{itemize}
  \item $\mathbb{N}=\{1,2,\dots\}$, $\mathbb{Z}_+=\{0,1,2,\dots\}$, $\mathbb{R}_+=[0,\infty)$, and $[k]=\{1,\dots,k\}$
        for $k\in\mathbb{N}$.
  \item $(t)_+=\max\{t,0\}$ for $t\in\mathbb{R}$; $\lceil t\rceil$ and $\lfloor t\rfloor$ round up and down to an
        integer; $|S|$ is the number of elements of a finite set $S$.
  \item Indices: $i\in[m]$ always denotes an item and $j\in[n]$ a bin. In the separation problem every bin $j$
        gives one function, so $j$ also indexes the functions (items) of the 2PCK.
  \item Variables are local to the model in which they are defined. In particular, the binaries $z_j$ of the big-M
        formulations (one index) are unrelated to the assignment variables $z_{ij}$ of the master problem (two
        indices).
  \item \emph{Relative gap} of a mixed-integer program, as defined by Gurobi: if $z^{\mathrm{inc}}$ is the objective
        value of the best feasible solution found and $z^{\mathrm{bd}}$ the best proven bound, the gap is
        $|z^{\mathrm{bd}}-z^{\mathrm{inc}}|/|z^{\mathrm{inc}}|$. ``Solving to relative gap $\tau$'' means that Gurobi
        stops as soon as the gap is at most $\tau$ (parameter \texttt{MIPGap}).
  \item References to the paper~\cite{GPM2026} use its own numbers, e.g.\ Proposition~1, Observation~1,
        Algorithm~1, equation~(16) and Tables~1--3. Results of this report are numbered by section, e.g.\
        Lemma~\ref{lem:reduction}, so they cannot be confused with those of the paper. The version of the paper used is
        the manuscript dated August 10, 2026.
  \item Table~\ref{tab:notation} relates the notation of this report to the notation of the paper, to the notation in
        which the big-M formulations were specified in this project, and to the names in the code.
\end{itemize}

\begin{table}[htbp]
\centering
\footnotesize
\setlength{\tabcolsep}{4pt}
\caption{Notation of this report, of the paper (as far as it is used here), of the specification of the big-M
formulations in this project, and of the code. ``--'' means that the symbol does not occur there.}
\label{tab:notation}
\begin{tabular}{llll}
\toprule
This report & Paper & Big-M specification & Code \\
\midrule
item $i\in[m]$; bin $j\in[n]$ & $i$; $j$ & -- & \texttt{i}; \texttt{j} \\
$\bar a_i$, $\hat a_i$, $V$, $\Omega$, $c_j$ & same & -- & \texttt{a\_bar}, \texttt{a\_hat}, \texttt{V}, \texttt{Omega}, \texttt{c} \\
$y_j$, $z_{ij}$, $\theta$, $\alpha_j(a)$ & same & -- & \texttt{y}, \texttt{z}, \texttt{theta}, \texttt{alpha} (master) \\
$U_\Omega$, $\widetilde U_\Omega$, $B_j$, $\eta^*$ & same & -- & -- \\
$\tau_0$, $\tau_1$ & same & -- & \texttt{TAU0}, \texttt{TAU1} \\
2PCK function $j\in[n]$ & $j$ & $i$ & row \texttt{j} of \texttt{p}, \texttt{b} \\
$\gamma_j$, $\beta_j$, $u_j$, $p_j(x)=(\gamma_j+\beta_jx)_+$ & (2PCK), (3) & $\beta_i$, $u_i$ & \texttt{slope}, \texttt{b[j,2]} \\
kink $b_j$ & $x_{j2}$; $\bar x_j$ (5.1) & $b_i$ & \texttt{b[j,1]}, \texttt{brk} \\
$\bar p_j=p_j(u_j)$ & $\bar p_j\equiv p_j(u_j)$ & -- & \texttt{p[j,2]} \\
$\kappa_j=(\gamma_j)_+$ & -- & -- & \texttt{constant} \\
$P^*$ & $P^*$ & -- & \texttt{objVal} \\
$x_{jk}$, $t_{jk}$ ($k=1,2,3$) & same, in (16) & -- & \texttt{b[j,k-1]}, \texttt{t[j,k-1]} \\
$x_j$, $\hat x_j$, $z_j$ & -- & $x_i$, $\hat x_i$, $z_i$ & \texttt{x}, \texttt{xh}, \texttt{z} \\
$M_j=b_j$, $\widehat M_j=u_j-b_j$ & -- & $M_i=b_i$, $\widehat M_i=u_i-b_i$ & \texttt{M}, \texttt{M\_hat} \\
$\pi_j$, $\sigma_j$ & -- & $\pi_i$, $y_i$ & \texttt{pi}, \texttt{y} \\
\bottomrule
\end{tabular}
\end{table}
"""

PROBLEM = r"""
\section{Robust extensible bin packing and Algorithm 1}\label{sec:problem}
\begin{definition}[REBP instance]
An instance consists of $m\in\mathbb{N}$ items with nominal durations $\bar a\in\mathbb{Z}_+^m$ and maximal deviations
$\hat a\in\mathbb{Z}_+^m$, $n\in\mathbb{N}$ bins of capacity $V\in\mathbb{N}$ with overtime costs $c\in(0,\infty)^n$
per unit, and a budget $\Omega\in\mathbb{Z}_+$. The uncertainty set is
\begin{equation*}
  U_\Omega=\Bigl\{a\in\mathbb{R}^m:\ 0\le a_i\le\hat a_i\ \ (i\in[m]),\ \ \sum_{i=1}^m a_i\le\Omega\Bigr\}.
\end{equation*}
\end{definition}

\noindent An \emph{assignment} is a pair $(y,z)$ with $y\in\{0,1\}^n$ ($y_j=1$ if bin $j$ is open) and
$z\in\{0,1\}^{m\times n}$ ($z_{ij}=1$ if item $i$ is in bin $j$) such that
\begin{equation*}
  \sum_{j=1}^n z_{ij}=1\quad(i\in[m]),\qquad z_{ij}\le y_j\quad(i\in[m],\ j\in[n]).
\end{equation*}
Let $X$ be the set of assignments. The overtime cost of $(y,z)\in X$ in scenario $a\in U_\Omega$ is
\begin{equation*}
  g(y,z;a)=\sum_{j=1}^n c_j\Bigl(\sum_{i=1}^m(\bar a_i+a_i)z_{ij}-Vy_j\Bigr)_+ ,
\end{equation*}
and REBP is the problem
\begin{equation*}
  \min_{(y,z)\in X}\ \Bigl\{\sum_{j=1}^n y_j+\max_{a\in U_\Omega} g(y,z;a)\Bigr\}.
\end{equation*}

\paragraph{Master problem.} For a finite set $\widetilde U_\Omega\subset U_\Omega$ of scenarios, the master problem
$\mathrm{MP}(\widetilde U_\Omega)$ (formulation~(1) of the paper) is
\begin{align*}
  \min\ & \sum_{j=1}^n y_j+\theta \\
  \text{s.t. } & (y,z)\in X,\qquad \theta\in\mathbb{R}_+,\qquad \alpha_j(a)\in\mathbb{R}_+\ \ (j\in[n],\ a\in\widetilde U_\Omega),\\
  & \sum_{i=1}^m(\bar a_i+a_i)z_{ij}\le Vy_j+\alpha_j(a) \qquad (j\in[n],\ a\in\widetilde U_\Omega), \\
  & \sum_{j=1}^n c_j\alpha_j(a)\le\theta \qquad (a\in\widetilde U_\Omega).
\end{align*}
For a fixed $(y,z)\in X$ the smallest feasible $\theta$ is $\max_{a\in\widetilde U_\Omega}g(y,z;a)$, so
$\mathrm{MP}(\widetilde U_\Omega)$ is REBP with $U_\Omega$ replaced by $\widetilde U_\Omega$.

\paragraph{Valid inequalities.} If $c_1=\dots=c_n=c$, the paper adds
\begin{alignat*}{2}
  &\text{(4)}\qquad && y_j\ge y_{j+1}\qquad (j\in[n-1]),\\
  &\text{(5)}\qquad && (1-y_{j+1})\,c\Bigl(\sum_{i=1}^m\bar a_i+\Omega-jV\Bigr)\le\theta
                       \qquad \Bigl(j\in[n-1],\ \sum_{i=1}^m\bar a_i+\Omega-jV>0\Bigr).
\end{alignat*}

\paragraph{Algorithm~1} (as implemented in \texttt{rebpp.solve\_instance}). Parameters: gaps $\tau_0>\tau_1>0$, the
tolerance $\varepsilon=10^{-3}$ and a time limit $T$.
\begin{enumerate}
  \item Set $\widetilde U_\Omega=\{0\}$, $\tau=\tau_0$ and $s=0$.
  \item Solve $\mathrm{MP}(\widetilde U_\Omega)$ with Gurobi to relative gap $\tau$, giving Gurobi the assignment of the
        previous iteration as a hint (\texttt{VarHintVal}); let $(y^*,z^*,\theta^*)$ be the returned solution.
  \item Solve the separation problem: compute $\eta^*=\max_{a\in U_\Omega}g(y^*,z^*;a)$ and a maximiser $a^*$
        (Section~\ref{sec:separation}).
  \item If $\eta^*\le\theta^*+\varepsilon$ and $\tau=\tau_1$, stop. If $\eta^*\le\theta^*+\varepsilon$ and
        $\tau=\tau_0$, set $\tau=\tau_1$.
  \item Set $\widetilde U_\Omega=\widetilde U_\Omega\cup\{a^*\}$ and $s=s+1$, and go to step~2.
\end{enumerate}
The algorithm also stops when the time limit $T$ is reached. The number of \emph{iterations} of a run is the final
value of $s$, the number of scenarios added.

\noindent The code differs from Algorithm~1 as printed in the paper in two details, which both versions of the
code (the authors' last commit \texttt{48d3cea} and the current one) share: the test $\eta^*>\theta^*$ of line~6 is
$\eta^*>\theta^*+\varepsilon$, and in the iteration in which $\tau$ is switched from $\tau_0$ to $\tau_1$ the
scenario $a^*$ is still added to $\widetilde U_\Omega$ (step~5). Such a scenario is not violated by more than
$\varepsilon$, so it only enlarges the master problem; it is counted in $s$.
"""

SEPARATION = r"""
\section{The separation problem}\label{sec:separation}
\begin{definition}[2PCK]\label{def:2pck}
As in the paper, an instance of the two-piece convex knapsack problem (2PCK) consists of $n\in\mathbb{N}$,
$\Omega\in\mathbb{R}_+$ and, for every $j\in[n]$, numbers $\gamma_j\le0$, $\beta_j>0$ and $u_j\ge0$. Its profit
functions and optimal value are
\begin{gather}
  p_j(x)=(\gamma_j+\beta_jx)_+\qquad(x\in[0,u_j],\ j\in[n]),\notag\\
  P^*=\max\Bigl\{\sum_{j=1}^n p_j(x_j):\ \sum_{j=1}^n x_j\le\Omega,\ \ 0\le x_j\le u_j\ \ (j\in[n])\Bigr\}.
  \label{eq:2pck}
\end{gather}
We call
\begin{equation*}
  b_j=\min\Bigl\{-\frac{\gamma_j}{\beta_j},\,u_j\Bigr\}\qquad(j\in[n])
\end{equation*}
the \emph{kink}, $u_j$ the \emph{upper limit} and $\beta_j$ the \emph{slope} of function $j$, and set, as in the
paper, $\bar p_j=p_j(u_j)$, and $J=\{j\in[n]:\ \bar p_j>0\}$.
\end{definition}

\noindent The paper assumes $\gamma_j\le0$ ``without loss of generality'' because positive values ``can be treated
as constants''; Lemma~\ref{lem:reduction} makes this explicit. The feasible set of~\eqref{eq:2pck} is non-empty and
compact and the objective is continuous, so $P^*$ is attained. The kink is the breakpoint $x_{j2}$ of the paper's
formulation~(16), and $\bar x_j$ in its Section~5.1. For $x\in[0,u_j]$,
\begin{equation}\label{eq:kink}
  p_j(x)=\beta_j\,(x-b_j)_+,\qquad\text{hence}\qquad \bar p_j=\beta_j(u_j-b_j)\quad\text{and}\quad
  J=\{j:\ u_j>b_j\}:
\end{equation}
if $-\gamma_j/\beta_j\le u_j$, then $b_j=-\gamma_j/\beta_j$ and $\gamma_j+\beta_jx=\beta_j(x-b_j)$; otherwise
$b_j=u_j$ and both sides of~\eqref{eq:kink} vanish on $[0,u_j]$. So $p_j$ is $0$ on $[0,b_j]$ and increases with
slope $\beta_j$ on $[b_j,u_j]$. The code stores function $j$ by its breakpoints $(0,b_j,u_j)$ and the values
$(0,0,\bar p_j)$ of $p_j$ at these breakpoints.

\begin{lemma}[Separation is a 2PCK; Observation~1 of the paper]\label{lem:reduction}
Let $(y^*,z^*)\in X$ and, for $j\in[n]$, let $B_j=\{i\in[m]:z^*_{ij}=1\}$ and, as in~(3) of the paper,
\begin{equation*}
  \bar A_j=\sum_{i\in B_j}\bar a_i,\qquad \gamma_j=c_j(\bar A_j-V),\qquad \beta_j=c_j,\qquad
  u_j=\sum_{i\in B_j}\hat a_i .
\end{equation*}
Then $\eta^*$, the optimal value of (SEP) in Proposition~1 of the paper, is
\begin{equation}\label{eq:sep2pck}
  \eta^*=\max_{a\in U_\Omega}g(y^*,z^*;a)=\max\Bigl\{\sum_{j=1}^n(\gamma_j+\beta_jx_j)_+:\
  \sum_{j=1}^nx_j\le\Omega,\ \ 0\le x_j\le u_j\ (j\in[n])\Bigr\}.
\end{equation}
Moreover, with $\kappa_j=(\gamma_j)_+$ and $\gamma'_j=\min\{\gamma_j,0\}$, we have $\eta^*=\sum_{j=1}^n\kappa_j+P^*$,
where $P^*$ is the optimal value of the 2PCK instance $(n,\Omega,\gamma',\beta,u)$, whose kinks are
$b_j=\min\{(V-\bar A_j)_+,\,u_j\}$.
\end{lemma}
\begin{proof}
\emph{Step 0.} For an open bin ($y^*_j=1$), $c_j\bigl(\sum_i(\bar a_i+a_i)z^*_{ij}-Vy^*_j\bigr)_+=
(\gamma_j+\beta_j\sum_{i\in B_j}a_i)_+$. For a closed bin, $B_j=\emptyset$ because $z^*_{ij}\le y^*_j$, so its term
in $g$ is $0$, and $\bar A_j=u_j=0$, so $(\gamma_j+\beta_j\cdot0)_+=(-c_jV)_+=0$ as well. Hence
$g(y^*,z^*;a)=\sum_j(\gamma_j+\beta_j\sum_{i\in B_j}a_i)_+$ for every $a\in U_\Omega$.

\emph{Step 1.} For $a\in U_\Omega$ let $x_j=\sum_{i\in B_j}a_i$. Then $0\le x_j\le u_j$ and, because every item lies
in exactly one set $B_j$, $\sum_jx_j=\sum_ia_i\le\Omega$. Conversely, let $x$ satisfy $\sum_jx_j\le\Omega$ and
$0\le x_j\le u_j$. For every $j$, list $B_j=\{i_1,\dots,i_r\}$ and set
$a_{i_k}=\min\{\hat a_{i_k},\,x_j-\sum_{l<k}a_{i_l}\}$ for $k=1,\dots,r$. Then $0\le a_i\le\hat a_i$ and, since
$x_j\le u_j$, $\sum_{i\in B_j}a_i=x_j$; hence $\sum_ia_i=\sum_jx_j\le\Omega$ and $a\in U_\Omega$. Together with
Step~0 this proves~\eqref{eq:sep2pck}.

\emph{Step 2.} For $x\ge0$, $(\gamma_j+\beta_jx)_+=\kappa_j+(\gamma'_j+\beta_jx)_+$: if $\gamma_j\ge0$, both sides
equal $\gamma_j+\beta_jx$ (as $\kappa_j=\gamma_j$, $\gamma'_j=0$); if $\gamma_j<0$, then $\kappa_j=0$ and
$\gamma'_j=\gamma_j$. Summing over $j$ in~\eqref{eq:sep2pck} gives $\eta^*=\sum_j\kappa_j+P^*$. Finally,
$-\gamma'_j/\beta_j=(V-\bar A_j)_+$ because $\beta_j=c_j>0$.
\end{proof}

\noindent The constant $\kappa_j$ is the overtime cost of bin $j$ in the nominal scenario. In the experiments
$c_j=c$ for all $j$, so all slopes of a separation instance are equal: $\beta_j=c$. From here on, $p_j$ denotes the
profit function~\eqref{eq:2pck} of a 2PCK instance with $\gamma_j\le0$, so~\eqref{eq:kink} applies.

\begin{lemma}[At most one partially filled function; cf.\ Observation~2 of the paper]\label{lem:pivot}
Every 2PCK instance has an optimal solution $x^*$ such that $x^*_j=0$ for all $j\notin J$, $x^*_j\in\{0,u_j\}$ for
all $j\in J$ except at most one index $f$, and $b_f<x^*_f<u_f$ for this index.
\end{lemma}
\begin{proof}
Let $x$ be optimal. Set $x'_j=0$ if $x_j\le b_j$ or $j\notin J$, and $x'_j=x_j$ otherwise. Then $x'\le x$ is
feasible and has the same objective value, because $p_j(x_j)=0$ when $x_j\le b_j$ or $j\notin J$. Let
$A=\{j:x'_j>b_j\}\subseteq J$ and $W=\Omega-\sum_{j\in A}b_j$; then $W\ge\sum_{j\in A}(x'_j-b_j)\ge0$. Consider the
continuous knapsack problem
\begin{equation*}
  \max\Bigl\{\sum_{j\in A}\beta_jw_j:\ \sum_{j\in A}w_j\le W,\ \ 0\le w_j\le u_j-b_j\ (j\in A)\Bigr\}.
\end{equation*}
The point $w_j=x'_j-b_j$ is feasible for it. The greedy solution $w^{\mathrm g}$ (fill the $w_j$ to their upper bounds
in order of non-increasing $\beta_j$ until $W$ is used up) is optimal, and at most one of its components satisfies
$0<w^{\mathrm g}_j<u_j-b_j$. Define $x^*_j=b_j+w^{\mathrm g}_j$ if $j\in A$ and $w^{\mathrm g}_j>0$, and $x^*_j=0$
otherwise. Then $\sum_jx^*_j\le\sum_{j\in A}b_j+W=\Omega$, so $x^*$ is feasible, and its objective value is
$\sum_{j\in A}\beta_jw^{\mathrm g}_j\ge\sum_{j\in A}\beta_j(x'_j-b_j)=P^*$. Hence $x^*$ is optimal and has the
stated form.
\end{proof}

\paragraph{From a 2PCK solution to a scenario.} Each formulation reports its solution as a set $F\subseteq J$ of
completely filled functions ($x_j=u_j$) and at most one partially filled function $f$; for a solution as in
Lemma~\ref{lem:pivot} these determine $x^*$. Algorithm~1 then builds $a^*$ as the repository does: $a^*_i=\hat a_i$
for $i\in\bigcup_{j\in F}B_j$; the remaining budget $r=\Omega-\sum_{j\in F}u_j$ is assigned greedily to the items of
$B_f$ (in index order, $a^*_i=\min\{\hat a_i,\text{remaining budget}\}$); and $a^*_i=0$ for all other items. Then
$\sum_{i\in B_j}a^*_i=x^*_j$ for $j\ne f$ and $\sum_{i\in B_f}a^*_i=\min\{u_f,r\}\ge x^*_f$, so, because the functions
$x\mapsto(\gamma_j+\beta_jx)_+$ are non-decreasing, Step~0 of the proof of Lemma~\ref{lem:reduction} gives
$g(y^*,z^*;a^*)\ge\sum_j(\gamma_j+\beta_jx^*_j)_+=\sum_j\kappa_j+P^*=\eta^*$, i.e.\ $a^*$ is a maximiser. A solver
need not return a solution of the form of Lemma~\ref{lem:pivot}; therefore the experiment evaluates
$g(y^*,z^*;a^*)$ in every separation call and compares it with $\eta^*$ (Section~\ref{sec:validation}).
"""

FORMULATIONS = r"""
\section{Three exact formulations of the 2PCK}\label{sec:formulations}
Throughout this section $(n,\Omega,\gamma,\beta,u)$ is a 2PCK instance with kinks $b_j$, and $p_j$, $\bar p_j$ and $J$
are as in Definition~\ref{def:2pck}; for $j\in J$
\begin{equation*}
  M_j=b_j,\qquad \widehat M_j=u_j-b_j\ (>0).
\end{equation*}
Functions $j\notin J$ have $p_j\equiv0$; by Lemma~\ref{lem:pivot} we may fix $x_j=0$ for them, and the big-M
formulations contain variables only for $j\in J$. (In Algorithm~1 the code also stores such functions with
breakpoints $(0,0,0)$, i.e.\ with $u_j$ replaced by $0$, which by the same lemma does not change $P^*$.) A
formulation is \emph{exact} if its optimal value equals $P^*$ and every optimal solution yields an optimal 2PCK
solution.

\subsection{(F1) SOS2 formulation \texttt{sos2\_gurobi}}
Formulation~(16) of the paper uses, for every $j\in[n]$, weights $t_{j1},t_{j2},t_{j3}\ge0$ and the breakpoints
\begin{equation*}
  x_{j1}=0,\qquad x_{j2}=\min\{(-\gamma_j/\beta_j)_+,\,u_j\},\qquad x_{j3}=u_j:
\end{equation*}
\begin{alignat*}{3}
  &\text{(16a)}\qquad && \max_t\ && \sum_{j\in[n]}(\gamma_j+\beta_jx_{j1})_+t_{j1}+(\gamma_j+\beta_jx_{j2})_+t_{j2}
                                    +(\gamma_j+\beta_jx_{j3})t_{j3}\\
  &\text{(16b)} && \text{s.t. } && \sum_{j\in[n]}x_{j2}t_{j2}+u_jt_{j3}\le\Omega\\
  &\text{(16c)} && && t_{j1}+t_{j2}+t_{j3}=1\qquad (j\in[n])\\
  &\text{(16d)} && && (t_{j1},t_{j2},t_{j3})\ \text{is SOS-2}\qquad (j\in[n]),
\end{alignat*}
where SOS-2 means that at most two of the three entries are non-zero and these are consecutive. For $\gamma_j\le0$,
$x_{j2}=b_j$, and the objective coefficients are $p_j(x_{j1})=0$, $p_j(x_{j2})=0$ and $\gamma_j+\beta_ju_j$; by
\eqref{eq:kink} the last one equals $\bar p_j$ if $j\in J$ and is at most $0=\bar p_j$ otherwise. The code uses the
values $(p_j(x_{j1}),p_j(x_{j2}),p_j(x_{j3}))=(0,0,\bar p_j)$, so the implemented formulation (F1) is
\begin{align*}
  \max\ & \sum_{j=1}^n\bar p_j\,t_{j3}\\
  \text{s.t. } & \sum_{j=1}^n\bigl(b_j\,t_{j2}+u_j\,t_{j3}\bigr)\le\Omega,\qquad\text{(16c), (16d)},\qquad t\ge0.
\end{align*}
It coincides with (16) except for the coefficient of $t_{j3}$, $j\notin J$. This does not change the optimal value:
for $j\notin J$, $x_{j2}=x_{j3}=u_j$, so moving the weight of $t_{j3}$ to $t_{j2}$ keeps (16b)--(16d) and does not
decrease the objective of either formulation. Size: $3n$ continuous variables, $n+1$ linear constraints and $n$ SOS2
constraints, which Gurobi enforces by branching.

\begin{proposition}\label{prop:sos2}
(F1) is exact, with $x_j=b_jt_{j2}+u_jt_{j3}$.
\end{proposition}
\begin{proof}
Let $t_j=(t_{j1},t_{j2},t_{j3})$ be SOS2 with sum $1$. If $t_{j3}=0$, then $x_j=b_jt_{j2}\in[0,b_j]$ and the
objective term is $0=p_j(x_j)$. Otherwise $t_{j1}=0$, $t_{j2}+t_{j3}=1$, $x_j\in[b_j,u_j]$, and if $u_j>b_j$ the
term is $\bar p_jt_{j3}=\bar p_j\frac{x_j-b_j}{u_j-b_j}=\beta_j(x_j-b_j)=p_j(x_j)$ (if $u_j=b_j$ both are $0$).
Conversely, $x_j\in[0,b_j]$ is represented by $t_j=(1-\frac{x_j}{b_j},\frac{x_j}{b_j},0)$ (or $t_j=(1,0,0)$ if
$b_j=0$) and $x_j\in(b_j,u_j]$ by $t_j=(0,\frac{u_j-x_j}{u_j-b_j},\frac{x_j-b_j}{u_j-b_j})$. So the feasible
solutions of (F1) correspond to the feasible $x$ of~\eqref{eq:2pck} with equal objective values.
\end{proof}

\subsection{(F2) Big-M formulation \texttt{bigm\_gurobi}}
This is the big-M formulation as specified in this project, there written with the index $i$ for the functions. For
$j\in J$, $x_j$ is the budget spent on the flat piece $[0,b_j]$, $\hat x_j$ the budget spent on the increasing
piece $[b_j,u_j]$, and $z_j$ a binary variable:
\begin{align*}
  \max\ & \sum_{j\in J}\beta_j\,\hat x_j\\
  \text{s.t. } & \sum_{j\in J}\bigl(x_j+\hat x_j\bigr)\le\Omega,\\
  & b_j-x_j\le M_j\,z_j \qquad (j\in J),\\
  & \hat x_j\le\widehat M_j\,(1-z_j) \qquad (j\in J),\\
  & 0\le x_j\le b_j,\qquad 0\le\hat x_j\le u_j-b_j,\qquad z_j\in\{0,1\}\qquad (j\in J),
\end{align*}
with $M_j=b_j$ and $\widehat M_j=u_j-b_j$. Size: $2|J|$ continuous and $|J|$ binary variables and $2|J|+1$
constraints.

\begin{proposition}\label{prop:bigm}
(F2) is exact, with $x_j+\hat x_j$ the budget given to function $j\in J$.
\end{proposition}
\begin{proof}
Let $(x,\hat x,z)$ be feasible and $w_j=x_j+\hat x_j$ for $j\in J$, $w_j=0$ for $j\notin J$. If $z_j=0$, the
constraints give $x_j\ge b_j$, hence $x_j=b_j$, and $\hat x_j\in[0,u_j-b_j]$; so $w_j\in[b_j,u_j]$ and
$\beta_j\hat x_j=\beta_j(w_j-b_j)=p_j(w_j)$. If $z_j=1$, they give $\hat x_j=0$; so $w_j=x_j\in[0,b_j]$ and
$\beta_j\hat x_j=0=p_j(w_j)$. Hence $w$ is feasible for~\eqref{eq:2pck} with the same objective value.
Conversely, let $w$ be feasible for~\eqref{eq:2pck} with $w_j=0$ for $j\notin J$ (by Lemma~\ref{lem:pivot} this
loses no optimal value). For $j\in J$ set $z_j=0$, $x_j=b_j$, $\hat x_j=w_j-b_j$ if $w_j\ge b_j$, and $z_j=1$,
$x_j=w_j$, $\hat x_j=0$ otherwise. All constraints hold and the objective value is $\sum_jp_j(w_j)$.
\end{proof}

\noindent The constants $M_j=b_j$ and $\widehat M_j=u_j-b_j$ are the upper bounds of $x_j$ and $\hat x_j$, the
smallest values for which the two big-M constraints are inactive when $z_j=1$ and $z_j=0$, respectively.

\subsection{(F3) Big-M formulation with three additional constraints \texttt{bigm\_gurobi\_three\_constraints}}
(F2) together with binary variables $\pi_j,\sigma_j\in\{0,1\}$ for $j\in J$ and the constraints
\begin{alignat*}{2}
  &\text{(C1)}\qquad && u_j-b_j-\hat x_j\le(u_j-b_j)\,\pi_j \qquad (j\in J),\\
  &\text{(C2)}\qquad && \sum_{j\in J}\bigl(\pi_j+z_j\bigr)\le 2\Bigl(|J|-\sum_{j\in J}\sigma_j\Bigr)+1,\\
  &\text{(C3)}\qquad && x_j\le b_j\,\sigma_j \qquad (j\in J).
\end{alignat*}
Size: $2|J|$ continuous and $3|J|$ binary variables and $4|J|+2$ constraints.

\paragraph{Relation to the specification.} In this project the three constraints were specified as
$u_i-b_i-\hat x_i\le(u_i-b_i)\pi_i$, $\sum_i(\pi_i+z_i)\le2(n-\sum_iy_i)+1$ and $x_i\le b_iy_i$ with binaries
$\pi_i,y_i$. (C1)--(C3) are these constraints with two changes of notation and one of scope: the index is $j$; the
binary $y_i$ (called \texttt{y} in the code) is written $\sigma_j$, because $y_j$ denotes the bin variables of the
master problem; and, as in the code, variables exist only for $j\in J$, so the number of functions in~(C2) is $|J|$
(in Table~1, $J=[n]$ and $|J|=n$). The version with variables for all $j\in[n]$ and $n$ in~(C2) is exact as well:
the proof of Proposition~\ref{prop:bigm3} below applies unchanged if every $j\notin J$ is set like an empty function
($\sigma_j=0$, $z_j=\pi_j=1$, $x_j=\hat x_j=0$).

\paragraph{Meaning.} (C1) forces $\pi_j=1$ unless function $j$ is completely filled ($\hat x_j=u_j-b_j$). (C3)
forces $x_j=0$ if $\sigma_j=0$; then, for $b_j>0$, the big-M constraints give $z_j=1$ and $\hat x_j=0$, and (C1)
gives $\pi_j=1$. If $b_j>0$ for all $j\in J$, every $j$ with $\sigma_j=0$ therefore contributes exactly $2$ to the
left-hand side of (C2), and (C2) becomes $\sum_{j\in J:\sigma_j=1}(\pi_j+z_j)\le1$: among the functions with
$\sigma_j=1$, at most one is not completely filled. This is the structure of Lemma~\ref{lem:pivot}.

\begin{proposition}\label{prop:bigm3}
(F3) is exact.
\end{proposition}
\begin{proof}
(F3) adds variables and constraints to (F2), so by Proposition~\ref{prop:bigm} every feasible solution of (F3)
yields a feasible 2PCK solution with the same objective value, and the optimal value of (F3) is at most $P^*$. Let
$x^*$ be an optimal 2PCK solution as in Lemma~\ref{lem:pivot}, and define for $j\in J$:
\begin{itemize}
  \item if $x^*_j=0$: $\sigma_j=0$, $z_j=1$, $\pi_j=1$, $x_j=\hat x_j=0$;
  \item if $x^*_j=u_j$: $\sigma_j=1$, $z_j=0$, $\pi_j=0$, $x_j=b_j$, $\hat x_j=u_j-b_j$;
  \item if $b_j<x^*_j<u_j$ (at most one $j$): $\sigma_j=1$, $z_j=0$, $\pi_j=1$, $x_j=b_j$, $\hat x_j=x^*_j-b_j$.
\end{itemize}
The constraints of (F2), (C1) and (C3) hold in each case. In (C2), with $N_0=|\{j\in J:x^*_j=0\}|$, the left-hand
side is $2N_0$ plus $1$ if the third case occurs, and the right-hand side is $2N_0+1$. The objective value is
$\sum_{j\in J}\beta_j\hat x_j=\sum_jp_j(x^*_j)=P^*$.
\end{proof}

\paragraph{Reported solution.} \texttt{bigm\_gurobi} and \texttt{bigm\_gurobi\_three\_constraints} report
$F=\{j\in J:z_j=0,\ \hat x_j\ge u_j-b_j-10^{-6}\}$ and $f$ an index with $z_j=0$ and
$10^{-6}<\hat x_j<u_j-b_j-10^{-6}$. \texttt{sos2\_gurobi} reports $j\in J$ as partially filled if $t_{j1}$ or
$t_{j2}$ lies in $(10^{-6},1-10^{-6})$, and otherwise as completely filled if $t_{j3}>10^{-6}$.
"""

SETUP = r"""
\section{Experimental setup}\label{sec:setup}
\subsection{Hardware and software}
All runs were made on the server \texttt{<<HOST>>}: <<CPU>> (96 physical cores, <<LCPU>> hardware threads),
754~GB RAM, Ubuntu 24.04.4 LTS. Software: Python <<PY>>, Gurobi <<GRB>> (academic license), Pyomo 6.10.1
(\texttt{gurobi\_direct} for the 2PCK models, \texttt{gurobi\_persistent} for the master problem), NumPy 2.5.3,
Numba 0.67.0, pandas 3.0.5. The runs reported here were made between <<START>> and <<END>> (UTC).

\subsection{Table 1: the 2PCK on random instances}
The instances are generated as in the paper's experiment script (\texttt{sos2.py}). The NumPy generator is seeded
with $0$; for $n\in\{100,250,500\}$, $R\in\{10^2,10^3,10^4\}$ and $i\in[30]$, and for $j\in[n]$,
\begin{equation*}
  \bar p_j=\lceil R\,r_j\rceil,\qquad u_j=\bar p_j+\frac{R}{10},\qquad b_j=u_j-1,\qquad \beta_j=\bar p_j,\qquad
  \Omega=\Bigl\lceil\frac{5+3i}{101}\sum_{j=1}^n u_j\Bigr\rceil,
\end{equation*}
where the $r_j$ are consecutive draws of the generator, uniform on $[0,1)$. Since $u_j-b_j=1$, the slope is
$\beta_j=\bar p_j$ (the paper writes $\bar x_j$ for $b_j$). The draws of the paper's $n=50$ rows are generated first
and discarded, so the instances are those of the paper's script; their SHA-256 hashes equal those of earlier runs of
this project. In all 270 instances $\bar p_j\ge1$, so $J=[n]$. Section~5.1 of the paper describes the same
construction without the rounding (Section~\ref{sec:issues}).

Each run is a separate process. Gurobi uses one thread (\texttt{Threads=1}), as stated in Section~5.1 of the paper
(but see Section~\ref{sec:paper}), a time limit of 1800~s and otherwise
default parameters (in particular \texttt{MIPGap}$=10^{-4}$). The Gurobi environment is started before the timed
solve. The measured time $t_r$ of run $r$ is the wall-clock time of the solve call of Pyomo, which includes passing
the model to Gurobi, as in the paper's script. Up to 48 runs were executed in parallel.

\subsection{Tables 2 and 3: Algorithm 1}
The data are the instances of Song et al.~\cite{SKL2018} with $a_{\max}=20$ (Table~2) or $a_{\max}=100$ (Table~3):
for every $m\in\{30,60,90\}$ ten files, each giving $\bar a\in\mathbb{N}^m$; for $m=20$ the first 20 values of the
$m=30$ files are used. As in the benchmark script \texttt{rbptest\_grb.py}, $\bar a$ is sorted and
\begin{gather*}
  \hat a_i=\lceil0.4\,\bar a_i\rceil\ \ (i\in[m]),\qquad \Omega=\Bigl\lceil0.1\sum_{i=1}^m\hat a_i\Bigr\rceil,\qquad
  V=\Bigl\lfloor\frac18\sum_{i=1}^m(\bar a_i+\hat a_i)\Bigr\rfloor,\\
  n=\Bigl\lceil\frac{2(\sum_{i=1}^m\bar a_i+\Omega)}{V}\Bigr\rceil,\qquad c_j=\frac{1.5}{V}\ \ (j\in[n]).
\end{gather*}
For all 80 data sets this gives $n=12$, so every separation problem is a 2PCK with $n=12$ functions.

Algorithm~1 is run with $\varepsilon=10^{-3}$, a time limit of $T=7200$~s per run, and Gurobi \texttt{Threads=32} for
the master problem. The tested formulation replaces the dynamic program as separation oracle; it is solved with
\texttt{Threads=32} and \texttt{MIPGap=0}, so that $\eta^*$ is exact, as with the dynamic program. The separation
problem passed to the formulation is the 2PCK instance of Lemma~\ref{lem:reduction}, and $\sum_j\kappa_j$ is added
to its optimal value. In Table~3 the column ``Ineq.'' gives the valid inequalities used: ``None'' (neither),
``(4)'', or ``(4),(5)''. Table~2 uses (4),(5), the default of the code. Each table row consists of 10 runs, one per
data file.

Three runs of Algorithm~1 were executed in parallel, and the three formulations of one data file were queued
together, so that they ran under the same conditions. From <<EXTRA_FROM>> UTC (during the first $m=90$ row of
Table~2) up to <<MAXPAR>> runs were allowed in parallel, but a run beyond the third was only started when the
machine (all users) used fewer than 56 of its 192 hardware threads; <<EXTRA>> runs started this way. Each run
records the number of parallel runs and the machine load at its start.

\subsection{Reported statistics}
For a table row, let $I$ be its set of runs ($|I|=30$ in Table~1, $|I|=10$ in Tables~2 and~3), $t_r$ the measured
time of run $r\in I$ (in Tables~2 and~3 the wall-clock time of \texttt{rebpp.solve\_instance}), and
$I_{\mathrm{lim}}\subseteq I$ the runs stopped by the time limit $T$. A Table~1 run is in $I_{\mathrm{lim}}$ if
$t_r>T-1$ (the rule of \texttt{sos2.py}); a run of Algorithm~1 is in $I_{\mathrm{lim}}$ if a master problem reached
the time limit or the loop ended after $T$ (the rule of \texttt{rbptest\_grb.py}). The columns are
\begin{gather*}
  \text{Avg}=\frac{1}{|I\setminus I_{\mathrm{lim}}|}\sum_{r\in I\setminus I_{\mathrm{lim}}}t_r,\qquad
  \text{Max}=\max_{r\in I\setminus I_{\mathrm{lim}}}t_r,\\
  \text{Avg w/l}=\text{Avg w/lim}=\frac{1}{|I|}\sum_{r\in I}t_r,\qquad
  \text{Limit}=|I_{\mathrm{lim}}|,
\end{gather*}
where Avg and Max are shown as ``--'' if $I_{\mathrm{lim}}=I$. With $s_r$ the number of iterations and $\nu_r$ the
number of branch-and-bound nodes of run $r$, Iterations Avg and Max are $\frac1{|I|}\sum_{r\in I}s_r$ and
$\max_{r\in I}s_r$, and Nodes Avg and Max are defined in the same way with $\nu_r$. In Table~1, $\nu_r$ is Gurobi's
\texttt{NodeCount} of the solve; in Tables~2 and~3 it is the sum of \texttt{NodeCount} over all separation calls of
run $r$.

\paragraph{Paired comparison.} An \emph{instance} of Algorithm~1 is a pair (table row, data file); each of the
$<<NPAIRS>>$ instances was solved with each formulation. For two formulations A and B and a quantity $q$ (iterations
or time), let $N$ be the number of instances with $q^A\ne q^B$ and $K$ the number with $q^A>q^B$. The two-sided
exact sign test gives $p=\Pr\bigl(|X-N/2|\ge|K-N/2|\bigr)$ for $X\sim\mathrm{Bin}(N,\frac12)$; a small $p$ means that
A is systematically larger (or smaller) than B. We also report the median and the geometric mean of the time ratios
$t^A/t^B$ over the instances.
"""

VALIDATION = r"""
\section{Validation}\label{sec:validation}
\begin{itemize}
<<MODEL_ITEM>>
  \item \textbf{Instances.} All 270 Table~1 instances match the SHA-256 hashes and budgets of earlier runs; their
        exact optimal values were computed with the paper's $\Omega$-DP.
  \item \textbf{Table 1 solutions.} Every reported solution was recomputed from the original data: <<T1_CHECK>> of
        810 failed the feasibility check. The largest relative difference between a returned objective value and
        the exact value was <<T1_GAP>>, within Gurobi's default gap of $10^{-4}$. Gurobi used
        \texttt{Threads}=<<T1_THREADS>> in every run.
  \item \textbf{Separation in Algorithm 1.} Over <<SEP_CALLS>> separation calls, <<SEP_NONOPT>> did not end with
        status optimal. In every call the scenario $a^*$ built from the reported solution was evaluated:
        $\eta^*-g(y^*,z^*;a^*)\le$ <<SEP_SHORT>>. The master problem used \texttt{Threads}=<<M_THREADS>> and the
        separation \texttt{Threads}=<<S_THREADS>>.
<<ETA_ITEM>>
<<REPEAT_ITEM>>
\end{itemize}
"""

RESULTS = r"""
\section{Results}\label{sec:results}
\subsection{Table 1: the 2PCK on its own}
Table~\ref{tab:t1} compares the three formulations. Both big-M formulations solve every instance within
<<BIGM_MAX>>~s; Gurobi needs at most <<BIGM_NODES>> nodes for (F2) and <<BIGM3_NODES>> for (F3). (F1) explores up to
<<SOS_NODES>> nodes and reaches the time limit on <<SOS_LIMITS>> of the 270 instances. Measured by Avg w/l, (F2) is
<<SPEED_BIGM>> times faster than (F1) in the nine rows, and (F3) <<SPEED_BIGM3>> times. The additional constraints do
not help on these instances: (F3) takes <<BIGM3_RATIO>> times as long as (F2).

<<TABLE1>>

\subsection{Tables 2 and 3: Algorithm 1}
Tables~\ref{tab:compare2} and~\ref{tab:compare3} show the three formulations side by side; the complete tables in the
layout of the paper are in Appendix~\ref{app:tables}. The separation problems have $n=12$ functions, every
formulation solves them in about <<SEP_MS>>~ms on average, and separation accounts for <<SEP_SHARE>>\% of the running
time (Table~\ref{tab:breakdown}). The formulation therefore affects the running time of Algorithm~1 only through
the scenario it returns. Because all slopes of a separation instance are equal ($\beta_j=c$), the separation problem
often has several optimal solutions; the formulations may then return different optimal scenarios, and Algorithm~1
follows a different path, with a different number of iterations. In the <<SLOW_ROWS>> expensive rows (Avg w/lim
above 10 minutes for every formulation) the slowest formulation needs at most <<SLOW_MAX>> times the time of the
fastest, and in the <<CHEAP_ROWS>> cheap rows the ratio reaches <<CHEAP_MAX>>.

Table~\ref{tab:paired} compares the formulations instance by instance (same table row and data file). No
formulation needs systematically fewer iterations: the sign tests on the iterations give $p\ge$ <<P_IT_MIN>>.
<<PAIRED_TIME_TEXT>> Summed over all <<NPAIRS>> instances, (F1) took <<H1>>~h and reached the time limit
<<L1>> times, (F2) <<H2>>~h and <<L2>> times, and (F3) <<H3>>~h and <<L3>> times (Table~\ref{tab:budget}).
<<TOP_TEXT>>

The rows with $\tau_1=0.01$ are by far the most expensive: the master problem is solved to a gap of 1\% in every
iteration, and the logs show $\theta^*$ increasing in small steps over more than a hundred iterations.
<<INEQ_TEXT>>

Table~\ref{tab:breakdown} also shows that for $m=90$ a large share of the time is spent outside the Gurobi calls.
<<PROFILE_TEXT>> This overhead is the same for all three formulations.

<<TABLE2>>

<<TABLE3>>

<<PAIRED>>

<<BREAKDOWN>>

<<BUDGET>>
"""

PAPER_CMP = r"""
\section{Comparison with the published results}\label{sec:paper}
This study is not a replication of the paper's tables in the strict sense: (F1)--(F3) replace the $\Omega$-DP inside
Algorithm~1, and Table~1 was run with one Gurobi thread. This section compares the published values with those of
this study and with reference runs of the paper's own code, to separate the effect of the formulations from
differences in the setup.

\subsection{Table 1}
Table~\ref{tab:paper1} compares the SOS column of the paper with (F1) and with a run of the paper's unmodified script
\texttt{sos2.py} on this machine (one run at a time, made in October 2026 before this study; its times are stored in
\texttt{validation/paper\_script\_table1}). The function \texttt{sos2\_gurobi} is functionally unchanged since the
authors' last commit, and the 30 instance files of that run that are still available are identical to the
corresponding instances of this study.
\begin{itemize}
  \item \textbf{The paper's script reproduces the paper.} It has the same number of runs at the time limit as the
        paper in <<SAME_ROWS>> of the 9 rows (<<SCRIPT_LIM>> in total, paper <<PAPER_LIM>>); its Avg w/l differs from
        the published value by at most <<SCRIPT_DEV>>\% and its DP time by at most <<SCRIPT_DP_DEV>>\%.
  \item \textbf{(F1) does not.} (F1) reaches the time limit on <<F1_LIM>> instances, <<SUBSET_TEXT>>, and on the
        instances solved by both runs it takes <<RATIO_MIN>> to <<RATIO_MAX>> times as long as the script (median per
        row).
  \item \textbf{The cause is the number of threads.} Section~5.1 of the paper says that the SOS formulation was
        solved by Gurobi ``running in a single thread configuration'', and this study follows that sentence
        (\texttt{Threads=1}). The script, however, does not set \texttt{Threads}, so Gurobi uses its default, which
        the beginning of Section~5 of the paper describes (``restricts the maximum number of threads to 32''). Two
        instances solved again one at a time (\texttt{validation/table1\_threads\_check.json}) confirm this:
        <<THREADS_TEXT>>
\end{itemize}
So the published SOS times were measured with Gurobi's default number of threads, not with one thread. The
comparison of (F1), (F2) and (F3) in Section~\ref{sec:results} is consistent, because all three were run with
\texttt{Threads=1}; it does not show how they compare when each may use up to 32 threads. For reference, (F2) with
one thread has a smaller Avg w/l than the (single-threaded) DP of Algorithm~2, as published and as measured by the
script, in <<BIGM_BELOW_DP>> of the 9 rows.

<<PAPER_TABLE1>>

\subsection{Tables 2 and 3}
Tables~\ref{tab:compare2} and~\ref{tab:compare3} list the published values next to those of (F1)--(F3). The
differences to the paper are much larger than those among the three formulations: in <<ROWS_SLOWER>> of the 30 rows
all three formulations have a larger Avg w/lim than the paper and in <<ROWS_FASTER>> a smaller one, and their average
number of iterations is <<IT_RATIO_MIN>> to <<IT_RATIO_MAX>> times the published one.

To find out whether this comes from the setup or from the separation, Algorithm~1 was also run with the $\Omega$-DP of
the repository, i.e.\ the separation of the paper, on the 12 rows of Tables~2 and~3 with $m\le30$ and $\tau_1=0.05$:
once with the current code and once with the authors' last version (commit \texttt{<<AUTHORS>>}, June 2026, whose
\texttt{src} files are identical to those on the \texttt{main} branch of the repository), all other settings as in
this study (\texttt{section5\_validation.py paper}). For every run, the exact worst-case overtime
cost $\eta^*$ of the final assignment was computed by enumerating the subsets of completely filled functions, as in
the proof of Lemma~\ref{lem:pivot}. Table~\ref{tab:paper23} shows the result.
\begin{itemize}
  \item \textbf{The authors' version stops too early.} In <<AUTH_UNDER>> of its <<AUTH_N>> runs, Algorithm~1 stopped
        although the final assignment has a scenario violated by more than $\varepsilon$ ($\eta^*-\theta^*$ up to
        <<AUTH_MAX>>). Algorithm~1 and the separation wrapper are functionally the same in both versions; the
        difference is the $\Omega$-DP. Its loop over the budget $U$ given to the completely filled functions ran over
        $\max\{\Omega-u_f,1\}\le U\le\Omega-1$ in the authors' version (and over no $U$ at all if $u_j>\Omega$ for all
        $j\ne f$) and was changed to
        $\max\{\Omega-u_f,0\}\le U\le\Omega$ in commit \texttt{22c8647} (September 22, 2026). Its runs also need
        fewer iterations.
  \item \textbf{The current version is exact in these runs} (<<CUR_UNDER>> of <<CUR_N>> runs stopped early), as are
        (F1)--(F3), whose $\eta^*$ was checked in every separation call (Section~\ref{sec:validation}). It needs more
        iterations than the authors' version.
  \item \textbf{Neither version reproduces the published averages.} <<ITER_TEXT>> The code that produced the
        published Tables~2 and~3 is therefore not identified. The October 2025 version of the repository (commit
        \texttt{9430211}) does not run with the installed NumPy~2 and was not tested.
\end{itemize}
Consequently, the published Tables~2 and~3 and those of this study are not directly comparable. The comparison of
(F1)--(F3) in Section~\ref{sec:results} is not affected: the three formulations were run with the same code, data and
settings, and all three solve the separation problem exactly.

<<PAPER_TABLE23>>
"""

CONCLUSIONS = r"""
\section{Conclusions}
As a stand-alone method for the 2PCK, the big-M formulations are far better than the SOS2 formulation: on the
paper's instances, with one Gurobi thread each, they are <<ORDERS>> orders of magnitude faster and never reach the
time limit, and the plain big-M formulation (F2) is the fastest. As separation oracle in Algorithm~1 the formulation
matters much less: the separation problems are small, and the formulation influences the running time only through
which optimal scenario it returns. Run by run, (F1) is not significantly slower than the big-M formulations, but in
total it needed <<EXTRA_PCT>>\% more time than (F2); <<M90_H>> of the <<DIFF_H>>~h difference come from the three
$m=90$ rows of Table~2. The running time of Algorithm~1 is determined by the master problem and the bookkeeping of the
master loop, so improvements should target these rather than the separation problem.

The comparison with the published results (Section~\ref{sec:paper}) adds two points that concern the paper itself:
its SOS times in Table~1 were measured with Gurobi's default of up to 32 threads, not with one thread as stated; and
its Tables~2 and~3 could not be reproduced with the repository's code, whose version on the \texttt{main} branch
(the authors' last version) lets Algorithm~1 stop before the worst case of the final assignment is reached.
"""

ISSUES = r"""
\section{Deviations, assumptions and issues found}\label{sec:issues}
\begin{itemize}
  \item \textbf{Separation in Tables~2 and~3.} The paper uses the $\Omega$-DP; this study replaces it by
        (F1)--(F3), which is its purpose.
  \item \textbf{Threads in Table~1.} This study uses \texttt{Threads=1}, as stated in Section~5.1 of the paper; the
        published SOS times were measured with Gurobi's default (Section~\ref{sec:paper}).
  \item \textbf{Table 1 instances.} Section~5.1 of the paper draws $\bar p_j$ uniformly from $(0,R)$ and sets
        $u_j=\lceil\bar p_j+R/10\rceil$ and $\Omega=\frac{5+3i}{101}\sum_ju_j$. The paper's script, which generated
        the instances used here, rounds instead: $\bar p_j=\lceil R\,r_j\rceil$, $u_j=\bar p_j+R/10$ and
        $\Omega=\lceil\frac{5+3i}{101}\sum_ju_j\rceil$. Both give the same $u_j$ and $\bar x_j=u_j-1$; here $\bar p_j$
        and $\Omega$ are integers.
  \item \textbf{Tables 2 and 3 instances.} Section~5.2 of the paper sets $\hat a_i=0.4\bar a_i$,
        $V=\frac18\sum_i(\bar a_i+\hat a_i)$ and $\Omega=0.1\sum_i\hat a_i$. The benchmark script of the repository
        (in the authors' version and now), used here, rounds as in Section~\ref{sec:setup}; the $\Omega$-DP needs
        integer budgets and weights.
  \item \textbf{Table 2 settings.} The paper does not state the time limit or the valid inequalities of Table~2.
        Its Avg w/lim values imply $T=7200$~s (e.g.\ $(9\cdot1040.2+7200)/10=1656.1$ for $m=20$, $\tau_0=0.2$,
        $\tau_1=0.01$), and the authors' code uses $T=7200$~s and (4),(5) by default; so does this study.
  \item \textbf{Gurobi version.} The paper used Gurobi 13.0.2, this study <<GRB>>.
  \item \textbf{Algorithm~1.} The code uses the tolerance $\varepsilon$ and adds a scenario in the iteration in
        which $\tau$ is switched (Section~\ref{sec:problem}).
  \item \textbf{Exact separation.} Inside Algorithm~1 the formulations are solved with \texttt{MIPGap=0}; Table~1 uses
        Gurobi's default gap, as in the paper's script.
  \item \textbf{Parallel runs.} Runs were executed in parallel (Section~\ref{sec:setup}). Solutions, iterations and
        node counts do not depend on this (see the repeatability check); measured times can be somewhat higher than
        on an idle machine, which matters for runs that finish close to the time limit.
  \item \textbf{Separation wrapper of the repository.} \texttt{rebpp.convex\_pw\_knapsack\_wrapper} has two problems,
        so it was not used: (i) its SOS2 branch stores the optimal value in \texttt{\_star} instead of
        \texttt{p\_star} and returns only $\sum_j\kappa_j$; (ii) it subtracts $\kappa_j$ only when $\kappa_j>0.1$, and
        the dynamic program ignores the remaining $\kappa_j$, so its $\eta^*$ can be too low. The experiment calls each
        formulation through a replacement that passes the 2PCK instance of Lemma~\ref{lem:reduction}, adds
        $\sum_j\kappa_j$, and builds $a^*$ exactly as the original wrapper does.
  \item \textbf{$\Omega$-DP of the authors' version.} It can return a value below $\eta^*$, so that Algorithm~1
        stops early (Section~\ref{sec:paper}). This version is still the one on the \texttt{main} branch; it was
        changed on the branch used for this study before the study.
  \item \textbf{Missing node counts.} Node counts were added while the experiment was running; <<NO_NODES>> runs of
        the first row of Table~2 have none, and the affected node averages in Appendix~\ref{app:tables} are marked
        with~$^*$.
\end{itemize}
"""

REPRO = r"""
\section{Reproducibility}
\begin{sloppypar}
Branch \texttt{<<BRANCH>>} of \url{https://github.com/noamgold/robust-binpacking-convex-knapsack} contains
the formulations (\texttt{src/sos2.py}), the experiment driver (\texttt{src/section5\_experiments.py}), the checks
(\texttt{src/section5\_validation.py}), the generator of this report (\texttt{src/section5\_report.py}) and all
results (\texttt{results/section5}, described in its \texttt{README.md}). The record of every run (settings, instance
identity, timings, solver status and parameters, node counts) is one line of \texttt{runs/runs.jsonl.gz}, and the
output of every run is in \texttt{runs/logs.tar.gz}; \texttt{tables} holds the tables in the layout of the paper and
CSV files, and \texttt{validation} the results of the checks of Sections~\ref{sec:validation} and~\ref{sec:paper}.
\end{sloppypar}
{\small
\begin{verbatim}
python src/section5_experiments.py run       # all runs (resumes)
python src/section5_experiments.py status    # progress
python src/section5_experiments.py render    # tables/
python src/section5_experiments.py pack      # raw/, logs/ -> runs/
python src/section5_validation.py models     # models built by the code
python src/section5_validation.py eta        # exactness of eta*
python src/section5_validation.py repeat     # repeatability
python src/section5_validation.py threads    # Table 1: Threads=1 vs default
python src/section5_validation.py paper      # Algorithm 1 with the Omega-DP
python src/section5_validation.py paper --src DIR   # ... with the code in DIR
python src/section5_report.py                # this report
\end{verbatim}}

\section*{Acknowledgment}
The code of this study and this report were prepared with the assistance of GitHub Copilot (agent mode in Visual
Studio Code) using the language model Claude Opus 5.5. All numbers in the report are computed by
\texttt{src/section5\_report.py} from the stored results.

\begin{thebibliography}{9}
\bibitem{GPM2026} N.~Goldberg, M.~Poss and Y.~N.~Marmor. Robust extensible bin packing and a convex knapsack problem.
  Manuscript, August 10, 2026.
\bibitem{SKL2018} G.~Song, D.~Kowalczyk and R.~Leus. The robust machine availability problem -- bin packing under
  uncertainty. \emph{IISE Transactions}, 50(11):997--1012, 2018.
\end{thebibliography}
"""


def build(out):
    f = collect(out)
    meta = f["meta"]
    done = len(f["ok"])
    status = ""
    if done < TOTAL_RUNS:
        status = (r"\par\smallskip\noindent\textbf{Preliminary version (%s UTC):} %d of %d runs are finished; table "
                  r"entries shown as -- are still running, and statements about Tables~2 and~3 refer to the finished "
                  r"rows only." % (datetime.datetime.utcnow().strftime("%Y-%m-%d %H:%M"), done, TOTAL_RUNS))
    common = dict(BIGM_MAX=num(max(f["t1_max_solved"][a] for a in s5.ALGORITHMS[1:])),
                  SOS_LIMITS=f["t1_limits"]["sos2_gurobi"], SEP_SHARE="%.2f" % f["sep_share"],
                  SLOW_MAX=num(f["slow_spread_max"]), NPAIRS=f["paired"][0]["n"],
                  H1="%.1f" % f["alg1_hours"][s5.ALGORITHMS[0]], H2="%.1f" % f["alg1_hours"][s5.ALGORITHMS[1]],
                  H3="%.1f" % f["alg1_hours"][s5.ALGORITHMS[2]],
                  P_TEXT="; ".join(r"(F%d) vs (F%d): $p=%.2f$" % (c["a"], c["b"], c["p_time"])
                                   for c in f["paired"] if c["a"] == 1))
    first_time = [c for c in f["paired"] if c["a"] == 1]
    paired_time_text = (r"(F1) is slower than (F2) on %d and than (F3) on %d of the %d instances (sign tests $p=%.2f$ "
                        r"and $p=%.2f$), and the median time ratios are %.2f and %.2f." % (
                            first_time[0]["slower"], first_time[1]["slower"], first_time[0]["n"],
                            first_time[0]["p_time"], first_time[1]["p_time"], first_time[0]["median"],
                            first_time[1]["median"]))
    top_text = ""
    if f["top_diff"]:
        diff, t, row = f["top_diff"]
        label = (r"$m=%d$, $\tau_0=%s$, $\tau_1=%s$" % row) if t == 2 else (r"$m=%d$, $\tau_1=%s$, Ineq.\ %s" % row)
        top_text = (r"The largest single contribution to the difference between (F1) and (F2) is the row %s of "
                    r"Table~%d, where (F1) took %.1f~h more in total." % (label, t, diff / 3600))
    extra_pct = 100 * (f["alg1_hours"][s5.ALGORITHMS[0]] / f["alg1_hours"][s5.ALGORITHMS[1]] - 1)
    limits = {"L%d" % (k + 1): f["alg1_limits"][a] for k, a in enumerate(s5.ALGORITHMS)}

    eta_item = repeat_item = ""
    if f["eta"]:
        e = f["eta"]
        eta_item = (r"  \item \textbf{Exactness of $\eta^*$.} In %d separation calls (one run of Algorithm~1 per "
                    r"formulation in each of two settings), $\eta^*$ of every formulation equalled both SOS2 on the "
                    r"unmodified data and a brute-force enumeration (%d mismatches). The repository's dynamic-program "
                    r"wrapper was too low in %d calls (largest difference %.4f)." % (
                        e["calls"], e["mismatches"], e["dp_mismatches"], e["dp_max_diff"]))
    if f["repeat"]:
        rr = f["repeat"]
        repeat_item = (r"  \item \textbf{Repeatability.} One Table~2 instance was solved again with each formulation "
                       r"after the experiment: %d of %d repeats gave identical iterations, master and separation node "
                       r"counts and objective, and the running time changed by at most %.0f\%%." % (
                           sum(r["identical"] for r in rr), len(rr),
                           100 * max(abs(r["repeat_time"] / r["original_time"] - 1) for r in rr)))

    ineq_text = ""
    if len(f["ineq"]) == 3:
        (t0, l0), (t4, l4), (t45, l45) = (f["ineq"][q] for q in s5.INEQS)
        lim = lambda k: "none of the 30 runs at the time limit" if k == 0 else "%d of the 30 runs at the time limit" % k
        ineq_text = (r"In Table~3 the valid inequalities matter far more than the separation formulation: for $m=20$, "
                     r"$\tau_1=0.01$, the Avg w/lim averaged over the three formulations is %s~s without "
                     r"inequalities (%s), %s~s with (4) (%s) and %s~s with (4),(5) (%s)."
                     % (big(t0), lim(l0), big(t4), lim(l4), big(t45), lim(l45)))
    p = f["profile"]
    profile_text = ""
    if p:
        profile_text = (r"A profile of %.0f~s of Algorithm~1 on one $m=90$ instance (%d iterations) attributes %.0f\%% of "
                        r"the time to copying the Pyomo master model in every iteration (\texttt{deepcopy}; the copy "
                        r"is only used by a disabled debugging block), %.0f\%% to rebuilding the Gurobi model from "
                        r"Pyomo in every iteration (\texttt{set\_instance}) and only %.0f\%% to Gurobi's solve."
                        % (p["total"], p["iterations"], p["deepcopy"], p["set_instance"], p["gurobi"]))

    table1 = s5.tex_table1_comparison(f["s1"])
    at = next(k for k, line in enumerate(table1) if line.startswith(r"\caption"))
    table1.insert(at + 1, r"\label{tab:t1}")
    appendix = [r"\clearpage", r"\appendix", r"\section{Tables in the layout of the paper}", r"\label{app:tables}"]
    for a in s5.ALGORITHMS:
        appendix += [r"\subsection*{%s}" % ALG_TEX[a]] + s5.tex_table23(2, a, f["s23"]) + \
                    s5.tex_table23(3, a, f["s23"]) + [r"\clearpage"]

    body = [
        fill(PREAMBLE, DATE=datetime.date.today().strftime("%B %d, %Y")),
        fill(ABSTRACT, STATUS=status, **common),
        INTRO, NOTATION, PROBLEM, SEPARATION, FORMULATIONS,
        fill(SETUP, HOST=meta["host"], CPU=meta["cpu"], LCPU=meta["logical_cpus"], PY=meta["python"].split()[0],
             GRB=meta["gurobi"], START=f["started"].replace("T", " "), END=f["finished"].replace("T", " "),
             MAXPAR=f["max_parallel"], EXTRA=f["extra_parallel"], EXTRA_FROM=f["extra_from"].replace("T", " ")[:16],
             NPAIRS=f["paired"][0]["n"]),
        fill(VALIDATION, T1_CHECK=f["t1_check_fail"], T1_GAP="%.2e" % f["t1_max_rel_gap"],
             T1_THREADS=",".join(map(str, f["t1_threads"])), SEP_CALLS=big(f["sep_calls"]),
             SEP_NONOPT=f["sep_nonoptimal"], SEP_SHORT="%.1e" % f["sep_max_shortfall"],
             M_THREADS=",".join(map(str, f["master_threads"])), S_THREADS=",".join(map(str, f["sep_threads"])),
             ETA_ITEM=eta_item, REPEAT_ITEM=repeat_item, MODEL_ITEM=model_item(f)),
        fill(RESULTS, TABLE1="\n".join(table1), TABLE2="\n".join(compare_table23(2, f["s23"])),
             TABLE3="\n".join(compare_table23(3, f["s23"])), BREAKDOWN="\n".join(breakdown_table(f)),
             BUDGET="\n".join(budget_table(f)), SPEED_BIGM=span(f["t1_speedup"]["bigm_gurobi"]),
             SPEED_BIGM3=span(f["t1_speedup"]["bigm_gurobi_three_constraints"]),
             BIGM3_RATIO="%.1f--%.1f" % (min(f["t1_bigm3_vs_bigm"]), max(f["t1_bigm3_vs_bigm"])),
             BIGM_NODES=big(f["t1_bigm_nodes_max"]["bigm_gurobi"]),
             BIGM3_NODES=big(f["t1_bigm_nodes_max"]["bigm_gurobi_three_constraints"]),
             SOS_NODES=big(f["t1_sos_nodes_max"]), SEP_MS="%.0f" % f["sep_ms"], SLOW_ROWS=f["slow_rows"],
             CHEAP_ROWS=f["cheap_rows"], CHEAP_MAX=num(f["cheap_spread_max"]),
             INEQ_TEXT=ineq_text, PROFILE_TEXT=profile_text, ORDERS=orders(f), PAIRED="\n".join(paired_table(f)),
             P_IT_MIN="%.2f" % min(c["p_it"] for c in f["paired"]), PAIRED_TIME_TEXT=paired_time_text,
             TOP_TEXT=top_text, EXTRA_PCT="%.0f" % extra_pct, M90_H="%.1f" % f["m90_t2_diff_h"],
             DIFF_H="%.1f" % f["total_diff_h"], **limits, **common),
        fill(PAPER_CMP, **paper_values(f)),
        fill(CONCLUSIONS, ORDERS=orders(f), EXTRA_PCT="%.0f" % extra_pct, M90_H="%.1f" % f["m90_t2_diff_h"],
             DIFF_H="%.1f" % f["total_diff_h"]),
        fill(ISSUES, NO_NODES=len(f["no_nodes"]), GRB=meta["gurobi"]),
        fill(REPRO, BRANCH=BRANCH), "\n".join(appendix), r"\end{document}", ""]
    return "\n".join(body)


def paper_values(f):
    """Placeholders of the section comparing with the published results."""
    th = {(r["n"], r["R"], r["i"], r["setting"]): r for r in f["threads"]}
    parts = []
    for n, R, i in sorted({(r["n"], r["R"], r["i"]) for r in f["threads"]}):
        d, one = th[(n, R, i, "default")], th[(n, R, i, "Threads=1")]
        same = "the same" if one["nodes"] == one["experiment_nodes"] else "different"
        parts.append(r"instance $(n,R,i)=(%d,10^{%d},%d)$ took %.1f~s with the default (script: %.1f~s) and "
                     r"%.1f~s with \texttt{Threads=1} (this study: %.1f~s, with %s %s nodes)" % (
                         n, round(math.log10(R)), i, d["elapsed"], d["script_elapsed"], one["elapsed"],
                         one["experiment_elapsed"], same, big(one["experiment_nodes"])))
    threads_text = "; ".join(parts) + "."

    rows = [(2, row) for row in s5.T2_ROWS] + [(3, row) for row in s5.T3_ROWS]
    s23 = f["s23"]
    slower = faster = 0
    it_ratio = []
    for table, row in rows:
        paper = PAPER_T23[(table, row)]
        ss = [s23[(table, a, row)] for a in s5.ALGORITHMS]
        slower += all(s["avg_wl"] > paper[2] for s in ss)
        faster += all(s["avg_wl"] < paper[2] for s in ss)
        it_ratio.append(statistics.fmean(s["it_avg"] for s in ss) / paper[3])

    groups = {}
    for label, runs in f["dp_runs"].items():
        for r in runs:
            groups.setdefault(dp_row_key(r), {}).setdefault(label, []).append(r["iterations"])
    keys = [k for k in rows if k in groups and all(len(groups[k].get(label, [])) == 10
                                                   for label in ("authors", "current"))]
    mean_it = {label: statistics.fmean(statistics.fmean(groups[k][label]) for k in keys)
               for label in ("authors", "current")}
    paper_it = statistics.fmean(PAPER_T23[k][3] for k in keys)
    between = sum(min(statistics.fmean(groups[k]["authors"]), statistics.fmean(groups[k]["current"]))
                  <= PAPER_T23[k][3] <= max(statistics.fmean(groups[k]["authors"]),
                                            statistics.fmean(groups[k]["current"])) for k in keys)
    iter_text = (r"Averaged over the %d rows, the paper reports %.1f iterations per run, the authors' version needs "
                 r"%.1f and the current version %.1f; the published value lies between the two versions in %d of "
                 r"the %d rows." % (len(keys), paper_it, mean_it["authors"], mean_it["current"], between, len(keys)))
    subset = (r"which include all %d instances at the limit in the script run" % f["t1_script_limits"]
              if f["t1_lim_subset"] else r"which do not include all instances at the limit in the script run")
    return dict(SAME_ROWS=f["t1_same_limit_rows"], SCRIPT_LIM=f["t1_script_limits"], PAPER_LIM=f["t1_paper_limits"],
                SCRIPT_DEV="%.1f" % (100 * f["t1_script_dev"]), SCRIPT_DP_DEV="%.0f" % (100 * f["t1_script_dp_dev"]),
                F1_LIM=f["t1_limits"]["sos2_gurobi"], SUBSET_TEXT=subset, RATIO_MIN="%.1f" % f["t1_ratio_min"],
                RATIO_MAX="%.1f" % f["t1_ratio_max"], THREADS_TEXT=threads_text,
                BIGM_BELOW_DP=f["t1_bigm_below_dp"], PAPER_TABLE1="\n".join(paper_table1(f)),
                ROWS_SLOWER=slower, ROWS_FASTER=faster, IT_RATIO_MIN="%.1f" % min(it_ratio),
                IT_RATIO_MAX="%.1f" % max(it_ratio), AUTHORS=AUTHORS_COMMIT, AUTH_UNDER=f["dp_under"]["authors"],
                AUTH_N=f["dp_n"]["authors"], AUTH_MAX="%.3f" % f["dp_under_max"]["authors"],
                CUR_UNDER=f["dp_under"]["current"], CUR_N=f["dp_n"]["current"], ITER_TEXT=iter_text,
                PAPER_TABLE23="\n".join(dp_table(f)))


def model_item(f):
    mc = f["models"]
    if not mc:
        return ""
    per = [mc["formulations"][a] for a in s5.ALGORITHMS]
    sep = mc["rebp_separation"]
    total = sum(p["models"] for p in per)
    wrong = sum(len(p["mismatches"]) for p in per)
    return (r"  \item \textbf{Implemented models.} For %d 2PCK instances (the first instance of each Table~1 row and "
            r"%d separation instances obtained from random assignments of the Table~2 and~3 data, using the same code "
            r"path as the experiment), the Gurobi model built by each of the three functions was compared with "
            r"(F1), (F2) and (F3) written directly from the formulas of Section~\ref{sec:formulations}: variables, "
            r"bounds, variable types, objective coefficients, constraint rows and SOS2 sets coincide in %d of %d "
            r"cases. For the %d separation instances, the 2PCK instance passed to the formulations and the constant "
            r"$\sum_j\kappa_j$ coincide with Lemma~\ref{lem:reduction} (%d differences), and $\eta^*$ differs from an "
            r"exact computation (brute force for at most 16 functions, otherwise the paper's $\Omega$-DP) by at most "
            r"%.1e." % (per[0]["models"], sep["instances"], total - wrong, total, sep["instances"],
                        len(sep["mismatches"]), sep["eta_max_abs_diff"]))


def orders(f):
    speedups = f["t1_speedup"]["bigm_gurobi"] + f["t1_speedup"]["bigm_gurobi_three_constraints"]
    lo, hi = (int(math.log10(v)) for v in (min(speedups), max(speedups)))
    words = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
    return words.get(lo, str(lo)) if lo == hi else "%s to %s" % (words.get(lo, str(lo)), words.get(hi, str(hi)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(s5.DEFAULT_OUT))
    args = parser.parse_args()
    out = Path(args.out)
    (out / "report").mkdir(exist_ok=True)
    path = out / "report" / "section5_report.tex"
    s5.write_text_atomic(path, build(out))
    print("wrote", path)


if __name__ == "__main__":
    main()
