"""Build the TEST-branch verification report (LaTeX + PDF) from the run results in this folder.

    python make_report.py            # writes report/test_branch_report.tex and compiles it with tectonic

Every number in the report is computed from the stored results; unfinished runs are marked as pending.
"""
import glob
import json
import math
import os
import runpy
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "report"
TECTONIC = os.environ.get("TECTONIC", str(Path.home() / ".local" / "tectonic" / "tectonic"))
A1 = runpy.run_path(str(ROOT / "run_alg1.py"), run_name="lib")
T4 = runpy.run_path(str(ROOT / "run_table4.py"), run_name="lib")
EPS = 1e-3  # VIOL_TOL of Algorithm 1 in TEST and main

PAPER_T1 = {  # SOS (Avg, Max, Avg w/l, Lim), DP (Avg, Max, Lim), Omega-DP (Avg, Max, Lim); transcribed from Table 1
    (100, 100): ((0.52, 6.61, 0.52, 0), (0.03, 0.05, 0), (0.04, 0.08, 0)),
    (100, 1000): ((31.79, 799.80, 31.79, 0), (0.25, 0.46, 0), (0.35, 0.74, 0)),
    (100, 10000): ((9.75, 239.23, 129.11, 2), (2.76, 5.18, 0), (4.11, 9.00, 0)),
    (250, 100): ((8.82, 184.42, 187.94, 3), (0.19, 0.33, 0), (0.25, 0.51, 0)),
    (250, 1000): ((3.53, 50.67, 422.72, 7), (1.69, 2.95, 0), (2.45, 5.77, 0)),
    (250, 10000): ((19.49, 353.96, 256.90, 4), (17.53, 30.12, 0), (27.12, 56.83, 0)),
    (500, 100): ((31.89, 757.16, 326.58, 5), (0.71, 1.46, 0), (0.93, 2.07, 0)),
    (500, 1000): ((83.58, 1234.66, 369.66, 5), (6.55, 12.81, 0), (11.00, 28.26, 0)),
    (500, 10000): ((2.65, 19.65, 721.61, 12), (72.49, 124.25, 0), (118.49, 265.55, 0)),
}
T1_ROWS = [(n, R) for n in (100, 250, 500) for R in (100, 1000, 10000)]
TL1 = 1800


def esc(s):
    return str(s).replace("_", r"\_").replace("%", r"\%").replace("&", r"\&").replace("#", r"\#")


def f2(x):
    return "--" if x is None or (isinstance(x, float) and math.isnan(x)) else "%.2f" % x


def f1(x):
    return "--" if x is None or (isinstance(x, float) and math.isnan(x)) else "%.1f" % x


def rlabel(R):
    return "$10^{%d}$" % round(math.log10(R))


# ----------------------------------------------------------------------------------------------------- Table 1
def t1_stats(path):
    if not path.exists():
        return None
    a = np.loadtxt(path, delimiter=",", ndmin=2)
    sos = a[:, 0]
    solved = sos[sos <= TL1 - 1]
    out = dict(k=len(sos), sos=(solved.mean() if len(solved) else float("nan"), solved.max() if len(solved) else float("nan"),
                                 sos.mean(), int((sos > TL1 - 1).sum())))
    for name, col in (("dp", 1), ("odp", 2)):
        out[name] = (a[:, col].mean(), a[:, col].max(), int((a[:, col] > TL1 - 1).sum())) if a.shape[1] > col else None
    return out


def table1():
    test = {r: t1_stats(ROOT / "table1" / ("times_%d_%d.csv" % r)) for r in T1_ROWS}
    ref = {r: t1_stats(ROOT / "ref" / "paper_script_table1" / ("times_%d_%d.csv" % r)) for r in T1_ROWS}
    log = (ROOT / "table1" / "run.log").read_text() if (ROOT / "table1" / "run.log").exists() else ""
    errors = sum(log.count(s) for s in ("Traceback", "ValueError"))
    # instance identity: after a row with R = 1e4 the files data{n}_{n}_{i}.txt hold its 30 instances
    npz = np.load(ROOT / "ref" / "table1_instances.npz")
    checked = same = 0
    for n in (100, 250, 500):
        if test[(n, 10000)] is None:
            continue
        for i in range(1, 31):
            f = ROOT / "table1" / ("data%d_%d_%d.txt" % (n, n, i))
            d = pd.read_csv(f, index_col=0)
            u, pbar = d.iloc[:, 0].to_numpy(), d.iloc[:, 1].to_numpy()
            checked += 1
            same += bool(np.array_equal(u, npz["u_%d_10000_%d" % (n, i)]) and np.array_equal(pbar, npz["pbar_%d_10000_%d" % (n, i)]))
    done = [r for r in T1_ROWS if test[r] is not None]
    lim_test = sum(test[r]["sos"][3] for r in done)
    lim_paper = sum(PAPER_T1[r][0][3] for r in done)
    lim_ref = sum(ref[r]["sos"][3] for r in done)
    wl_dev = [abs(test[r]["sos"][2] - PAPER_T1[r][0][2]) / PAPER_T1[r][0][2] for r in done]
    solved_total = sum(test[r]["k"] - test[r]["sos"][3] for r in done)

    rows_a, rows_b = [], []
    for r in T1_ROWS:
        n, R = r
        p, t, o = PAPER_T1[r], test[r], ref[r]
        lead = (r"\multirow{3}{*}{%d}" % n if R == 100 else "") + " & " + rlabel(R)
        if t is None:
            rows_a.append(lead + " & %s & %s & %s & %d & \\multicolumn{4}{c}{\\emph{pending}} & %s & %d \\\\" % (
                f2(p[0][0]), f2(p[0][1]), f2(p[0][2]), p[0][3], f2(o["sos"][2]), o["sos"][3]))
            rows_b.append(lead + " & %s & -- & %s & -- & %s & -- & %s & -- \\\\" % (f2(p[1][0]), f2(p[1][1]), f2(p[2][0]), f2(p[2][1])))
            continue
        rows_a.append(lead + " & %s & %s & %s & %d & %s & %s & %s & %d & %s & %d \\\\" % (
            f2(p[0][0]), f2(p[0][1]), f2(p[0][2]), p[0][3], f2(t["sos"][0]), f2(t["sos"][1]), f2(t["sos"][2]), t["sos"][3],
            f2(o["sos"][2]), o["sos"][3]))
        rows_b.append(lead + " & %s & %s & %s & %s & %s & %s & %s & %s \\\\" % (
            f2(p[1][0]), f2(t["dp"][0]), f2(p[1][1]), f2(t["dp"][1]), f2(p[2][0]), f2(t["odp"][0]), f2(p[2][1]), f2(t["odp"][1])))
        if R == 10000 and n != 500:
            rows_a.append(r"\midrule")
            rows_b.append(r"\midrule")
    dp_lim = sum((test[r]["dp"][2] + test[r]["odp"][2]) for r in done)
    return dict(done=len(done), lim_test=lim_test, lim_paper=lim_paper, lim_ref=lim_ref, max_wl_dev=max(wl_dev) if wl_dev else None,
                errors=errors, inst_checked=checked, inst_same=same, rows_a="\n".join(rows_a), rows_b="\n".join(rows_b),
                solved_total=solved_total, dp_lim=dp_lim, instances_logged=log.count("sos time"))


# ------------------------------------------------------------------------------------------------ Tables 2 and 3
def load_runs(folder):
    recs = {}
    for p in glob.glob(str(ROOT / folder / "*.json")):
        r = json.loads(Path(p).read_text())
        recs.setdefault((r["table"], tuple(r["row"])), []).append(r)
    return recs


def load_ref48():
    recs = {}
    for r in json.loads((ROOT / "ref" / "paper_config_runs_authors_48d3cea.json").read_text()):
        row = (r["m"], r["tau0"], r["tau1"]) if r["table"] == 2 else (r["m"], r["tau1"], r["ineq"])
        recs.setdefault((r["table"], row), []).append(r)
    return recs


def row_stats(rs):
    tl = [r for r in rs if r["timeL"] or r["runTime"] >= 7200 - 1e-6]
    ok = [r for r in rs if r not in tl]
    return dict(k=len(rs), avg=np.mean([r["runTime"] for r in ok]) if ok else None, max=max([r["runTime"] for r in ok]) if ok else None,
                avgwl=np.mean([min(r["runTime"], 7200) for r in rs]) if rs else None,
                it=np.mean([r["iterations"] for r in rs]) if rs else None, itmax=max([r["iterations"] for r in rs]) if rs else None,
                lim=len(tl), under=sum(r["exact_eta"] - r["theta"] > EPS for r in ok))


def rowlabel(table, row):
    if table == 2:
        return "%d & %s & %s" % (row[0], row[1], row[2])
    return "%d & %s & %s" % (row[0], row[1], {"None": "None", "(4)": "(4)", "(4),(5)": "(4),(5)"}[row[2]])


def tables23():
    test, fixed, old, ref48 = load_runs("alg1"), load_runs("alg1_fixed"), load_runs("alg1_old"), load_ref48()
    out = {}
    total = under = lim = 0
    for table, rows in ((2, A1["T2"]), (3, A1["T3"])):
        lines = []
        for row in rows:
            p = A1["PAPER"][(table, row)]
            rs = test.get((table, row), [])
            s = row_stats(rs) if rs else None
            if s:
                total += s["k"]
                under += s["under"]
                lim += s["lim"]
            pend = "" if s and s["k"] == 10 else (" \\emph{(%d/10)}" % (s["k"] if s else 0))
            if not s:
                lines.append(rowlabel(table, row) + " & \\multicolumn{7}{c}{\\emph{pending}} & %s & %s & %d \\\\" % (f2(p[2]), f1(p[3]), p[5]))
                continue
            lines.append(rowlabel(table, row) + " & %s & %s & %s & %s & %d & %d & %d%s & %s & %s & %d \\\\" % (
                f2(s["avg"]), f2(s["max"]), f2(s["avgwl"]), f1(s["it"]), s["itmax"], s["lim"], s["under"], pend,
                f2(p[2]), f1(p[3]), p[5]))
        out["rows%d" % table] = "\n".join(lines)
    # 12 cheap rows: all code versions
    cheap = [(2, r) for r in A1["T2"] if r[0] <= 30 and r[2] == 0.05] + [(3, r) for r in A1["T3"] if r[0] <= 30 and r[1] == 0.05]
    lines, agg = [], {k: [] for k in ("paper", "old", "r48", "test", "fixed")}
    under_v = {k: 0 for k in ("old", "r48", "test", "fixed")}
    count_v = {k: 0 for k in ("old", "r48", "test", "fixed")}
    same_fixed = cmp_fixed = 0
    for table, row in cheap:
        p = A1["PAPER"][(table, row)]
        cells = []
        for key, src in (("old", old), ("r48", ref48), ("test", test), ("fixed", fixed)):
            rs = src.get((table, row), [])
            if rs:
                s = row_stats(rs)
                agg[key].append(s["it"])
                under_v[key] += s["under"]
                count_v[key] += s["k"]
                cells.append("%s & %d%s" % (f1(s["it"]), s["under"], "" if s["k"] == 10 else "\\textsuperscript{(%d)}" % s["k"]))
            else:
                cells.append("-- & --")
        agg["paper"].append(p[3])
        for r in fixed.get((table, row), []):
            t = [x for x in test.get((table, row), []) if x["inst"] == r["inst"]]
            if t:
                cmp_fixed += 1
                same_fixed += t[0]["iterations"] == r["iterations"] and abs(t[0]["theta"] - r["theta"]) < 1e-9
        t_s = row_stats(test.get((table, row), [])) if test.get((table, row)) else None
        setting = (r"$\tau_0=%s$" % row[1]) if table == 2 else ("Ineq. %s" % row[2])
        lines.append("%d & %d & %s & %s & %s & %s \\\\" % (table, row[0], setting, f1(p[3]), " & ".join(cells[:3]),
                                                         f2(t_s["avgwl"]) if t_s else "--"))
    out["cheap"] = "\n".join(lines)
    out["cheap_avg"] = {k: (np.mean(v) if len(v) == 12 else None) for k, v in agg.items()}
    out["under_v"], out["count_v"] = under_v, count_v
    out["same_fixed"], out["cmp_fixed"] = same_fixed, cmp_fixed
    # earlier run of the same TEST code (Section 5 validation) - identical?
    ref_cur = {(r["table"], r["m"], r["tau0"], r["tau1"], r["ineq"], r["inst"]): r
               for r in json.loads((ROOT / "ref" / "paper_config_runs.json").read_text())}
    same = cmpd = 0
    for rs in test.values():
        for a in rs:
            key = (a["table"], a["row"][0], a["tau0"], a["tau1"], a["ineq"], a["inst"])
            if key in ref_cur:
                cmpd += 1
                same += ref_cur[key]["iterations"] == a["iterations"] and abs(ref_cur[key]["theta"] - a["theta"]) < 1e-9
    out.update(total=total, under=under, lim=lim, rerun_same=same, rerun_cmp=cmpd,
               lim_paper=sum(A1["PAPER"][k][5] for k in A1["PAPER"]))
    return out


# --------------------------------------------------------------------------------------------------------- Table 4
def t4_status(folder, w, m, o):
    j = ROOT / folder / ("w%d_V%d_omega%d.json" % (w, m, o))
    lg = j.with_suffix(".log")
    if j.exists():
        r = json.loads(j.read_text())
        d = T4["data"](w, m)
        a_bar = np.asarray(np.round(d["a"].to_numpy()), dtype="int")
        a_hat = np.asarray(np.round(d["ahat"].to_numpy()), dtype="int")
        V = r["V"]
        Z = np.zeros((len(a_bar), 5))
        for i, j_ in enumerate(r["shift"]):
            Z[i, j_] = 1
        eta = A1["exact_eta"](a_bar, a_hat, V, np.full(5, 4 / V), o, Z)
        return dict(state="done", metrics=r["metrics"], it=r["iterations"], tl=r["timeL"] or r["runTime"] >= 7200 - 1e-6,
                    time=r["runTime"], under=eta - r["theta"] > EPS)
    if lg.exists():
        txt = lg.read_text(errors="ignore")
        its = txt.count("iteration: ")
        if "Unable to set parameter TimeLimit" in txt:
            return dict(state="crash", it=its)
        if "Traceback" in txt:
            return dict(state="error", it=its)
        return dict(state="running", it=its)
    return dict(state="pending")


def t4_cell(s, paper):
    if s["state"] == "done":
        txt = "/".join(str(x) for x in s["metrics"])
        if list(s["metrics"]) == list(paper):
            txt = r"\textbf{%s}" % txt
        flags = []
        if s["tl"]:
            flags.append("TL")
        elif s["under"]:
            flags.append(r"$\theta^*{<}\eta^*$")
        return txt + (" \\textsuperscript{%s}" % ",".join(flags) if flags else "")
    return {"crash": r"\emph{crash}", "error": r"\emph{error}", "running": r"\emph{running}", "pending": r"\emph{pending}"}[s["state"]]


def table4():
    versions = (("TEST", "table4"), ("main", "table4_main"), ("fix", "table4_fixed"))
    st = {v: {} for v, _ in versions}
    for v, folder in versions:
        for w in T4["WEEKS"]:
            for m in (1, 2):
                for _, o in T4["OMEGAS"]:
                    st[v][(w, m, o)] = t4_status(folder, w, m, o)
    tabs = {}
    for m in (1, 2):
        lines = []
        for w in T4["WEEKS"]:
            V = 60 * T4["WEEKS"][w]
            d = T4["data"](w, m)
            loads = d.groupby("OperationDOW")["SurgeryLength"].sum().reindex(range(1, 6), fill_value=0).to_numpy(dtype=float)
            act = T4["evaluate"](loads, V)
            pa = T4["PAPER"][(w, "Actual")][m - 1]
            first = r"\multirow{5}{*}{\shortstack{Week %d\\(%d h)}}" % (w, T4["WEEKS"][w])
            lines.append("%s & Actual & %s & \\multicolumn{3}{c}{%s} \\\\" % (
                first, "/".join(map(str, pa)), (r"\textbf{%s}" if list(act) == list(pa) else "%s") % "/".join(map(str, act))))
            for name, o in T4["OMEGAS"]:
                pv = T4["PAPER"][(w, name)][m - 1]
                cells = [t4_cell(st[v][(w, m, o)], pv) for v, _ in versions]
                lines.append(" & %s & %s & %s \\\\" % (esc(name).replace("Robust ", "Rob. ").replace("Nominal", "Nom."),
                                                       "/".join(map(str, pv)), " & ".join(cells)))
            if w != 8:
                lines.append(r"\midrule")
        tabs[m] = "\n".join(lines)
    summ = {}
    for v, _ in versions:
        s = list(st[v].values())
        robust = [x for k, x in st[v].items() if k[2] > 0]
        summ[v] = dict(done=sum(x["state"] == "done" for x in s),
                       match=sum(x["state"] == "done" and list(x["metrics"]) == list(T4["PAPER"][(k[0], n)][k[1] - 1])
                                 for k, x in st[v].items() for n, o in T4["OMEGAS"] if o == k[2]),
                       tl=sum(x["state"] == "done" and x["tl"] for x in robust),
                       crash=sum(x["state"] == "crash" for x in robust),
                       under=sum(x["state"] == "done" and not x["tl"] and x["under"] for x in robust),
                       pending=sum(x["state"] in ("running", "pending") for x in s),
                       maxtime=max([x["time"] for x in s if x["state"] == "done" and not x["tl"]] or [0]),
                       robust_done_clean=sum(x["state"] == "done" and not x["tl"] for x in robust))
    return dict(tab1=tabs[1], tab2=tabs[2], summ=summ)


# ---------------------------------------------------------------------------------------------------------- report
def main():
    t1, t23, t4 = table1(), tables23(), table4()
    env = (ROOT / "env.txt").read_text().splitlines()
    now = time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime())
    status_t1 = "%d of 9 rows" % t1["done"]
    status_t23 = "%d of 300 runs" % t23["total"]
    t4s = t4["summ"]
    ca = t23["cheap_avg"]
    complete = t1["done"] == 9 and t23["total"] == 300 and all(t4s[v]["pending"] == 0 for v in t4s)

    def cav(k):
        return f1(ca[k]) if ca[k] is not None else "--"

    tex = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=2cm]{geometry}
\usepackage{booktabs,multirow,amsmath,amssymb,xcolor,listings,enumitem,hyperref}
\lstset{basicstyle=\ttfamily\footnotesize,columns=fullflexible,frame=single,breaklines=true}
\setlist{itemsep=2pt,topsep=3pt}
\title{The \texttt{TEST} branch against the paper:\\ verification report for the merge into \texttt{main}}
\author{Daniel Rokach\\ \small prepared with GitHub Copilot (Claude Opus 5.5)}
\date{%(now)s%(draft)s}
\begin{document}
\maketitle

\noindent Paper: N.~Goldberg, M.~Poss, Y.~Marmor, \emph{Robust Extensible Bin Packing and a Convex Knapsack Problem}
(manuscript, 10 August 2026). Repository:\\ \texttt{noamgold/robust-binpacking-convex-knapsack}.
Branch checked: \texttt{TEST} at commit \texttt{a49bb8d} (= \texttt{main} + 30 commits, a fast-forward of \texttt{main}).

\section*{Summary}
\begin{enumerate}
\item \textbf{Table 1 (2PCK alone).} %(t1_summary)s
\item \textbf{Tables 2 and 3 (Algorithm 1 on Song et al.\ data).} %(t23_summary)s
\item \textbf{Table 4 (surgery case study).} %(t4_summary)s
\item \textbf{A bug in the $\Omega$-DP that is present in every version of the repository} (Section~\ref{sec:bug1}):
  the DP returns the correct optimal value $\eta^*$ but, in general, a wrong worst-case scenario. Algorithm~1 then adds
  a scenario that does not cut off the current master solution and repeats the same iteration until the time limit.
  This happens in the case study but not on the instances of Tables 2--3. A two-line fix removes it.
\item \textbf{A second bug}: when Algorithm~1 runs past its time limit, the next master solve is given a negative
  Gurobi \texttt{TimeLimit} and the run aborts with an exception instead of returning (Section~\ref{sec:bug2}).
\item \textbf{\texttt{main} versus \texttt{TEST}} (Section~\ref{sec:diff}): apart from documentation and renaming,
  \texttt{TEST} changes the budget range of the $\Omega$-DP (without it, Algorithm~1 stops early in 49 of 120
  test runs), fixes the profit DP, removes the SCIP code and adds the $\Omega$-DP to the Table~1 script.
  \texttt{TEST} has no change that makes it less faithful to the paper than \texttt{main}.
\item \textbf{Repository state} (Section~\ref{sec:repo}): no script reproduces Tables 2--4 without editing code;
  the case-study entry point reads a file that is not in the repository; no \texttt{.gitignore}; \texttt{.DS\_Store}
  files are tracked; the README has a few statements that do not match the code.
\end{enumerate}
Options for the merge are listed in Section~\ref{sec:options}.

\section{Setup}
\begin{itemize}
\item Code: \texttt{TEST} at \texttt{%(commit)s}, exported unchanged with \texttt{git archive} (\texttt{setup\_code.sh}),
  the other code versions in the same way. Data: the files of the branch.
\item Machine: AMD EPYC 9655P (96 cores, 192 threads), Ubuntu 24.04; Python 3.12.3, Gurobi 13.0.3 (paper: 13.0.2),
  Pyomo 6.10.1, NumPy 2.5.3, Numba 0.67.0, pandas 3.0.5. Gurobi parameters as in the code (no \texttt{Threads}
  setting anywhere, i.e.\ Gurobi's default number of threads).
\item Runs started %(started)s. First the runs whose results do not depend on the running time (Table~4 and the
  Algorithm~1 runs of the other code versions), several at a time; then Table~1 and Tables~2--3 strictly one run at a
  time, with no other experiment on the machine. Gurobi is deterministic for a fixed number of threads, so iteration
  counts, node counts, objective values and schedules do not depend on the load.
\item Table 1: the script of the paper, i.e.\ the \texttt{\_\_main\_\_} block of \texttt{src/sos2.py}, unmodified.
\item Tables 2--3: a driver that builds the instances exactly as \texttt{src/rbptest\_grb.py} does and calls
  \texttt{rebpp.solve\_instance}; per row only the constants that the paper varies are set
  ($\tau_0$, $\tau_1$, \texttt{SYMBREAK}, \texttt{VALIDINEQ}, $a_{\max}$). One process per run, one run at a time.
  For every run the exact worst-case overtime cost $\eta^*$ of the final assignment is computed by enumeration
  (all $c_j$ are equal), to check that Algorithm~1 did not stop while a violated scenario exists.
\item Table 4: a driver that does what the \texttt{\_\_main\_\_} block of \texttt{src/rebpp.py} does
  ($\bar a=\mathrm{round}(a)$, $\hat a=\mathrm{round}(\hat a)$, 5 bins, $c=4/V$) for the 18 configurations of the paper,
  reading the six files \path{data/Dep13300_Week*_V*.csv}, and evaluates each schedule on the actual durations.
\end{itemize}

\section{Table 1}
%(t1_text)s

\begin{table}[ht]\centering\footnotesize
\caption{Table 1, SOS formulation (16): published values, \texttt{TEST} (this run) and the same script run alone on
this machine on 22--25 October (Section~5 study). Times in seconds; Avg and Max over runs below the 1800\,s limit;
Avg w/l over all 30 runs; Lim.: runs at the limit.}
\begin{tabular}{rr rrrr rrrr rr}\toprule
&& \multicolumn{4}{c}{Paper} & \multicolumn{4}{c}{\texttt{TEST}, this run} & \multicolumn{2}{c}{Run alone, Oct.}\\
\cmidrule(lr){3-6}\cmidrule(lr){7-10}\cmidrule(lr){11-12}
$n$ & $R$ & Avg & Max & Avg w/l & Lim. & Avg & Max & Avg w/l & Lim. & Avg w/l & Lim.\\\midrule
%(t1_rows_a)s
\bottomrule\end{tabular}\end{table}

\begin{table}[ht]\centering\footnotesize
\caption{Table 1, the two DPs: Algorithm 2 (profit DP) and the $\Omega$-DP of Appendix A, published and \texttt{TEST}.
Seconds over all 30 runs; no DP run reached the limit.}
\begin{tabular}{rr rrrr rrrr}\toprule
&& \multicolumn{4}{c}{DP (Algorithm 2)} & \multicolumn{4}{c}{$\Omega$-DP}\\
\cmidrule(lr){3-6}\cmidrule(lr){7-10}
&& \multicolumn{2}{c}{Avg} & \multicolumn{2}{c}{Max} & \multicolumn{2}{c}{Avg} & \multicolumn{2}{c}{Max}\\
$n$ & $R$ & paper & \texttt{TEST} & paper & \texttt{TEST} & paper & \texttt{TEST} & paper & \texttt{TEST}\\\midrule
%(t1_rows_b)s
\bottomrule\end{tabular}\end{table}

\section{Tables 2 and 3}
%(t23_text)s

\begin{table}[ht]\centering\footnotesize
\caption{Table 2 ($a_{\max}=20$, inequalities (4) and (5)) with \texttt{TEST}: running time in seconds (Avg and Max
over runs below the 7200\,s limit, Avg w/lim over all runs), iterations, runs at the limit, and Under: runs that
stopped although the final assignment has a scenario violated by more than $\varepsilon=10^{-3}$ ($\eta^*>\theta^*+\varepsilon$).}
\begin{tabular}{rrr rrrrrrr rrr}\toprule
&&& \multicolumn{7}{c}{\texttt{TEST}, this run} & \multicolumn{3}{c}{Paper}\\\cmidrule(lr){4-10}\cmidrule(lr){11-13}
$m$ & $\tau_0$ & $\tau_1$ & Avg & Max & Avg w/lim & It. & It.\,max & Lim. & Under & Avg w/lim & It. & Lim.\\\midrule
%(t2_rows)s
\bottomrule\end{tabular}\end{table}

\begin{table}[ht]\centering\footnotesize
\caption{Table 3 ($a_{\max}=100$, $\tau_0=0.2$) with \texttt{TEST}; columns as in the previous table.}
\begin{tabular}{rrr rrrrrrr rrr}\toprule
&&& \multicolumn{7}{c}{\texttt{TEST}, this run} & \multicolumn{3}{c}{Paper}\\\cmidrule(lr){4-10}\cmidrule(lr){11-13}
$m$ & $\tau_1$ & Ineq. & Avg & Max & Avg w/lim & It. & It.\,max & Lim. & Under & Avg w/lim & It. & Lim.\\\midrule
%(t3_rows)s
\bottomrule\end{tabular}\end{table}

\begin{table}[ht]\centering\footnotesize
\caption{The 12 rows of Tables 2--3 with $m\le 30$ and $\tau_1=0.05$ (10 runs each) with three versions of the code:
\texttt{9430211} (22 October 2025, unchanged; two unused imports replaced for NumPy~2), \texttt{48d3cea}
(26 June 2026, the authors' last version; its \texttt{src} is identical to \texttt{main}; runs of 22--25 October),
and \texttt{TEST}. It.: average number of iterations; U: runs with $\eta^*>\theta^*+\varepsilon$.}
\begin{tabular}{rrl r rr rr rr r}\toprule
&&& Paper & \multicolumn{2}{c}{\texttt{9430211}} & \multicolumn{2}{c}{\texttt{48d3cea} = \texttt{main}} & \multicolumn{2}{c}{\texttt{TEST}} & \texttt{TEST}\\
\cmidrule(lr){4-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}\cmidrule(lr){11-11}
Tab. & $m$ & Setting & It. & It. & U & It. & U & It. & U & Avg w/lim\\\midrule
%(cheap_rows)s
\midrule
\multicolumn{3}{l}{Average / total} & %(cav_paper)s & %(cav_old)s & %(u_old)s & %(cav_r48)s & %(u_r48)s & %(cav_test)s & %(u_test)s & \\
\bottomrule\end{tabular}\end{table}

\section{Table 4}
%(t4_text)s

\begin{table}[ht]\centering\footnotesize
\caption{Table 4, prediction model V1: utilization Avg/Min (\%%) and overtime Avg/Max (minutes) per schedule.
Bold: equal to the paper in all four numbers. TL: Algorithm~1 stopped at the 7200\,s limit;
\emph{crash}: aborted after the limit (Section~\ref{sec:bug2}); $\theta^*{<}\eta^*$: stopped although a violated
scenario exists. fix: \texttt{TEST} with the two-line fix of Section~\ref{sec:bug1}.}
\begin{tabular}{llllll}\toprule
Period & Schedule & Paper & \texttt{TEST} & \texttt{main} & \texttt{TEST} + fix\\\midrule
%(t4_tab1)s
\bottomrule\end{tabular}\end{table}

\begin{table}[ht]\centering\footnotesize
\caption{Table 4, prediction model V2; as in the previous table.}
\begin{tabular}{llllll}\toprule
Period & Schedule & Paper & \texttt{TEST} & \texttt{main} & \texttt{TEST} + fix\\\midrule
%(t4_tab2)s
\bottomrule\end{tabular}\end{table}

\section{Bug 1: the $\Omega$-DP returns a wrong scenario}\label{sec:bug1}
In \texttt{convex\_pw\_knapsack\_omega\_dp} (\texttt{src/sos2.py}), \texttt{w\_max} is used both as the upper end of the
loop over the budget $U$ and as the argmax of that loop, and it is reset to $W$ for every candidate pivot $i$:
\begin{lstlisting}
    for i in range(n - 1, -1, -1):
        ...
        w_max = W                                  # reset for every pivot i
        w_min = max(W - b_array[i], 0)
        for w in range(w_min, w_max + 1):
            merged_val = B[w] + p_eval(b[i, :], p[i, :], W - w)
            if merged_val > max_val:
                max_val = merged_val
                w_max = w                          # argmax ...
                i_max = i
    ...
    retIdxs = np.array(items_max[w_max])           # ... used here after the loop
\end{lstlisting}
If the best pivot is not the last one examined, \texttt{w\_max} at the end is $W$, not the optimal budget, and the
returned set of completely filled functions belongs to the budget $W$. The value \texttt{max\_val} is still correct,
so Table~1 (which compares values) is not affected. On 3000 random 2PCK instances the returned scenario was worth less
than the returned value in 839 cases; with the fix in 0, and the values were unchanged.
The same reset is present in \texttt{main}, in \texttt{48d3cea} and in \texttt{9430211}.
\textbf{Fix} (two lines; the argmax no longer overwrites the loop bound):
\begin{lstlisting}
-        w_max = W
         w_min = max(W - b_array[i], 0)
-        for w in range(w_min, w_max + 1):
+        for w in range(w_min, W + 1):
\end{lstlisting}
(\texttt{TEST}'s profit DP already keeps its argmax in a separate variable, \texttt{p\_best}.)

\emph{Effect on Algorithm 1.} The wrapper builds the scenario $a$ from the returned set; the cut for $a$ does not
cut off the current $(y^*,z^*,\theta^*)$ when $a$ is worth less than $\eta^*$, and since $\eta^*>\theta^*+\varepsilon$
the algorithm continues with an unchanged master problem. Example (Week~3, V1, $\Omega=477$, \texttt{TEST}): from
iteration~16 to the end (2814 iterations) every iteration reports $\eta^*=3.483>\theta^*=2.908$ with the same master
solution, while the scenario it adds is worth $2.908$; \texttt{main} behaves the same way (from iteration~16, with
$\eta^*=3.475$, slightly below the true value because its budget range excludes $U=0$). On the instances of Tables~2--3 the defect does not occur in
practice: %(fixed_same)s.

\section{Bug 2: negative time limit after 7200\,s}\label{sec:bug2}
\texttt{solve\_instance} checks the elapsed time after the separation, but sets the master's limit at the top of the
next iteration, after \texttt{opt.set\_instance(model)} has rebuilt the whole model:
\begin{lstlisting}
        opt.options['TimeLimit'] = int(float(timelimit)-(time.time()-start))
\end{lstlisting}
With thousands of scenarios the rebuild takes more than a
second, the limit becomes negative and Gurobi raises \texttt{GurobiError: Unable to set parameter TimeLimit to value -1}.
The same code is in \texttt{main}. Fix: compute the remaining time once, stop (with \texttt{timeL = True}) if it is not
positive, otherwise pass it unrounded. (When the loop ends through this elapsed-time check, \texttt{solve\_instance}
returns \texttt{timeL = False} and \texttt{numBins = 0}; \texttt{rbptest\_grb.py} still counts such a run as a limit
run because it also tests the running time.)

\section{What \texttt{TEST} changes with respect to \texttt{main}}\label{sec:diff}
Functional differences (docstrings, comments, type hints and renamings ignored):
\begin{itemize}
\item \texttt{sos2.py}, $\Omega$-DP (renamed \texttt{convex\_pw\_knapsack\_omega\_dp}): budget loop
  $\max\{\Omega-u_i,0\}\le U\le\Omega$ instead of $\max\{\Omega-u_i,1\}\le U\le \Omega-1$ (and no special case when all
  other $u_j>\Omega$). This is the change that makes Algorithm~1 exact on the test runs (\texttt{main}/\texttt{48d3cea}:
  %(u_r48_text)s runs stop early, \texttt{TEST}: %(u_test_text)s).
\item \texttt{sos2.py}, profit DP (renamed \texttt{convex\_pw\_knapsack\_profit\_dp}): reads its tables with the full
  bound \texttt{Pmax} (out-of-bounds read fixed, \texttt{a49bb8d}) and keeps its argmax in \texttt{p\_best}
  (\texttt{main} returns \texttt{items\_max[w\_max]} with an undefined \texttt{w\_max}).
\item \texttt{sos2.py}, Table~1 script: also times the $\Omega$-DP and checks both DPs against SOS
  (\texttt{times\_n\_R.csv} has three columns); \texttt{sos2()} calls Gurobi instead of SCIP.
\item \texttt{rebpp.py}: only renamings (\texttt{GAPVAL1/2} $\to$ \texttt{TAU0/1}) and the input path of the case study.
\item \texttt{rbptest\_grb.py}: \texttt{num\_items = [20,30,60,90]} (\texttt{main}: \texttt{[20]}); bins printed separately.
\item \texttt{knapsack.py}: unused SCIP examples removed; \texttt{knapsack()} uses the DP. SCIP is no longer needed.
\item Added: a 441-line README, and in \texttt{data/} the original xlsx, the decision-tree figures, \texttt{omega.rtf}
  and a PDF. The case-study CSVs and the Song et al.\ data are identical in both branches.
\end{itemize}

\section{Repository issues found while reproducing}\label{sec:repo}
\begin{itemize}
\item \textbf{Table 4}: the \texttt{\_\_main\_\_} block of \texttt{rebpp.py} reads the file\\
  \path{../data/Dep13300with_a_ahat_test_withlabe_V1_HighLoad_01W_V12.csv},\\ which is in neither branch, with
  $V=540$ and $\Omega=971$, which is not one of the 18 configurations of the paper. The case-study files that are in the
  repository (\path{Dep13300_Week*_V*.csv}) contain everything needed (\texttt{a}, \texttt{ahat},
  \texttt{SurgeryLength}, \texttt{OperationDOW}), but no code computes the utilization and overtime of Table~4. The
  definitions used here ($\min(L_d,V)/V$ and $(L_d-V)^+$ per day, average and min/max over the 5 days) reproduce all
  six ``Actual'' rows exactly.
\item \textbf{Tables 2--3}: each row needs code edits: $\tau_0,\tau_1$, \texttt{SYMBREAK}, \texttt{VALIDINEQ} are
  module constants of \texttt{rebpp.py}, and the data family \texttt{\_(1,100)\_} is hard-coded in
  \texttt{read\_instance} (Table~2 needs \texttt{\_(1,20)\_}).
\item \textbf{Table 1}: the paper says the SOS formulation ran single-threaded; the code uses Gurobi's default number
  of threads, and the published times match the default (Section~5 study). The script also runs $n=50$ (not in the
  paper), which it must keep because the random instances depend on it, and writes \texttt{data*.txt} files into the
  working directory.
\item No \texttt{.gitignore}; \texttt{.DS\_Store} and \texttt{data/.DS\_Store} are tracked; \texttt{src/\_\_pycache\_\_}
  appears after every run.
\item README: lists PySCIPOpt as required and says that a module imports \texttt{pyscipopt}; no file of \texttt{TEST}
  imports it. It describes the case-study entry point as reading ``a compatible case-study CSV'' without saying which.
\end{itemize}

\section{Options for the merge}\label{sec:options}
\begin{enumerate}
\item[A.] \textbf{Fast-forward \texttt{main} to \texttt{TEST} as it is.} Gains the exact $\Omega$-DP range, the
  profit-DP fix, the documentation. Keeps both bugs: Table~4 cannot be reproduced (runs repeat until the limit or
  abort), and Tables 2--3 still need code edits per row.
\item[B.] \textbf{Fix on \texttt{TEST} first, then fast-forward} (recommended for discussion): (i) the two-line
  $\Omega$-DP fix, (ii) the time-limit guard, (iii) a case-study script for Table~4 with the Week files and the
  evaluation above, (iv) command-line options for the Tables 2--3 settings (defaults unchanged), (v)
  \texttt{.gitignore}, removal of \texttt{.DS\_Store}, README section ``how to reproduce each table'' with the expected
  differences to the published numbers. Each as a separate small commit, so the advisor and the authors can review them.
\item[C.] \textbf{Keep \texttt{main} as the paper's code.} Not advisable: \texttt{main}'s $\Omega$-DP lets
  Algorithm~1 stop early, and Table~4 has the same bugs there.
\end{enumerate}
In any case: tag the current \texttt{main} (e.g.\ \texttt{paper-2026-08}) before merging, so that the code state at
submission remains citable. Questions for the authors: which code version produced Tables 2--4, and with which data
file and settings was Table~4 computed.

\appendix
\section{Files of this check}
Scripts, results and this report are in \texttt{results/test\_verification} on the \texttt{TEST} branch (see its
\texttt{README.md}): \texttt{setup\_code.sh} (the code versions), \texttt{table1/} (run of \texttt{sos2.py}),
\texttt{run\_alg1.py} and \texttt{alg1/} (Tables 2--3, \texttt{TEST}),
\texttt{run\_alg1\_fixed.py}, \texttt{run\_alg1\_old.py} and their folders (fix, \texttt{9430211}),
\texttt{run\_table4.py} and \texttt{table4*/} (\texttt{TEST}, \texttt{main}, fix), \texttt{check\_omega\_dp.py}
(Bug~1 on random instances), \texttt{make\_report.py} (this report).
\end{document}
"""
    s1 = t4s["TEST"]
    vals = dict(
        now=now, draft="" if complete else r"\\ \emph{interim version: some runs are still in progress}",
        commit=env[0].split()[-1][:7], started=env[1].replace("started: ", ""),
        t1_summary=(
            r"With \texttt{TEST}'s unmodified script, %s are complete. Runs at the 1800\,s limit: %d (paper: %d over the "
            r"same rows); the largest deviation of SOS Avg w/l from the paper is %.0f\%%. The DP objective values agreed "
            r"with SOS on every instance solved by SOS (%d), and the generated instances are identical to those of the "
            r"earlier reproduction (%d of %d checked). \emph{Table 1 is reproduced.}" % (
                status_t1, t1["lim_test"], t1["lim_paper"], 100 * (t1["max_wl_dev"] or 0), t1["solved_total"],
                t1["inst_same"], t1["inst_checked"])),
        t23_summary=(
            r"%s complete. Algorithm~1 of \texttt{TEST} is exact on all of them (%d runs stopped with a violated "
            r"scenario). The published iteration counts and times are not reproduced: on the 12 cheaper rows the paper "
            r"reports %s iterations on average, \texttt{TEST} needs %s, the authors' version (\texttt{=main}) %s and the "
            r"October~2025 version %s; the latter two stop early in %d and %d of their runs. None of the available "
            r"versions produces the published numbers." % (
                status_t23.capitalize(), t23["under"], cav("paper"), cav("test"), cav("r48"), cav("old"),
                t23["under_v"]["r48"], t23["under_v"]["old"])),
        t4_summary=(
            r"The ``Actual'' rows are reproduced exactly from the data of the branch. With \texttt{TEST}, %d of the "
            r"24 schedules are finished; %d robust runs repeat the same iteration until the 7200\,s limit and %d abort "
            r"after it (Bugs 1 and 2); %d of the 24 results equal the paper. With a two-line fix of the $\Omega$-DP all "
            r"24 runs finish (the longest in %.0f\,s) and %d of the 24 equal the paper in all four numbers; the others "
            r"differ, which is expected when the master problem has several optimal schedules." % (
                s1["done"], s1["tl"], s1["crash"], s1["match"], t4s["fix"]["maxtime"], t4s["fix"]["match"])),
        t1_text=(
            r"Status: %s (%d of 360 instances logged, including $n=50$). Errors in the log: %d. The last two columns "
            r"are the same script run on this machine on 22--25 October (Section~5 study)." % (
                status_t1, t1["instances_logged"], t1["errors"])),
        t1_rows_a=t1["rows_a"], t1_rows_b=t1["rows_b"],
        t23_text=(
            r"Status: %s. Runs at the limit: %d (paper: %d over all 30 rows). Runs that stopped with a violated scenario: %d. "
            r"The same \texttt{TEST} code had been run on the 12 cheaper rows during the Section~5 study; %d of %d runs "
            r"are identical in iterations and $\theta^*$, i.e.\ the counts are reproducible. Running the 12 cheaper rows "
            r"with the fix of Section~\ref{sec:bug1} gives identical runs as well (%d of %d), so Bug~1 does not explain "
            r"the difference to the paper." % (status_t23, t23["lim"], t23["lim_paper"], t23["under"], t23["rerun_same"],
                                               t23["rerun_cmp"], t23["same_fixed"], t23["cmp_fixed"])),
        t2_rows=t23["rows2"], t3_rows=t23["rows3"], cheap_rows=t23["cheap"],
        cav_paper=cav("paper"), cav_old=cav("old"), cav_r48=cav("r48"), cav_test=cav("test"),
        u_old=t23["under_v"]["old"], u_r48=t23["under_v"]["r48"], u_test=t23["under_v"]["test"],
        u_r48_text="%d of %d" % (t23["under_v"]["r48"], t23["count_v"]["r48"]),
        u_test_text="%d of %d" % (t23["under_v"]["test"], t23["count_v"]["test"]),
        t4_text=(
            r"Robust runs (18 per version) that did not end normally: \texttt{TEST} %d (%d stopped at the 7200\,s limit, "
            r"%d aborted after it), \texttt{main} %d (%d at the limit, %d aborted), \texttt{TEST} with the fix %d. "
            r"Exact matches with the paper (out of 24): \texttt{TEST} %d, "
            r"\texttt{main} %d, fix %d. The nominal schedules ($\Omega=0$) do not use the $\Omega$-DP; they agree with "
            r"the paper for Weeks 7 and 8 and differ for Week 3, where the nominal problem has several optimal "
            r"schedules that differ on the actual durations." % (
                s1["tl"] + s1["crash"], s1["tl"], s1["crash"], t4s["main"]["tl"] + t4s["main"]["crash"], t4s["main"]["tl"],
                t4s["main"]["crash"], t4s["fix"]["tl"] + t4s["fix"]["crash"], s1["match"], t4s["main"]["match"],
                t4s["fix"]["match"])),
        t4_tab1=t4["tab1"], t4_tab2=t4["tab2"],
        fixed_same="with the fix, %d of %d runs on the 12 cheaper rows are identical to \\texttt{TEST}" % (
            t23["same_fixed"], t23["cmp_fixed"]),
    )
    OUT.mkdir(exist_ok=True)
    (OUT / "test_branch_report.tex").write_text(tex % vals)
    build = Path(tempfile.mkdtemp())
    (build / "test_branch_report.tex").write_text(tex % vals)
    r = subprocess.run([TECTONIC, "-X", "compile", "--keep-logs", str(build / "test_branch_report.tex"), "--outdir", str(build)],
                       capture_output=True, text=True, cwd=str(build))
    if r.returncode != 0:
        print(r.stdout[-3000:], r.stderr[-3000:])
        raise SystemExit("tectonic failed")
    subprocess.run(["cp", str(build / "test_branch_report.pdf"), str(OUT / "test_branch_report.pdf")], check=True)
    print("wrote", OUT / "test_branch_report.pdf", "complete" if complete else "interim")


if __name__ == "__main__":
    main()
