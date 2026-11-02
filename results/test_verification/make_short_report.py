"""Short summary report: TEST vs the paper, with B&B node counts, bugs in main/TEST and options.

    python make_short_report.py     # writes report/test_branch_summary.{tex,pdf}

Node counts: TEST's own (table1/nodes.jsonl and the master_nodes_* fields of alg1/*.json) where available; until then
the Section 5 counts (SOS formulation with 1 thread; Algorithm 1 master with SOS2 separation) are shown next to them.
"""
import gzip
import json
import runpy
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
M = runpy.run_path(str(ROOT / "make_report.py"), run_name="lib")
A1, T4 = M["A1"], M["T4"]
f1, f2, rlabel = M["f1"], M["f2"], M["rlabel"]
T1_N = (50, 100, 250, 500)
T1_R = (100, 1000, 10000)


def fnodes(x):
    if x is None:
        return r"\emph{pend.}"
    return "{:,.0f}".format(x)


# ------------------------------------------------------------------------------------------------- node data
def s5_records():
    with gzip.open(ROOT / "ref" / "s5_runs.jsonl.gz", "rt") as fh:
        return [json.loads(line) for line in fh]


def t1_nodes():
    """TEST rerun: one Gurobi solve per instance, in the order of the script (n=50 first)."""
    test = {}
    p = ROOT / "table1" / "nodes.jsonl"
    lines = p.read_text().splitlines() if p.exists() else []
    k = 0
    for n in T1_N:
        for R in T1_R:
            vals = []
            for _ in range(30):
                if k < len(lines):
                    vals.append(json.loads(lines[k])["nodes"])
                k += 1
            if n != 50:
                test[(n, R)] = (np.mean(vals), max(vals)) if len(vals) == 30 else None
    s5 = {}
    for r in S5:
        if r["table"] == 1 and r["alg"] == "sos2_gurobi":
            s5.setdefault((r["n"], r["R"]), []).append(r["grb_nodes"])
    s5 = {k: (np.mean(v), max(v)) for k, v in s5.items()}
    return test, s5, len(lines)


def alg1_nodes():
    test = {k: v for k, v in M["load_runs"]("alg1").items()}
    s5 = {}
    for r in S5:
        if r["table"] in (2, 3) and r["alg"] == "sos2_gurobi" and r.get("master_nodes_total") is not None:
            row = (r["m"], r["tau0"], r["tau1"]) if r["table"] == 2 else (r["m"], r["tau1"], r["ineq"])
            s5.setdefault((r["table"], row), []).append(r["master_nodes_total"])
    return test, {k: np.mean(v) for k, v in s5.items()}


S5 = s5_records()


# ------------------------------------------------------------------------------------------------------ main
def main():
    t1n_test, t1n_s5, t1n_lines = t1_nodes()
    a1n_test, a1n_s5 = alg1_nodes()
    test = M["load_runs"]("alg1")
    t1 = {r: M["t1_stats"](ROOT / "table1" / ("times_%d_%d.csv" % r)) for r in M["T1_ROWS"]}
    P1 = M["PAPER_T1"]
    nodes_t1_done = sum(v is not None for v in t1n_test.values())
    nodes_a1_done = sum(len(v) for v in a1n_test.values())
    complete = nodes_t1_done == 9 and nodes_a1_done == 300

    def a1_nodes_avg(table, row):
        rs = a1n_test.get((table, row), [])
        return np.mean([r["master_nodes_total"] for r in rs]) if len(rs) == 10 else None

    # ---------------------------------------------------------------- verdict numbers
    lim1_p = sum(P1[r][0][3] for r in M["T1_ROWS"])
    lim1_t = sum(t1[r]["sos"][3] for r in M["T1_ROWS"])
    dev1 = max(abs(t1[r]["sos"][2] / P1[r][0][2] - 1) for r in M["T1_ROWS"])
    verdict = {}
    for table, rows in ((2, A1["T2"]), (3, A1["T3"])):
        st = {row: M["row_stats"](test[(table, row)]) for row in rows}
        ratio = [st[row]["it"] / A1["PAPER"][(table, row)][3] for row in rows]
        verdict[table] = dict(lim_p=sum(A1["PAPER"][(table, row)][5] for row in rows), lim_t=sum(s["lim"] for s in st.values()),
                              med=np.median(ratio), within=sum(0.8 < x < 1.2 for x in ratio), under=sum(s["under"] for s in st.values()))
    t4 = M["table4"]()["summ"]

    # ---------------------------------------------------------------- compact Table 1
    rows1 = []
    for (n, R) in M["T1_ROWS"]:
        s, p = t1[(n, R)], P1[(n, R)]
        lead = (r"\multirow{3}{*}{%d}" % n if R == 100 else "") + " & " + rlabel(R)
        tn, sn = t1n_test.get((n, R)), t1n_s5.get((n, R))
        rows1.append(lead + " & %s & %s & %d & %d & %s & %s & %s & %s & %s & %s \\\\" % (
            f2(p[0][2]), f2(s["sos"][2]), p[0][3], s["sos"][3], fnodes(tn[0] if tn else None), fnodes(sn[0] if sn else None),
            f2(p[1][0]), f2(s["dp"][0]), f2(p[2][0]), f2(s["odp"][0])))
        if R == 10000 and n != 500:
            rows1.append(r"\midrule")

    # ---------------------------------------------------------------- grouped Tables 2-3
    groups = [("$m=20$, $\\tau_1=0.01$", lambda t, r: r[0] == 20 and 0.01 in r),
              ("$m\\in\\{20,30\\}$, $\\tau_1=0.05$", lambda t, r: r[0] <= 30 and 0.01 not in r),
              ("$m=60$", lambda t, r: r[0] == 60), ("$m=90$", lambda t, r: r[0] == 90)]
    rows23 = []
    for table, rows in ((2, A1["T2"]), (3, A1["T3"])):
        for gi, (label, sel) in enumerate(groups):
            rs = [r for r in rows if sel(table, r)]
            P = [A1["PAPER"][(table, r)] for r in rs]
            S = [M["row_stats"](test[(table, r)]) for r in rs]
            tn = [a1_nodes_avg(table, r) for r in rs]
            sn = [a1n_s5.get((table, r)) for r in rs]
            rows23.append("%s & %s & %d & %s & %s & %s & %s & %d & %d & %s & %s \\\\" % (
                (r"\multirow{4}{*}{%d}" % table) if gi == 0 else "", label, len(rs),
                f2(np.mean([p[2] for p in P])), f2(np.mean([s["avgwl"] for s in S])),
                f1(np.mean([p[3] for p in P])), f1(np.mean([s["it"] for s in S])),
                sum(p[5] for p in P), sum(s["lim"] for s in S),
                fnodes(np.mean(tn) if all(x is not None for x in tn) else None),
                fnodes(np.mean(sn) if all(x is not None for x in sn) else None)))
        if table == 2:
            rows23.append(r"\midrule")

    # ---------------------------------------------------------------- Table 4 summary
    rows4 = []
    for v, name in (("TEST", r"\texttt{TEST}"), ("main", r"\texttt{main}"), ("fix", r"\texttt{TEST} + fix of bug 1")):
        s = t4[v]
        rows4.append("%s & %d & %d & %d & %d & %d \\\\" % (name, s["robust_done_clean"] - s["under"], s["tl"], s["crash"], s["under"], s["match"]))

    # ---------------------------------------------------------------- appendix: Table 1 in paper layout
    app1 = []
    for (n, R) in M["T1_ROWS"]:
        s, p, tn = t1[(n, R)], P1[(n, R)], t1n_test.get((n, R))
        app1.append("%s & %s & Paper & %s & %s & %s & %d & -- & %s & %s & %d & %s & %s & %d \\\\" % (
            n if R == 100 else "", rlabel(R), f2(p[0][0]), f2(p[0][1]), f2(p[0][2]), p[0][3], f2(p[1][0]), f2(p[1][1]), p[1][2],
            f2(p[2][0]), f2(p[2][1]), p[2][2]))
        app1.append(" & & \\texttt{TEST} & %s & %s & %s & %d & %s & %s & %s & %d & %s & %s & %d \\\\" % (
            f2(s["sos"][0]), f2(s["sos"][1]), f2(s["sos"][2]), s["sos"][3], fnodes(tn[0] if tn else None),
            f2(s["dp"][0]), f2(s["dp"][1]), s["dp"][2], f2(s["odp"][0]), f2(s["odp"][1]), s["odp"][2]))
        app1.append(r"\addlinespace[2pt]" if R != 10000 else (r"\midrule" if n != 500 else ""))

    # ---------------------------------------------------------------- appendix: Tables 2 and 3 in paper layout
    def app23(table, rows):
        out = []
        for row in rows:
            p, s = A1["PAPER"][(table, row)], M["row_stats"](test[(table, row)])
            lab = "%s & %s & %s" % row if table == 2 else "%s & %s & %s" % (row[0], row[1], row[2])
            out.append("%s & Paper & %s & %s & %s & %s & %d & %d & -- \\\\" % (lab, f2(p[0]), f2(p[1]), f2(p[2]), f1(p[3]), p[4], p[5]))
            out.append(" & & & \\texttt{TEST} & %s & %s & %s & %s & %d & %d & %s \\\\" % (
                f2(s["avg"]), f2(s["max"]), f2(s["avgwl"]), f1(s["it"]), s["itmax"], s["lim"], fnodes(a1_nodes_avg(table, row))))
            out.append(r"\addlinespace[2pt]")
        return "\n".join(out)

    # ---------------------------------------------------------------- appendix: Table 4 in paper layout
    app4 = []
    for w in T4["WEEKS"]:
        V = 60 * T4["WEEKS"][w]
        acts = []
        for m in (1, 2):
            d = T4["data"](w, m)
            loads = d.groupby("OperationDOW")["SurgeryLength"].sum().reindex(range(1, 6), fill_value=0).to_numpy(dtype=float)
            acts.append(T4["evaluate"](loads, V))
        first = r"\multirow{16}{*}{\shortstack{Week %d\\(%d h)}}" % (w, T4["WEEKS"][w])
        pa = T4["PAPER"][(w, "Actual")]
        app4.append("%s & Actual & Paper & %s \\\\" % (first, layout4(pa[0], pa[1])))
        app4.append(" & & data & %s \\\\" % layout4(acts[0], acts[1], paper=pa))
        for name, o in T4["OMEGAS"]:
            pv = T4["PAPER"][(w, name)]
            app4.append(r"\cmidrule(lr){2-11}")
            app4.append(" & %s & Paper & %s \\\\" % (M["esc"](name), layout4(pv[0], pv[1])))
            for v, folder, lab in (("TEST", "table4", r"\texttt{TEST}"), ("main", "table4_main", r"\texttt{main}"),
                                   ("fix", "table4_fixed", "fix")):
                st = [M["t4_status"](folder, w, m, o) for m in (1, 2)]
                app4.append(" & & %s & %s \\\\" % (lab, layout4(*[cell4(x) for x in st], paper=pv)))
        if w != 8:
            app4.append(r"\midrule")

    # ---------------------------------------------------------------- document
    v2, v3 = verdict[2], verdict[3]
    now = time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime())
    status = ("" if complete else
              r"\\ \emph{interim: \texttt{TEST} node counts for %d of 9 Table~1 rows and %d of 300 Algorithm~1 runs; "
              r"the other node columns are from the Section~5 study}" % (nodes_t1_done, nodes_a1_done))
    rerun_note = ""
    tex = TEMPLATE
    for key, val in dict(
            NOW=now, STATUS=status, LIM1P=str(lim1_p), LIM1T=str(lim1_t), DEV1="%.0f" % (100 * dev1),
            LIM2P=str(v2["lim_p"]), LIM2T=str(v2["lim_t"]), MED2="%.2f" % v2["med"], WITHIN2=str(v2["within"]),
            LIM3P=str(v3["lim_p"]), LIM3T=str(v3["lim_t"]), MED3="%.2f" % v3["med"], WITHIN3=str(v3["within"]),
            UNDER=str(v2["under"] + v3["under"]), T4TEST=str(t4["TEST"]["match"]), T4MAIN=str(t4["main"]["match"]),
            T4FIX=str(t4["fix"]["match"]), T4BAD=str(18 - t4["TEST"]["robust_done_clean"] + t4["TEST"]["under"]),
            ROWS1="\n".join(rows1), ROWS23="\n".join(rows23), ROWS4="\n".join(rows4), RERUN=rerun_note,
            APP1="\n".join(app1), APP2=app23(2, A1["T2"]), APP3=app23(3, A1["T3"]), APP4="\n".join(app4)).items():
        tex = tex.replace("<<%s>>" % key, val)
    assert "<<" not in tex, tex[tex.index("<<"):tex.index("<<") + 40]
    tex = tex.replace(r"\begin{table}[h]", r"\begin{table}[H]")
    out = ROOT / "report"
    (out / "test_branch_summary.tex").write_text(tex)
    build = Path(tempfile.mkdtemp())
    (build / "test_branch_summary.tex").write_text(tex)
    r = subprocess.run([M["TECTONIC"], "-X", "compile", "--keep-logs", str(build / "test_branch_summary.tex"), "--outdir", str(build)],
                       capture_output=True, text=True, cwd=str(build))
    if r.returncode != 0:
        print(r.stdout[-3000:], r.stderr[-3000:])
        raise SystemExit("tectonic failed")
    subprocess.run(["cp", str(build / "test_branch_summary.pdf"), str(out / "test_branch_summary.pdf")], check=True)
    print("wrote", out / "test_branch_summary.pdf", "complete" if complete else "interim")


def cell4(s):
    if s["state"] == "done":
        return list(s["metrics"]) + [("TL" if s["tl"] else (r"$\theta{<}\eta$" if s["under"] else ""))]
    return {"crash": "crash", "error": "error", "running": "running", "pending": "pending"}[s["state"]]


def layout4(v1, v2, paper=None):
    """Paper column order: util V1 avg/min, util V2 avg/min, overtime V1 avg/max, overtime V2 avg/max, note."""
    cols, notes = [], []
    for part in ((0, 1), (2, 3)):
        for k, v in enumerate((v1, v2)):
            if isinstance(v, str):
                cols.append(r"\multicolumn{2}{c}{\emph{%s}}" % v if part == (0, 1) else r"\multicolumn{2}{c}{}")
                continue
            p = paper[k] if paper else None
            for i in part:
                txt = str(v[i]) + ("\\%" if i < 2 else "")
                cols.append(r"\textbf{%s}" % txt if p is not None and v[:4] == list(p) else txt)
    for k, v in enumerate((v1, v2)):
        if not isinstance(v, str) and len(v) > 4 and v[4]:
            notes.append("V%d %s" % (k + 1, v[4]))
    return " & ".join(cols) + " & " + ", ".join(notes)


TEMPLATE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=2cm]{geometry}
\usepackage{booktabs,multirow,amsmath,amssymb,xcolor,enumitem,hyperref,array,float}
\usepackage[labelformat=empty,font=small]{caption}
\setlist{itemsep=2pt,topsep=3pt}
\title{The \texttt{TEST} branch against the paper: summary}
\author{Daniel Rokach\\ \small prepared with GitHub Copilot (Claude Opus 5.5)}
\date{<<NOW>><<STATUS>>}
\begin{document}
\maketitle
\noindent Paper: Goldberg, Poss, Marmor, \emph{Robust Extensible Bin Packing and a Convex Knapsack Problem}
(manuscript, 10 August 2026). Code: \texttt{TEST} at \texttt{a49bb8d} (\texttt{main} + 30 commits), run unmodified on an
AMD EPYC 9655P with Gurobi 13.0.3 and Gurobi's default number of threads. Full details: \texttt{test\_branch\_report.pdf}.

\section{Bottom line}
\begin{center}\small
\begin{tabular}{l l c c l}\toprule
Paper & Comparison & Paper & \texttt{TEST} & Verdict\\\midrule
Table 1 & SOS runs at the 1800\,s limit & <<LIM1P>> & <<LIM1T>> & \textbf{reproduced}\\
 & largest deviation of SOS Avg w/l & & <<DEV1>>\% & \\
Table 2 & runs at the 7200\,s limit & <<LIM2P>> & <<LIM2T>> & not reproduced\\
 & iterations \texttt{TEST}/paper: median (rows $\pm$20\%) & & <<MED2>> (<<WITHIN2>>/15) & \\
Table 3 & runs at the 7200\,s limit & <<LIM3P>> & <<LIM3T>> & not reproduced\\
 & iterations \texttt{TEST}/paper: median (rows $\pm$20\%) & & <<MED3>> (<<WITHIN3>>/15) & \\
Table 4 & schedules equal to the paper (of 24) & & <<T4TEST>> & only with a fix\\
 & \quad fix of bug 1 / \texttt{main} & & <<T4FIX>> / <<T4MAIN>> & \\\bottomrule
\end{tabular}\end{center}
\begin{itemize}
\item Table 1 is reproduced: same instances, same number of limit runs in every row, both DPs equal to SOS.
\item Algorithm 1 of \texttt{TEST} is exact (<<UNDER>> of the runs below the limit stopped with a violated scenario), but
  the published iteration counts and times of Tables 2--3 are not reproduced by \texttt{TEST}, by \texttt{main}, or by the
  October 2025 version of the code. The code that produced them is not in the repository.
\item Table 4: <<T4BAD>> of the 18 robust runs of \texttt{TEST} do not end normally (bugs 1 and 5 below). With a two-line fix
  all runs finish in minutes and <<T4FIX>> of 24 schedules equal the paper; the rest differ because the master problem has
  several optimal schedules.
\end{itemize}

\section{Comparison with B\&B nodes}
\begin{table}[h]\centering\footnotesize
\caption{Table 1. SOS: Avg w/l in seconds and runs at the limit; B\&B nodes of the SOS formulation (average per
instance; at the limit: nodes explored until then) with \texttt{TEST}'s setting (Gurobi default threads) and, for
comparison, with one thread (Section~5 study). DP and $\Omega$-DP: average seconds.}
\begin{tabular}{rr rr rr rr rr rr}\toprule
&& \multicolumn{2}{c}{SOS Avg w/l} & \multicolumn{2}{c}{SOS Limit} & \multicolumn{2}{c}{SOS B\&B nodes} &
\multicolumn{2}{c}{DP Avg} & \multicolumn{2}{c}{$\Omega$-DP Avg}\\
\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}\cmidrule(lr){11-12}
$n$ & $R$ & paper & \texttt{TEST} & paper & \texttt{TEST} & \texttt{TEST} & 1 thread & paper & \texttt{TEST} & paper & \texttt{TEST}\\\midrule
<<ROWS1>>
\bottomrule\end{tabular}\end{table}

\begin{table}[h]\centering\footnotesize
\caption{Tables 2 and 3 by groups of rows (averages over the rows of a group; Limit: total). Master B\&B nodes:
total nodes of all master MILP solves of a run, averaged over the runs; \texttt{TEST} and, for comparison, Algorithm~1
with the SOS2 formulation as separation (Section~5 study). The separation of \texttt{TEST} is the $\Omega$-DP and has
no B\&B.<<RERUN>>}
\begin{tabular}{cl r rr rr rr rr}\toprule
&&& \multicolumn{2}{c}{Avg w/lim (s)} & \multicolumn{2}{c}{Iterations} & \multicolumn{2}{c}{Limit} & \multicolumn{2}{c}{Master B\&B nodes}\\
\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-9}\cmidrule(lr){10-11}
Table & Rows & \# & paper & \texttt{TEST} & paper & \texttt{TEST} & paper & \texttt{TEST} & \texttt{TEST} & SOS2 sep.\\\midrule
<<ROWS23>>
\bottomrule\end{tabular}\end{table}

\begin{table}[h]\centering\footnotesize
\caption{Table 4: the 18 robust runs (3 weeks $\times$ 2 models $\times$ 3 values of $\Omega$) and the 24 schedules
(with the 6 nominal ones) compared with the paper.}
\begin{tabular}{l ccccc}\toprule
Code & ended normally & at 7200\,s limit & crashed & stopped with $\theta^*<\eta^*$ & equal to paper (of 24)\\\midrule
<<ROWS4>>
\bottomrule\end{tabular}\end{table}

\section{Bugs in \texttt{main} and \texttt{TEST}}
\begin{center}\footnotesize
\begin{tabular}{r >{\raggedright\arraybackslash}p{5.2cm} >{\raggedright\arraybackslash}p{6.3cm} cc}\toprule
& Bug & Effect & \texttt{main} & \texttt{TEST}\\\midrule
1 & $\Omega$-DP: the argmax \texttt{w\_max} is reset to $\Omega$ for every pivot (\texttt{sos2.py}) &
  correct value $\eta^*$, wrong worst-case scenario (839 of 3000 random instances); Algorithm~1 repeats an iteration
  until the time limit (Table~4) & yes & yes\\
2 & $\Omega$-DP: budget range $\max\{\Omega-u_i,1\}\le U\le\Omega-1$ & $\eta^*$ underestimated; Algorithm~1 stops
  early in 49 of 120 test runs & yes & fixed\\
3 & profit DP: returns \texttt{items\_max[w\_max]} with \texttt{w\_max} undefined & Numba cannot compile it: the
  Table~1 script of \texttt{main} stops at the first instance & yes & fixed\\
4 & profit DP: reads its tables with the smaller bound \texttt{Pmaxi} & out-of-bounds read & yes & fixed\\
5 & \texttt{solve\_instance}: Gurobi \texttt{TimeLimit} computed after rebuilding the model & negative after 7200\,s:
  the run aborts with \texttt{GurobiError} & yes & yes\\
6 & \texttt{solve\_instance}: the elapsed-time stop returns \texttt{timeL=False}, \texttt{numBins=0} & misleading
  result (\texttt{rbptest\_grb.py} still counts it as a limit run) & yes & yes\\
7 & case study: \texttt{rebpp.py} reads a file that is in neither branch, with $V$, $\Omega$ not used in the paper;
  no code for the utilization/overtime of Table~4 & Table~4 cannot be reproduced without new code & yes & yes\\
8 & Tables 2--3: $\tau_0,\tau_1$, inequalities and data family are constants in the code & each row needs code edits
  & yes & yes\\
9 & Table 1: the paper says one thread, the code uses Gurobi's default & paper text or code to be aligned & yes & yes\\
10 & repository: no \texttt{.gitignore}, tracked \texttt{.DS\_Store}; README mentions PySCIPOpt, which \texttt{TEST}
  does not use & hygiene & yes & yes\\\bottomrule
\end{tabular}\end{center}

\section{Options}
\begin{enumerate}
\item[A.] \textbf{Fast-forward \texttt{main} to \texttt{TEST} now.} Fixes bugs 2--4 on \texttt{main}; keeps 1, 5--10, so
  Table~4 still cannot be reproduced.
\item[B.] \textbf{Fix on \texttt{TEST}, then fast-forward \texttt{main}} (recommended). Small separate commits:
  bug 1 (two lines), bugs 5--6 (time-limit guard), bug 7 (a Table~4 script with the Week files and the evaluation),
  bug 8 (command-line options, defaults unchanged), bug 10 (\texttt{.gitignore}, remove \texttt{.DS\_Store}, README
  section ``how to reproduce each table'' with the expected differences). Tag the current \texttt{main} first.
\item[C.] \textbf{Keep \texttt{main} unchanged.} Not advisable: its Table~1 script does not run (bug 3) and Algorithm~1
  stops early (bug 2).
\end{enumerate}
\textbf{Next steps:} decide A/B/C; ask the authors which code version and settings produced Tables 2--4 (bug 9:
which thread setting is meant); after the merge, move the Section~5 study to its own repository.

\clearpage
\appendix
\section{Full comparison in the layout of the paper}
\begin{table}[h]\centering\scriptsize
\caption{Table 1: elapsed seconds; Avg and Max over runs below the 1800\,s limit, Avg w/l over all 30 runs.
Nodes: average B\&B nodes of the SOS formulation per instance.}
\begin{tabular}{rr l rrrrr rrr rrr}\toprule
&&& \multicolumn{5}{c}{SOS} & \multicolumn{3}{c}{DP (Algorithm 2)} & \multicolumn{3}{c}{$\Omega$-DP (Appendix A)}\\
\cmidrule(lr){4-8}\cmidrule(lr){9-11}\cmidrule(lr){12-14}
$n$ & $R$ & & Avg & Max & Avg w/l & Limit & Nodes & Avg & Max & Limit & Avg & Max & Limit\\\midrule
<<APP1>>
\bottomrule\end{tabular}\end{table}

\begin{table}[h]\centering\scriptsize
\caption{Table 2 ($a_{\max}=20$, $c=1.5/V$, inequalities (4) and (5)): elapsed seconds (Avg and Max over runs below the
7200\,s limit), iterations, runs at the limit, and master B\&B nodes per run (\texttt{TEST}).}
\begin{tabular}{rrr l rrr rr r r}\toprule
$m$ & $\tau_0$ & $\tau_1$ & & Avg & Max & Avg w/lim & It.\ Avg & It.\ Max & Limit & Nodes\\\midrule
<<APP2>>
\bottomrule\end{tabular}\end{table}

\begin{table}[h]\centering\scriptsize
\caption{Table 3 ($a_{\max}=100$, $\tau_0=0.2$); columns as in Table~2.}
\begin{tabular}{rrr l rrr rr r r}\toprule
$m$ & $\tau_1$ & Ineq. & & Avg & Max & Avg w/lim & It.\ Avg & It.\ Max & Limit & Nodes\\\midrule
<<APP3>>
\bottomrule\end{tabular}\end{table}

\begin{table}[h]\centering\scriptsize
\caption{Table 4: utilization (Avg, Min) and overtime in minutes (Avg, Max) per prediction model. Bold: equal to the
paper in all four numbers of that model. TL: stopped at the 7200\,s limit; $\theta{<}\eta$: stopped with a violated
scenario; crash: aborted after the limit (bug 5). fix: \texttt{TEST} with the fix of bug 1.}
\setlength{\tabcolsep}{4pt}
\begin{tabular}{lll rrrr rrrr l}\toprule
&&& \multicolumn{4}{c}{Utilization} & \multicolumn{4}{c}{Overtime} &\\
\cmidrule(lr){4-7}\cmidrule(lr){8-11}
&&& \multicolumn{2}{c}{V1} & \multicolumn{2}{c}{V2} & \multicolumn{2}{c}{V1} & \multicolumn{2}{c}{V2} &\\
Period & Schedule & & Avg & Min & Avg & Min & Avg & Max & Avg & Max & Note\\\midrule
<<APP4>>
\bottomrule\end{tabular}\end{table}
\end{document}
"""

if __name__ == "__main__":
    main()
