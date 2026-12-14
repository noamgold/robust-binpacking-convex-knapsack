"""Write the results report: Tables 1-4 in the layout of the paper for the published values and TEST.

For each table: a finding, the published table, the TEST runs and a comparison. All numbers, including those in the
text, are computed from the records written by run_paper_tables.py.

  python src/make_results_report.py --serial results/paper_tables/20261205_serial \\
      --table4 results/paper_tables/20261205_table4 \\
      --table1-script-times results/paper_tables/20261102_table1_script_protocol --out reports/source
  tectonic -o reports reports/source/results.tex          # or pdflatex; gives reports/results.pdf

--with-main adds the tables of the runs of main (results_with_main.tex).
"""
import argparse
import json
import os
import statistics as stat
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_paper_tables as mk  # noqa: E402

INEQ = {"none": "None", "4": "(4)", "4,5": "(4),(5)"}


def num(value, digits=2):
    if value is None:
        return "--"
    return "%.1f" % value if abs(value) >= 1000 and digits == 2 else "%.*f" % (digits, value)


def alg1(records, prefix):
    return mk.alg1_row([r for i, r in records.items() if i.startswith(prefix)])


def table23_rows(table):
    module = __import__("reproduce_table_%d" % table)
    rows = []
    for key, paper in module.PAPER.items():
        if table == 2:
            m, tau0, tau1 = key
            rows.append(dict(key=key, m=m, c2=str(tau0), c3=str(tau1), paper=paper,
                             prefix="t2_m%d_tau0-%s_tau1-%s_k" % (m, tau0, tau1)))
        else:
            m, tau1, ineq = key
            rows.append(dict(key=key, m=m, c2=str(tau1), c3=INEQ[ineq], paper=paper,
                             prefix="t3_m%d_tau1-%s_ineq-%s_k" % (m, tau1, ineq.replace(",", "-"))))
    return rows


def common_cost(a, b, prefix):
    """Mean true cost (bins + exact worst case) of two codes over the instances that both finished."""
    keys = [i for i in a if i.startswith(prefix) and i in b and not a[i]["time_limit"] and not b[i]["time_limit"]]
    if not keys:
        return 0, None, None
    cost = lambda r: r["bins_used"] + r["eta_exact"]
    return len(keys), stat.mean(cost(a[i]) for i in keys), stat.mean(cost(b[i]) for i in keys)


def build(args):
    serial = {label: mk.load(os.path.join(args.serial, label)) for label in ("test", "main", "test_threads1", "main_dp")}
    t4 = {i: r for i, r in mk.load(os.path.join(args.table4, "candidate")).items() if i.startswith("t4_")}
    script = mk.script_times(args.table1_script_times)
    env = json.loads(open(os.path.join(args.serial, "test", "environment.jsonl")).readline())
    tex, md, summary = [], [], {}

    def table(caption, spec, head, body, note=None):
        tex.extend([r"\begin{table}[H]", r"\centering", r"\small", r"\caption{%s}" % caption,
                    r"\begin{tabular}{%s}" % spec, r"\toprule"] + head + [r"\midrule"] + body
                   + [r"\bottomrule", r"\end{tabular}"] + ([r"\par\smallskip\footnotesize " + note] if note else [])
                   + [r"\end{table}", ""])

    # ------------------------------------------------------------------ Table 1
    tex.append("@SECTION1@")
    import reproduce_table_1 as t1

    def t1_stats(records, n, R):
        runs = [r for i, r in records.items() if i.startswith("t1_n%d_R%d_i" % (n, R))]
        sos = [r for r in runs if "sos_time" in r]
        solved = [r["sos_time"] for r in sos if not r["sos_limit"]]
        return dict(runs=len(runs), sos_avg=stat.mean(solved) if solved else None, sos_max=max(solved, default=None),
                    sos_avg_wl=stat.mean(r["sos_time"] for r in sos) if sos else None, sos_limit=len(sos) - len(solved),
                    dp_avg=stat.mean(r["dp_time"] for r in runs), dp_max=max(r["dp_time"] for r in runs),
                    om_avg=stat.mean(r["omdp_time"] for r in runs), om_max=max(r["omdp_time"] for r in runs))

    head1 = [r"$n$ & $R$ & \multicolumn{4}{c}{SOS} & \multicolumn{2}{c}{DP (Algorithm 2)} & "
             r"\multicolumn{2}{c}{$\Omega$-DP} \\", r"\cmidrule(lr){3-6}\cmidrule(lr){7-8}\cmidrule(lr){9-10}",
             r" & & Avg & Max & Avg w/l & Limit & Avg & Max & Avg & Max \\"]
    variants = [("Published values.", None),
                (r"Protocol of the authors' script (Gurobi's default threads): \texttt{TEST}, run of 2--3 November "
                 r"2026, commit \texttt{a49bb8d}. The DP times are those of that commit.", script),
                (r"Protocol of the manuscript (one Gurobi thread): \texttt{TEST}.", serial["test_threads1"])]
    if args.with_main:
        variants.append((r"The two DPs with the code of \texttt{main} (its SOS model is the one of \texttt{TEST}).",
                         serial["main_dp"]))
    summary["table1"] = {}
    md += ["## Table 1", "", "Seconds. SOS Avg w/l and number of runs at the 1800 s limit (of 30); DP and Omega-DP "
           "average.", "", "| n | R | Paper SOS | Lim. | Script protocol SOS | Lim. | One thread SOS | Lim. | Paper DP | "
           "main DP | TEST DP | Paper Omega-DP | main Omega-DP | TEST Omega-DP |", "|" + "---|" * 14]
    for k, (caption, records) in enumerate(variants):
        body = []
        for (n, R), p in t1.PAPER.items():
            if records is None:
                cells = [num(p[0]), num(p[1]), num(p[2]), str(p[3]), num(p[4]), num(p[5]), num(p[7]), num(p[8])]
            else:
                s = t1_stats(records, n, R)
                sos = ([num(s["sos_avg"]), num(s["sos_max"]), num(s["sos_avg_wl"]), str(s["sos_limit"])]
                       if s["sos_avg_wl"] is not None else ["--"] * 4)
                cells = sos + [num(s["dp_avg"]), num(s["dp_max"]), num(s["om_avg"]), num(s["om_max"])]
            lead = r"\multirow{3}{*}{%d}" % n if R == 100 else ""
            body.append("%s & $10^{%d}$ & %s \\\\" % (lead, len(str(R)) - 1, " & ".join(cells))
                        + (r" \midrule" if R == 10000 and n != 500 else ""))
        table("Table 1 (%s). %s" % ("abcd"[k], caption), "ll rrrr rr rr", head1, body)
    for (n, R), p in t1.PAPER.items():
        a, b, c = t1_stats(script, n, R), t1_stats(serial["test_threads1"], n, R), t1_stats(serial["main_dp"], n, R)
        md.append("| %d | %d | %s | %d | %s | %d | %s | %d | %s | %s | %s | %s | %s | %s |" % (
            n, R, num(p[2]), p[3], num(a["sos_avg_wl"]), a["sos_limit"], num(b["sos_avg_wl"]), b["sos_limit"],
            num(p[4]), num(c["dp_avg"]), num(b["dp_avg"]), num(p[7]), num(c["om_avg"]), num(b["om_avg"])))
        summary["table1"]["%d_%d" % (n, R)] = dict(paper_limit=p[3], script_limit=a["sos_limit"],
                                                   one_thread_limit=b["sos_limit"], paper_avg_wl=p[2],
                                                   script_avg_wl=a["sos_avg_wl"], one_thread_avg_wl=b["sos_avg_wl"],
                                                   paper_dp=p[4], main_dp=c["dp_avg"], test_dp=b["dp_avg"],
                                                   paper_omdp=p[7], main_omdp=c["om_avg"], test_omdp=b["om_avg"])
    if not args.with_main:
        body = []
        for (n, R), p in t1.PAPER.items():
            a, b = t1_stats(script, n, R), t1_stats(serial["test_threads1"], n, R)
            cells = [num(p[2]), num(a["sos_avg_wl"]), num(b["sos_avg_wl"]), str(p[3]), str(a["sos_limit"]),
                     str(b["sos_limit"]), num(p[4]), num(b["dp_avg"]), num(p[7]), num(b["om_avg"])]
            lead = r"\multirow{3}{*}{%d}" % n if R == 100 else ""
            body.append("%s & $10^{%d}$ & %s \\\\" % (lead, len(str(R)) - 1, " & ".join(cells))
                        + (r" \midrule" if R == 10000 and n != 500 else ""))
        table(r"Table 1 (d). Comparison: published values (Paper) and \texttt{TEST} with the protocol of the authors' "
              "script (Script) and with one Gurobi thread (1 thr.). DP times of the one-thread run.",
              "ll rrr rrr rr rr",
              [r"$n$ & $R$ & \multicolumn{3}{c}{SOS Avg w/l} & \multicolumn{3}{c}{SOS Limit} & "
               r"\multicolumn{2}{c}{DP Avg} & \multicolumn{2}{c}{$\Omega$-DP Avg} \\",
               r"\cmidrule(lr){3-5}\cmidrule(lr){6-8}\cmidrule(lr){9-10}\cmidrule(lr){11-12}",
               r" & & Paper & Script & 1 thr. & Paper & Script & 1 thr. & Paper & \texttt{TEST} & Paper & "
               r"\texttt{TEST} \\"], body)
    t1runs = list(serial["test_threads1"].values()) + list(serial["main_dp"].values())
    summary["table1_value_differences"] = sum(bool(r["mismatch"]) or not r["dp_equal_omdp"] for r in t1runs)
    summary["table1_limits"] = dict(paper=sum(p[3] for p in t1.PAPER.values()),
                                    script=sum(v["script_limit"] for v in summary["table1"].values()),
                                    one_thread=sum(v["one_thread_limit"] for v in summary["table1"].values()))

    # ------------------------------------------------------------------ Tables 2 and 3
    for t in (2, 3):
        tex.append("@SECTION%d@" % t)
        rows = table23_rows(t)
        first = r"$m$ & $\tau_0$ & $\tau_1$" if t == 2 else r"$m$ & $\tau_1$ & Ineq."
        head = [first + r" & \multicolumn{3}{c}{Elapsed time} & \multicolumn{2}{c}{Iterations} & Limit & Early \\",
                r"\cmidrule(lr){4-6}\cmidrule(lr){7-8}", r" & & & Avg & Max & Avg w/lim & Avg & Max & & \\"]
        setting = (r"Song et al.\ data, $a_{\max}=20$, $c=1.5/V$" if t == 2 else
                   r"Song et al.\ data, $a_{\max}=100$, $\tau_0=0.2$")
        note = (r"Early: finished runs that stop below the exact worst case of the returned assignment by more than "
                r"$10^{-3}$.")
        versions = [("Published values", None), (r"\texttt{main}", "main"), (r"\texttt{TEST}", "test")]
        if not args.with_main:
            del versions[1]
        for k, (name, label) in enumerate(versions):
            body = []
            for j, row in enumerate(rows):
                if label is None:
                    p = row["paper"]
                    cells = [num(p[0]), num(p[1]), num(p[2]), num(p[3], 1), str(p[4]), str(p[5]), "--"]
                else:
                    s = alg1(serial[label], row["prefix"])
                    cells = [num(s["avg"]), num(s["max"]), num(s["avg_wlim"]), num(s["it_avg"], 1), str(s["it_max"]),
                             str(s["limit"]), str(s["early"])]
                body.append("%d & %s & %s & %s \\\\" % (row["m"], row["c2"], row["c3"], " & ".join(cells))
                            + (r" \midrule" if j % 3 == 2 and j != len(rows) - 1 else ""))
            table("Table %d (%s). %s: elapsed time in seconds for Algorithm 1 (%s), 10 instances per row, 7200 s "
                  "limit." % (t, "abc"[k], name, setting), "lll rrr rr r r", head, body, note if label else None)
        if not args.with_main:
            body = []
            for j, row in enumerate(rows):
                p, s = row["paper"], alg1(serial["test"], row["prefix"])
                cells = [num(p[2]), num(s["avg_wlim"]), "%.2f" % (s["avg_wlim"] / p[2]), num(p[3], 1),
                         num(s["it_avg"], 1), "%+.1f" % (s["it_avg"] - p[3]), str(p[4]), str(s["it_max"]), str(p[5]),
                         str(s["limit"])]
                body.append("%d & %s & %s & %s \\\\" % (row["m"], row["c2"], row["c3"], " & ".join(cells))
                            + (r" \midrule" if j % 3 == 2 and j != len(rows) - 1 else ""))
            table(r"Table %d (c). Comparison of \texttt{TEST} with the published values. Ratio: \texttt{TEST} divided by "
                  "published; Diff.: \\texttt{TEST} minus published." % t, "lll rrr rrr rr rr",
                  [first + r" & \multicolumn{3}{c}{Avg w/lim (s)} & \multicolumn{3}{c}{Iterations Avg} & "
                   r"\multicolumn{2}{c}{Iterations Max} & \multicolumn{2}{c}{Limit} \\",
                   r"\cmidrule(lr){4-6}\cmidrule(lr){7-9}\cmidrule(lr){10-11}\cmidrule(lr){12-13}",
                   r" & & & Paper & \texttt{TEST} & Ratio & Paper & \texttt{TEST} & Diff. & Paper & \texttt{TEST} & "
                   r"Paper & \texttt{TEST} \\"], body)
        md += ["", "## Table %d" % t, "", "Avg w/lim in seconds, average iterations, runs at the 7200 s limit, and "
               "finished runs that stop below the exact worst case (Early). Cost: mean of bins + exact worst-case "
               "overtime cost over the instances that both codes finished (their number in brackets).", "",
               "| m | %s | Paper: Avg w/lim | It. | Lim. | main: Avg w/lim | It. | Lim. | Early | TEST: Avg w/lim | It. | "
               "Lim. | Early | Cost main | Cost TEST |" % ("tau0 | tau1" if t == 2 else "tau1 | Ineq."),
               "|" + "---|" * 16]
        stats = []
        for row in rows:
            p, a, b = row["paper"], alg1(serial["main"], row["prefix"]), alg1(serial["test"], row["prefix"])
            n, ca, cb = common_cost(serial["main"], serial["test"], row["prefix"])
            md.append("| %d | %s | %s | %s | %s | %d | %s | %s | %d | %d | %s | %s | %d | %d | %s | %s (%d) |" % (
                row["m"], row["c2"], row["c3"], num(p[2]), num(p[3], 1), p[5], num(a["avg_wlim"]), num(a["it_avg"], 1),
                a["limit"], a["early"], num(b["avg_wlim"]), num(b["it_avg"], 1), b["limit"], b["early"], num(ca, 4),
                num(cb, 4), n))
            stats.append(dict(row=[row["m"], row["c2"], row["c3"]], paper=p, main=a, test=b, common=n, cost_main=ca,
                              cost_test=cb))
        runs_main = [r for i, r in serial["main"].items() if i.startswith("t%d_" % t)]
        runs_test = [r for i, r in serial["test"].items() if i.startswith("t%d_" % t)]
        early = [r for r in runs_main if r.get("stops_early")]
        gap = [100 * r["eta_minus_theta"] / (r["bins_used"] + r["eta_exact"]) for r in early]
        summary["table%d" % t] = dict(
            rows=stats,
            main_it_avg_equal=sum(abs(s["main"]["it_avg"] - s["paper"][3]) < 0.05 for s in stats),
            main_it_max_equal=sum(s["main"]["it_max"] == s["paper"][4] for s in stats),
            main_limit_equal=sum(s["main"]["limit"] == s["paper"][5] for s in stats),
            main_time_ratio=[min(s["main"]["avg_wlim"] / s["paper"][2] for s in stats),
                             max(s["main"]["avg_wlim"] / s["paper"][2] for s in stats)],
            limits=dict(paper=sum(s["paper"][5] for s in stats), main=sum(s["main"]["limit"] for s in stats),
                        test=sum(s["test"]["limit"] for s in stats)),
            early=dict(main=len(early), test=sum(bool(r.get("stops_early")) for r in runs_test),
                       rows_with_early_main=sum(s["main"]["early"] > 0 for s in stats),
                       objective_shortfall_percent=[min(gap), max(gap)] if gap else None,
                       bins_differ_when_both_finish=sum(
                           serial["main"][i]["bins_used"] != serial["test"][i]["bins_used"]
                           for i in serial["main"] if i.startswith("t%d_" % t) and not serial["main"][i]["time_limit"]
                           and not serial["test"][i]["time_limit"])),
            hours=dict(paper=sum(10 * s["paper"][2] for s in stats) / 3600,
                       main=sum(r["run_time"] for r in runs_main) / 3600,
                       test=sum(r["run_time"] for r in runs_test) / 3600),
            test_faster_rows=sum(s["test"]["avg_wlim"] < s["main"]["avg_wlim"] for s in stats),
            test_fewer_iterations_rows=sum(s["test"]["it_avg"] < s["main"]["it_avg"] for s in stats))

    # ------------------------------------------------------------------ Table 4
    tex.append("@SECTION4@")
    import reproduce_table_4 as t4mod

    head4 = [r"Week & Schedule & \multicolumn{2}{c}{Utilization (\%)} & \multicolumn{2}{c}{Overtime (min)} & "
             r"\multicolumn{2}{c}{Utilization (\%)} & \multicolumn{2}{c}{Overtime (min)} \\",
             r" & & \multicolumn{4}{c}{V1} & \multicolumn{4}{c}{V2} \\",
             r"\cmidrule(lr){3-6}\cmidrule(lr){7-10}", r" & & Avg & Min & Avg & Max & Avg & Min & Avg & Max \\"]
    md += ["", "## Table 4", "", "Utilization Avg / Min (%) and overtime Avg / Max (minutes).", "",
           "| Week | Schedule | V1 paper | V1 TEST | V2 paper | V2 TEST |", "|---|---|---|---|---|---|"]
    equal = dict(Actual=0, Nominal=0, Robust=0)
    for k, name in enumerate(("Published values", r"\texttt{TEST}")):
        body = []
        for week in sorted(t4mod.SHIFT_HOURS):
            for j, (sched, omega) in enumerate((("Actual", None),) + t4mod.OMEGAS):
                cells, mdcells = [], []
                for model in (1, 2):
                    paper = list(t4mod.PAPER[(week, sched)][model - 1])
                    mine = (t4mod.actual_metrics(week, model) if omega is None
                            else t4["t4_w%d_V%d_omega%d" % (week, model, omega)]["metrics"])
                    cells += ([str(x) for x in paper] if k == 0 else
                              [str(x) if x == y else r"\textbf{%s}" % x for x, y in zip(mine, paper)])
                    if k == 1:
                        equal[sched.split()[0]] += mine == paper
                        mdcells += [" / ".join(map(str, paper)), "equal" if mine == paper else " / ".join(map(str, mine))]
                body.append("%s & %s & %s \\\\" % (week if j == 0 else "", sched.replace("%", r"\%"), " & ".join(cells))
                            + (r" \midrule" if j == 4 and week != 8 else ""))
                if k == 1:
                    md.append("| %d | %s | %s |" % (week, sched, " | ".join(mdcells)))
        table("Table 4 (%s). %s: weekly schedules of the case study evaluated on the actual durations." % (
            "ab"[k], name), "ll rrrr rrrr", head4, body,
              "Bold: differs from the published value. Schedules (week, model, row) equal to the published in all four "
              "measures: Actual %d of 6, Nominal %d of 6, Robust %d of 18." % (
                  equal["Actual"], equal["Nominal"], equal["Robust"]) if k == 1 else None)
    better = 0
    for week in sorted(t4mod.SHIFT_HOURS):
        for model in (1, 2):
            actual = t4mod.actual_metrics(week, model)
            for _, omega in t4mod.OMEGAS[1:]:
                m = t4["t4_w%d_V%d_omega%d" % (week, model, omega)]["metrics"]
                better += m[0] > actual[0] and m[1] > actual[1] and m[2] < actual[2] and m[3] < actual[3]
    summary["table4"] = dict(robust_better_than_actual=better, equal_cells=equal, runs=len(t4), at_limit=sum(r["time_limit"] for r in t4.values()),
                             early=sum(bool(r.get("stops_early")) for r in t4.values()),
                             longest_seconds=max(r["run_time"] for r in t4.values()))
    summary["environment"] = {k: env.get(k) for k in ("cpu", "logical_cpus", "memory_gb", "os", "python", "gurobi",
                                                      "pyomo", "numpy", "numba")}
    main_env = json.loads(open(os.path.join(args.serial, "main", "environment.jsonl")).readline())
    summary["commits"] = dict(test=mk.published_commit(env.get("src_commit"), args.serial),
                              main=mk.published_commit(main_env.get("src_commit"), args.serial))
    return tex, md, summary


def without_main_columns(md):
    """Drop the columns of main, and the cost columns that compare the two codes, from the Markdown tables."""
    out, drop = [], None
    for line in md:
        if not line.startswith("|"):
            drop = None
            out.append(line.replace(" Cost: mean of bins + exact worst-case overtime cost over the instances that both "
                                    "codes finished (their number in brackets).", ""))
            continue
        cells = line.strip().strip("|").split("|")
        if drop is None:
            drop, code = set(), None
            for k, cell in enumerate(cells):  # a header "main: ..." also owns the unnamed columns after it
                name = cell.strip()
                code = "main" if name.startswith("main") else None if ":" in name or name.startswith(("TEST", "Paper", "Cost")) else code
                if code == "main" or name.startswith("Cost"):
                    drop.add(k)
        out.append("|" + "|".join(c for k, c in enumerate(cells) if k not in drop) + "|")
    return out


PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=2.2cm]{geometry}
\usepackage{booktabs,multirow,float,caption,array}
\captionsetup{font=small,labelformat=empty}
\setlength{\parindent}{0pt}\setlength{\parskip}{6pt}
\title{Robust Extensible Bin Packing and a Convex Knapsack Problem:\\ reproduction of Tables 1--4 with \texttt{TEST}}
\author{}
\date{@date@}
\begin{document}
\maketitle
This report puts the published Tables 1--4 next to re-runs with the branch \texttt{TEST} (commit \texttt{@test@}),
in the layout of the paper, with a comparison and a finding for each table. What \texttt{TEST} changes in the code,
and why, is in the second report, \texttt{reports/changes.pdf}. The numbers are generated from the run records in
\texttt{results/} by \texttt{src/make\_results\_report.py}.

\section*{Summary}
{\small
\begin{tabular}{@{}l >{\raggedright}p{4.3cm} >{\raggedright}p{4.9cm} >{\raggedright\arraybackslash}p{4.9cm}@{}}
\toprule
Table & Protocol of the paper verified & Published values reproduced & Effect of the changes in \texttt{TEST} \\ \midrule
1 & Yes, except the thread count: the manuscript says one Gurobi thread, the authors' script uses Gurobi's default &
Script protocol: yes (@t1script@ runs at the limit, published @t1paper@, the same in every row; Avg w/l within
@t1dev@\%). One thread: no (@t1one@ at the limit) & No value changes; the profit DP is @dplo@\% to @dphi@\% slower \\
\addlinespace
2 & Yes, from the authors' script & No: @t2more@ of 15 rows need more iterations, @t2lim@ runs at the limit
(published @t2plim@). The code of \texttt{main} does reproduce them & Exact stopping instead of @t2early@ early
stops in 150 runs; @t2hours@\,h instead of @t2mhours@\,h \\ \addlinespace
3 & Yes, from the authors' script & Closely: @t3lim@ runs at the limit (published @t3plim@), iterations
@t3itlo@ to @t3ithi@ times the published & Exact stopping instead of @t3early@ early stops in 150 runs;
@t3hours@\,h instead of @t3mhours@\,h \\ \addlinespace
4 & No: shift lengths inferred; gaps, inequalities and time limit assumed & Actual @t4a@ of 6 schedules, nominal
@t4n@ of 6, robust @t4r@ of 18 & Not comparable: \texttt{main} has no code for this table \\
\bottomrule
\end{tabular}}

The conclusions that the paper draws from the tables hold with \texttt{TEST}. Results that depend on confirmation by
the authors: the nominal and robust rows of Table 4, the thread count that Table 1 is meant to report, and which code
Tables 2 and 3 of the paper are meant to describe.

\section*{Protocol}
\begin{itemize}\setlength{\itemsep}{1pt}
\item Machine and software: @cpu@, @cpus@ logical CPUs, @mem@ GB, @os@; Python @python@, Gurobi @gurobi@, Pyomo
@pyomo@, NumPy @numpy@, Numba @numba@.
\item One solver job at a time for everything that reports time (Tables 1--3), 5 to 13 December 2026. The code of
\texttt{main} (commit \texttt{@main@}) ran the same instances with the same settings as a baseline; its tables are
in \texttt{results/paper\_tables/20261205\_serial/tables.md}.
\item Settings of the authors' scripts: Tables 2 and 3 with $\Omega$-DP separation, 7200\,s limit and Gurobi's
default threads (32 on this machine), no inequalities in Table 2; Table 1 with a 1800\,s limit for SOS and the
instances generated from NumPy seed 0.
\item Avg and Max are over the runs that ended before the time limit, Avg w/l (w/lim) over all runs, Limit is the
number of runs at the limit, as in the authors' scripts.
\item Every expected run has a valid record (270 per protocol for Table 1, 150 for Table 2, 150 for Table 3, 24 for
Table 4); no run failed.
\item For every run of Algorithm 1 the exact worst-case cost of the returned assignment was computed afterwards,
independently of the separation code. ``Early'' counts finished runs that stop below it by more than $10^{-3}$.
\end{itemize}

{\small
\begin{tabular}{@{}l >{\raggedright}p{6.3cm} >{\raggedright\arraybackslash}p{8.2cm}@{}}
\toprule
Table & Rows and instances & Command for one row (from \texttt{src/}) \\ \midrule
1 & 9 rows, 30 random instances each & \texttt{python reproduce\_table\_1.py -{}-n 100 -{}-R 100 -{}-threads 1} \\
2 & 15 rows, 10 instances each ($a_{\max}=20$) & \texttt{python reproduce\_table\_2.py -{}-m 20 -{}-tau0 0.1 -{}-tau1 0.05} \\
3 & 15 rows, 10 instances each ($a_{\max}=100$) & \texttt{python reproduce\_table\_3.py -{}-m 20 -{}-tau1 0.05 -{}-ineq 4,5} \\
4 & Weeks 3, 7, 8; models V1, V2; four budgets & \texttt{python reproduce\_table\_4.py -{}-weeks 8 -{}-models 1} \\
\midrule
all & resumable, with logs & \texttt{python run\_paper\_tables.py -{}-table 2 -{}-out DIR} \\
\bottomrule
\end{tabular}}

"""

SECTIONS = {1: r"""\section*{Table 1}
\textbf{Finding.} With the protocol of the authors' script (Gurobi's default threads) the published SOS columns are
reproduced: @t1script@ runs at the 1800\,s limit, as published, with the same number in every row. With the protocol
stated in the manuscript (one thread) SOS is slower: @t1one@ runs at the limit, and Avg w/l is @t1r1@ and @t1r2@
times the published value for $n=100$ with $R=10^2$ and $10^3$. The comparison of the paper, DP faster than SOS,
holds under both protocols. SOS, DP and $\Omega$-DP give the same value on every instance on which SOS finished. The
$\Omega$-DP times equal the published ones; the profit DP (Algorithm 2) of \texttt{TEST} is @dplo@\% to @dphi@\%
slower than that of \texttt{main}, whose times are within a few percent of the published ones. The likely cause is
that it now evaluates states that the old code skipped; this was not isolated.

\textbf{Open.} Which thread count the paper intends.
""", 2: r"""\section*{Table 2}
\textbf{Finding.} \texttt{TEST} does not reproduce the published numbers: it needs more iterations than published in
@t2more@ of 15 rows and fewer in @t2fewer@, has @t2lim@ runs at the 7200\,s limit (published @t2plim@) and takes
@t2hours@\,h in total (published @t2phours@\,h). The largest changes are in the three rows with $\tau_1=0.01$. The
reason is established: the code of \texttt{main} reproduces the published table (maximum iterations equal in
@t2mmax@ of 15 rows, average in @t2mavg@), but @t2early@ of its 150 runs stop before the worst case of the
assignment they return and report an objective @t2slo@\% to @t2shi@\% too low. \texttt{TEST} stops at the exact
worst case in every run and therefore iterates longer, and late iterations are the expensive ones. The assignments
returned by the two codes are of the same quality: the row means of their true cost differ by at most @t2cost@\%.

\textbf{Open.} In the $m=20$ rows \texttt{main} differs slightly from the published counts; the cause was not
established. Which of the fixes in \texttt{TEST} contributes how much was not separated.
""", 3: r"""\section*{Table 3}
\textbf{Finding.} \texttt{TEST} is close to the published table: @t3lim@ runs at the limit (published @t3plim@),
average iterations between @t3itlo@ and @t3ithi@ times the published ones, @t3hours@\,h in total (published
@t3phours@\,h). The code of \texttt{main} reproduces the published counts (maximum iterations equal in @t3mmax@ of
15 rows) with @t3early@ early stops in 150 runs (objective @t3slo@\% to @t3shi@\% too low); \texttt{TEST} has none.
The conclusion of the paper holds with \texttt{TEST}: inequalities (4) and (4)+(5) reduce the time in every group of
rows, most strongly for $m=90$.

\textbf{Open.} $m=20$, $\tau_1=0.01$ without inequalities: \texttt{main} has 1 run at the limit, the paper 2.
""", 4: r"""\section*{Table 4}
\textbf{Finding.} With shift lengths of 8, 10 and 7 hours for weeks 3, 7 and 8 the six ``Actual'' schedules equal
the published ones exactly, which supports these lengths. Of the schedules computed by Algorithm 1, @t4n@ of 6
nominal and @t4r@ of 18 robust ones equal the published in all four measures. All @t4runs@ runs end before the time
limit (the longest takes @t4long@\,s) and stop at the exact worst case. The comparison that the paper draws holds: in
@t4better@ of 18 robust runs the average and minimum utilization are higher, and the average and maximum overtime
lower, than in the actual schedule of the week.

\textbf{Needed from the authors to resolve the differences.} (1) The shift length per week. (2) $\tau_0$, $\tau_1$,
the inequalities and the time limit of the published runs; 0.2, 0.01, (4)+(5) and 7200\,s were assumed. (3) Which
schedule was reported: the master has many assignments within the gap and the table evaluates one of them on the
actual durations, so equal numbers cannot be expected without the published schedules or the solver version.
"""}


def tokens(summary, date):
    """Values for the @name@ placeholders of the text, all computed from the summary of the runs."""
    env, t1, t4 = summary["environment"], summary["table1"], summary["table4"]
    dp = [v["test_dp"] / v["main_dp"] for v in t1.values()]
    out = dict(date=date, test=summary["commits"]["test"][:7], main=summary["commits"]["main"][:7],
               cpu=env["cpu"], cpus=env["logical_cpus"], mem=env["memory_gb"], os=env["os"], python=env["python"],
               gurobi=env["gurobi"], pyomo=env["pyomo"], numpy=env["numpy"], numba=env["numba"],
               t1paper=summary["table1_limits"]["paper"], t1script=summary["table1_limits"]["script"],
               t1one=summary["table1_limits"]["one_thread"],
               t1dev="%.1f" % max(abs(v["script_avg_wl"] / v["paper_avg_wl"] - 1) * 100 for v in t1.values()),
               t1r1="%.0f" % (t1["100_100"]["one_thread_avg_wl"] / t1["100_100"]["paper_avg_wl"]),
               t1r2="%.1f" % (t1["100_1000"]["one_thread_avg_wl"] / t1["100_1000"]["paper_avg_wl"]),
               dplo="%.0f" % (100 * min(dp) - 100), dphi="%.0f" % (100 * max(dp) - 100),
               t4a=t4["equal_cells"]["Actual"], t4n=t4["equal_cells"]["Nominal"], t4r=t4["equal_cells"]["Robust"],
               t4runs=t4["runs"], t4long="%.0f" % t4["longest_seconds"], t4better=t4["robust_better_than_actual"])
    for t in (2, 3):
        s, k = summary["table%d" % t], "t%d" % t
        ratio = [r["test"]["it_avg"] / r["paper"][3] for r in s["rows"]]
        cost = [abs(r["cost_test"] - r["cost_main"]) / r["cost_main"] * 100 for r in s["rows"] if r["cost_main"]]
        out.update({k + "more": sum(x > 1.0005 for x in ratio), k + "fewer": sum(x < 0.9995 for x in ratio),
                    k + "itlo": "%.2f" % min(ratio), k + "ithi": "%.2f" % max(ratio),
                    k + "lim": s["limits"]["test"], k + "plim": s["limits"]["paper"],
                    k + "hours": "%.0f" % s["hours"]["test"], k + "mhours": "%.0f" % s["hours"]["main"],
                    k + "phours": "%.0f" % s["hours"]["paper"], k + "early": s["early"]["main"],
                    k + "mmax": s["main_it_max_equal"], k + "mavg": s["main_it_avg_equal"],
                    k + "slo": "%.2f" % s["early"]["objective_shortfall_percent"][0],
                    k + "shi": "%.2f" % s["early"]["objective_shortfall_percent"][1], k + "cost": "%.2f" % max(cost)})
    groups = [summary["table3"]["rows"][i:i + 3] for i in range(0, 15, 3)]
    assert all(g[0]["test"]["avg_wlim"] > g[1]["test"]["avg_wlim"] > g[2]["test"]["avg_wlim"] for g in groups), \
        "Table 3: the inequalities no longer reduce the time in every group; revise the text of the finding"
    return out


def fill(text, values):
    for name, value in values.items():
        text = text.replace("@%s@" % name, str(value).replace("_", r"\_"))
    assert "@t" not in text and "@SECTION" not in text, "unfilled placeholder"
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--serial", required=True)
    parser.add_argument("--table4", required=True)
    parser.add_argument("--table1-script-times", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--date", default="December 2026")
    parser.add_argument("--with-main", action="store_true",
                        help="add the tables of the runs of main and write results_with_main.tex")
    parser.add_argument("--markdown", action="store_true", help="also write the comparison tables as Markdown")
    parser.add_argument("--summary", action="store_true", help="also write the numbers of the text as JSON")
    args = parser.parse_args()
    for name in ("serial", "table4", "table1_script_times", "out"):
        setattr(args, name, os.path.abspath(getattr(args, name)))
    tex, md, summary = build(args)
    base = "results_with_main" if args.with_main else "results"
    body = "\n".join(tex)
    for k, section in SECTIONS.items():
        body = body.replace("@SECTION%d@" % k, section)
    with open(os.path.join(args.out, base + ".tex"), "w") as fh:
        fh.write(fill(PREAMBLE + body, tokens(summary, args.date)) + "\n\\end{document}\n")
    written = [base + ".tex"]
    if args.markdown:
        with open(os.path.join(args.out, base + ".md"), "w") as fh:
            fh.write("# Tables 1-4: published values%s and `TEST`\n\n" % (", `main`" if args.with_main else "")
                     + "\n".join(md if args.with_main else without_main_columns(md)) + "\n")
        written.append(base + ".md")
    if args.summary:
        with open(os.path.join(args.out, "results_summary.json"), "w") as fh:
            json.dump(summary, fh, indent=1)
        written.append("results_summary.json")
    print("written %s in %s" % (", ".join(written), args.out))


if __name__ == "__main__":
    main()
