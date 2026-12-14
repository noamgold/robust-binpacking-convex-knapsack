"""Write the results report: Tables 1-4 in the layout of the paper for the published values and TEST.

With --with-main the runs of main are added and the files are named results_tables_with_main.*.

    python make_results_report.py --serial DIR --table4 DIR --table1-script-times DIR --out docs

DIR are folders written by run_paper_tables.py (labels test, main, test_threads1, main_dp in --serial; label
candidate in --table4) and the folder with the times_<n>_<R>.csv files of the Table 1 block of sos2.py. Writes
<out>/results_tables.tex (compile with pdflatex or tectonic), <out>/results_tables.md and <out>/results_summary.json
(the numbers quoted in the reports). Every number is computed from the records.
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
    summary["table4"] = dict(equal_cells=equal, runs=len(t4), at_limit=sum(r["time_limit"] for r in t4.values()),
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
\usepackage{booktabs,multirow,float,caption}
\captionsetup{font=small,labelformat=empty}
\title{Robust Extensible Bin Packing and a Convex Knapsack Problem:\\ Tables 1--4, published values and re-runs with
%s}
\author{}
\date{%s}
\begin{document}
\maketitle
\noindent Every table is in the layout of the paper. For each table the published values come first, then the
re-runs%s. All runs were made one solver job at a time on one machine (%s, %s logical CPUs, Gurobi %s); %s. Avg and Max are over the runs that ended before the time
limit, Avg w/l (w/lim) over all runs, Limit is the number of runs at the limit. The numbers are generated from the
run records by \texttt{src/make\_results\_report.py}; the reports \texttt{reports/reproduction.md} and
\texttt{reports/changes\_vs\_main.md} explain the differences.

"""


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--serial", required=True)
    parser.add_argument("--table4", required=True)
    parser.add_argument("--table1-script-times", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--date", default="December 2026")
    parser.add_argument("--with-main", action="store_true",
                        help="add the runs of main and write results_tables_with_main.* instead of results_tables.*")
    args = parser.parse_args()
    for name in ("serial", "table4", "table1_script_times", "out"):
        setattr(args, name, os.path.abspath(getattr(args, name)))
    tex, md, summary = build(args)
    env, commits = summary["environment"], summary["commits"]
    base = "results_tables_with_main" if args.with_main else "results_tables"
    test_commit = r"\texttt{TEST} is commit \texttt{%s}" % commits["test"][:7]
    if args.with_main:
        who, extra = r"\texttt{main} and \texttt{TEST}", ""
        code = r"\texttt{main} is commit \texttt{%s} and %s" % (commits["main"][:7], test_commit)
    else:
        who, extra, code = r"\texttt{TEST}", " and a comparison of the two", test_commit
    with open(os.path.join(args.out, base + ".tex"), "w") as fh:
        fh.write(PREAMBLE % (who, args.date, extra, env["cpu"], env["logical_cpus"], env["gurobi"], code)
                 + "\n".join(tex) + "\n\\end{document}\n")
    if not args.with_main:
        md = without_main_columns(md)
    with open(os.path.join(args.out, base + ".md"), "w") as fh:
        fh.write("# Tables 1-4: published values%s and `TEST`\n\nGenerated by `src/make_results_report.py` from the "
                 "run records; the same tables in the layout of the paper are in `%s.pdf`.\n\n"
                 % (", `main`" if args.with_main else "", base) + "\n".join(md) + "\n")
    with open(os.path.join(args.out, "results_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    print("written %s.tex, %s.md, results_summary.json in %s" % (base, base, args.out))


if __name__ == "__main__":
    main()
