"""Build Tables 1-4 from the records of run_paper_tables.py, next to the published values.

    python make_paper_tables.py --out DIR [--labels candidate main]

Writes DIR/tables.md and one CSV per table and label (DIR/table<k>_<label>.csv). Rows whose runs are not all
finished are marked with the number of finished runs. Statistics as in the paper and in the reproduce_table
scripts: Avg and Max over the runs that ended before the time limit, Avg w/lim over all runs, Limit = runs at the
limit.
"""
import argparse
import csv
import glob
import json
import os
import statistics as stat
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
INEQ_NAME = {"none": "none", "4": "(4)", "4,5": "(4),(5)"}


def published_commit(commit, out):
    """Commit ID of the published branch for a commit ID stored in a run record.

    The unpushed history was rewritten once after the runs; ``COMMIT_MAP`` next to the run folders lists
    "recorded published" pairs. IDs that are not listed are returned unchanged.
    """
    path = os.path.join(os.path.dirname(os.path.abspath(out)), "COMMIT_MAP")
    if commit and os.path.exists(path):
        for line in open(path):
            pair = line.split()
            if len(pair) == 2 and not line.startswith("#") and pair[0] == commit:
                return pair[1]
    return commit


def load(base):
    records = {}
    for path in glob.glob(os.path.join(base, "records", "*.json")):
        rec = json.load(open(path))
        records[rec["id"]] = rec
    return records


def fmt(value, digits=2):
    return "-" if value is None else "%.*f" % (digits, value)


def mean(values):
    return stat.mean(values) if values else None


def alg1_row(runs, expected=10):
    ok = [r for r in runs if r["status"] == "ok"]
    solved = [r for r in ok if not r["time_limit"]]
    return dict(done=len(ok), errors=len(runs) - len(ok), complete=len(ok) == expected,
                avg=mean([r["run_time"] for r in solved]), max=max([r["run_time"] for r in solved], default=None),
                avg_wlim=mean([r["run_time"] for r in ok]), it_avg=mean([r["iterations"] for r in ok]),
                it_max=max([r["iterations"] for r in ok], default=None), limit=len(ok) - len(solved),
                early=sum(bool(r.get("stops_early")) for r in solved), obj=mean([r["obj"] for r in solved]),
                true_cost=mean([r["bins_used"] + r["eta_exact"] for r in solved if "eta_exact" in r]))


def alg1_cells(s):
    if not s["done"]:
        return ["-"] * 8
    mark = "" if s["complete"] else " (%d/10)" % s["done"]
    return [fmt(s["avg"]), fmt(s["max"]), fmt(s["avg_wlim"]) + mark, fmt(s["it_avg"], 1), str(s["it_max"]),
            str(s["limit"]), str(s["early"]), fmt(s["true_cost"], 4)]


def table23(table, data, labels, lines, out):
    sys.path.insert(0, HERE)
    module = __import__("reproduce_table_%d" % table)
    lines += ["", "## Table %d" % table, "",
              "Time in seconds. It.: iterations. Lim.: runs at the 7200 s limit. Early: finished runs that stopped "
              "below the exact worst case of the returned assignment by more than 0.001. Cost: mean of bins + exact "
              "worst-case overtime cost of the returned assignment over the finished runs.", ""]
    head = "| m | %s | tau1 | Paper: Avg | Max | Avg w/lim | It. avg | It. max | Lim. |" % (
        "tau0" if table == 2 else "Ineq.")
    for label in labels:
        head += " %s: Avg | Max | Avg w/lim | It. avg | It. max | Lim. | Early | Cost |" % label
    lines += [head, "|" + "---|" * (head.count("|") - 1)]
    rows_csv = {label: [] for label in labels}
    for key in module.PAPER:
        if table == 2:
            m, tau0, tau1 = key
            setting, prefix = str(tau0), "t2_m%d_tau0-%s_tau1-%s_k" % (m, tau0, tau1)
        else:
            m, tau1, ineq = key
            setting, prefix = INEQ_NAME[ineq], "t3_m%d_tau1-%s_ineq-%s_k" % (m, tau1, ineq.replace(",", "-"))
        p = module.PAPER[key]
        line = "| %d | %s | %s | %s | %s | %s | %s | %d | %d |" % (m, setting, tau1, fmt(p[0]), fmt(p[1]), fmt(p[2]),
                                                                  fmt(p[3], 1), p[4], p[5])
        for label in labels:
            s = alg1_row([r for i, r in data[label].items() if i.startswith(prefix)])
            line += " " + " | ".join(alg1_cells(s)) + " |"
            rows_csv[label].append(dict(m=m, setting=setting, tau1=tau1, paper_avg=p[0], paper_max=p[1],
                                        paper_avg_wlim=p[2], paper_it_avg=p[3], paper_it_max=p[4], paper_limit=p[5],
                                        **s))
        lines.append(line)
    for label in labels:
        write_csv(os.path.join(out, "table%d_%s.csv" % (table, label)), rows_csv[label])


def table1(data, labels, lines, out):
    sys.path.insert(0, HERE)
    import reproduce_table_1 as t1

    lines += ["", "## Table 1", "",
              "Time in seconds over 30 instances per row. SOS: formulation (16) in Gurobi with its default number of "
              "threads, 1800 s limit; Lim.: runs at the limit. DP: profit DP (Algorithm 2). Omega-DP: weight DP "
              "(Appendix A). Diff.: instances on which the methods give different values (SOS runs at the limit not "
              "counted).", ""]
    head = "| n | R | Paper: SOS Avg | Max | Avg w/l | Lim. | DP Avg | Max | Omega-DP Avg | Max |"
    for label in labels:
        head += " %s: SOS Avg | Max | Avg w/l | Lim. | DP Avg | Max | Omega-DP Avg | Max | Diff. |" % label
    lines += [head, "|" + "---|" * (head.count("|") - 1)]
    rows_csv = {label: [] for label in labels}
    for (n, R), p in t1.PAPER.items():
        line = "| %d | %d | %s | %s | %s | %d | %s | %s | %s | %s |" % (n, R, fmt(p[0]), fmt(p[1]), fmt(p[2]), p[3],
                                                                         fmt(p[4]), fmt(p[5]), fmt(p[7]), fmt(p[8]))
        for label in labels:
            runs = [r for i, r in data[label].items() if i.startswith("t1_n%d_R%d_i" % (n, R)) and r["status"] == "ok"]
            if not runs:
                line += " -" + " | -" * 8 + " |"
                continue
            sos = [r for r in runs if "sos_time" in r]
            solved = [r["sos_time"] for r in sos if not r["sos_limit"]]
            s = dict(done=len(runs), sos_avg=mean(solved), sos_max=max(solved, default=None),
                     sos_avg_wl=mean([r["sos_time"] for r in sos]), sos_limit=len(sos) - len(solved) if sos else None,
                     dp_avg=mean([r["dp_time"] for r in runs]), dp_max=max(r["dp_time"] for r in runs),
                     omdp_avg=mean([r["omdp_time"] for r in runs]), omdp_max=max(r["omdp_time"] for r in runs),
                     different=sum(r["mismatch"] or not r.get("dp_equal_omdp", True) for r in runs))
            mark = "" if len(runs) == 30 else " (%d/30)" % len(runs)
            line += " %s | %s | %s | %s | %s | %s | %s | %s | %d |" % (
                fmt(s["sos_avg"]), fmt(s["sos_max"]), fmt(s["sos_avg_wl"]) + mark,
                "-" if s["sos_limit"] is None else s["sos_limit"], fmt(s["dp_avg"]),
                fmt(s["dp_max"]), fmt(s["omdp_avg"]), fmt(s["omdp_max"]), s["different"])
            rows_csv[label].append(dict(n=n, R=R, **s))
        lines.append(line)
    for label in labels:
        write_csv(os.path.join(out, "table1_%s.csv" % label.split(",")[0].replace(" ", "_")), rows_csv[label])


def table4(data, labels, lines, out):
    sys.path.insert(0, HERE)
    import reproduce_table_4 as t4

    lines += ["", "## Table 4", "",
              "Each cell: utilization Avg / Min (%), overtime Avg / Max (minutes) over the 5 days, evaluated on the "
              "actual durations. For the runs: iterations in brackets, TL if the run reached the time limit.", ""]
    head = "| Week | Schedule | Model | Paper |" + "".join(" %s |" % label for label in labels) + " Equal to paper |"
    lines += [head, "|" + "---|" * (head.count("|") - 1)]
    rows_csv = {label: [] for label in labels}
    for week in sorted(t4.SHIFT_HOURS):
        for name, omega in (("Actual", None),) + t4.OMEGAS:
            for model in (1, 2):
                paper = list(t4.PAPER[(week, name)][model - 1])
                line = "| %d | %s | V%d | %s |" % (week, name, model, " / ".join(map(str, paper)))
                equal = []
                for label in labels:
                    if omega is None:
                        metrics, extra = t4.actual_metrics(week, model), ""
                    else:
                        rec = data[label].get("t4_w%d_V%d_omega%d" % (week, model, omega))
                        if rec is None or rec["status"] != "ok":
                            line += " - |"
                            continue
                        metrics = rec["metrics"]
                        extra = " [%d%s]" % (rec["iterations"], ", TL" if rec["time_limit"] else "")
                        rows_csv[label].append(dict(week=week, schedule=name, model=model, omega=omega,
                                                    util_avg=metrics[0], util_min=metrics[1], ot_avg=metrics[2],
                                                    ot_max=metrics[3], paper=" / ".join(map(str, paper)),
                                                    iterations=rec["iterations"], run_time=rec["run_time"],
                                                    time_limit=rec["time_limit"], obj=rec["obj"],
                                                    stops_early=rec.get("stops_early")))
                    equal.append(metrics == paper)
                    line += " %s%s |" % (" / ".join(map(str, metrics)), extra)
                lines.append(line + " %s |" % (", ".join("yes" if e else "no" for e in equal) or "-"))
    for label in labels:
        write_csv(os.path.join(out, "table4_%s.csv" % label), rows_csv[label])


def script_times(folder):
    """Records from the times_<n>_<R>.csv files that the Table 1 block of sos2.py writes (SOS, profit DP, weight DP)."""
    records = {}
    for path in glob.glob(os.path.join(folder, "times_*_*.csv")):
        n, R = (int(x) for x in os.path.basename(path)[6:-4].split("_"))
        rows = [line.split(",") for line in open(path) if line.strip() and not line.startswith("#")]
        for i, (sos, dp, omdp) in enumerate(rows, start=1):
            rid = "t1_n%d_R%d_i%02d" % (n, R, i)
            records[rid] = dict(id=rid, status="ok", sos_time=float(sos), sos_limit=float(sos) > 1799,
                                dp_time=float(dp), omdp_time=float(omdp), mismatch=False)
    return records


def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True)
    parser.add_argument("--labels", nargs="*", help="sub-directories of --out to show (default: all with records)")
    parser.add_argument("--table1-script-times", help="folder with times_<n>_<R>.csv of an earlier run of the "
                                                      "Table 1 block of sos2.py, shown as an extra column group")
    args = parser.parse_args()
    out = os.path.abspath(args.out)
    names = args.labels or sorted(os.listdir(out))
    labels = [label for label in names if os.path.isdir(os.path.join(out, label, "records"))]
    data = {label: load(os.path.join(out, label)) for label in labels}
    lines = ["# Tables 1-4: published values and runs", ""]
    for label in labels:
        recs = list(data[label].values())
        env_file = os.path.join(out, label, "environment.jsonl")
        env = json.loads(open(env_file).readline()) if os.path.exists(env_file) else {}
        lines.append("- `%s`: commit %s, %d runs recorded (%d failed), Gurobi %s, %s, %s logical CPUs." % (
            label, published_commit(env.get("src_commit") or env.get("runner_commit"), out), len(recs),
            sum(r["status"] != "ok" for r in recs), env.get("gurobi"), env.get("cpu"), env.get("logical_cpus")))
    if args.table1_script_times:
        label = "script protocol, earlier run"
        data[label] = script_times(args.table1_script_times)
        labels.append(label)

    def having(prefix):
        return [label for label in labels if any(i.startswith(prefix) for i in data[label])]

    table1(data, having("t1_"), lines, out)
    table23(2, data, having("t2_"), lines, out)
    table23(3, data, having("t3_"), lines, out)
    table4(data, having("t4_"), lines, out)
    with open(os.path.join(out, "tables.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("written", os.path.join(out, "tables.md"))


if __name__ == "__main__":
    main()
