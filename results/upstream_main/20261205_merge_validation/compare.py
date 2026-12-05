"""Compare the validation runs with each other and with the reference runs made with origin/main."""
import collections
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER_IT = {(2, 20, 0.1, "none"): 22.1, (2, 20, 0.2, "none"): 21.0, (2, 20, 0.4, "none"): 24.2,
            (2, 30, 0.1, "none"): 34.6, (2, 30, 0.2, "none"): 34.8, (2, 30, 0.4, "none"): 37.5,
            (3, 20, 0.2, "none"): 29.2, (3, 20, 0.2, "4"): 20.1, (3, 20, 0.2, "4,5"): 16.8,
            (3, 30, 0.2, "none"): 33.7, (3, 30, 0.2, "4"): 31.7, (3, 30, 0.2, "4,5"): 27.5}


def load(pattern):
    out = {}
    for path in sorted(glob.glob(pattern)):
        for line in open(path):
            r = json.loads(line)
            out[(r["table"], r["m"], r["tau0"], r["ineq"], r["instance"])] = r
    return out


sets = collections.OrderedDict(
    upstream=load(os.path.join(HERE, "..", "20261205_exactness_check", "records_*.jsonl")),
    merged_upstream_dp=load(os.path.join(HERE, "merged_upstream_dp_*.jsonl")),
    merged=load(os.path.join(HERE, "merged_t*.jsonl")),
    pre_merge=load(os.path.join(HERE, "pre_merge_*.jsonl")))
summary = {}
print("%-20s %5s %12s %12s %s" % ("code", "runs", "time limits", "stop early", "largest eta* - theta*"))
for name, recs in sets.items():
    early = [r for r in recs.values() if r["stops_early"]]
    summary[name] = dict(runs=len(recs), time_limits=sum(r["time_limit"] for r in recs.values()), stops_early=len(early),
                         largest_gap=max((r["eta_minus_theta"] for r in recs.values()), default=None))
    print("%-20s %5d %12d %12d %.6f" % (name, len(recs), summary[name]["time_limits"], len(early), summary[name]["largest_gap"]))


def same(a, b):
    keys = sorted(set(sets[a]) & set(sets[b]))
    it = sum(sets[a][k]["iterations"] == sets[b][k]["iterations"] for k in keys)
    val = sum(abs(sets[a][k]["obj"] - sets[b][k]["obj"]) < 1e-9 and abs(sets[a][k]["theta"] - sets[b][k]["theta"]) < 1e-9
              for k in keys)
    summary["%s_vs_%s" % (a, b)] = dict(runs=len(keys), identical_iterations=it, identical_theta_and_objective=val)
    print("%-20s vs %-20s: %d runs, identical iterations %d, identical theta* and objective %d" % (a, b, len(keys), it, val))


print()
same("merged_upstream_dp", "upstream")
same("merged", "upstream")
same("merged", "pre_merge")

print("\naverage iterations per row")
print("%-5s %-3s %-5s %-5s | %8s %8s %18s %8s %10s" % ("table", "m", "tau0", "ineq", "paper", "upstream", "merged+upstream DP", "merged", "pre-merge"))
rows = collections.OrderedDict()
for k in sets["upstream"]:
    rows.setdefault(k[:4], []).append(k)
by_row = []
for row, keys in rows.items():
    avg = {name: sum(recs[k]["iterations"] for k in keys) / len(keys) for name, recs in sets.items() if all(k in recs for k in keys)}
    by_row.append(dict(table=row[0], m=row[1], tau0=row[2], ineq=row[3], paper=PAPER_IT[row], **avg))
    print("%-5d %-3d %-5s %-5s | %8.1f %8.1f %18.1f %8.1f %10.1f" % (*row, PAPER_IT[row], avg.get("upstream", float("nan")),
          avg.get("merged_upstream_dp", float("nan")), avg.get("merged", float("nan")), avg.get("pre_merge", float("nan"))))
tot = {name: sum(r["iterations"] for r in recs.values()) / max(1, len(recs)) for name, recs in sets.items()}
print("%-21s | %8.1f %8.1f %18.1f %8.1f %10.1f" % ("all 120 runs", sum(PAPER_IT.values()) / 12, tot["upstream"], tot["merged_upstream_dp"], tot["merged"], tot["pre_merge"]))
summary["average_iterations_by_row"] = by_row
summary["average_iterations_all"] = dict(paper=sum(PAPER_IT.values()) / 12, **tot)

# true cost of the returned assignment: bins used + exact worst-case overtime cost
better = sum(sets["merged"][k]["bins_used"] + sets["merged"][k]["eta_exact"] < sets["upstream"][k]["bins_used"] + sets["upstream"][k]["eta_exact"] - 1e-9 for k in sets["merged"])
worse = sum(sets["merged"][k]["bins_used"] + sets["merged"][k]["eta_exact"] > sets["upstream"][k]["bins_used"] + sets["upstream"][k]["eta_exact"] + 1e-9 for k in sets["merged"])
print("\ntrue cost (bins + exact worst-case overtime cost) of the returned assignment, merged vs upstream: lower in %d runs, higher in %d, equal in %d" % (
    better, worse, len(sets["merged"]) - better - worse))
summary["true_cost_merged_vs_upstream"] = dict(lower=better, higher=worse, equal=len(sets["merged"]) - better - worse)
json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)
