# Pull request `TEST` into `main`

Title and body for the pull request, and the commands to publish it. The pull request is for review by the authors;
it is not to be merged by the submitter.

## Commands

```bash
git push origin TEST
gh pr create --base main --head TEST \
  --title "Exact separation, tests and reproduction of Tables 1-4" \
  --body-file <(sed -n '/^<!-- body -->$/,$p' docs/pull_request.md | tail -n +2)
```

Without `gh`: push, then open
`https://github.com/noamgold/robust-binpacking-convex-knapsack/compare/main...TEST` and paste the body below.
The unpushed history was rewritten on 14 December 2026 so that no commit contains the Gurobi license number;
`results/paper_tables/COMMIT_MAP` (branch `TEST-results`) maps the commit IDs stored in the run records to the published ones.

<!-- body -->
## What changed in the algorithm, and does it change the paper's results?

The weight DP that solves the separation problem never assigned the whole budget to one bin, so its value could be
one unit of overtime cost too low and Algorithm 1 could stop before the worst case. `TEST` fixes this and five
smaller defects of the separation step, adds tests against enumeration, a script for Table 4, and a re-run of every
table with `main` and `TEST` under the same conditions (one solver job at a time, the settings of the authors'
scripts).

- `main` reproduces the published Tables 2 and 3 (maximum iterations equal in 13 and 14 of 15 rows), so the published
  numbers were made with this defect: 42 of 150 runs of Table 2 and 36 of 150 of Table 3 stop early, and the reported
  objective is then 0.03% to 0.77% below the true cost of the returned assignment.
- With `TEST` every run stops at the exact worst case. The numbers of the tables change: Table 2 needs more
  iterations in 11 rows, has 14 runs at the time limit instead of 2 and takes 55 h instead of 27 h; Table 3 changes
  little (8 runs at the limit with both, 40 h against 35 h).
- The conclusions drawn from the tables hold: DP faster than SOS (Table 1), inequalities (4) and (5) reduce the time
  (Table 3), robust schedules better than the actual ones on all four measures (Table 4).

| Table | Protocol verified | Published values reproduced | Changed on `TEST` |
|---|---|---|---|
| 1 | Yes, except the thread count: manuscript one thread, script and published times Gurobi's default | Script protocol: yes (38 runs at the limit, the same in all 9 rows, times within 0.8%). One thread: no (50 at the limit) | Values no; profit DP 12% to 16% slower |
| 2 | Yes, from the authors' script | By `main`: yes | Exact stopping (42 early stops on `main`); 14 runs at the limit against 2; 55 h against 27 h |
| 3 | Yes, from the authors' script | By `main`: yes | Exact stopping (36 early stops on `main`); 8 runs at the limit with both; 40 h against 35 h |
| 4 | No: shift lengths inferred, gaps and inequalities assumed | Actual 6 of 6, nominal 4 of 6, robust 3 of 18 cells | `main` has no code for it |

Reports:
- [docs/results_tables.pdf](docs/results_tables.pdf): every table in the layout of the paper, published values and `TEST`, with a comparison.
- [docs/results_tables_with_main.pdf](docs/results_tables_with_main.pdf): the same with the runs of `main`.
- [docs/reproduction.md](docs/reproduction.md): protocol, findings and row-by-row comparison, with the records behind each number.
- [docs/changes_vs_main.md](docs/changes_vs_main.md): each bug with trigger, old behaviour, fix, verification and effect on the tables.

## Tests

`.venv/bin/python -m pytest`: 68 tests in about 45 s, 67 pass and 1 is an expected failure that documents
`MONOTONICITY_CUT`. They compare the solvers, the separation and Algorithm 1 with enumeration on small instances. A
fresh clone installed from `requirements-dev.txt` passes them, reproduces a row with the command in the README, and
regenerates the tables from the records on the branch `TEST-results` (the run records and logs, 17 MB, are kept
there and are not part of this pull request).

## Known limitations

- Iteration counts and times depend on the Gurobi version (13.0.3 here), the thread count and the machine. In a few
  m = 20 rows `main` differs slightly from the published counts; the cause was not established.
- Which of the fixes contributes how much to the changes in Tables 2 and 3 was not separated; only the budget fix was
  shown to act on its own.
- The four core files show as almost fully changed in the diff because of earlier documentation and renaming on
  `TEST`; `docs/changes_vs_main.md` lists the functional differences.
- No performance work or restructuring was done. The profit DP needs integer profits; this is not checked at run time.

## Decisions requested

1. **Which numbers accompany the paper**: the tables of `TEST` (exact, other iteration counts and times), the
   published tables with a note on the early stop, or both.
2. **`MONOTONICITY_CUT`** (on by default on `main`) can exclude the optimum when tau0 > 0. It is off on `TEST` and in
   all reproduction scripts and was not changed. Remove, restrict to exact master solves, or keep as is?
3. **Table 4 settings**: shift length per week (8, 10, 7 hours inferred from the Actual rows), tau0, tau1,
   inequalities, time limit, and which of the equally good schedules was reported.
4. **Threads in Table 1**: should the table follow the manuscript (one thread) or the script (default)?
