# Pull request `TEST` into `main`

Title and body for the pull request, and the commands to publish it. Status of 5 December 2026: the serial runs of
Tables 1-3 are in progress; complete the summary table from
`results/paper_tables/20261205_serial/tables.md` before asking for review.

## Commands

```bash
git push origin TEST
gh pr create --base main --head TEST --draft \
  --title "Exact separation, tests and reproduction of Tables 1-4" \
  --body-file <(sed -n '/^<!-- body -->$/,$p' docs/pull_request.md | tail -n +2)
```

Without `gh`: push, then open
`https://github.com/noamgold/robust-binpacking-convex-knapsack/compare/main...TEST` and paste the body below.
Before pushing, decide items 5 and 7 of "Decisions requested".

<!-- body -->
## What changed in the algorithm, and does it change the paper's results?

The weight DP that solves the separation problem never assigned the whole budget to one bin, so its value could be
one unit of overtime cost too low and Algorithm 1 could stop before the worst case. `TEST` fixes this and five
smaller defects of the separation step. With `main`, 24 of the 120 runs of the twelve cheapest rows of Tables 2 and 3
stop early; the reported objective is then 0.08% to 0.63% below the true cost of the returned assignment, and the
number of bins is unaffected. With `TEST` every run stops at the exact worst case, and the iteration counts differ
from the published ones (30.1 against 27.8 on average over these rows). The conclusions drawn from the tables are
not affected on the rows finished so far; the published counts are those of `main`.

| Table | Protocol verified | Published values reproduced | Changed on `TEST` |
|---|---|---|---|
| 1 | Yes, except the thread count: manuscript one thread, script and published times Gurobi's default | Yes with the script's protocol (38 runs at the limit, the same in all 9 rows; times within a few percent). One-thread runs: in progress | Values no; DP times in progress |
| 2 | Yes, from the authors' script | By `main`: yes on the 6 rows finished; 9 rows in progress | Exact stopping; other iteration counts |
| 3 | Yes, from the authors' script | By `main`: yes on the 6 rows finished; 9 rows in progress | As Table 2 |
| 4 | No: shift lengths inferred, gaps and inequalities assumed | Actual 6 of 6, nominal 4 of 6, robust 3 of 18 cells | `main` has no code for it |

Reports: [docs/reproduction.md](docs/reproduction.md) (every row, published values next to the runs, protocols) and
[docs/changes_vs_main.md](docs/changes_vs_main.md) (each bug: trigger, old behaviour, fix, verification, effect).

## Tests

`.venv/bin/python -m pytest`: 68 tests in about 45 s, 67 pass and 1 is an expected failure that documents
`MONOTONICITY_CUT`. They compare the solvers, the separation and Algorithm 1 with enumeration on small instances. A
fresh clone installed from `requirements-dev.txt` passes them and reproduces a row with the command in the README.

## Known limitations

- Iteration counts and times depend on the Gurobi version, the thread count and the load of the shared machine.
- The four core files show as almost fully changed in the diff because of earlier documentation and renaming on
  `TEST`; `docs/changes_vs_main.md` lists the functional differences.
- No performance work or restructuring was done; the settings of Algorithm 1 remain module-level names.
- The profit DP needs integer profits; this is not checked at run time.

## Decisions requested

1. **Which numbers accompany the paper**: the tables of `TEST` (exact, other iteration counts), the published tables
   with a note on the early stop, or both.
2. **`MONOTONICITY_CUT`** (on by default on `main`) can exclude the optimum when tau0 > 0. It is off on `TEST` and in
   all reproduction scripts and was not changed. Remove, restrict to exact master solves, or keep as is?
3. **Table 4 settings**: shift length per week (8, 10, 7 hours inferred from the Actual rows), tau0, tau1,
   inequalities, time limit, and which of the equally good schedules was reported.
4. **Threads in Table 1**: should the table follow the manuscript (one thread) or the script (default)?
5. **Data files that `main` removed and `TEST` still has**: `data/Department 13300_English_Lean.xlsx` (one row per
   surgery case), `data/omega.rtf` (19 MB), a PDF and two PNG files. Merging brings them back. Keep or remove?
6. **`results/`** holds about 1,300 files (26 MB), mostly logs of the study of October and November. Keep or move out?
7. **Gurobi license number**: removed from all files, but 541 log files of the unpushed commit `7b74e85` contain it.
   Push as is, or rewrite that commit first?
