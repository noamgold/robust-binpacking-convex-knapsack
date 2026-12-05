# Reproduction of the tables

What has been reproduced, with which code, what remains, and how to run it. Last updated 5 December 2026.

## Reference values and settings

The published values of Tables 1-3 are in the `PAPER` dictionaries of `src/reproduce_table_1.py`,
`src/reproduce_table_2.py` and `src/reproduce_table_3.py`, written by the authors. The scripts also state the settings
that the authors recovered from their logs:

| | Table 1 | Table 2 | Table 3 |
|---|---|---|---|
| Problem | 2PCK alone: SOS2 in Gurobi, profit DP, weight DP | Algorithm 1 | Algorithm 1 |
| Instances | random, `n` in {100, 250, 500}, `R` in {10^2, 10^3, 10^4}, 30 budgets each (the `n = 50` block is generated first and not solved) | Song et al., `a_max = 20`, 10 files per row | Song et al., `a_max = 100`, 10 files per row |
| Rows | 9 | 15: tau0 in {0.1, 0.2, 0.4}; tau1 = 0.01 for m = 20, tau1 = 0.05 for m = 20, 30, 60, 90 | 15: tau0 = 0.2; the same m and tau1; no inequalities, (4), (4)+(5) |
| Inequalities | | none | per row |
| Separation | | weight DP | weight DP |
| Time limit | 1800 s | 7200 s | 7200 s |
| Gurobi threads | default (the paper's text says one) | default | default |
| Other | | `VarHintVal` warm start; for the rows with tau1 = 0.01 the master with variables `f[j]` (`PAPER_VERSION_FORMULATION`) | `VarHintVal` warm start |

Table 4 (case study) has no script in `src/` yet.

## Status

| Table | Code | Rows run | Result |
|---|---|---|---|
| 2 and 3 | `main` (`25ef433`), unmodified | 12 of 30: tau1 = 0.05, m = 20 and 30 | Published values reproduced closely: maximum iterations equal in 11 rows, average iterations within 1.7, times 0.87 to 1.13 of the published ones. 24 of the 120 runs stop one unit of overtime cost below the true worst case. |
| 2 and 3 | this branch (`368fb42`; the later `cfc97fb` does not touch Algorithm 1) | the same 12 rows | Every run stops at the exact worst case. Iterations differ from the published ones (table below). |
| 1 | this branch at the merge (`014f50f`) | 2 of 9: n = 100, R = 100 and 1000 | SOS2, profit DP and weight DP give the same value on all 60 instances; average times close to the published ones. |
| 1 | this branch (`cfc97fb`), DPs only | n = 100, 250 with R = 100, 1000 | Profit DP and weight DP give the same value on all 120 instances. |
| 2 and 3 | any | 18 rows: m = 60, m = 90 and tau1 = 0.01 | Not run. |
| 1 | any | 7 rows | Not run. |
| 4 | any | | Not run on this branch. |

Average and maximum number of iterations on the 12 rows (10 instances each), and average time in seconds:

| Table | m | Setting | Iterations: paper | `main` | this branch | Max: paper | `main` | this branch | Time: paper | `main` | this branch |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 20 | tau0 = 0.1 | 22.1 | 22.4 | 24.7 | 32 | 32 | 41 | 11.58 | 11.92 | 13.45 |
| 2 | 20 | tau0 = 0.2 | 21.0 | 22.7 | 26.3 | 31 | 45 | 44 | 9.87 | 11.34 | 15.07 |
| 2 | 20 | tau0 = 0.4 | 24.2 | 24.3 | 25.4 | 38 | 38 | 35 | 11.75 | 11.47 | 8.47 |
| 2 | 30 | tau0 = 0.1 | 34.6 | 34.4 | 33.0 | 49 | 49 | 37 | 25.35 | 26.06 | 19.69 |
| 2 | 30 | tau0 = 0.2 | 34.8 | 34.8 | 31.7 | 62 | 62 | 36 | 22.69 | 22.03 | 15.33 |
| 2 | 30 | tau0 = 0.4 | 37.5 | 37.5 | 57.2 | 73 | 73 | 94 | 16.32 | 16.49 | 24.79 |
| 3 | 20 | none | 29.2 | 29.4 | 26.9 | 40 | 40 | 62 | 17.57 | 18.42 | 18.55 |
| 3 | 20 | (4) | 20.1 | 19.7 | 22.5 | 34 | 34 | 33 | 2.77 | 2.71 | 3.35 |
| 3 | 20 | (4),(5) | 16.8 | 16.8 | 17.2 | 28 | 28 | 32 | 1.68 | 1.46 | 1.69 |
| 3 | 30 | none | 33.7 | 32.7 | 33.0 | 50 | 50 | 53 | 19.56 | 19.11 | 20.02 |
| 3 | 30 | (4) | 31.7 | 31.7 | 38.1 | 56 | 56 | 76 | 9.73 | 10.31 | 15.66 |
| 3 | 30 | (4),(5) | 27.5 | 27.5 | 25.7 | 39 | 39 | 46 | 3.89 | 4.24 | 4.15 |
| | | all 120 runs | 27.8 | 27.8 | 30.1 | | | | | | |

The runs of each code were made four at a time next to other jobs, so the times are indicative only. The runs of
`main` are repeatable: two separate passes gave the same iterations and objective in 120 of 120 runs.

The evidence is in `results/upstream_main/` (logs, one record per run, the scripts that made them, and a README).

## Why the two codes differ

The weight DP on `main` never gives the whole budget to one function, so its value can be one unit of overtime cost
too low; Algorithm 1 then stops early or continues along another path. This branch has the corrected DP and further
fixes of the separation ([decisions.md](decisions.md), entries 3 and 4). With the weight DP of `main` substituted, the
merged code of this branch gave the iterations, Theta and objective of `main` in 120 of 120 runs, so at the merge the
DP was the only difference in behaviour on these rows.

## How to run

All commands from `src/`, with the virtual environment of the repository. Results go to `src/reproduce_out/`.

```bash
../.venv/bin/python reproduce_table_3.py --tau1 0.05 --m 20 --ineq 4,5      # one row, about 15 s
../.venv/bin/python reproduce_table_2.py --tau1 0.05 --m 20 30              # six rows, about 15 min
../.venv/bin/python reproduce_table_3.py --tau1 0.05 --m 20 30              # six rows, about 10 min
../.venv/bin/python reproduce_table_1.py --n 100 --R 100                    # one row, about 30 s
../.venv/bin/python reproduce_table_2.py                                    # the whole table
```

To run the code of `main` without changing the working tree:

```bash
git archive origin/main | tar -x -C /tmp/main_export && cd /tmp/main_export/src
```

## Time needed

Sum of the published average times over all runs of a table, run one after the other:

| Table | Hours | Of which |
|---|---|---|
| 1 | 22.6 | SOS2 20.4 |
| 2 | 29.5 | rows with tau1 = 0.01: 14.6; m = 90: 9.5; m = 60: 5.1 |
| 3 | 37.4 | rows with tau1 = 0.01: 19.2; m = 90: 16.9; m = 60: 1.1 |

So one complete pass over Tables 1-3 takes about 90 hours of run time; this is the sum of many runs with limits of
30 minutes and 2 hours, not a single long solve. The rows can be run side by side, which shortens the wall-clock
time and makes the measured times less comparable with the paper.

Where the time of an Algorithm 1 run goes was measured in the re-run of October 2026 on the branch
`section5-2pck-formulations` (`results/section5` there; 900 runs with three Gurobi formulations as separation):
87.7% in the master solves, 0.05% in the separation and 12.3% in Python between them. In the Table 2 rows with
m = 90 the last share was 45.8%; a profile of one such run attributes it to the deep copy of the Pyomo model and the
rebuild of the Gurobi model in every iteration. No Gurobi log of any run was kept, so why individual master solves
are slow is not known.

## Open points

- The 18 expensive rows of Tables 2 and 3 and seven rows of Table 1 have not been run with either code.
- Table 4 needs a script in `src/`; an earlier study on this branch is in `results/test_verification/`.
- The average iterations of `main` differ from the published ones in 7 of the 12 rows by up to 1.7. Whether the
  Gurobi version explains this (13.0.3 here) has not been tested.
- In 3 of the 120 runs of `main`, Theta is above the exact worst case of the returned assignment by more than 0.001
  (at most 0.028). Not explained.
