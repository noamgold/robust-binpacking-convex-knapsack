# Reproduction of the tables

What each table needs, what has been run, how the results compare with the paper, and what is open. Last updated
5 December 2026. Published values are those in the `PAPER` dictionaries of `src/reproduce_table_1.py` to
`src/reproduce_table_4.py`.

## Row map

Every row of Tables 1-4, its instances, settings and command (run from `src/` with `../.venv/bin/python`). The
settings of Tables 1-3 are those the authors recovered from their logs and wrote into their scripts.

| Table | Rows | Instances | Settings | Command for one row |
|---|---|---|---|---|
| 1 | 9: `n` in {100, 250, 500} x `R` in {10^2, 10^3, 10^4} | 30 per row, random, NumPy seed 0, generated in the order n = 50, 100, 250, 500 (the n = 50 block is generated and not solved); budget ceil((5+3i)/101 * sum u), i = 1..30 | SOS2 model (16) in Gurobi, 1800 s limit, Gurobi's default threads (the paper's text says one thread); profit DP; weight DP | `reproduce_table_1.py --n 100 --R 100` |
| 2 | 15: m = 20 with tau1 = 0.01, and m in {20, 30, 60, 90} with tau1 = 0.05, each for tau0 in {0.1, 0.2, 0.4} | 10 per row: `data/<m>/<m>_(1,20)_<k>.txt`, k = 0..9; m = 20 uses the first 20 items of the 30-item file | no inequalities; weight DP separation; `VarHintVal` warm start; 7200 s limit; default threads; for tau1 = 0.01 the master with variables `f[j]` | `reproduce_table_2.py --m 20 --tau0 0.1 --tau1 0.05` |
| 3 | 15: the same m and tau1, each with no inequalities, (4), (4)+(5); tau0 = 0.2 | 10 per row: `data/<m>/<m>_(1,100)_<k>.txt` | as Table 2 otherwise | `reproduce_table_3.py --m 20 --tau1 0.05 --ineq 4,5` |
| 4 | 15: Weeks 3, 7, 8 x Actual, Nominal, Robust 80/90/95%, each for models V1 and V2 | `data/Dep13300_Week<w>_V<v>.csv`; a_bar = round(a), a_hat = round(ahat); Omega = 0, 477, 721, 971; 5 bins; c = 4/V | V = 8, 10, 7 hours for Weeks 3, 7, 8; tau0 = 0.2, tau1 = 0.01, inequalities (4)+(5), 7200 s limit (assumed, see below) | `reproduce_table_4.py --weeks 8 --models 1` |

In all runs of Algorithm 1: a_hat = ceil(0.4 a_bar), Omega = ceil(0.1 sum a_hat), V = floor((sum a_bar + sum a_hat)/8),
c = 1.5/V and ceil(2 (sum a_bar + Omega)/V) bins (Tables 2 and 3); stopping tolerance 0.001.

`src/run_paper_tables.py --table <k> --out DIR` runs the same rows one instance per process, resumably, with a record
and a log per run; `src/make_paper_tables.py --out DIR` builds the tables from the records.

## Missing details for the authors (Table 4)

The manuscript and the repository do not state the following; the values used are in `src/reproduce_table_4.py`.

1. **Shift length V per week.** 8, 10 and 7 hours are used. Evidence: with these values the six "Actual" rows computed
   from the data equal the published ones exactly.
2. **Gaps tau0 and tau1, inequalities, time limit.** The defaults of `rebpp.py` are used (0.2, 0.01, (4)+(5), 7200 s).
3. **Which schedule was reported.** The master has many optimal and near-optimal assignments (12 to 14 surgeries, 5
   days, gap 0.01), and Table 4 evaluates one of them on the actual durations. Even the nominal rows (Omega = 0, one
   master solve) differ from the paper in some cells. Without the solver version, thread count and gap of the
   published runs, or the published schedules themselves, equal numbers cannot be expected.

## Runs of 5 December 2026: all tables (in progress)

Folder `results/paper_tables/20261205/` (its README explains how to follow and continue the runs).

- **Candidate:** this branch at commit `28bf936`, all four tables.
- **Baseline:** `main` at `25ef433`, Tables 2 and 3, because the correctness fixes change those results. Table 1 does
  not depend on the fixes and is run with the candidate only. `main` has no Table 4 code.
- Three queues run side by side, each with one Gurobi process (default threads, at most 32), on a shared 96-core
  machine. Times are therefore comparable between candidate and baseline only roughly, and with the paper only as an
  order of magnitude.
- Expected duration by the published times: about 2.3 days. `results/paper_tables/20261205/tables.md` is generated
  from the finished runs and shows unfinished rows as such.

**Table 4 with the candidate is finished** (24 runs; none at the time limit, the longest 723 s; every run stops at
the exact worst case). Each cell is utilization Avg / Min (%) and overtime Avg / Max (minutes):

| Week | Schedule | V1 paper | V1 candidate | V2 paper | V2 candidate |
|---|---|---|---|---|---|
| 3 | Actual | 81 / 24 / 131 / 625 | equal | 81 / 24 / 131 / 625 | equal |
| 3 | Nominal | 90 / 68 / 87 / 410 | 94 / 84 / 69 / 320 | 96 / 81 / 61 / 200 | 90 / 62 / 89 / 170 |
| 3 | Robust 80% | 96 / 86 / 61 / 170 | 96 / 86 / 59 / 170 | 97 / 86 / 53 / 160 | 100 / 99 / 41 / 100 |
| 3 | Robust 90% | 95 / 84 / 62 / 310 | 96 / 84 / 61 / 295 | 97 / 86 / 53 / 160 | equal |
| 3 | Robust 95% | 95 / 86 / 62 / 310 | 98 / 95 / 48 / 180 | 97 / 86 / 53 / 125 | equal |
| 7 | Actual | 75 / 10 / 66 / 210 | equal | 75 / 10 / 66 / 210 | equal |
| 7 | Nominal | 79 / 48 / 38 / 105 | equal | 79 / 44 / 38 / 105 | equal |
| 7 | Robust 80% | 83 / 67 / 16 / 80 | 83 / 66 / 16 / 80 | 86 / 78 / 0 / 0 | 86 / 68 / 0 / 0 |
| 7 | Robust 90% | 82 / 52 / 22 / 105 | 82 / 66 / 21 / 105 | 86 / 73 / 1 / 5 | 86 / 76 / 0 / 0 |
| 7 | Robust 95% | 86 / 67 / 0 / 0 | 84 / 66 / 13 / 63 | 81 / 38 / 30 / 85 | equal |
| 8 | Actual | 57 / 10 / 399 / 1640 | equal | 57 / 10 / 399 / 1640 | equal |
| 8 | Nominal | 83 / 57 / 290 / 1225 | equal | 91 / 76 / 254 / 1000 | equal |
| 8 | Robust 80% | 90 / 56 / 260 / 1225 | 87 / 50 / 270 / 1075 | 91 / 54 / 256 / 1075 | 87 / 46 / 273 / 1230 |
| 8 | Robust 90% | 88 / 57 / 267 / 1230 | 90 / 82 / 258 / 1145 | 97 / 93 / 230 / 1030 | 86 / 57 / 276 / 1215 |
| 8 | Robust 95% | 82 / 46 / 294 / 1055 | 87 / 38 / 271 / 1170 | 89 / 65 / 261 / 1205 | 92 / 60 / 250 / 995 |

All 6 Actual cells, 4 of 6 nominal cells and 3 of 18 robust cells equal the published ones. The differences are
open: they can come from the unknown gaps and from the choice among equally good schedules (see above). The
comparison that the paper draws holds here too: in all 18 robust runs the average and minimum utilization are
higher, and the average and maximum overtime lower, than in the actual schedule of the week.

## Checkpoint: the 12 cheap rows of Tables 2 and 3 (120 runs per code)

Rows with tau1 = 0.05 and m = 20, 30. Evidence in `results/upstream_main/` (its README lists the folders).

| Table | m | Setting | Iterations avg: paper | `main` | candidate | Iterations max: paper | `main` | candidate | Time avg (s): paper | `main` | candidate | Early stops `main` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 20 | tau0 = 0.1 | 22.1 | 22.4 | 24.7 | 32 | 32 | 41 | 11.58 | 11.92 | 13.45 | 4 |
| 2 | 20 | tau0 = 0.2 | 21.0 | 22.7 | 26.3 | 31 | 45 | 44 | 9.87 | 11.34 | 15.07 | 1 |
| 2 | 20 | tau0 = 0.4 | 24.2 | 24.3 | 25.4 | 38 | 38 | 35 | 11.75 | 11.47 | 8.47 | 2 |
| 2 | 30 | tau0 = 0.1 | 34.6 | 34.4 | 33.0 | 49 | 49 | 37 | 25.35 | 26.06 | 19.69 | 1 |
| 2 | 30 | tau0 = 0.2 | 34.8 | 34.8 | 31.7 | 62 | 62 | 36 | 22.69 | 22.03 | 15.33 | 4 |
| 2 | 30 | tau0 = 0.4 | 37.5 | 37.5 | 57.2 | 73 | 73 | 94 | 16.32 | 16.49 | 24.79 | 2 |
| 3 | 20 | none | 29.2 | 29.4 | 26.9 | 40 | 40 | 62 | 17.57 | 18.42 | 18.55 | 1 |
| 3 | 20 | (4) | 20.1 | 19.7 | 22.5 | 34 | 34 | 33 | 2.77 | 2.71 | 3.35 | 2 |
| 3 | 20 | (4),(5) | 16.8 | 16.8 | 17.2 | 28 | 28 | 32 | 1.68 | 1.46 | 1.69 | 2 |
| 3 | 30 | none | 33.7 | 32.7 | 33.0 | 50 | 50 | 53 | 19.56 | 19.11 | 20.02 | 1 |
| 3 | 30 | (4) | 31.7 | 31.7 | 38.1 | 56 | 56 | 76 | 9.73 | 10.31 | 15.66 | 2 |
| 3 | 30 | (4),(5) | 27.5 | 27.5 | 25.7 | 39 | 39 | 46 | 3.89 | 4.24 | 4.15 | 2 |
| | | all 120 runs | 27.8 | 27.8 | 30.1 | | | | | | | 24 |

The paper does not publish objective values, so only `main` and the candidate can be compared on them.

- **`main` reproduces the published counts** (maximum equal in 11 of 12 rows, average within 1.7), and its runs are
  repeatable (two passes: 120 of 120 equal).
- **Early stops of `main`.** In 24 runs the reported objective is below the true cost of the returned assignment
  (bins + exact worst-case overtime cost) by exactly one unit of overtime cost, 0.005 to 0.039, which is 0.08% to
  0.63% of the cost. The number of bins is not affected. The candidate has no such run.
- **Do the early stops change the solution quality?** Hardly, on these rows. Mean true cost over the 24 instances:
  `main` 6.3284, candidate 6.3294; over the other 96: 6.2998 and 6.3037. Per instance the candidate is lower in 30,
  equal in 53 and higher in 37, by at most 1.2%. Both codes stop the master at a gap of 5%, which is much larger than
  the error of the early stop.
- **Reported objective above the true cost.** In 3 runs of `main` and 2 of the candidate, Theta is above the exact
  worst case of the returned assignment (by at most 0.028). This is expected: the master is solved to a gap, and a
  solution inside the gap need not have Theta at its smallest value.
- **Why the iteration counts differ.** The two codes add different scenarios from the first early stop or the first
  different worst-case scenario on, and then follow different paths; with a gap of 5% both paths are valid. With the
  weight DP of `main` substituted, the candidate at the merge gave the iterations, Theta and objective of `main` in 120
  of 120 runs.

### One early stop in detail

Table 2, m = 20, tau0 = 0.4, instance 4 (`results/upstream_main/20261205_worked_case/`): V = 38, Omega = 10, c = 1.5/38.
`main` stops after 26 iterations with 6 bins and Theta = 0.3158, which is 8 units of overtime. Three of the bins have
load 37, one unit below capacity, and total deviation 16. Giving the whole budget of 10 to one of them causes 9 units
of overtime, 0.3553. The weight DP of `main` only considers leaving 1 to Omega - 1 units of budget to the other bins,
so the case "everything to one bin" is missing and it reports 8 units. The stopping test eta <= Theta + 0.001 passes
with 0.3158 and would fail with 0.3553. Reported objective 6.3158; true cost of the assignment 6.3553 (0.62% more).

## Earlier runs on this branch

- Table 1 with the candidate at the merge (`014f50f`): n = 100 with R = 100 and 1000, all three methods agree on 60
  instances, times close to the published ones. DPs only at `cfc97fb`: n = 100, 250 with R = 100, 1000, the two DPs
  agree on 120 instances.
- `results/test_verification/`: a study of October and November 2026 with the code before the merge (Tables 1-4).
- `results/section5` on the branch `section5-2pck-formulations`: 900 runs of Algorithm 1 with three Gurobi
  formulations as separation. There the master solves took 87.7% of the run time, the separation 0.05% and Python
  between them 12.3% (45.8% in the Table 2 rows with m = 90, from the deep copy of the Pyomo model and the rebuild
  of the Gurobi model in every iteration).

## Time needed

Sum of the published average times over all runs of a table, one after the other:

| Table | Hours | Of which |
|---|---|---|
| 1 | 22.6 | SOS2 20.4 |
| 2 | 29.5 | rows with tau1 = 0.01: 14.6; m = 90: 9.5; m = 60: 5.1 |
| 3 | 37.4 | rows with tau1 = 0.01: 19.2; m = 90: 16.9; m = 60: 1.1 |
| 4 | under 1 | measured with the candidate |

One pass over Tables 1-3 takes about 90 hours of run time. It is the sum of 570 runs with limits of 30 minutes and
2 hours, not one long solve.

## Open points

- The full runs are in progress; rows without results are open until `tables.md` shows them.
- Table 4: the three details above.
- The average iterations of `main` differ from the published ones in 7 of the 12 cheap rows by up to 1.7. Whether the
  Gurobi version explains this (13.0.3 here) has not been tested.
- The paper states one thread for the SOS2 runs of Table 1; the authors' script and logs use Gurobi's default. The
  runs here follow the script.
