# Checks of the authors' reproduction scripts (`origin/main`, commit `25ef433`)

On 2026-12-01 the repository owner added `src/reproduce_table_1.py`, `src/reproduce_table_2.py`,
`src/reproduce_table_3.py` and `src/reproduce_common.py` to `main`. This folder holds two checks of that code,
run on 2026-12-05 on `optisparse` (AMD EPYC 9655P, 96 cores) with Python 3.12.3, Gurobi 13.0.3 and Pyomo 6.10.1.
Both ran an unmodified export of the commit (`git archive origin/main | tar -x -C <dir>`), not the working tree.

| Folder | Question | Answer |
|---|---|---|
| [20261205_representative_rows](20261205_representative_rows) | Do the scripts reproduce the published values on the cheap rows? | Yes, closely: 11 of 12 rows have the published maximum number of iterations. |
| [20261205_exactness_check](20261205_exactness_check) | Does Algorithm 1 stop at the true worst case? | Not always: 24 of 120 runs stop one unit of overtime cost early. |

## 1. Representative rows

Rows with tau1 = 0.05 and m = 20, 30 of Tables 2 and 3 (12 rows, 10 instances each), with the settings the
scripts state for the paper: Omega-DP separation, `VarHintVal` warm start, no branch-and-cut, 7200 s limit, Gurobi's
default thread count; Table 2 without inequalities (4),(5).

```bash
cd <export>/src
python reproduce_table_2.py --tau1 0.05 --m 20 30
python reproduce_table_3.py --tau1 0.05 --m 20 30
```

| Table | m | Setting | Avg time (s) | Paper | Iterations avg | Paper | Iterations max | Paper |
|---|---|---|---|---|---|---|---|---|
| 2 | 20 | tau0 = 0.1 | 11.87 | 11.58 | 22.4 | 22.1 | 32 | 32 |
| 2 | 20 | tau0 = 0.2 | 11.18 | 9.87 | 22.7 | 21.0 | 45 | 31 |
| 2 | 20 | tau0 = 0.4 | 11.41 | 11.75 | 24.3 | 24.2 | 38 | 38 |
| 2 | 30 | tau0 = 0.1 | 25.28 | 25.35 | 34.4 | 34.6 | 49 | 49 |
| 2 | 30 | tau0 = 0.2 | 22.05 | 22.69 | 34.8 | 34.8 | 62 | 62 |
| 2 | 30 | tau0 = 0.4 | 16.53 | 16.32 | 37.5 | 37.5 | 73 | 73 |
| 3 | 20 | none | 18.39 | 17.57 | 29.4 | 29.2 | 40 | 40 |
| 3 | 20 | (4) | 2.62 | 2.77 | 19.7 | 20.1 | 34 | 34 |
| 3 | 20 | (4),(5) | 1.45 | 1.68 | 16.8 | 16.8 | 28 | 28 |
| 3 | 30 | none | 18.57 | 19.56 | 32.7 | 33.7 | 50 | 50 |
| 3 | 30 | (4) | 10.32 | 9.73 | 31.7 | 31.7 | 56 | 56 |
| 3 | 30 | (4),(5) | 4.26 | 3.89 | 27.5 | 27.5 | 39 | 39 |

- No run reached the time limit and no run failed.
- The average number of iterations equals the published one in 5 rows and differs by at most 1.7 in the others.
- Times are 0.87 to 1.13 times the published ones. The two scripts ran at the same time, next to other analysis
  processes, so the times are indicative only.
- Not tested: whether the remaining differences come from the Gurobi version (the earlier study records 13.0.2 for the
  paper; this machine's environment has 13.0.3).

Files: `table<k>.stdout.log` (output of the script), `table<k>_<stamp>.csv` and `..._instances.csv` (written by the
script), `metadata.json` (commit, commands, software, comparison).

## 2. Exactness check

[check_exactness.py](20261205_exactness_check/check_exactness.py) runs the same 120 instances with the same settings
(`reproduce_common.configure_rebpp`). For the assignment that `rebpp.solve_instance` returns, it computes the exact
worst-case overtime cost eta* without any separation code of the repository, and compares it with the theta* at which
Algorithm 1 stopped. eta* is computed twice (an integer dynamic program over the bins, and enumeration of the sets of
bins pushed into overtime); the two agree in every run, and both agree with exhaustive enumeration on 400 random small
cases.

```bash
python check_exactness.py --snapshot <export> --table 2 --m 20 --out .   # also --table 2 --m 30, --table 3 --m 20, 30
```

| Table | m | Setting | Runs with eta* > theta* + 0.001 | Instances |
|---|---|---|---|---|
| 2 | 20 | tau0 = 0.1 | 4 of 10 | 0, 4, 7, 9 |
| 2 | 20 | tau0 = 0.2 | 1 of 10 | 9 |
| 2 | 20 | tau0 = 0.4 | 2 of 10 | 4, 9 |
| 2 | 30 | tau0 = 0.1 | 1 of 10 | 9 |
| 2 | 30 | tau0 = 0.2 | 4 of 10 | 1, 2, 8, 9 |
| 2 | 30 | tau0 = 0.4 | 2 of 10 | 1, 9 |
| 3 | 20 | none | 1 of 10 | 0 |
| 3 | 20 | (4) | 2 of 10 | 2, 8 |
| 3 | 20 | (4),(5) | 2 of 10 | 5, 8 |
| 3 | 30 | none | 1 of 10 | 4 |
| 3 | 30 | (4) | 2 of 10 | 1, 6 |
| 3 | 30 | (4),(5) | 2 of 10 | 1, 2 |
| | | **Total** | **24 of 120** | |

- In all 24 runs the difference is exactly one unit of overtime cost, c = 1.5/V. The largest is 0.0395, which is
  0.63% of the objective value of that run. The stopping tolerance of Algorithm 1 is 0.001.
- Cause, from the code: in `convex_pw_knapsack_dp` (`src/sos2.py`, lines 225-230 of the commit) the capacity left to
  the other functions runs over `range(max(W - u_i, 1), W)`, so the case in which one function receives the whole
  budget is never evaluated. Smallest example: functions `p = [[0, 0, 10], [0, 0, 0]]`, `b = [[0, 2, 12], [0, 0, 0]]`
  with budget 12 give 9.0; the exact value is 10.0 (budget 11: 8.0 against 9.0; budget 13: both 10.0).
- In 3 further runs theta* is above eta* by more than 0.001 (largest 0.028). Not explained yet.
- The iteration counts and objective values of all 120 runs are identical to those of the runs in section 1, so the
  behaviour is repeatable on this machine.

Files: `records_t<k>_m<m>.jsonl` (one JSON object per run), `summary.json`, `t<k>_m<m>.stdout.log`.

## 3. Validation of the merge of `main` into `TEST` (merge commit `014f50f`)

`TEST` had rewritten the four core files, so the changes of `main` were ported into them by hand; `TEST` keeps its
corrected weight DP (`convex_pw_knapsack_omega_dp`). [validate_merge.py](20261205_merge_validation/validate_merge.py)
runs the same 120 instances as sections 1 and 2 with three versions of the code, and
[compare.py](20261205_merge_validation/compare.py) compares them with the runs of section 2 ("main").

| Code | Runs stopping early | Identical to main: iterations | Identical to main: theta* and objective |
|---|---|---|---|
| main (section 2) | 24 of 120 | | |
| merged `TEST` with the weight DP of main substituted | 24 of 120 | 120 of 120 | 120 of 120 |
| merged `TEST` as committed | 0 of 120 | 13 of 120 | 42 of 120 |
| `TEST` before the merge (`7b74e85`) | 0 of 120 | | |

- The second line shows that the port is faithful: apart from the weight DP, merged `TEST` behaves exactly like main
  on these runs.
- Merged `TEST` and `TEST` before the merge have the same iteration count in 50 of 120 runs. The difference comes
  from the changes of main, of which the threshold for moving nominal overtime into the constant (0.1 to 0.01) is
  the one that alters the separation instances.

Average number of iterations per row:

| Table | m | Setting | Paper | main | Merged, DP of main | Merged | Before merge |
|---|---|---|---|---|---|---|---|
| 2 | 20 | tau0 = 0.1 | 22.1 | 22.4 | 22.4 | 24.7 | 20.6 |
| 2 | 20 | tau0 = 0.2 | 21.0 | 22.7 | 22.7 | 26.3 | 24.4 |
| 2 | 20 | tau0 = 0.4 | 24.2 | 24.3 | 24.3 | 25.4 | 24.2 |
| 2 | 30 | tau0 = 0.1 | 34.6 | 34.4 | 34.4 | 33.0 | 32.7 |
| 2 | 30 | tau0 = 0.2 | 34.8 | 34.8 | 34.8 | 31.7 | 33.7 |
| 2 | 30 | tau0 = 0.4 | 37.5 | 37.5 | 37.5 | 57.2 | 58.2 |
| 3 | 20 | none | 29.2 | 29.4 | 29.4 | 28.1 | 22.0 |
| 3 | 20 | (4) | 20.1 | 19.7 | 19.7 | 22.1 | 22.7 |
| 3 | 20 | (4),(5) | 16.8 | 16.8 | 16.8 | 18.1 | 17.1 |
| 3 | 30 | none | 33.7 | 32.7 | 32.7 | 32.9 | 34.5 |
| 3 | 30 | (4) | 31.7 | 31.7 | 31.7 | 33.2 | 35.8 |
| 3 | 30 | (4),(5) | 27.5 | 27.5 | 27.5 | 27.5 | 22.6 |
| | | all 120 runs | 27.8 | 27.8 | 27.8 | 30.0 | 29.0 |

Other checks of the merged code:

- `reproduce_table_1.py --n 100 --R 100 1000` (run next to the other checks, so times are indicative): SOS, profit DP
  and weight DP give the same value on all 60 instances. SOS Avg 0.70 s and 34.39 s (paper 0.52 and 31.79), profit DP
  Avg 0.03 s and 0.26 s (paper 0.03 and 0.25), weight DP Avg 0.04 s and 0.35 s (paper 0.04 and 0.35).
- `reproduce_table_1.py --no-sos --n 100 250 --R 100 1000`: profit DP and weight DP give the same value on all 120
  instances.
- `reproduce_table_2.py` and `reproduce_table_3.py`, run end to end on five instances, give the iterations and
  objective values recorded by `validate_merge.py`.
- [dp_small_instances_check.py](20261205_merge_validation/dp_small_instances_check.py), 300 random instances with at
  most four functions against exhaustive enumeration: the weight DP is exact in all 300 before and after the merge;
  the profit DP is wrong in 86 before and in 46 after.
- [profit_dp_small_instances_check.py](20261205_merge_validation/profit_dp_small_instances_check.py) splits these
  cases. After the merge the profit DP is wrong in 39 of 61 instances whose budget is at least the total length, in 7
  of 239 other instances, and in 16 of 300 small instances with the structure of Table 1 (22 before the merge). On the
  real Table 1 instances above it agrees with the other two methods. With the `sos2.py` of main the same script ends
  with a memory-corruption error of the C library.

Files: `<label>_t<k>_m<m>.jsonl` and `.stdout.log` for the labels `merged_upstream_dp`, `merged` and `pre_merge`,
`summary.json`, and the Table 1 logs and CSV files.

## 4. After the fixes on `develop` (commit `368fb42`)

The same 120 instances with the fixed code, run with `validate_merge.py --label fixed`
([20261205_after_fixes](20261205_after_fixes)): no run stops early and none reaches the time limit. The average
number of iterations is 30.1 (main and paper 27.8). Against the merged code before the fixes, the iteration count is
the same in 60 of 60 Table 2 runs and in 51 of 60 Table 3 runs. The per-row table is in
[docs/reproduction.md](../../docs/reproduction.md); `summary.json` holds the numbers. The folder also holds the output
of `reproduce_table_1.py` for n = 100, R = 100 (all three methods agree on 30 instances) and for the DPs alone on
n = 100, 250 with R = 100, 1000 (agree on 120 instances).

In all logs of this folder the line with the Gurobi license number was replaced by `Set parameter LicenseID`.

## Not covered

The rows with m = 60, m = 90 and tau1 = 0.01, and Table 1, were not run. By the published averages the remaining rows
of Tables 2 and 3 take about 66 hours of run time.
