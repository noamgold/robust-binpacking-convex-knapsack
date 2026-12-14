# Decisions

Decisions that change what the code computes or how the work is organised, newest last. Each entry states what was
decided, why, and what it means for results. The evidence is in the commit named and, for the runs, in
`results/paper_tables/` on the branch `TEST-results` (see [reproduction.md](reproduction.md)).

## 1. `main` was merged by porting its changes into this branch's files

Commit `85b54a0`, 5 December 2026.

- **Situation.** `main` (`25ef433`) added the reproduction scripts and changed the four core files. This branch had
  rewritten those files (documentation, names, fixes), so Git could not merge them.
- **Decision.** Keep this branch's versions and port every functional change of `main` into them by hand; adapt the
  scripts to this branch's names (`TAU0`, `TAU1`, `convex_pw_knapsack_omega_dp`, `convex_pw_knapsack_profit_dp`).
- **Check.** With the weight DP of `main` substituted, the merged code gives the same iterations, Theta and
  objective as `main` in 120 of 120 runs on the cheap rows of Tables 2 and 3.

## 2. The switches that came from `main` are off by default

`MONOTONICITY_CUT` and `PAPER_VERSION_FORMULATION` are `True` on `main` and `False` here, and `ITEMSYMBREAK` and
`SOS_SOLVE` keep this branch's `False`. The values on `main` are the state of the authors' last experiment, not
settings of the paper's tables; the reproduction scripts set every switch explicitly, so the defaults do not affect
them.

## 3. The weight DP stays corrected, so iteration counts differ from the paper

- **Situation.** On `main` the weight DP (`convex_pw_knapsack_dp`) never gives the whole budget to one function. Its
  value is then one unit of overtime cost too low, and Algorithm 1 can stop before the worst case: in 24 of the 120
  cheap-row runs with `main`. The published iteration counts were obtained with that DP; `main` reproduces them.
- **Decision.** This branch keeps the corrected DP (budget range from max(Omega - u, 0) to Omega). Published counts are
  reproduced by running `main`, not by a switch in this branch.
- **Consequence.** Every run of this branch stops at the exact worst case, and its iteration counts differ from the
  published ones run by run.
- **Open.** Which numbers the paper and the repository should show is for the authors to decide.

## 4. Errors found by the tests were fixed, one commit each

Each fix has a test that failed before it. The last column is about the benchmark runs of Tables 2 and 3.

| Commit | Fix | Can change benchmark results |
|---|---|---|
| `1a153f7` | The weight DP returns the solution of its best pivot, so the scenario attains eta* | Scenarios and iteration counts; not eta* |
| `6a7da49` | The profit DP is exact when the budget is 0, at least the total length, or there is one function | No (Table 1 instances are not of these kinds) |
| `77ab0c5` | Every positive nominal overtime cost is moved out of the knapsack (the threshold was 0.01) | eta* when V >= 150: the rows with a_max = 100, and m = 90 with a_max = 20 |
| `12d093f` | Inequality (5) uses min(Omega, sum of deviations); item symmetry constraints with more bins than items; equal item sizes; error for different costs per bin with (4), (5) | No |
| `bf7c7cc` | Time limit that is zero or negative after rebuilding the master; time-limit flag and bins of a time-limit run; a failed master solve raises | Only runs at the limit |
| `ad2efbb` | `NO_VAR_GEN` works when set after import; branch and cut uses `VIOL_TOL` instead of 0.1 | No (variants not used for the tables) |
| `d5fb587` | The profit DP no longer writes outside its table when the first item alone exceeds the budget | No (does not occur on the 360 Table 1 instances; Algorithm 1 does not use this DP) |

On the 120 cheap-row runs the fixes together changed the iteration count in 9 of the 60 Table 3 runs and in none of
the 60 Table 2 runs. Which fix caused each change was not separated.

## 5. Correctness is tested against enumeration, not against iteration counts

Iteration counts depend on the Gurobi version, the thread count and on which of several optimal scenarios the
separation returns. The tests therefore check values: the 2PCK optimum, the worst-case cost of an assignment and the
robust optimum on instances small enough to enumerate (`tests/reference.py`), and exact stopping on a few benchmark
instances.
| `a710f1e` (code) | A bin with a gain below 1e-6 (cost per unit below about 1e-6) is no longer treated as having no gain | No (benchmark costs are above 0.0017) |

The `d5fb587` fix was found because the test suite sometimes crashed at exit after all tests had passed. The tests now
compile the kernels with array bounds checking, so an index outside a table fails the test that causes it.

**Known and not fixed: `MONOTONICITY_CUT`.** The cut assumes that the master was solved to optimality. With a
positive gap tau0 it can exclude the optimum; `tests/test_algorithm1.py` has an instance (expected failure) on
which Algorithm 1 then returns 2.7727 instead of 2.5455. The switch is off here and in the reproduction scripts,
and on by default on `main`. Changing the cut is a mathematical change and is left to the authors.

## 5a. Table 4 is run with assumed settings

`src/reproduce_table_4.py` takes the inputs from the `__main__` block of `rebpp.py` and the evaluation on the actual
durations from the study of November 2026. Shift lengths of 8, 10 and 7 hours reproduce the six
"Actual" rows exactly. The gaps, inequalities and time limit are not stated anywhere and are the defaults of
`rebpp.py`. The published robust and nominal rows are therefore not expected to be matched cell by cell
([reproduction.md](reproduction.md)).

## 6. No restructuring before the tables are reproduced

The files keep their names, functions and module-level switches. The per-iteration rebuild of the Gurobi model and
the unused deep copy of the Pyomo model also stay for now: they do not change results, but they are part of the run
times that the tables report. They are to be removed in separate commits with measurements before and after, once
the tables of this branch exist.

## 7. The branch keeps the name `TEST`

The pull request is `TEST` into `main`. The branch was called `develop` locally for a few hours on 5 December 2026
and renamed back before anything was pushed; some commit messages and result folders of that day say `develop`.
