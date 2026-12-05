# What `TEST` changes relative to `main`

Base: `main` at `25ef433`. `TEST` contains that commit. This report groups the differences, and for each bug states
the trigger, the old behaviour, the fix, how it was verified, and what is known about its effect on the tables of the
paper. "Unknown" means that the evidence at hand does not establish the effect. Results per row are in
[reproduction.md](reproduction.md).

## How to read the diff

`git diff origin/main TEST` shows `knapsack.py`, `sos2.py`, `rebpp.py` and `rbptest_grb.py` as almost fully changed
(about 3,500 changed lines), because `TEST` had earlier added docstrings, type annotations and formatting to these
files and renamed three names: `GAPVAL1`/`GAPVAL2` became `TAU0`/`TAU1`, `convex_pw_knapsack_dp` became
`convex_pw_knapsack_omega_dp`, and `convex_pw_knapsack_dp_profit` became `convex_pw_knapsack_profit_dp`. The
functional differences are the ones listed below. At the merge (`014f50f`) the code of `TEST` was compared with
`main` function by function after removing comments, docstrings and annotations: `rebpp.py` was identical apart
from default values, and with the weight DP of `main` substituted `TEST` gave the same iterations, Theta and objective
as `main` in 120 of 120 runs.

Default values that differ: `MONOTONICITY_CUT`, `PAPER_VERSION_FORMULATION`, `ITEMSYMBREAK` and `SOS_SOLVE` are `True`
on `main` and `False` on `TEST`; the reproduction scripts set all of them explicitly.

## 1. Algorithm fixes

### 1.1 Weight DP never gives the whole budget to one function (early stop of Algorithm 1)

- **Where:** `convex_pw_knapsack_dp` on `main`, `sos2.py` lines 225-230; fixed on `TEST` in `22c8647` (before the merge).
- **Trigger:** the worst case puts the entire budget Omega on one bin (or leaves nothing to the others).
- **Old behaviour:** the budget left to the other functions runs over `range(max(W - u, 1), W)`, so the cases "all to
  the pivot" and "nothing to the pivot" are not evaluated. The returned eta is then too low by one unit of overtime
  cost, the stopping test `eta <= Theta + 0.001` passes, and Algorithm 1 ends with an assignment whose true worst case
  is higher than reported.
- **Fix:** the range is `max(W - u, 0) .. W`.
- **Verification:** `tests/test_two_piece_knapsack.py` (value against enumeration on 1,200 instances);
  the exact worst case of every returned assignment is recomputed in the table runs.
- **Worked example** (`results/upstream_main/20261205_worked_case/`): Table 2, m = 20, tau0 = 0.4, tau1 = 0.05,
  instance 4. V = 38, Omega = 10, c = 1.5/38. `main` stops after 26 iterations with 6 bins loaded 35, 35, 33, 37, 37,
  37 and Theta = 0.3158 (8 units of overtime). Bin 9 has load 37 and total deviation 16: with all 10 units of budget
  it runs 9 units over, cost 0.3553. The DP of `main` reports 0.3158, the test passes, and the run reports objective
  6.3158; the true cost of that assignment is 6.3553 (0.62% more).
- **Effect on the tables:** on the 12 rows with tau1 = 0.05 and m = 20, 30, `main` stops early in 24 of 120 runs
  (1 to 4 per row); the reported objective is 0.08% to 0.63% below the true cost and the number of bins is unchanged.
  With the fix the iteration counts change (27.8 to 30.1 on average over these rows). Rows with m = 60, 90 and
  tau1 = 0.01: unknown until the runs in progress finish.

### 1.2 Weight DP returns the solution of the wrong pivot

- **Where:** `convex_pw_knapsack_omega_dp`; the same statement is in `convex_pw_knapsack_dp` on `main`. Fix `15be6a2`.
- **Trigger:** the best pivot is not the last one examined.
- **Old behaviour:** the index `w_max` of the best split was reset for every pivot, so the "full" functions returned
  belonged to the last pivot. The value was right; the scenario built from the returned solution could cost less.
  Algorithm 1 then adds a scenario that is not a worst case. In the case study this made runs repeat an iteration
  until the time limit (`results/test_verification`, bug 1).
- **Fix:** the index is kept from the best pivot.
- **Verification:** the returned solution attains the value on 1,200 test instances (42 of 400 failed before on the
  instances with different slopes); scenario checks in `tests/test_separation.py`.
- **Effect on the tables:** changes which scenarios are added, hence iteration counts in Tables 2-4. Not separated
  from 1.3 and 1.4: on the 120 cheap-row runs the three fixes together changed the count in 9 of the 60 Table 3 runs
  and in none of the 60 Table 2 runs. Table 4: with the code before the fix, 12 of 18 robust runs did not end normally
  in the November study; after it all 24 runs end within 723 s.

### 1.3 Nominal overtime below a threshold was left inside the knapsack

- **Where:** `convex_pw_knapsack_wrapper` in `rebpp.py` (threshold `NZ_TOL = 0.01` on `main`, `INT_TOL = 0.1` on
  `TEST` before the merge). Fix `2f4663c`.
- **Trigger:** a bin that is over capacity already without deviations, by a cost of at most the threshold. One unit
  of overtime costs 1.5/V, which is below 0.01 when V >= 150: all instances with a_max = 100, those with a_max = 20
  and m = 90, and the case study.
- **Old behaviour:** the function of that bin entered the DP with a positive value at zero, which the DP does not
  handle; if the bin was neither full nor pivot, its nominal overtime was dropped from eta.
- **Fix:** every positive nominal overtime is moved into the constant; a budget of zero returns the constant.
- **Verification:** `tests/test_separation.py` (exact value and valid, attaining scenario on 300 assignments per
  setting; 3 of 300 failed before with cost 0.002).
- **Effect on the tables:** can lower eta and cause an early stop in the rows named above. Observed size: unknown
  (not separated from 1.2; see there).

### 1.4 Bins with a gain below 1e-6 were treated as having no gain

- **Where:** `create_sos_instance`. Fix `7490425`. **Trigger:** cost per unit of about 1e-6 or less.
- **Old behaviour:** error "uses more than the budget" or a scenario that does not attain the value.
- **Effect on the tables:** none (benchmark costs are above 0.0017).

### 1.5 Profit DP: degenerate instances and a write outside its table

- **Where:** `convex_pw_knapsack_profit_dp`, `P_upper_bound`, `for_loop_method_all_p_save_all`. Fixes `c0c48c8`,
  `cfc97fb`; part of it came from `main` in the merge (start at profit 0).
- **Trigger:** budget 0; budget at least the total length; one function; and, for the stray write, a first item whose
  profit exceeds the bound on the attainable profit. The stray write is also in the kernel on `main`.
- **Old behaviour:** wrong value (0), an exception, or a write into another row of the table or past its end. The
  latter crashed the test process at exit in 3 of 6 runs.
- **Verification:** 800 test instances against enumeration with array bounds checking.
- **Effect on the tables:** none found. None of the conditions occurs on the 360 generated Table 1 instances, and the
  profit DP and the weight DP agree on the 120 instances with n = 100, 250 and R = 100, 1000. Rows with R = 10^4 and
  n = 500: values are compared in the runs in progress.

### 1.6 Inequality (5), symmetry constraints, unequal costs

- **Where:** `rebppinit_pyomo`. Fix `aa731d1`.
- **Trigger and old behaviour:** (5) assumed a total deviation of Omega and cut off the optimum when Omega exceeds the
  sum of all deviations; the item symmetry constraints failed with more bins than items; equal item sizes or a single
  item raised an error; with different costs per bin, (4) and (5) are not valid and now raise an error.
- **Effect on the tables:** none. The benchmark has Omega = ceil(0.1 sum of deviations), more items than bins, equal
  costs; the case study has Omega of at most 971 against deviations summing to more than 2,000.

### 1.7 Time limit and failed master solves

- **Where:** `solve_instance`. Fix `1229cc0`.
- **Old behaviour:** the Gurobi time limit could become zero or negative after the master was rebuilt, which aborts
  the run with an error; a run stopped by the elapsed-time check was not flagged as a time-limit run and reported 0
  bins; a failed master solve was ignored.
- **Effect on the tables:** only runs at the 7200 s limit: they now end as time-limit runs instead of aborting. The
  counts of time-limit runs: from the runs in progress.

### 1.8 Variants not used for the tables

`NO_VAR_GEN` had no effect when set after import and its cut used undefined names; branch and cut accepted a violation
of up to 0.1 (`368fb42`). Effect on the tables: none.

## 2. Known issue, not changed: `MONOTONICITY_CUT`

With `SYMBREAK` and `MONOTONICITY_CUT`, each iteration adds `Theta_current * (1 - y[first closed bin]) <= Theta`: if no
more bins are opened than now, Theta is at least its current value. This holds only if the current master solution
is optimal. With a positive gap (every row of the tables has tau0 >= 0.1 and tau1 >= 0.01) the current Theta can be
above the minimum for that number of bins, and the cut then excludes better solutions. Instance in
`tests/test_algorithm1.py` (expected failure): items 2, 5, 6, 7 with deviations 1, 2, 3, 3, V = 11, Omega = 4, tau0 = 0.4,
tau1 = 0: 2.7727 is returned, the optimum is 2.5455.

The cut is `True` by default on `main` and `False` on `TEST`. `reproduce_common.configure_rebpp` and
`reproduce_table_4.py` set it to `False`, so no run of Tables 2-4 uses it. `rbptest_grb.py` and the `__main__` block
of `rebpp.py` use the default of the branch. The cut was not changed, because that is a change to the method.

## 3. Reproduction scripts

- `reproduce_table_1.py`, `_2.py`, `_3.py`, `reproduce_common.py`: from `main`, adapted to the names of `TEST`.
- `reproduce_table_4.py` (new): the case study; the evaluation on the actual durations had no code.
- `run_paper_tables.py` (new): all rows of Tables 1-4, one process per instance, resumable, with Gurobi's log and
  the exact worst case of every returned assignment; runs the code of `TEST` or an export of `main`.
- `make_paper_tables.py` (new): the tables from the records, next to the published values.

## 4. Tests

`tests/`, 68 tests in about 45 s (`.venv/bin/python -m pytest`): binary-knapsack kernels, the three 2PCK solvers
(value and returned solution), the separation (value and scenario), Algorithm 1 on instances small enough to enumerate
all assignments for every switch, time-limit and failure handling, six benchmark runs with an exact stopping check,
and the scripts. The compiled kernels are tested with array bounds checking. One test is an expected failure
(section 2).

## 5. Documentation and organisation

- `README.md` (the mathematical description, from earlier work on `TEST`), `docs/architecture.md`,
  `docs/reproduction.md`, `docs/decisions.md`, this file, `AGENTS.md`, `CLAUDE.md`, `.github/pull_request_template.md`.
- `.gitignore`, `requirements.txt`, `requirements-dev.txt`, `pytest.ini`; `.DS_Store` files removed.
- `results/`: `test_verification` (study of October and November 2026, 1,256 files, 22.6 MB), `upstream_main`
  (checks of 5 December, 3.4 MB), `paper_tables` (the runs of the tables).
- `data/`: five files that `main` no longer has are still on `TEST`: `Department 13300_English_Lean.xlsx` (one row per
  surgery case), `omega.rtf` (19 MB), `Distributions Sum Surgery Times for Rolling windows of Weeks.pdf`,
  `decision_tree_V1.png`, `decision_tree_V2.png`. No code in `src/` reads them; `data/cart_v2.py` reads the
  spreadsheet. Whether they are merged is the owner's decision.
