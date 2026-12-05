# Pull request `TEST` into `main`: description

Text for the pull request, following `.github/pull_request_template.md`. Status of 5 December 2026; the runs of the
full tables are in progress, and the table comparison below is to be completed from
`results/paper_tables/20261205/tables.md` before the request is marked ready for review.

## Summary

`TEST` contains all of `main` (`25ef433`) and adds: fixes that make the separation step and Algorithm 1 exact, a
test suite that checks the code against enumeration, a script for Table 4, a resumable runner and table generator for
Tables 1-4, and documentation. The code of `main` reproduces the published iteration counts of Tables 2 and 3 on the
rows checked, but in 24 of 120 runs it stops one unit of overtime cost below the true worst case; `TEST` stops at the
exact worst case in every run and therefore has other iteration counts.

## Reproduction status

| Table | Code and settings | Result against the paper | Evidence |
|---|---|---|---|
| 1 | `TEST`, settings of `reproduce_table_1.py` (default threads) | n = 100, R = 100 and 1000: values of the three methods agree on 60 instances, times close to the published ones. Remaining rows: running. | `results/upstream_main/20261205_merge_validation`, `results/paper_tables/20261205` |
| 2, 3 | `main`, settings of its scripts | 12 cheap rows: published iteration counts reproduced (maximum equal in 11 rows, average within 1.7); 24 of 120 runs stop early. Remaining 18 rows: running as baseline. | `results/upstream_main`, `results/paper_tables/20261205/main` |
| 2, 3 | `TEST`, the same settings | 12 cheap rows: exact stop in 120 of 120 runs; iterations 30.1 on average against 27.8 published. Remaining rows: running. | `results/upstream_main/20261205_after_fixes`, `results/paper_tables/20261205/candidate` |
| 4 | `TEST`, `reproduce_table_4.py` | The six "Actual" rows equal the published ones. With assumed gaps, 4 of 6 nominal cells and 3 of 18 robust cells equal the published ones; the others are open. | `results/paper_tables/20261205/tables.md` |

Not run: Table 1 with the code of `main` beyond earlier partial runs (its values do not depend on the fixes).

## Changes

| Component | Change | Reason | Effect on values, scenarios or iteration counts | Validation | Commit |
|---|---|---|---|---|---|
| `sos2.py` weight DP | budget range includes "all to one function" (already on `TEST` before this work) | value one unit too low | eta*, iteration counts | 120 runs with exact check | `22c8647` |
| `sos2.py` weight DP | returns the solution of its best pivot | scenario did not attain the value | scenarios, iteration counts | `tests/test_two_piece_knapsack.py` | `15be6a2` |
| `sos2.py` profit DP | budget 0, budget above total length, one function | wrong value or exception | none on Table 1 | same | `c0c48c8` |
| `knapsack.py` | no write outside the profit table | memory corruption | none on Table 1 (the condition does not occur there) | bounds-checked tests | `cfc97fb` |
| `rebpp.py` separation | every positive nominal overtime moved to the constant; exact convexity checks; no budget handled directly; tiny gains kept | eta* too low for V >= 150 | eta* and iteration counts in rows with a_max = 100 and m = 90 | `tests/test_separation.py` | `2f4663c`, `7490425` |
| `rebpp.py` master | inequality (5) with min(Omega, sum of deviations); item symmetry indices; equal sizes; error for unequal costs with (4), (5) | optimum cut off in edge cases | none on the benchmark | `tests/test_algorithm1.py` | `aa731d1` |
| `rebpp.py` Algorithm 1 | time limit after rebuild, limit flag, bins of a limit run, failed master raises | aborts and misleading results | runs at the limit only | same | `1229cc0` |
| `rebpp.py` variants | `NO_VAR_GEN`, branch and cut | switch ignored; tolerance 0.1 | none (not used for the tables) | same | `368fb42` |
| scripts | `reproduce_table_4.py`, `run_paper_tables.py`, `make_paper_tables.py` | Table 4 had no code; runs were not resumable and kept no logs | none | `tests/test_smoke.py` | `28bf936` |
| merge | `main` ported into the rewritten files | histories had diverged | none beyond `main`'s own changes | 120 of 120 runs equal to `main` with its DP substituted | `014f50f` |

Tests: `.venv/bin/python -m pytest`, 68 tests (67 pass, 1 expected failure documenting `MONOTONICITY_CUT`), about
45 s; a fresh clone installed from `requirements-dev.txt` passes them and reproduces a row.

## Performance

Not changed. The per-iteration rebuild of the Gurobi model and the deep copy of the Pyomo model are known costs
(`docs/reproduction.md`) and are left for a later change so that the times of this request stay comparable.

## Decisions and open questions for the authors

1. **Which numbers accompany the paper.** `main` reproduces the published iteration counts and stops early in part of
   the runs; `TEST` is exact and has other counts. On the 12 rows checked the early stops change the objective by at
   most 0.63% and the true cost of the two codes differs by at most 1.2% per instance, so the conclusions of the
   tables are not affected there; the published counts themselves are. Options: publish the tables of `TEST`, keep
   the published tables with a note, or show both (`docs/decisions.md`, entry 3).
2. **`MONOTONICITY_CUT`** (on by default on `main`) can exclude the optimum when tau0 > 0; an instance is in
   `tests/test_algorithm1.py`. It is off on `TEST` and in all reproduction scripts and has not been changed.
3. **Table 4 settings**: shift lengths, gaps, inequalities, time limit, and how the reported schedule was chosen
   (`docs/reproduction.md`).
4. **Threads in Table 1**: the paper says one thread, the script and the published times use Gurobi's default.
5. **Files that `main` removed and `TEST` contains**: `data/Department 13300_English_Lean.xlsx` (one row per surgery
   case), `data/omega.rtf` (19 MB), a PDF and two PNG files. Merging would bring them back to `main`. No code in
   `src/` reads them. Keep or remove before merging?
6. **Size of `results/`**: 1,326 files (about 26 MB), mostly logs of earlier studies under `results/test_verification`.
   Keep in the repository, or move out before merging?
7. **License number in history**: 541 log files of commit `7b74e85` contained the Gurobi license number. It is
   removed from the files (`f36bfc6`) but remains in that commit. The commit has not been pushed, so it can still be
   rewritten before the first push if wanted.

## Known limitations

- Iteration counts and times depend on the Gurobi version, the thread count and the load of the shared machine.
- The settings of Algorithm 1 are module-level names in `rebpp.py`; no restructuring was done.
- The profit DP needs integer profits; this is not checked at run time.
- From the original work plan, not done: performance work and solver tuning, refactoring of the modules, data format
  changes (loading an instance takes 0.2 ms, so none is needed), and a draft pull request on GitHub (no credentials
  in the working session).

## Checklist

- [x] `pytest` passes
- [x] No objective, constraint, tolerance, data file or stopping rule was changed to match a published number
- [x] Every change of values, scenarios or iteration counts is listed above
- [ ] Reproduction claims point to results in the repository (full tables in progress)
- [x] README and `docs/` describe the code as it is
- [x] No credentials or license files are included (license number: see item 7)
- [ ] An owner has approved the merge
