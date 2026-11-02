# Verification of the TEST branch against the paper

Goldberg, Poss, Marmor, *Robust Extensible Bin Packing and a Convex Knapsack Problem* (manuscript, 10 August 2026).
This folder checks whether the code of the `TEST` branch (commit `a49bb8d`, = `main` + 30 commits) reproduces the
paper's Tables 1–4, before `TEST` is merged into `main`.

**Reports:** [report/test_branch_report.pdf](report/test_branch_report.pdf) (full, 7 pages) and
[report/test_branch_summary.pdf](report/test_branch_summary.pdf) (short, with B&B node counts; interim).
Both `.tex` files compile on their own (`pdflatex` twice, or Overleaf).

## Results (runs of 25–27 October 2026)

| Paper | Comparison | Paper | `TEST` | Verdict |
|---|---|---|---|---|
| Table 1 (2PCK) | SOS runs at the 1800 s limit | 38 | 38 (same in every row) | reproduced |
| | largest deviation of SOS Avg w/l | | 6 % | |
| Tables 2–3 (Algorithm 1) | runs at the 7200 s limit | 13 | 22 | not reproduced |
| | iterations `TEST`/paper, median over 30 rows | | 1.13 (16 rows within ±20 %) | |
| Table 4 (case study) | schedules equal to the paper (of 24) | | 4 (`main` 5, `TEST` + fix 9) | only with a fix |

- **Table 1** is reproduced: same instances, same number of limit runs in every row, both DPs equal to SOS.
- **Tables 2–3**: Algorithm 1 of `TEST` is exact (no run below the limit stopped with a violated scenario), but the
  published iteration counts are reproduced by no version of the code. On the 12 cheaper rows: paper 27.8 iterations
  on average, `TEST` 34.5, `main` 21.3 (stops early in 49 of 120 runs), October 2025 version `9430211` 24.0 (45 of 120).
- **Table 4**: the "Actual" rows are reproduced exactly. With `TEST`, 12 of the 18 robust runs do not end normally
  (bugs 1 and 5); with the two-line fix in [omega_dp_fix.patch](omega_dp_fix.patch) all finish within 807 s.

## Settings

| | Table 1 | Table 2 | Table 3 |
|---|---|---|---|
| code run | `sos2.py` `__main__`, unchanged | `rebpp.solve_instance` | `rebpp.solve_instance` |
| rows | n ∈ {100, 250, 500}, R ∈ {10², 10³, 10⁴}, 30 instances | m ∈ {20, 30, 60, 90}, 10 instances | m ∈ {20, 30, 60, 90}, 10 instances |
| τ0 | – | 0.1, 0.2, 0.4 | 0.2 |
| τ1 | – | 0.01 (m = 20), 0.05 (all m) | 0.01 (m = 20), 0.05 (all m) |
| inequalities | – | (4) and (5) | none, (4), (4)+(5) |
| data | random, seeds of the script | `{m}_(1,20)_{i}.txt`, a_max = 20 | `{m}_(1,100)_{i}.txt`, a_max = 100 |
| time limit | 1800 s | 7200 s | 7200 s |

Algorithm 1: â = ⌈0.4 ā⌉, Ω = ⌈0.1 Σâ⌉, V = ⌊(Σā + Σâ)/8⌋, c = 1.5/V, ⌈2(Σā + Ω)/V⌉ bins; for m = 20 the first 20
items of the m = 30 file; Gurobi solves only the master MILP (MIPGap τ0, then τ1), with its default number of threads.
**The separation problem is solved by the Ω-DP** (`convex_pw_knapsack_omega_dp`, the weight-based DP of Appendix A),
because `rebpp.py` has `SOS_SOLVE = False`; this is also what the paper states for Section 5.2. The `TEST` version of
the Ω-DP uses the budget range max{Ω − uᵢ, 0} ≤ U ≤ Ω (`main`: max{Ω − uᵢ, 1} ≤ U ≤ Ω − 1).

Table 4: `rebpp.solve_instance` on `data/Dep13300_Week{3,7,8}_V{1,2}.csv` with ā = round(a), â = round(ahat),
5 bins, V = 8/10/7 h, c = 4/V, Ω ∈ {0, 477, 721, 971}; each schedule is evaluated on the actual durations
(utilization min(L, V)/V and overtime (L − V)⁺ per day, average and min/max over the 5 days).

## Bugs found

| # | Bug | Effect | `main` | `TEST` |
|---|---|---|---|---|
| 1 | Ω-DP: argmax `w_max` reset to Ω for every pivot | correct η\*, wrong worst-case scenario; Algorithm 1 repeats an iteration until the time limit | yes | yes |
| 2 | Ω-DP budget range max{Ω − uᵢ, 1} ≤ U ≤ Ω − 1 | η\* underestimated, Algorithm 1 stops early | yes | fixed |
| 3 | profit DP returns `items_max[w_max]`, `w_max` undefined | Numba cannot compile it; `main`'s Table 1 script stops at the first instance | yes | fixed |
| 4 | profit DP reads its tables with the smaller bound `Pmaxi` | out-of-bounds read | yes | fixed |
| 5 | Gurobi `TimeLimit` computed after rebuilding the master | negative after 7200 s, run aborts with `GurobiError` | yes | yes |
| 6 | elapsed-time stop returns `timeL = False`, `numBins = 0` | misleading result | yes | yes |
| 7 | case study reads a file that is in no branch; no Table 4 evaluation code | Table 4 not reproducible without new code | yes | yes |
| 8 | τ0, τ1, inequalities and data family are constants in the code | each table row needs code edits | yes | yes |
| 9 | paper: SOS with one thread; code: Gurobi default threads | text or code to align | yes | yes |
| 10 | no `.gitignore`, tracked `.DS_Store`; README mentions PySCIPOpt | hygiene | yes | yes |
| 11 | wrapper with `SOS_SOLVE = True` stores Gurobi's value in `_star` instead of `p_star` | the SOS2 separation option returns 0 + constant; not used in any run | yes | yes |

## Status of the data

The per-run results of 25–27 October (on which both reports are based) were kept in `/tmp` and lost when the server
rebooted on 29 October. The scripts here were rebuilt unchanged from the session record (checked byte by byte against
the earlier file sizes and by re-running known instances), with paths changed to this folder. `run_all.sh` repeats all
runs; Table 1 and Tables 2–3 run strictly one at a time and now also record Gurobi's B&B node counts. When it has
finished, the result folders and both reports are regenerated from them.

## Files

| File | Purpose |
|---|---|
| `setup_code.sh` | exports the code versions into `code/` (not committed): `TEST` (`a49bb8d`), `main` (`1ce47cd`), `TEST_fix` (`TEST` + [omega_dp_fix.patch](omega_dp_fix.patch)), `v9430211` |
| `run_all.sh` | runs everything in order and builds both reports (`run_all.log`: phases with times) |
| `run_table1.py` | `TEST`'s Table 1 script unchanged, plus B&B nodes per solve → `table1/` |
| `run_alg1.py` | Tables 2–3 with `TEST` (`--jobs 1`, resumable; `--summary` prints the paper layout) → `alg1/` |
| `run_alg1_fixed.py`, `run_alg1_old.py` | the 12 cheaper rows with `TEST` + fix and with `9430211` → `alg1_fixed/`, `alg1_old/` |
| `run_table4.py` | Table 4 (`T4_SRC`, `T4_OUT` select the code version) → `table4/`, `table4_main/`, `table4_fixed/` |
| `check_omega_dp.py` | bug 1 on 3000 random 2PCK instances → `check_omega_dp.txt` |
| `debug_table4.py`, `funcdiff.py`, `funcdiff2.py` | diagnosis of the cycling case-study run; functional diffs between code versions |
| `make_report.py`, `make_short_report.py` | build `report/` (needs `tectonic`; path in `$TECTONIC`) |
| `ref/` | data of the Section 5 study (branch `section5-2pck-formulations`): instances, runs of the same and of the authors' code |

```bash
cd results/test_verification
bash setup_code.sh
setsid nohup bash run_all.sh > /dev/null 2>&1 &     # several days; survives closing the terminal
../../.venv/bin/python run_alg1.py --summary        # progress of Tables 2-3 in the paper layout
```

Prepared with GitHub Copilot (Claude Opus 5.5).
