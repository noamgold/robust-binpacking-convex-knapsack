# Reproduction of Tables 1-4

Published values next to re-runs with `main` (`25ef433`) and `TEST`, with the protocol of each run, the findings per
table and what is open. The tables in the layout of the paper are in [results_tables.pdf](results_tables.pdf) (published
values and `TEST`) and [results_tables_with_main.pdf](results_tables_with_main.pdf) (with the runs of `main`); the
tables below are generated from the run records by `src/make_results_report.py` (also in
[results_tables_with_main.md](results_tables_with_main.md)), not transcribed. Bugs and their effects:
[changes_vs_main.md](changes_vs_main.md). Runs finished 13 December 2026.

## Summary

| Table | Original protocol verified | Published values reproduced | What changes on `TEST` |
|---|---|---|---|
| 1 | Yes, except the thread count: the manuscript says one Gurobi thread, the authors' script and the published times use Gurobi's default | With the script's protocol: yes (38 runs at the limit against 38 published, the same number in every row, times within 0.8%). With one thread: no (50 runs at the limit, SOS up to 10 times slower in the small rows) | No value changes. The profit DP is 12% to 16% slower |
| 2 | Yes, from the authors' script | By `main`: yes (iteration maximum equal in 13 of 15 rows, average in 8, times 0.80 to 1.13 of the published ones) | Exact stopping instead of 42 early stops; more iterations in 11 rows; 14 runs at the limit instead of 2; 55 h instead of 27 h |
| 3 | Yes, from the authors' script | By `main`: yes (iteration maximum equal in 14 of 15 rows, average in 8, times 0.86 to 1.09) | Exact stopping instead of 36 early stops; the same 8 runs at the limit; 40 h instead of 35 h |
| 4 | No: shift lengths inferred, gaps, inequalities and time limit assumed | Actual 6 of 6 cells, nominal 4 of 6, robust 3 of 18 | Not comparable: `main` has no code for the table |

Results that depend on confirmation by the authors: the nominal and robust cells of Table 4 (settings below); the
thread count that Table 1 is meant to report; and which code Tables 2 and 3 of the paper are meant to describe.

## Protocol

- **Machine and software:** AMD EPYC 9655P 96-Core Processor, 192 logical CPUs, 755 GB, Linux-6.8.0-147-generic-x86_64-with-glibc2.39;
  Python 3.12.3, Gurobi 13.0.3, Pyomo 6.10.1, NumPy 2.5.3, Numba 0.67.0.
- **One solver job at a time** for everything that reports time (Tables 1-3). The load average of the shared machine
  at the start of a run had a median of 2.1; every record holds it. `main` and `TEST` ran the same instances with the
  same settings, one after the other.
- **Code:** `main` at `25ef433`; `TEST` at `98a8889` (Tables 1-3) and `c069b88` (Table 4). `knapsack.py`, `sos2.py`,
  `rebpp.py` and the reproduction scripts are identical in these two commits and in the final branch;
  `results/paper_tables/20261205_serial/CODE_TREES` holds the Git tree hashes of `src/` and `data/`.
  The run records name these two commits by the IDs they had before the unpushed history was rewritten to remove a
  license number (`791aa6b`, `28bf936`; the files are unchanged): `results/paper_tables/COMMIT_MAP`.
- **Settings:** those of the authors' scripts (table below). Gurobi's default on this machine is 32 threads.
- **Aggregation:** Avg and Max over the runs that ended before the time limit, Avg w/lim over all runs, Limit = runs
  at the limit, as in the authors' scripts.
- **Completeness:** every expected run has a valid record: 270 + 270 for Table 1, 150 per code for Table 2 and for
  Table 3, 24 for Table 4; no run failed.
- **Added to every run of Algorithm 1, outside the timed part:** the exact worst-case overtime cost of the returned
  assignment, computed independently of the separation code. "Early" counts finished runs whose Theta is below it by
  more than the stopping tolerance 0.001.

| Table | Rows | Instances | Settings | Command for one row (from `src/`) |
|---|---|---|---|---|
| 1 | 9: `n` in {100, 250, 500} x `R` in {10^2, 10^3, 10^4} | 30 per row, random, NumPy seed 0, generated in the order n = 50, 100, 250, 500; budget ceil((5+3i)/101 * sum u), i = 1..30 | SOS2 model (16) in Gurobi, 1800 s limit; profit DP; weight DP | `reproduce_table_1.py --n 100 --R 100 --threads 1` |
| 2 | 15: m = 20 with tau1 = 0.01; m in {20, 30, 60, 90} with tau1 = 0.05; tau0 in {0.1, 0.2, 0.4} | 10 per row: `data/<m>/<m>_(1,20)_<k>.txt`; m = 20 uses the first 20 items of the 30-item file | no inequalities; weight DP separation; `VarHintVal` warm start; 7200 s; for tau1 = 0.01 the master with variables `f[j]` | `reproduce_table_2.py --m 20 --tau0 0.1 --tau1 0.05` |
| 3 | 15: the same m and tau1 with no inequalities, (4), (4)+(5); tau0 = 0.2 | 10 per row: `data/<m>/<m>_(1,100)_<k>.txt` | as Table 2 | `reproduce_table_3.py --m 20 --tau1 0.05 --ineq 4,5` |
| 4 | 15: Weeks 3, 7, 8 x Actual, Nominal, Robust 80/90/95%; models V1, V2 | `data/Dep13300_Week<w>_V<v>.csv`; Omega = 0, 477, 721, 971; 5 bins; c = 4/V | V = 8, 10, 7 h; tau0 = 0.2, tau1 = 0.01, (4)+(5), 7200 s | `reproduce_table_4.py --weeks 8 --models 1` |

All rows at once, resumably and with logs: `run_paper_tables.py --table <k> --out DIR [--src <export of main>]`.

Records and logs:

The run records, logs and generated CSVs are not on this branch: they are in `results/` on the branch
`TEST-results`, which is this branch plus that folder. Paths starting with `results/` below refer to it.

| What | Folder (on `TEST-results`) |
|---|---|
| Tables 2 and 3, `TEST` and `main`; Table 1 with one thread; DPs of `main` | `results/paper_tables/20261205_serial/` (`<label>/records/<run>.json`, `logs_<label>.tar.gz`, `table<k>_<label>.csv`) |
| Table 1, authors' script protocol (2-3 November 2026, commit `a49bb8d`, run alone) | `results/paper_tables/20261102_table1_script_protocol/` |
| Table 4 | `results/paper_tables/20261205_table4/` |

## Table 1

**Finding.** The published SOS column is reproduced under the protocol of the authors' script (default threads): 38
runs at the 1800 s limit, as published, with the same number in each row. Under the protocol stated in the manuscript
(one thread) SOS is slower: 50 runs at the limit, and Avg w/l is 10 and 5.6 times the published value for
n = 100 with R = 10^2 and 10^3. The comparison of the paper, DP faster than SOS, holds under both protocols and is
stronger with one thread. All methods give the same value on every instance on which SOS finished, and the two DPs
agree on all 270 instances with both codes. The DP times of `main` are within a few percent of the published ones; the
profit DP of `TEST` is 12% to 16% slower than that of `main`; the likely cause is that it now also evaluates the states
that the old code skipped (changes_vs_main.md, 1.5), but this was not isolated. The weight DP has the same times.

Seconds. SOS Avg w/l and number of runs at the 1800 s limit (of 30); DP and Omega-DP average.

| n | R | Paper SOS | Lim. | Script protocol SOS | Lim. | One thread SOS | Lim. | Paper DP | main DP | TEST DP | Paper Omega-DP | main Omega-DP | TEST Omega-DP |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 100 | 100 | 0.52 | 0 | 0.52 | 0 | 5.29 | 0 | 0.03 | 0.03 | 0.03 | 0.04 | 0.04 | 0.04 |
| 100 | 1000 | 31.79 | 0 | 31.60 | 0 | 176.99 | 1 | 0.25 | 0.25 | 0.29 | 0.35 | 0.35 | 0.35 |
| 100 | 10000 | 129.11 | 2 | 129.00 | 2 | 191.09 | 3 | 2.76 | 2.92 | 3.27 | 4.11 | 4.14 | 4.13 |
| 250 | 100 | 187.94 | 3 | 186.44 | 3 | 300.38 | 4 | 0.19 | 0.16 | 0.19 | 0.25 | 0.23 | 0.23 |
| 250 | 1000 | 422.72 | 7 | 422.41 | 7 | 501.44 | 8 | 1.69 | 1.59 | 1.84 | 2.45 | 2.39 | 2.39 |
| 250 | 10000 | 256.90 | 4 | 256.88 | 4 | 482.47 | 7 | 17.53 | 18.26 | 20.67 | 27.12 | 27.47 | 27.45 |
| 500 | 100 | 326.58 | 5 | 326.46 | 5 | 436.66 | 7 | 0.71 | 0.64 | 0.74 | 0.93 | 0.95 | 0.95 |
| 500 | 1000 | 369.66 | 5 | 368.35 | 5 | 485.63 | 8 | 6.55 | 6.65 | 7.71 | 11.00 | 11.20 | 11.19 |
| 500 | 10000 | 721.61 | 12 | 721.33 | 12 | 731.98 | 12 | 72.49 | 74.58 | 84.64 | 118.49 | 117.30 | 117.79 |

- **Exact match:** number of runs at the limit per row, script protocol against paper.
- **Timing difference:** one thread against default threads (protocol); profit DP of `TEST` against `main` (code).
- **Open:** which protocol the paper intends. The script-protocol run used commit `a49bb8d`, whose SOS model and
  instance generator are the current ones; its DP times are those of that commit.

## Table 2

**Finding.** `main` reproduces the published table: the maximum number of iterations is equal in 13 of 15 rows
and the average in 8; from m = 30 with tau0 = 0.2 on, every row has exactly the published counts. The remaining
differences are in the m = 20 rows (average within 5.0 iterations; in two tau1 = 0.01 rows `main` finishes the one
run that is at the limit in the paper). But 42 of the 150 runs of `main` stop below the exact worst case of the
assignment they return, in 13 of the 15 rows; the reported objective is then 0.14% to 0.77% below the true
cost. `TEST` has no such run. It needs more iterations in 11 rows (up to 1.82 times) and fewer in 4, and because late
iterations are the expensive ones, the three tau1 = 0.01 rows take about 2.5 times as long and have 4 runs at the
limit each. In total `TEST` has 14 runs at the limit (2 with `main`, 4 published) and takes 55.1 h against 27.1 h.
The quality of the returned assignments is the same: the row means of the true cost differ by at most 0.42%, and
`TEST` is lower in 7 rows and `main` in 8.

Avg w/lim in seconds, average iterations, runs at the 7200 s limit, and finished runs that stop below the exact worst case (Early). Cost: mean of bins + exact worst-case overtime cost over the instances that both codes finished (their number in brackets).

| m | tau0 | tau1 | Paper: Avg w/lim | It. | Lim. | main: Avg w/lim | It. | Lim. | Early | TEST: Avg w/lim | It. | Lim. | Early | Cost main | Cost TEST |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 20 | 0.1 | 0.01 | 1791.3 | 91.6 | 1 | 1456.1 | 91.7 | 0 | 8 | 4642.8 | 160.5 | 4 | 0 | 6.2782 | 6.2634 (6) |
| 20 | 0.2 | 0.01 | 1656.1 | 87.9 | 1 | 1326.2 | 88.9 | 0 | 8 | 4382.4 | 161.5 | 4 | 0 | 6.2782 | 6.2634 (6) |
| 20 | 0.4 | 0.01 | 1796.6 | 96.8 | 1 | 1770.0 | 101.8 | 1 | 7 | 4372.9 | 157.4 | 4 | 0 | 6.2782 | 6.2634 (6) |
| 20 | 0.1 | 0.05 | 11.58 | 22.1 | 0 | 11.33 | 22.4 | 0 | 4 | 12.95 | 24.7 | 0 | 0 | 6.2937 | 6.3047 (10) |
| 20 | 0.2 | 0.05 | 9.87 | 21.0 | 0 | 11.18 | 22.7 | 0 | 1 | 14.85 | 26.3 | 0 | 0 | 6.2951 | 6.3033 (10) |
| 20 | 0.4 | 0.05 | 11.75 | 24.2 | 0 | 11.38 | 24.3 | 0 | 2 | 8.43 | 25.4 | 0 | 0 | 6.3013 | 6.3002 (10) |
| 30 | 0.1 | 0.05 | 25.35 | 34.6 | 0 | 25.32 | 34.4 | 0 | 1 | 19.11 | 33.0 | 0 | 0 | 6.2995 | 6.3083 (10) |
| 30 | 0.2 | 0.05 | 22.69 | 34.8 | 0 | 22.10 | 34.8 | 0 | 4 | 15.29 | 31.7 | 0 | 0 | 6.3162 | 6.3072 (10) |
| 30 | 0.4 | 0.05 | 16.32 | 37.5 | 0 | 16.69 | 37.5 | 0 | 2 | 25.16 | 57.2 | 0 | 0 | 6.3047 | 6.3197 (10) |
| 60 | 0.1 | 0.05 | 255.69 | 59.3 | 0 | 254.08 | 59.3 | 0 | 1 | 340.98 | 61.4 | 0 | 0 | 6.2845 | 6.2853 (10) |
| 60 | 0.2 | 0.05 | 162.72 | 57.3 | 0 | 159.02 | 57.3 | 0 | 2 | 870.18 | 84.5 | 1 | 0 | 6.2813 | 6.2549 (9) |
| 60 | 0.4 | 0.05 | 1434.0 | 232.1 | 0 | 1337.7 | 232.1 | 0 | 1 | 2858.9 | 302.6 | 1 | 0 | 6.2901 | 6.2763 (9) |
| 90 | 0.1 | 0.05 | 451.02 | 77.5 | 0 | 446.99 | 77.5 | 0 | 1 | 568.92 | 78.2 | 0 | 0 | 6.2536 | 6.2641 (10) |
| 90 | 0.2 | 0.05 | 898.81 | 98.0 | 0 | 828.73 | 98.0 | 0 | 0 | 611.74 | 91.1 | 0 | 0 | 6.2520 | 6.2619 (10) |
| 90 | 0.4 | 0.05 | 2073.8 | 139.3 | 1 | 2071.2 | 139.3 | 1 | 0 | 1076.4 | 122.6 | 0 | 0 | 6.2470 | 6.2509 (9) |

- **Exact match (`main` against paper):** iteration average and maximum in the 8 rows from m = 30, tau0 = 0.2 on.
- **Numerical difference:** `TEST` against `main` and paper in every row, explained by the exact separation.
- **Open:** in the m = 20 rows `main` differs slightly from the paper (for example 88.9 against 87.9 iterations);
  whether the Gurobi version explains this was not tested. Which of the fixes of `TEST` causes how much of the change
  was not separated.

## Table 3

**Finding.** `main` reproduces the published table: iteration maximum equal in 14 of 15 rows, average in 8, the
number of runs at the limit in 14. 36 of its 150 runs stop early (objective 0.03% to 0.16% too low). `TEST` stops
exactly in all runs, has the same 8 runs at the limit, between 0.82 and 1.21 times the iterations, and takes
39.8 h against 35.3 h. The conclusion of the paper from this table holds with `TEST` as with `main`:
inequalities (4) and (4)+(5) reduce the time in every group of rows, most strongly for m = 90.

Avg w/lim in seconds, average iterations, runs at the 7200 s limit, and finished runs that stop below the exact worst case (Early). Cost: mean of bins + exact worst-case overtime cost over the instances that both codes finished (their number in brackets).

| m | tau1 | Ineq. | Paper: Avg w/lim | It. | Lim. | main: Avg w/lim | It. | Lim. | Early | TEST: Avg w/lim | It. | Lim. | Early | Cost main | Cost TEST |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 20 | 0.01 | None | 4691.3 | 148.1 | 2 | 4033.2 | 140.9 | 1 | 7 | 4766.7 | 160.8 | 1 | 0 | 6.2803 | 6.2803 (9) |
| 20 | 0.01 | (4) | 1389.7 | 154.3 | 0 | 1349.8 | 150.2 | 0 | 7 | 1608.6 | 164.4 | 0 | 0 | 6.2818 | 6.2809 (10) |
| 20 | 0.01 | (4),(5) | 840.10 | 135.5 | 0 | 817.90 | 134.2 | 0 | 8 | 1030.6 | 155.1 | 0 | 0 | 6.2818 | 6.2809 (10) |
| 20 | 0.05 | None | 17.57 | 29.2 | 0 | 17.86 | 29.4 | 0 | 1 | 18.03 | 26.9 | 0 | 0 | 6.3109 | 6.3169 (10) |
| 20 | 0.05 | (4) | 2.77 | 20.1 | 0 | 2.66 | 19.7 | 0 | 2 | 3.34 | 22.5 | 0 | 0 | 6.3095 | 6.3087 (10) |
| 20 | 0.05 | (4),(5) | 1.68 | 16.8 | 0 | 1.47 | 16.8 | 0 | 2 | 1.72 | 17.2 | 0 | 0 | 6.3104 | 6.3056 (10) |
| 30 | 0.05 | None | 19.56 | 33.7 | 0 | 18.58 | 32.7 | 0 | 1 | 19.53 | 33.0 | 0 | 0 | 6.3093 | 6.3139 (10) |
| 30 | 0.05 | (4) | 9.73 | 31.7 | 0 | 10.29 | 31.7 | 0 | 2 | 15.42 | 38.1 | 0 | 0 | 6.3072 | 6.3070 (10) |
| 30 | 0.05 | (4),(5) | 3.89 | 27.5 | 0 | 4.24 | 27.5 | 0 | 2 | 4.26 | 25.7 | 0 | 0 | 6.3089 | 6.3109 (10) |
| 60 | 0.05 | None | 264.52 | 66.1 | 0 | 263.79 | 66.1 | 0 | 0 | 536.35 | 72.9 | 0 | 0 | 6.3070 | 6.3044 (10) |
| 60 | 0.05 | (4) | 108.52 | 60.0 | 0 | 109.36 | 60.0 | 0 | 1 | 166.31 | 72.6 | 0 | 0 | 6.3029 | 6.3035 (10) |
| 60 | 0.05 | (4),(5) | 39.03 | 69.1 | 0 | 41.53 | 69.1 | 0 | 1 | 34.08 | 56.9 | 0 | 0 | 6.3022 | 6.3043 (10) |
| 90 | 0.05 | None | 5614.6 | 132.1 | 7 | 5600.2 | 133.8 | 7 | 0 | 5641.0 | 131.6 | 7 | 0 | 6.2983 | 6.3036 (3) |
| 90 | 0.05 | (4) | 349.05 | 69.3 | 0 | 342.88 | 69.3 | 0 | 1 | 407.03 | 61.5 | 0 | 0 | 6.3002 | 6.2976 (10) |
| 90 | 0.05 | (4),(5) | 103.56 | 79.5 | 0 | 105.72 | 79.5 | 0 | 1 | 68.60 | 65.5 | 0 | 0 | 6.2996 | 6.2933 (10) |

- **Exact match (`main` against paper):** iteration average and maximum in 8 rows; limit counts in 14.
- **Numerical difference:** `TEST` against `main`: iterations and times, explained by the exact separation.
- **Open:** m = 20, tau1 = 0.01 without inequalities: `main` has 140.9 iterations and 1 run at the limit, the paper
  148.1 and 2.

## Table 4

**Finding.** With shift lengths of 8, 10 and 7 hours the six "Actual" cells equal the published ones exactly, which
supports these lengths. Of the cells that depend on Algorithm 1, 4 of 6 nominal and 3 of 18 robust cells are
equal. All 24 runs end before the time limit (the longest 723 s) and stop at the exact worst case. The comparison
that the paper draws holds: in all 18 robust runs the average and minimum utilization are higher, and the average
and maximum overtime lower, than in the actual schedule of the week.

Utilization Avg / Min (%) and overtime Avg / Max (minutes).

| Week | Schedule | V1 paper | V1 TEST | V2 paper | V2 TEST |
|---|---|---|---|---|---|
| 3 | Actual | 81 / 24 / 131 / 625 | equal | 81 / 24 / 131 / 625 | equal |
| 3 | Nominal (0) | 90 / 68 / 87 / 410 | 94 / 84 / 69 / 320 | 96 / 81 / 61 / 200 | 90 / 62 / 89 / 170 |
| 3 | Robust (80%) | 96 / 86 / 61 / 170 | 96 / 86 / 59 / 170 | 97 / 86 / 53 / 160 | 100 / 99 / 41 / 100 |
| 3 | Robust (90%) | 95 / 84 / 62 / 310 | 96 / 84 / 61 / 295 | 97 / 86 / 53 / 160 | equal |
| 3 | Robust (95%) | 95 / 86 / 62 / 310 | 98 / 95 / 48 / 180 | 97 / 86 / 53 / 125 | equal |
| 7 | Actual | 75 / 10 / 66 / 210 | equal | 75 / 10 / 66 / 210 | equal |
| 7 | Nominal (0) | 79 / 48 / 38 / 105 | equal | 79 / 44 / 38 / 105 | equal |
| 7 | Robust (80%) | 83 / 67 / 16 / 80 | 83 / 66 / 16 / 80 | 86 / 78 / 0 / 0 | 86 / 68 / 0 / 0 |
| 7 | Robust (90%) | 82 / 52 / 22 / 105 | 82 / 66 / 21 / 105 | 86 / 73 / 1 / 5 | 86 / 76 / 0 / 0 |
| 7 | Robust (95%) | 86 / 67 / 0 / 0 | 84 / 66 / 13 / 63 | 81 / 38 / 30 / 85 | equal |
| 8 | Actual | 57 / 10 / 399 / 1640 | equal | 57 / 10 / 399 / 1640 | equal |
| 8 | Nominal (0) | 83 / 57 / 290 / 1225 | equal | 91 / 76 / 254 / 1000 | equal |
| 8 | Robust (80%) | 90 / 56 / 260 / 1225 | 87 / 50 / 270 / 1075 | 91 / 54 / 256 / 1075 | 87 / 46 / 273 / 1230 |
| 8 | Robust (90%) | 88 / 57 / 267 / 1230 | 90 / 82 / 258 / 1145 | 97 / 93 / 230 / 1030 | 86 / 57 / 276 / 1215 |
| 8 | Robust (95%) | 82 / 46 / 294 / 1055 | 87 / 38 / 271 / 1170 | 89 / 65 / 261 / 1205 | 92 / 60 / 250 / 995 |

Documented in the repository or the manuscript: the data files, a_bar = round(a), a_hat = round(ahat), 5 days,
c = 4/V, Omega = 0, 477, 721, 971. Needed from the authors to resolve the differences:

1. **Shift length V per week** (8, 10, 7 hours inferred from the Actual rows).
2. **tau0, tau1, inequalities and time limit** of the published runs (0.2, 0.01, (4)+(5), 7200 s assumed, the
   defaults of `rebpp.py`).
3. **Which schedule was reported.** The master has many assignments within the gap, and the table evaluates one of
   them on the actual durations; even two nominal cells (Omega = 0, a single master solve) differ. Without the
   published schedules or the solver version and settings, equal numbers cannot be expected.

## One early stop in detail

Table 2, m = 20, tau0 = 0.4, tau1 = 0.05, instance 4 (`results/worked_case_early_stop/`): V = 38, Omega = 10, c = 1.5/38.
`main` stops after 26 iterations with 6 bins and Theta = 0.3158, which is 8 units of overtime. Three bins have load 37,
one unit below capacity, and total deviation 16. Giving the whole budget of 10 to one of them causes 9 units of
overtime, 0.3553. The weight DP of `main` only considers leaving 1 to Omega - 1 units of budget to the other bins, so
this case is missing and it reports 8 units. The stopping test eta <= Theta + 0.001 passes with 0.3158 and would fail
with 0.3553. Reported objective 6.3158; true cost of the assignment 6.3553 (0.62% more).
