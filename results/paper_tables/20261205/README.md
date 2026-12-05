# Runs of Tables 1-4, started 5 December 2026

Candidate: branch `TEST` at the commit in `CANDIDATE_COMMIT` (all tables). Baseline: `main` at the commit in
`MAIN_COMMIT` (Tables 2 and 3). Machine: `optisparse`, AMD EPYC 9655P (96 cores, 192 threads), 754 GB, Ubuntu 24.04;
software versions are in `<label>/environment.jsonl`. The machine is shared and three queues run side by side, so
run times are indicative.

| Path | Content |
|---|---|
| `launch.sh` | exports both commits to `code_candidate/` and `code_main/` (not committed) and starts the three queues in the tmux session `paper_tables` |
| `candidate/records/<run>.json`, `main/records/<run>.json` | one record per run: settings, iterations, times, Theta, objective, exact worst case of the returned assignment, time-limit flag |
| `candidate/logs/<run>.log`, `main/logs/<run>.log` | output of the run, including Gurobi's log of every master solve |
| `queue_A.log`, `queue_B.log`, `queue_C.log` | one line per finished run |
| `tables.md`, `table<k>_<label>.csv` | the tables, generated from the records |

```bash
tmux attach -t paper_tables                       # watch (detach with Ctrl-b d)
tail -n 3 queue_?.log                             # last finished runs
bash launch.sh                                    # continue after a reboot or an interruption; finished runs are skipped
../../../.venv/bin/python ../../../src/make_paper_tables.py --out .    # rebuild tables.md from what is finished
```

The records and logs are not committed while the runs are in progress. When they are finished, commit `tables.md`,
the CSV files and the records, and pack the logs (`tar -czf logs_<label>.tar.gz -C <label> logs`) before committing
them: with Gurobi's output they are large.

Run names: `t1_n<n>_R<R>_i<budget index>`, `t2_m<m>_tau0-<tau0>_tau1-<tau1>_k<instance>`,
`t3_m<m>_tau1-<tau1>_ineq-<inequalities>_k<instance>`, `t4_w<week>_V<model>_omega<Omega>`.
