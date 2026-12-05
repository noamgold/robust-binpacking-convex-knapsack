# Serial runs of Tables 1-3, started 5 December 2026 20:37 UTC

One solver job at a time. `TEST` at the commit in `CANDIDATE_COMMIT`, `main` at the commit in `MAIN_COMMIT`;
`CODE_TREES` holds the Git tree hashes of `src/` and `data/` of both, which stay valid if commits are rewritten.

| Label | Code | What |
|---|---|---|
| `test` | `TEST` | Tables 2 and 3 |
| `main` | `main` | Tables 2 and 3 (baseline) |
| `test_threads1` | `TEST` | Table 1 with one Gurobi thread (protocol of the manuscript) and both DPs |
| `main_dp` | `main` | Table 1, the two DPs only (the SOS2 model of `main` is the one of `TEST`) |

Order of the queue: Table 2 `test`, Table 2 `main`, Table 3 `test`, Table 3 `main`, Table 1 `test_threads1`, Table 1
`main_dp`. Expected duration by the published times: about 7 days.

```bash
tmux attach -t paper_tables_serial                # watch (detach with Ctrl-b d)
tail -n 3 queue.log                               # last finished runs
bash launch.sh                                    # continue after a reboot or an interruption; finished runs are skipped
../../../.venv/bin/python ../../../src/make_paper_tables.py --out . --table1-script-times ../../test_verification/table1
```

`<label>/records/<run>.json`: settings, iterations, times, Theta, objective, exact worst case of the returned
assignment, time-limit flag, load average at start and end. `<label>/logs/<run>.log`: output of the run with
Gurobi's log of every master solve. `<label>/environment.jsonl`: machine and software versions. `code_test/` and
`code_main/` are the exported commits (not committed).

When the queue has finished: regenerate `tables.md`, pack the logs
(`tar -czf logs_<label>.tar.gz -C <label> logs && rm -r <label>/logs`), and commit this folder.
