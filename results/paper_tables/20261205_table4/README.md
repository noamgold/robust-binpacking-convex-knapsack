# Table 4 (case study), 5 December 2026

24 runs of `src/reproduce_table_4.py` through `src/run_paper_tables.py --table 4` with `TEST` at the commit in
`CANDIDATE_COMMIT`: weeks 3, 7, 8, models V1 and V2, Omega = 0, 477, 721, 971. Settings: V = 8, 10, 7 hours, 5 bins,
c = 4/V, tau0 = 0.2, tau1 = 0.01, inequalities (4) and (5), 7200 s limit; the shift lengths are inferred and the rest
assumed (`reports/reproduction.md`). The table reports no times; the runs were made while other runs used the machine.

`candidate/records/t4_*.json`: one record per run. `logs_candidate.tar.gz`: output with Gurobi's logs.
`tables.md`, `table4_candidate.csv`:

```bash
../../../.venv/bin/python ../../../src/make_paper_tables.py --out .
```
