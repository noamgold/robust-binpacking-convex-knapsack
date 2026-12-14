# Experiment records and logs

The runs behind [`../reports/results.pdf`](../reports/results.pdf). Each folder has a README with code, settings and machine.

| Folder | Content |
|---|---|
| `paper_tables/20261205_serial/` | Tables 2 and 3 with `TEST` and `main`, Table 1 with one Gurobi thread, DPs of `main`: 1,140 runs, one at a time. `<label>/records/<run>.json`, `logs_<label>.tar.gz`, `table<k>_<label>.csv`, `tables.md` |
| `paper_tables/20261102_table1_script_protocol/` | Table 1 with Gurobi's default threads (protocol of the authors' script) |
| `paper_tables/20261205_table4/` | Table 4 (case study), 24 runs |
| `paper_tables/COMMIT_MAP` | Commit IDs stored in the records and the IDs they have on the published branch |
| `worked_case_early_stop/` | One early stop of `main` worked through |
