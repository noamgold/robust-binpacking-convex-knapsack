# Reports

| File | Content |
|---|---|
| [results_tables.pdf](results_tables.pdf) | Tables 1-4 in the layout of the paper: published values, `TEST`, comparison |
| [changes_vs_main.pdf](changes_vs_main.pdf) | What `TEST` changes relative to `main`; each bug with trigger, fix, verification and effect |
| [reproduction.pdf](reproduction.pdf) | Protocol, finding per table, row-by-row comparison, open points |
| [results_tables_with_main.pdf](results_tables_with_main.pdf) | The tables with the runs of `main` added |

Sources: the `.md` and `.tex` files of the same names; `results_summary.json` holds the numbers quoted in the reports.
The tables are generated from the records in [`../results/`](../results) (from the repository root):

```bash
P=results/paper_tables
python src/make_results_report.py --serial $P/20261205_serial --table4 $P/20261205_table4 \
    --table1-script-times $P/20261102_table1_script_protocol --out reports      # add --with-main for the second file
tectonic reports/results_tables.tex                                           # or pdflatex
pandoc reports/reproduction.md -f gfm --columns=60 -V classoption=landscape -V geometry:margin=1.6cm \
    --pdf-engine=tectonic -o reports/reproduction.pdf                          # likewise changes_vs_main
```
