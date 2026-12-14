# Table 1 with the protocol of the authors' script, 2-3 November 2026

SOS2 model with Gurobi's default thread count, 1800 s limit, and both DPs, on the 270 instances of Table 1; code of
commit `a49bb8d` (`origin/TEST`), run alone on the machine described in `env.txt`. `times_<n>_<R>.csv`: one line per
instance; `nodes.jsonl`: Gurobi node counts. The SOS2 model and the instance generator are those of the final
branch; the DP times are those of that commit. The one-thread runs are in `../20261205_serial/test_threads1/`.
