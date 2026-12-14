#!/bin/bash
# Runs of Tables 1-3, one solver job at a time, in a tmux session that survives the end of the login session.
#   bash launch.sh                       start; after a reboot or an interruption run it again: finished runs are skipped
#   tmux attach -t paper_tables_serial   watch (detach with Ctrl-b d);  tail -n 3 queue.log
# One queue, in this order:
#   Table 2: TEST, then main        Table 3: TEST, then main
#   Table 1: TEST with one Gurobi thread (protocol of the manuscript), then the two DPs of main
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
PY="$ROOT/.venv/bin/python"
CANDIDATE="$(cat "$HERE/CANDIDATE_COMMIT")"
MAIN="$(cat "$HERE/MAIN_COMMIT")"
for pair in "test:$CANDIDATE" "main:$MAIN"; do
  name="${pair%%:*}"; commit="${pair##*:}"; dir="$HERE/code_$name"
  if [ ! -d "$dir" ]; then
    mkdir -p "$dir"
    git -C "$ROOT" archive "$commit" -- src data | tar -x -C "$dir"
    echo "$commit" > "$dir/COMMIT"
  fi
  [ "$(cat "$dir/COMMIT")" = "$commit" ] || { echo "$dir holds another commit"; exit 1; }
done
if tmux has-session -t paper_tables_serial 2>/dev/null; then echo "tmux session paper_tables_serial is already running"; exit 1; fi
RUN="cd $HERE/code_test/src && $PY run_paper_tables.py --out $HERE"
MAINSRC="--src $HERE/code_main/src"
Q="$RUN --table 2 --label test; $RUN --table 2 --label main $MAINSRC"
Q="$Q; $RUN --table 3 --label test; $RUN --table 3 --label main $MAINSRC"
Q="$Q; $RUN --table 1 --label test_threads1 --threads 1; $RUN --table 1 --label main_dp --skip-sos $MAINSRC"
tmux new-session -d -s paper_tables_serial -n queue "($Q) 2>&1 | tee -a $HERE/queue.log"
echo "started: tmux session paper_tables_serial, TEST $CANDIDATE, main $MAIN"
