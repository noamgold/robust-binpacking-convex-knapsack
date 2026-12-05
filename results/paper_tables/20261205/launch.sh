#!/bin/bash
# Start (or continue) the runs of Tables 1-4 in a tmux session that survives the end of the login session.
#   bash launch.sh            start; after a reboot or an interruption, run it again: finished runs are skipped
#   tmux attach -t paper_tables     look at the three queues
# Three queues run side by side, each with at most one Gurobi process (up to 32 threads):
#   A: candidate Table 4, candidate Table 1, main Table 2
#   B: candidate Table 2, main Table 3 (rows with tau1 = 0.01)
#   C: candidate Table 3, main Table 3 (rows with tau1 = 0.05)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
PY="$ROOT/.venv/bin/python"
CANDIDATE="$(cat "$HERE/CANDIDATE_COMMIT")"
MAIN="$(cat "$HERE/MAIN_COMMIT")"
for pair in "candidate:$CANDIDATE" "main:$MAIN"; do
  name="${pair%%:*}"; commit="${pair##*:}"; dir="$HERE/code_$name"
  if [ ! -d "$dir" ]; then
    mkdir -p "$dir"
    git -C "$ROOT" archive "$commit" -- src data | tar -x -C "$dir"
    echo "$commit" > "$dir/COMMIT"
  fi
  [ "$(cat "$dir/COMMIT")" = "$commit" ] || { echo "$dir holds another commit"; exit 1; }
done
if tmux has-session -t paper_tables 2>/dev/null; then echo "tmux session paper_tables is already running"; exit 1; fi
RUN="cd $HERE/code_candidate/src && $PY run_paper_tables.py --out $HERE"
MAINSRC="--label main --src $HERE/code_main/src"
A="$RUN --table 4; $RUN --table 1; $RUN --table 2 $MAINSRC"
B="$RUN --table 2; $RUN --table 3 --tau1 0.01 $MAINSRC"
C="$RUN --table 3; $RUN --table 3 --tau1 0.05 $MAINSRC"
tmux new-session -d -s paper_tables -n A "($A) 2>&1 | tee -a $HERE/queue_A.log"
tmux new-window -t paper_tables -n B "($B) 2>&1 | tee -a $HERE/queue_B.log"
tmux new-window -t paper_tables -n C "($C) 2>&1 | tee -a $HERE/queue_C.log"
echo "started: tmux session paper_tables, candidate $CANDIDATE, main $MAIN"
