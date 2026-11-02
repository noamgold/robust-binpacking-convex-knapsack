#!/bin/bash
# Full run of this study:
#   1. code versions (setup_code.sh)
#   2. runs whose results do not depend on running time, several at a time:
#      Table 4 with TEST, main and TEST + fix; Algorithm 1 cheap rows with TEST + fix and 9430211; the bug-1 check
#   3. Table 1 (TEST's sos2.py script), alone
#   4. Tables 2-3 with TEST, strictly one run at a time
#   5. both reports
# Start detached so that closing a terminal does not stop it:  setsid nohup bash run_all.sh > /dev/null 2>&1 &
cd "$(dirname "$0")" || exit 1
HERE=$(pwd)
PY=${PY:-$(git rev-parse --show-toplevel)/.venv/bin/python}
log() { echo "$(date -u '+%Y-%m-%d %H:%M:%S UTC') $*" >> run_all.log; }

[ -d code ] || bash setup_code.sh
{ echo "commit: $(git rev-parse a49bb8d)"; echo "started: $(date -u '+%Y-%m-%d %H:%M UTC')";
  $PY -c "import gurobipy; print('gurobi', gurobipy.gurobi.version())"; echo "threads: $(nproc)"; } > env.txt

log "phase 1: Table 4 (TEST, main, fix), Algorithm 1 cheap rows (fix, 9430211), bug-1 check"
$PY -W ignore run_table4.py --jobs 8 > table4_orchestrator.log 2>&1 &
T4_SRC=$HERE/code/main/src T4_OUT=table4_main $PY -W ignore run_table4.py --jobs 8 > table4_main_orchestrator.log 2>&1 &
T4_SRC=$HERE/code/TEST_fix/src T4_OUT=table4_fixed $PY -W ignore run_table4.py --jobs 4 > table4_fixed_orchestrator.log 2>&1 &
ALG1_CHEAP=1 $PY -W ignore run_alg1_fixed.py --jobs 2 > alg1_fixed_orchestrator.log 2>&1 &
ALG1_CHEAP=1 $PY -W ignore run_alg1_old.py --jobs 2 > alg1_old_orchestrator.log 2>&1 &
$PY -W ignore check_omega_dp.py > check_omega_dp.txt 2>&1 &
wait
log "phase 1 done"

log "phase 2: Table 1, alone"
mkdir -p table1
(cd table1 && $PY -W ignore ../run_table1.py > run.log 2>&1)
log "phase 2 done (exit $?)"

log "phase 3: Tables 2-3, one run at a time"
$PY -W ignore run_alg1.py --jobs 1 > alg1_orchestrator.log 2>&1
log "phase 3 done (exit $?)"

$PY -W ignore make_report.py >> run_all.log 2>&1
$PY -W ignore make_short_report.py >> run_all.log 2>&1
log "reports built"
