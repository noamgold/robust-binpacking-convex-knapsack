"""Run TEST's Table 1 script (src/sos2.py __main__) unchanged, recording Gurobi's B&B node count of every solve.

    mkdir -p table1 && cd table1 && python ../run_table1.py   # times_*.csv and data*.txt of the script, nodes.jsonl
"""
import json
import runpy
import sys
from pathlib import Path

from pyomo.solvers.plugins.solvers.gurobi_direct import GurobiDirect

SRC = Path(__file__).resolve().parent / "code" / "TEST" / "src"
LOG = open(Path.cwd() / "nodes.jsonl", "a", buffering=1)
_apply = GurobiDirect._apply_solver


def _apply_and_record(self):
    res = _apply(self)
    m = self._solver_model
    LOG.write(json.dumps(dict(nodes=m.NodeCount, runtime=m.Runtime, status=m.Status,
                              objval=m.ObjVal if m.SolCount else None, bound=m.ObjBound)) + "\n")
    return res


GurobiDirect._apply_solver = _apply_and_record
sys.path.insert(0, str(SRC))
sys.argv = [str(SRC / "sos2.py")]
runpy.run_path(str(SRC / "sos2.py"), run_name="__main__")
