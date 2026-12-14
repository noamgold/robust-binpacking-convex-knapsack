# Project guidelines

Code for Goldberg, Poss and Marmor, *Robust Extensible Bin Packing and a Convex Knapsack Problem*. The current work
is to reproduce Tables 1-4 of the paper with code that is exact, and to bring the branch `TEST` into `main`
through one pull request.

Read before changing anything: [README.md](README.md) (model and mathematics),
[docs/architecture.md](docs/architecture.md) (which function does what, how a run proceeds),
[docs/reproduction.md](docs/reproduction.md) (what is reproduced, expected values, run times),
[docs/decisions.md](docs/decisions.md) (why the code differs from `main`).

## Priorities

1. Mathematical correctness and research integrity
2. Reproducibility of the experiments
3. Explainability and traceability
4. Computational performance
5. Reliability
6. Maintainability
7. Convenience

## Environment

- Experiments, tests and development all run on the compute server itself; there is no separate remote machine.
- Python 3.12 in `.venv`; package versions in `requirements.txt`. Gurobi 13 with an academic license in the user's
  home directory. Never print, copy or commit license files, and never commit credentials.
- The server is shared. Check the load (`uptime`) before starting anything that uses many threads.

## Test

```bash
.venv/bin/python -m pytest                    # all tests, under a minute
.venv/bin/python -m pytest -m "not gurobi"    # without a Gurobi license
```

- Every change to `src/knapsack.py`, `src/sos2.py` or `src/rebpp.py` needs a test in `tests/` that compares with
  enumeration (`tests/reference.py`), and the whole suite must pass before a commit.
- The tests compile the Numba kernels with bounds checking (`tests/conftest.py`). Experiments do not: there an
  index outside an array corrupts memory silently. Run new kernel code through the tests first.
- A full table is not a test. Use the tests and a few cheap rows
  (`cd src && ../.venv/bin/python reproduce_table_3.py --tau1 0.05 --m 20 --ineq 4,5`, about 15 s).

## Rules for the algorithms

- Do not change the objective, a constraint, a tolerance (`VIOL_TOL`, the gaps), the data, the stopping rule or the
  uncertainty set in order to match a published number. A change that alters values, scenarios or iteration counts
  must say so in its commit message and get an entry in `docs/decisions.md`.
- A mathematical change (a new formulation, a relaxed constraint, an approximation) needs the owner's approval first.
- State what was measured. Never report a run as finished, exact or reproduced without its output.
- The settings of Algorithm 1 are module-level names in `src/rebpp.py`. Set all of them for every run, as
  `reproduce_common.configure_rebpp` does; a name that `rebpp.py` does not define is silently ignored by Python.

## Things that go wrong

- Importing `rebpp` changes the working directory to `src/` and prints a line. Use absolute paths for output.
- Importing `rbptest_grb` starts a benchmark. Never import it.
- One Gurobi solver object (`rebpp.opt`) is shared by all runs of a process.
- In `rebpp.py`, `n` counts items and `m` counts bins; the paper and the README use the opposite.
- Iteration counts depend on the Gurobi version and thread count. Compare values and exactness, not counts, unless
  both runs used the same machine and settings.

## Experiments

- A long run (more than a few minutes, or more than 32 threads) needs the owner's approval, runs in `tmux`, and
  must not be interrupted or restarted by an agent without approval.
- Do not edit `src/` while a run that imports it is active. Run long experiments from an export of a commit
  (`git archive <commit> | tar -x -C <dir>`).
- Run records and logs are kept on the branch `TEST-results`, not on the branch that is merged. Each run gets its
  own folder under `results/` there, with a README stating commit, command, settings, machine and software
  versions. Never overwrite the results of an earlier run.
- Gurobi's default thread count is used for the tables, as in the paper. Timings of runs that shared the machine
  with other jobs are indicative only; say so.

## Data

- `data/30`, `data/60`, `data/90` are the Song et al. benchmark instances. Do not modify them.
- The other files in `data/` come from a hospital department. Do not copy their rows into reports, logs, issues or
  external services, and do not add further case-study data without the owner's approval.

## Git

- `TEST` holds all work; `main` is the authors' branch. No other branches or worktrees
  without approval.
- Conventional Commits (`fix:`, `test:`, `docs:`, `perf:`, `refactor:`, `feat:`, `chore:`), one logical change per
  commit, with what changed, why, the mathematical impact and the validation in the message.
- Never force-push, rewrite history, or merge into `main` without the owner's approval. Pushing needs the owner's
  GitHub credentials.
- Keep the pull request description current; its sections are in `.github/pull_request_template.md`.

## Working with several agents

- Use subagents for independent read-only investigations and for reviews; give each a bounded question and ask for
  `file:line` evidence. Do not accept a conclusion without it.
- Only one agent edits `src/` at a time, and none while a run that imports it is active.
- No third-party skills or plugins are installed. Two methods are followed: find the root cause before fixing
  (reproduce, isolate, one change at a time), and verify with a command before reporting that something works.
