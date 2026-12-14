# Architecture

How the code is organised, which function implements which part of the paper, and how an experiment runs. The
equation numbers are those used in the code comments and in the [README](../README.md); they have not been checked
against the manuscript in this repository.

## Modules

```mermaid
flowchart LR
    subgraph Scripts
        T1[reproduce_table_1.py]
        T2[reproduce_table_2.py]
        T3[reproduce_table_3.py]
        RC[reproduce_common.py]
        RB[rbptest_grb.py]
    end
    subgraph Algorithms
        R[rebpp.py<br/>master model, Algorithm 1,<br/>separation wrapper]
        S[sos2.py<br/>SOS2 model, Omega-DP,<br/>profit DP]
        K[knapsack.py<br/>0/1 knapsack tables,<br/>profit bound, generator]
    end
    T2 --> RC
    T3 --> RC
    RC --> R
    RB --> R
    T1 --> S
    T1 --> K
    R --> S
    S --> K
    RC --> D[(data/30, 60, 90)]
    R --> G[(Gurobi)]
    S --> G
```

| File | Responsibility | Used for |
|---|---|---|
| `src/knapsack.py` | Binary-knapsack tables indexed by weight and by profit, the fractional profit bound, the random instance generator | Table 1 instances; building blocks of both DPs |
| `src/sos2.py` | The three solvers of the two-piece convex knapsack problem (2PCK): `sos2_gurobi`, `convex_pw_knapsack_profit_dp`, `convex_pw_knapsack_omega_dp` | Table 1; separation in Algorithm 1 |
| `src/rebpp.py` | Master model (`rebppinit_pyomo`), scenario update (`update_rebpp_pyomo`), 2PCK instance of an assignment (`create_sos_instance`), separation (`convex_pw_knapsack_wrapper`), Algorithm 1 (`solve_instance`) | Tables 2, 3, 4 |
| `src/reproduce_table_1.py`, `_2.py`, `_3.py`, `reproduce_common.py` | One script per table; every setting of a row is passed explicitly | Reproduction |
| `src/rbptest_grb.py` | Older driver of Tables 2 and 3 with settings edited in the file; runs on import | Kept for reference |
| `tests/` | Tests against enumeration ([reference.py](../tests/reference.py)) | Every change |

## From the paper to the code

| Paper | Code |
|---|---|
| Master problem (1a)-(1e): bins `y`, assignment `z`, worst-case overtime cost `Theta` | `rebpp.rebppinit_pyomo`; one block of constraints per scenario in `update_rebpp_pyomo` |
| Inequalities (4): bins opened in order | `symbreak` in `rebppinit_pyomo`, switch `SYMBREAK` |
| Inequalities (5): lower bound on `Theta` if a bin stays closed | `overtimeLB`, switch `VALIDINEQ` (adds (4) as well) |
| Observation 1: the worst case of an assignment is a 2PCK with one function per bin | `rebpp.create_sos_instance` |
| Separation value eta* and worst-case scenario (Proposition 1) | `rebpp.convex_pw_knapsack_wrapper` |
| Algorithm 1: scenario generation with gaps tau0 then tau1 | `rebpp.solve_instance`, `TAU0`, `TAU1`, tolerance `VIOL_TOL` |
| Formulation (16): SOS2 model of the 2PCK | `sos2.sos2_gurobi` |
| Algorithm 2: profit-indexed DP | `sos2.convex_pw_knapsack_profit_dp` |
| Appendix A: weight-indexed DP ("Omega-DP") | `sos2.convex_pw_knapsack_omega_dp` |

The 2PCK data are passed as two arrays with one row per function: `b = (0, kink, u)` are the breakpoints and
`p = (p0, p1, p2)` the values at them. In the separation problem `kink` is the free capacity of the bin, `u` the sum
of the deviations of its items, and the slope after the kink is the overtime cost `c`.

## One run of Algorithm 1

```mermaid
flowchart TD
    A[Build the master: no scenario yet] --> B[Rebuild the Gurobi model and solve it with gap tau]
    B -->|time limit| L[Stop: time-limit run]
    B --> C[2PCK instance of the assignment]
    C --> D[Separation: eta* and a scenario that attains it]
    D --> E{eta* at most Theta + 0.001?}
    E -->|no| F[Add the scenario to the master]
    F --> B
    E -->|yes and tau = tau0| G[Set tau = tau1 and add the scenario]
    G --> B
    E -->|yes and tau = tau1| H[Stop: the assignment is robust]
```

- The gap starts at `TAU0` and switches to `TAU1` once, the first time no violated scenario is found.
- The number of iterations reported in the tables is the number of scenarios added.
- The master is a Pyomo model solved through `gurobi_persistent`; the separation is solved by the Omega-DP unless
  `SOS_SOLVE` is set.
- The settings are module-level names in `rebpp.py`. `reproduce_common.configure_rebpp` sets all of them for a table
  row; code that calls `solve_instance` directly must do the same.

## Things that surprise

- Importing `rebpp` prints the conda environment and changes the working directory to `src/`.
- `rbptest_grb.py` has no `__main__` guard: importing it starts a benchmark.
- One Gurobi solver object is shared by all runs of a process (`rebpp.opt`).
- In `rebpp.py`, `n` is the number of items and `m` the number of bins; the README and the paper use the opposite.
- The Gurobi model of the master is rebuilt from the Pyomo model in every iteration (`opt.set_instance`), and the
  Pyomo model is deep-copied once per iteration for a disabled debugging block. Both cost time and neither changes
  the result; see [reproduction.md](../reports/reproduction.md).
