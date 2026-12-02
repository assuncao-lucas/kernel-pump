# Vendored: Feasibility Jump (C++ reference header)

| | |
| --- | --- |
| Upstream | <https://github.com/SINTEF/feasibilityjump> |
| Commit | `93f1c2ae4bb00fa333dd82c23d7d1abec7dd4fc5` (`93f1c2a`, 2026-09-25) |
| Files taken | `feasibilityjump.hh`, `LICENSE` (MIT, © 2022 SINTEF) |
| Not taken | `xpress_fj.cc` (an Xpress driver built on global state and detached threads), the Rust version, benchmarks |
| Paper | Luteberget & Sartor, *Feasibility Jump: an LP-free Lagrangian MIP heuristic*, MPC 2023, <https://doi.org/10.1007/s12532-023-00234-8> (`papers/feasibility-jump.pdf`) |

Used only by `src/fj_heuristic.cpp` (the `fj` feasibility heuristic, see
`docs/spec-fj-heuristic.md`). **Include it from no other file**: it declares global, unscoped names
(`Equal`, `Lte`, `Gte`, `Integer`, `Continuous`, `Terminate`, `Continue`, `Constraint`, `Var`,
`Problem`, `Move`, …) and the macro `FJ_LOG_PREFIX`. `Constraint` in particular collides with
`dominiqs::Constraint`, which `mipmodel.h` pulls into the global namespace with a using-directive, so
`fj_heuristic.cpp` includes this header inside `namespace fj { … }`.

Builds as strict C++17 (`g++ 15 -std=c++17 -pedantic-errors -Wall -Wextra`, no warnings). Not yet
compiled with MSVC v143 on this branch.

## Local patches

Every changed line is tagged `[kernel-pump patch Pn]`. To review or re-apply on a newer upstream:

```bash
git clone https://github.com/SINTEF/feasibilityjump /tmp/fj && git -C /tmp/fj checkout 93f1c2a
diff -u /tmp/fj/feasibilityjump.hh extern/feasibilityjump/feasibilityjump.hh
```

The search itself is unchanged: none of the patches alters which moves FJ makes or how `totalEffort`
is counted, so the paper's effort limits keep their meaning.

| Patch | Where | What and why |
| --- | --- | --- |
| **P1** | `Problem` | `incumbentViolation`: the unweighted total violation of the incumbent (Σ over rows of the violation beyond `violationTolerance`), kept incrementally in `setValue` and recomputed in `resetIncumbent`. Upstream only tracks the *number* of violated rows. |
| **P2** | `FeasibilityJumpSolver` | Tracks the **least-violated assignment** seen during `solve()` (by `incumbentViolation`) and the move count at which it was reached; counts moves. Snapshots go through a journal of the moves since the last snapshot, so they cost amortised O(1) per move rather than a copy per improvement; the journal is not counted as effort. Read-only accessors: `getBestViolationAssignment()`, `getBestViolation()`, `getMovesAtBestViolation()`, `getNumMoves()`, `getTotalEffort()`. Needed because upstream only exposes a point when it is **feasible**, while the Kernel Pump needs the closest point of a failed run for its warm start and its closest-point test. |
| **P3** | `FeasibilityJumpSolver` | `setMaxTotalEffort(n)` (0 = no cap; `solve()` returns once `totalEffort ≥ n`) with `effortLimitReached()`, and `setCallbackEffort(n)` replacing the hardcoded 500 000 effort units between periodic callbacks (default unchanged). |
