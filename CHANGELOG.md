# Changelog

## [1.1.0] - 2026-12-06

Changes since v1.0.3. The first part of this section, up to the Gurobi backend (#9), is a summary
of PRs #6 to #9. The rest lists in detail what changed after `0dcd93b8` ("Gurobi backend (#9)").

> **Commit hashes.** The repository history was rewritten on 2026-12-06 to remove the `papers/`
> PDFs, so every commit hash changed, including those of the v1.0.0–v1.0.3 tags (same names, new
> commits). Hashes in this file and in `docs/` are the new ones. `.sol` files written before the
> rewrite record the old hash in their git-hash field.

### Since v1.0.3, up to `0dcd93b8`

- **Fixed: initial-kernel repair** (#6). The repair that makes the initial kernel LP-feasible
  excluded the variables at zero distance from integrality. It now excludes those with zero value
  in the LP relaxation, as intended.
- **Changed: statistical tests** (#7) adjusted for the article's last revision.
- **Added: native Windows build** with MSVC 2022 (#8, #9). The code is now strict C++17,
  dependencies come from vcpkg (`vcpkg.json`, `CMakePresets.json`), and solution-folder names no
  longer contain `:`, which Windows forbids in file names.
- **Added: Gurobi solver backend** (`solver=grb`, #9), through Gurobi's C API. It refuses to start
  unless `grb.licenseFile=<path>` is given, and has no MIP presolve.

> **Reproducing the article.** The solver is now seeded from `seed=`, and several defects that
> affected edge cases were fixed (see below), so a run with this version can differ from the
> published numbers even with the same config and seed. To reproduce the article exactly, build a
> commit up to and including `0dcd93b8`. The regression golden set in
> `.claude/skills/kernel-pump-regression/` was recorded before the solver was seeded, so it needs
> re-recording before it can validate later changes. Re-record it with that skill's
> `tools/rerecord.sh`, on a machine with the full CPLEX.

### Added

- **HiGHS solver backend** (`solver=highs`). [HiGHS](https://highs.dev) (MIT) is used through its
  C++ API by `HiGHSModel` (`src/highsmodel.cpp`). Design: `docs/spec-highs-backend.md`.
  - On Windows it is the optional vcpkg feature `highs` (`-DVCPKG_MANIFEST_FEATURES=highs`), built
    without the HiPO extras. Elsewhere CMake finds an installed HiGHS, hinted by `HIGHS_HOME`
    (`cmake/modules/FindHIGHS.cmake`), and defines `HAS_HIGHS`.
  - No MIP presolve yet: FP and KP run on the original model, as with Gurobi and MIPster.
  - HiGHS's run clock accumulates over the lifetime of a `Highs` object and `time_limit` is
    compared with it, so every solve sets its limit relative to the time already accumulated.
  - The default solver of `method=solver` is unchanged.
- **MIPster solver backend** (`solver=mipster`). [MIPster](https://h-g-s.github.io/mipster/) is an
  open-source (EPL-2.0) fork of CBC, used only through its C API, so the official MinGW-built
  Windows binaries link into the MSVC build.
  - CMake finds it through `MIPSTER_HOME` (`cmake/modules/FindMIPSTER.cmake`), or through
    pkg-config on Linux, and defines `HAS_MIPSTER`.
  - On Windows, `libmipster-0.dll` and its runtime DLLs are copied next to `kp.exe`.
  - The Linux release tarball bundles an older GCC runtime next to `libmipster.so`. CMake links it
    through a directory of symlinks that leaves out `libstdc++` and `libgcc_s`, so `kp` keeps the
    system's copies (linking the release directory directly made `kp` fail to start).
  - FP and KP use it for LP solves, warm-started from the previous basis.
  - When it is compiled in, it is the default solver for `method=solver`, but only if the config
    sets no `solver=`. Every config in `settings/all` sets `solver=cpx`, so none of them changes.
- **Pluggable feasibility heuristics.** The Kernel Pump now drives the abstract
  `FeasibilityHeuristic` interface (`include/kernelpump/feasibility_heuristic.h`) instead of a
  concrete `FeasibilityPump`.
  - Heuristics are registered in `HeuristicsFactory`.
  - `kp.heuristic=` (default `feaspump`) selects the heuristic KP uses per bucket.
  - `method=<name>` runs any registered heuristic standalone. `method=feaspump` keeps working.
  - The contract: one instance per KP run, `readConfig()` once, then `init()` + `run()` per bucket.
    This is what keeps `fp.iterLimit` a budget shared by all buckets, as in the article. See
    `docs/spec-heuristic-interface.md`.
- **`submip` heuristic** (`kp.heuristic=submip`). Each bucket's restricted problem goes to the
  backend's own MIP solver, which stops at the first feasible solution.
  - Settings: `submip.nodeLimit` (default 500) and `submip.feasEmphasis`.
  - The objective follows the same `fp.forceNullObjectiveInitialLP` /
    `fp.forceSumVarsObjectiveInitialLP[MaxSense]` switch as FP's initial LP, so KP⁻/KP⁺ mean the
    same thing with either heuristic.
  - It requires `kp.forceBucketVarsIntoKernel=1`.
  - `method=submip` is refused: run standalone, it is `method=solver` capped at the node limit.
  - Design in `docs/spec-submip-heuristic.md`.
  - New experimental configs, not in `settings/settings_list.txt`:
    - `config26` = KP\* + submip
    - `config27` = KP⁻ + submip
    - `config28` = KP⁺ + submip
- **`fj` heuristic: Feasibility Jump** (Luteberget & Sartor, MPC 2023). It runs standalone
  (`method=fj`) and per bucket inside the Kernel Pump (`kp.heuristic=fj`).
  - It uses the authors' reference implementation, vendored in `extern/feasibilityjump/`
    under its own MIT license (SINTEF). Only `src/fj_heuristic.cpp` includes it.
  - Settings: the `fj.*` keys, e.g. `fj.improve` (keep improving after the first feasible point),
    `fj.maxEffort`, `fj.restarts`, `fj.timeSlices`.
  - New experimental configs `config29`–`config40`, not in `settings/settings_list.txt` (see
    `TESTSET.md`). `script_run_experiments.sh --time-slices-from` supplies `fj.timeSlices` for
    `config34`, the restart control.
  - Design: `docs/spec-fj-heuristic.md`.
- **MIT license** (`LICENSE`) for this repository's own code. Code inherited from
  FeasPumpCollection, which has no license, is excluded; the README's License section lists it.
- `MIPModelI::isProvenInfeasible()`, which tells a proven-infeasible solve from one stopped by a
  limit. CPLEX, Gurobi, MIPster and HiGHS implement it. Other backends report `false`, which is the safe
  answer when a backend cannot tell.
- `kp.kernelRepairLpMethod`: the LP method for the initial-kernel repair LPs. It takes the same
  values as `fp.reOptMethod`, and its default (`default`, i.e. `S`) reproduces the previous
  behaviour.
- Tests, each run manually:
  - `heuristic_interface_test`: interface contract and every kernel-absorption branch. Needs CPLEX.
  - `mipstermodel_test`: the MIPster backend on toy models, plus a field-by-field comparison with
    the CPLEX backend when CPLEX is compiled in.
  - `highsmodel_test`: the same checks for the HiGHS backend, plus the HiGHS-specific ones (time
    limit over repeated solves, determinism, barrier without crossover).
- Claude Code skills:
  - `kernel-pump-regression`: replays recorded runs and diffs every `.sol` field.
  - `kernel-pump-literature`: the published method key by key, variants already rejected, the
    experimental protocol, and notes on the prior art in `papers/`.
- `cmake_env.sh`, a workaround for machines where a vendor library on the global loader path stops
  `cmake` from starting.
- README: publication section with the article's DOI and a BibTeX entry.

### Changed

- **The solver is seeded from `seed=` for every method** (`model->seed()` in `main.cpp`).
  - Before, the solver always used its default seed, and `seed=` only drove FP's random choices
    (rounding threshold, rank noise, perturbations and restarts).
  - So `method=solver` produced the same run for every seed, and the three-seed protocol gave three
    copies of one baseline run.
  - Seeding can also change the LP solves inside FP/KP.
- **`kp` exits with status 1 when a run fails** and prints the error on stderr, even in silent
  mode.
  - Before, errors were logged through `consoleError()`, which `-DSILENT_EXEC` (the default build)
    compiles out, and the exit status was 0. A failed run looked like a run that found nothing.
  - `script_run_experiments.sh` now warns when `kp` exits non-zero.
- An unknown `kp.heuristic` or `kp.kernelRepairLpMethod`, or a heuristic refusing its role, is now
  rejected in `main.cpp` before the run starts, instead of failing silently inside it.

### Fixed

- **Ranged rows in the CPLEX backend.** When CPLEX reads an MPS `L` row with a RANGES entry, it
  stores the range as a negative number.
  - `retrieveConstraints_impl` and `CPXModel::row()` assumed a range ≥ 0 (an assertion compiled
    out in Release) and built the wrong `Constraint`.
  - Those `Constraint` objects are used by the final feasibility check and FP's propagator.
  - Both places now normalise the range (`normalizeRangedRow()`).
  - None of the 233 MIPLIB, 48 R-STOP-DP or 36 TTP-PV instances has such a row (all were scanned),
    so no published result was affected.
- **Absolute Windows paths.** The path utilities split only on `/`. With an absolute Windows
  instance path, the problem name became the whole path and no `.sol` file was written, silently.
  Backslashes are now converted to `/` on Windows.
- **Solution files that could not be written** no longer pass silently: `Solution::WriteToFile`
  now throws when the file cannot be opened or written.
- `CPXModel::ctypes` failed (`CPXERR_NOT_MIP`) on problems of type LP. It now reports every column
  as continuous.
- `CPXModel::isInfeasibleOrTimeReached` now reports a MIP solve that ended without an incumbent,
  whatever the reason (node limit, abort, solver error, ...).
  - Before, `method=solver` could then ask for a solution that did not exist.
  - LP solves, the only ones FP and KP check, are unaffected.
- The initial-kernel repair LPs ignored `fp.reOptMethod` and always used `S`, because that
  setting was read before the FP had read its config. This is now an explicit key,
  `kp.kernelRepairLpMethod`, whose default keeps that behaviour.
- `heuristic_interface_test` was linked with GNU-only whole-archive flags. MSVC ignored them,
  dropped the self-registering heuristics, and the test crashed. It is now linked like `kp`.
- Corrected two comments that said `lpopt()` returning `false` meant an infeasible LP; it means the
  solver call failed.
- Removed a duplicate PDF from `papers/`.

### Removed

- **`papers/`** is no longer distributed: the PDFs are not ours to redistribute. It is
  git-ignored and kept locally only, and was removed from the whole history.

### Known limitations

- **MIPster backend:**
  - No MIP presolve: the C API cannot map solutions back to the original model, so FP and KP run
    on the original model, as with Gurobi.
  - Ctrl-C does not interrupt a running MIP solve.
  - LP iteration counts are not exposed by the API, so they are reported as 0.
  - Because LP solves warm-start, the LP method (`P`/`D`/`B`) only applies to the first solve.
  - Each MIP solve prints a "Non-default parameters" block even with logging off.
- `submip` with `solver=grb` follows the interface contract but has not been run on real instances.
- Backend errors during a MIP solve, such as a CPLEX Community size-limit error, are still silent:
  the run is reported as having found no solution, not as an error.
