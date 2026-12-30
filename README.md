# Kernel Pump and Feasibility Pump Collection

At this moment, the code supports the Feasibility Pump (FP) versions [[1]](#1),[[2]](#2),[[3]](#3),[[4]](#4),[[5]](#5) and the improved method called Kernel Pump (KP) [[6]](#6).
This code was developed by adapting and extending the freely available [FeasPumpCollection](https://github.com/GioniMexi/FeasPumpCollection).

## Publication

This repository is the implementation accompanying the following open-access article, which
describes the Kernel Pump method and reports the computational experiments reproducible with the
scripts below:

> L. Assunção, S. Urrutia, and A. C. Santos. **Kernel pump: Boosting the convergence of the
> feasibility pump through a kernel search-based decomposition.** *Mathematical Programming
> Computation*, 2026. [doi:10.1007/s12532-026-00333-2](https://doi.org/10.1007/s12532-026-00333-2)

The article is published under a [Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/).
The code is licensed separately; see [License](#license).

If you use this code, please cite:

```bibtex
@article{AssuncaoUrrutiaSantos2026,
  author  = {Assun{\c{c}}{\~a}o, Lucas and Urrutia, Sebasti{\'a}n and Santos, Andr{\'e}a Cynthia},
  title   = {Kernel pump: Boosting the convergence of the feasibility pump through a kernel
             search-based decomposition},
  journal = {Mathematical Programming Computation},
  year    = {2026},
  doi     = {10.1007/s12532-026-00333-2}
}
```

## Code overview

All the code is available at the folder [src](src), being the file [src/main.cpp](src/main.cpp) the starting point. The main KP and FP codes are in [src/kernelpump.cpp](src/kernelpump.cpp) and [src/feaspump.cpp](src/feaspump.cpp). Interfaces to the supported solvers are in [src/cpxmodel.cpp](src/cpxmodel.cpp), [src/grbmodel.cpp](src/grbmodel.cpp), [src/mosekmodel.cpp](src/mosekmodel.cpp), [src/xprsmodel.cpp](src/xprsmodel.cpp), [src/scipmodel.cpp](src/scipmodel.cpp), and [src/pdlpmodel.cpp](src/pdlpmodel.cpp), all implementing the abstract `MIPModelI` interface in [include/kernelpump/mipmodel.h](include/kernelpump/mipmodel.h).
The feasibility heuristic that KP drives at each step is also pluggable, behind `FeasibilityHeuristic` ([include/kernelpump/feasibility_heuristic.h](include/kernelpump/feasibility_heuristic.h)): the classical FP is one implementation, selected by default with `kp.heuristic=feaspump`. Two more are experimental and not part of the published method: `submip` (a capped sub-MIP solve, [src/submip_heuristic.cpp](src/submip_heuristic.cpp)) and `fj`, Feasibility Jump (Luteberget & Sartor, MPC 2023) over its MIT-licensed reference header vendored in [extern/feasibilityjump](extern/feasibilityjump) ([src/fj_heuristic.cpp](src/fj_heuristic.cpp)), which also runs standalone with `method=fj`. Their configs (26–40) are listed in [TESTSET.md](TESTSET.md); the FJ experiment design is in [docs/spec-fj-heuristic.md](docs/spec-fj-heuristic.md).
Transformers (objects responsible for rounding a solution) are in [src/transformers.cpp](src/transformers.cpp). Different strategies for sorting variables before rounding the FP are in [src/ranking.cpp](src/ranking.cpp).

## Compilation instructions

This project uses CMake. For compiling, perform the following steps on the root folder of the project. Use the correct paths on your machine for CPLEX, XPRESS, SCIP:

- mkdir build
- cd build
- cmake -DCMAKE_BUILD_TYPE=Release -S=.. -DCPLEX_ROOT_DIR=/opt/ibm/ILOG/CPLEX_Studio2211/cplex -DXPRESSDIR=/opt/fico/xpressmp87 -DSCIP_DIR=/opt/scip..
- make -j12
- IF YOU NEED TO RUN IN **VERBOSE MODE**, comment line 'add_definitions(-DSILENT_EXEC)' in the main [CMAKELists.txt](CMakeLists.txt) file **BEFORE** executing 'make -j12'.
- cd ..

Solver support:

- **CPLEX** (`solver=cpx`) is the reference backend, and the one all published experiments use. Pass `-DCPLEX_ROOT_DIR=...`.
- **Gurobi** (`solver=grb`) is available but less exercised. Pass `-DGUROBI_HOME=...` (the full distribution, not the pip/conda `gurobipy` package, which ships no headers). Two things differ from CPLEX: a license file must be named explicitly with `grb.licenseFile=<path>`, so a user-level license is never picked up implicitly, and MIP presolve is not implemented (Gurobi's C API offers no crush/uncrush), so FP and KP run on the original model.
- **MIPster** (`solver=mipster`), an open-source CBC fork, is available and is the default for `method=solver` when compiled in and the config sets no `solver=` (see [MIPster](#mipster-experimental) below). Like Gurobi, it has no MIP presolve.
- **HiGHS** (`solver=highs`), open source (MIT), is available (see [HiGHS](#highs-experimental) below). Like Gurobi and MIPster, it has no MIP presolve yet.
- **MOSEK** (`solver=mosek`) is available when its SDK is installed (see [MOSEK](#mosek-experimental) below); it requires a valid MOSEK license.
- **XPRESS**, **SCIP** and **PDLP** model classes exist and compile conditionally, but are not production-ready.

Solver availability is detected at configure time, so omitting a `-D..._DIR` simply leaves that backend out.

Dependencies: a C++17 compiler, CMake ≥ 3.10, Boost headers and zlib (on Debian/Ubuntu: `sudo apt install build-essential cmake libboost-dev zlib1g-dev`).

### Windows

Requirements: [Visual Studio Build Tools 2022](https://visualstudio.microsoft.com/downloads/) (workload "Desktop development with C++"), CMake, Ninja and [vcpkg](https://github.com/microsoft/vcpkg) with the environment variable `VCPKG_ROOT` pointing to it. Boost and zlib are declared in [vcpkg.json](vcpkg.json) and installed automatically. From a "Developer PowerShell for VS 2022":

- cmake --preset windows-release -DCPLEX_ROOT_DIR="C:/Program Files/IBM/ILOG/CPLEX_Studio2211/cplex"
- cmake --build build

The results sub-project builds the same way: `cmake -S results -B results/build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_TOOLCHAIN_FILE=%VCPKG_ROOT%/scripts/buildsystems/vcpkg.cmake -DVCPKG_TARGET_TRIPLET=x64-windows-static-md -DCPLEX_ROOT_DIR=...` followed by `cmake --build results/build`.

In VS Code, install the C/C++ and CMake Tools extensions and pick the `windows-release` preset. The experiment scripts (`*.sh`) run under Git Bash.

### Gurobi (experimental)

If `GUROBI_HOME` is set (or `-DGUROBI_HOME=...` is passed), CMake also builds the Gurobi backend. Select it with `solver=grb` and always name the license file explicitly, e.g.:
```
./kp instance.mps -c settings/all/config16.cfg solver=grb grb.licenseFile=/path/to/gurobi.lic
```
Without `grb.licenseFile` the run stops before starting Gurobi. MIP presolve is not yet supported with Gurobi, so FP/KP run on the original model.

### MIPster (experimental)

[MIPster](https://h-g-s.github.io/mipster/) is an open-source (EPL-2.0) fork of CBC, used through its C API. Point `MIPSTER_HOME` at an unpacked release (e.g. `mipster-windows-x86_64.zip`, or a Linux tarball/install prefix) and CMake builds the backend; on Windows the MinGW-built `libmipster-0.dll` and its runtime DLLs are copied next to `kp.exe`. On Linux, unpack `mipster-linux-x86_64.tar.gz` (e.g. to `~/opt/mipster-0.3.12`, no root needed) and pass `-DMIPSTER_HOME` to it; the GCC runtime bundled in the tarball is left out of the link, so `kp` keeps the system's `libstdc++`:
```
cmake --preset windows-release -DCPLEX_ROOT_DIR=... -DMIPSTER_HOME=C:/mipster-0.3.12
```
Select it with `solver=mipster`. When MIPster is compiled in, it is also the default solver for `method=solver` if the config does not set `solver=` (every config in `settings/all` sets `solver=cpx` explicitly, so their behaviour is unchanged). As with Gurobi, MIP presolve is not supported, so FP/KP run on the original model. `mipstermodel_test <scratch dir>` checks the backend on toy models and, when CPLEX is compiled in, compares it with the CPLEX backend.

### HiGHS (experimental)

[HiGHS](https://highs.dev) (MIT license) is used through its C++ API. On Windows it is an optional vcpkg feature of this project, built from source at configure time; add `-DVCPKG_MANIFEST_FEATURES=highs`:
```
cmake --preset windows-release -DCPLEX_ROOT_DIR=... -DVCPKG_MANIFEST_FEATURES=highs
```
On Linux, install HiGHS (it ships a CMake package) and pass `-DHIGHS_HOME=<install prefix>` if it is not in a default location. HiGHS 1.14 or later is required, and the version tested is 1.16.0, the one vcpkg builds on Windows. Distribution packages can be older (Ubuntu 26.04 ships 1.12), so build it from source:
```bash
git clone --depth 1 --branch v1.16.0 https://github.com/ERGO-Code/HiGHS.git
cmake -S HiGHS -B HiGHS/build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF \
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DBUILD_TESTING=OFF -DHIPO=OFF -DCMAKE_INSTALL_PREFIX=$HOME/opt/highs-1.16.0
cmake --build HiGHS/build -j12 && cmake --install HiGHS/build
# then, in build/: cmake ... -DHIGHS_HOME=$HOME/opt/highs-1.16.0
```
The static library (`BUILD_SHARED_LIBS=OFF`) mirrors the Windows build and leaves no shared library to find at run time. The build excludes HiGHS's optional HiPO interior-point solver, which would make the HiGHS license Apache 2.0. Select the backend with `solver=highs`. MIP presolve is not supported yet, so FP/KP run on the original model. HiGHS's default tolerances are kept (primal feasibility 1e-7, integrality 1e-6, ten times tighter than CPLEX's), and `IntParam::Emphasis=1` (`submip.feasEmphasis`, `mipFeasEmphasis`) raises `mip_heuristic_effort` from 0.05 to 0.3. `highsmodel_test <scratch dir>` checks the backend on toy models and, when CPLEX is compiled in, compares it with the CPLEX backend. Design: [docs/spec-highs-backend.md](docs/spec-highs-backend.md).

### MOSEK (experimental)

Install the MOSEK SDK and set `MOSEK_HOME` to its versioned installation directory (the directory containing `tools/platform/...`), or pass `-DMOSEK_HOME=...` when configuring. For example:

```
cmake --preset windows-release -DMOSEK_HOME="C:/Program Files/Mosek/11.2"
```

CMake builds the optional C API backend and copies its runtime DLL beside `kp.exe`. MOSEK also needs a valid license available through its normal license discovery mechanism; installing the SDK alone is not sufficient. Select it with `solver=mosek`, for example `./kp instance.mps -c settings/all/config16.cfg solver=mosek`. MOSEK becomes selectable for `method=solver`, FP, and KP, but does not become the default solver. This adapter does not provide a presolved-model mapping, so FP/KP operate on the original model. Shared feasibility-emphasis and work-memory requests have no direct mapping in this adapter; non-default requests generate a warning and are not applied. `mosekmodel_test <scratch dir>` exercises model reading, LP/MIP solves and kernel repair; it also requires a valid MOSEK license.

### Results

There is a sub-project dedicated to generating the results summary and LaTeX tables. It should also be compiled similarly as the main project. 

- cd ./results
- mkdir build
- cd build
- cmake -DCMAKE_BUILD_TYPE=Release -S=.. -DCPLEX_ROOT_DIR=/opt/ibm/ILOG/CPLEX_Studio2211/cplex -DXPRESSDIR=/opt/fico/xpressmp87 -DSCIP_DIR=/opt/scip..
- make -j12
- cd ../..

## Usage

The main execution file is stored in the folder [build](build) after compiled.
```
./kp PATH_INSTANCE_FILE --config (-c) CONFIG_FILE seed=INTEGER solutionFolder=PATH timeLimit=FLOAT
```
Seed can be any integer number, and all the directories and files given as argument should exist.

Is is also possible to overrride config arguments like this:
```
.kp PATH_INSTANCE_FILE --config (-c) CONFIG_FILE arg=value
```

Check examples of config files in the folder [settings](settings/all).

## Experiments reproduction

In the main experiments of the Kernel Pump method, three benchmark of instances were used:
- [MIPLIB 2017 benchmark](https://miplib.zib.de/downloads/benchmark.zip)
- [Robust Steiner Team Orienteering Problem instances](https://drive.google.com/file/d/1LPPfpt_mbNgHhu0PWz8pNHT4-Qvi9ACa/view?usp=drive_link)
- [Traveling Tournament Problem with Predefined Venues](https://drive.google.com/file/d/1cf_0n4XnAH7WJKVh6aOf6OI10p2Ep7c0/view?usp=drive_link)

The specific instances used from each benchmark are listed in the files:
- [instances/miplib.txt](instances/miplib.txt)
- [instances/r-stop-dp.txt](instances/r-stop-dp.txt)
- [instances/ttp-pv.txt](instances/ttp-pv.txt)

The configurations tested are stored in the [settings/all](settings/all) folder, and listed in [settings/setting_list.txt](settings/settings_list.txt). The raw name of each configuration tested in the article is displayed as follows:
- config1 corresponds to FP<sup>*</sup>
- config3 corresponds to FP<sup>-</sup>
- config20 corresponds to FP<sup>+</sup>
- config16 corresponds to KP<sup>*</sup>
- config17 corresponds to KP<sup>-</sup>
- config21 corresponds to KP<sup>+</sup>
- config23 corresponds to KP<sup>+/-</sup>
- config19 corresponds to CPLEX<sub>std</sub>
- config18 corresponds to CPLEX<sub>feas</sub>

It is possible to run all the experiments by calling the script [script_reproduce_experiments.sh](script_reproduce_experiments.sh). In this case, **the code is automatically compiled to run in silent mode**, as to avoid unnecessary printing time in the final executions.

Script Usage:
```
./script_reproduce_experiments.sh --instances-dir PATH --instances-list FILE --configs-list FILE --time-limit FLOAT --num-seeds INT>0 [--solver NAME] [--percentage-random-sample INTEGER 0-100]
```

For example, to reproduce the full experiments for all MIPLIB instances and configurations tested in the article, one could run:
```
./script_reproduce_experiments.sh --instances-dir PATH_TO_MIPLIB_INSTANCE_FOLDER --instances-list "./instances/miplib.txt" --configs-list "./settings/settings_list.txt" --num-seeds 3 --time-limit 3600
```

### Random Sampling Execution

The optinal parameter [--percentage-random-sample INTEGER 0-100] determines a percentage of the instances listed in --instances-list that should be randomly selected to run. The default value is 100, case where the full instance set is considered.

### Results generation

In the last step of the script execution, the results of the execution are compiled and stored in a sub-folder within [solutions](solutions). The sub-folder is created during the execution with the current date/timestamp. Aside from a solution file for each combination of *instance x configuration x seed*, other result files are stored in this sub-folder:
- **sorted_files_list.txt**:  keeps the list of the instances considered in the experiments (specially useful when randomly sampling);
- **summary.csv**: raw results for each *instance x configuration x seed* execution. Important columns are *status* (which points out if the execution suceeded in findind a feasible solution or not) and *total time* (in seconds);
- The remaining .txt files are the *body* of the LaTeX tables displayed in the article.

## License

The [MIT License](LICENSE) covers only the original contributions of this repository's authors: the
Kernel Pump and everything else added to or changed in the code since it was forked from
[FeasPumpCollection](https://github.com/GioniMexi/FeasPumpCollection).

It does **not** cover code inherited from FeasPumpCollection, which remains the copyright of its
authors (Gioni Mexi, Domenico Salvagnin and contributors). FeasPumpCollection was published without
a license, so no license is granted for that code here, including the parts of those files that came from
FeasPumpCollection even where this repository has since modified them. The inherited files are
the following (FeasPumpCollection's `include/feaspump/` was renamed `include/kernelpump/` here):

- **Libraries, every file:** [extern/utils](extern/utils) and [extern/propagator](extern/propagator).
  Some of their files were modified here.
- **Unchanged since the fork:** [FPscip.set](FPscip.set),
  [cmake/modules/FindORTOOLS.cmake](cmake/modules/FindORTOOLS.cmake),
  [cmake/modules/FindSCIP.cmake](cmake/modules/FindSCIP.cmake),
  [cmake/modules/FindXPRESS.cmake](cmake/modules/FindXPRESS.cmake),
  [include/kernelpump/fp_c_interface.h](include/kernelpump/fp_c_interface.h),
  [include/kernelpump/ranking.h](include/kernelpump/ranking.h),
  [include/kernelpump/transformers.h](include/kernelpump/transformers.h).
- **Modified here:** [CMakeLists.txt](CMakeLists.txt),
  [cmake/modules/FindCPLEX.cmake](cmake/modules/FindCPLEX.cmake),
  [include/kernelpump/cpxmodel.h](include/kernelpump/cpxmodel.h),
  [include/kernelpump/feaspump.h](include/kernelpump/feaspump.h),
  [include/kernelpump/fp_interface.h](include/kernelpump/fp_interface.h),
  [include/kernelpump/mipmodel.h](include/kernelpump/mipmodel.h),
  [include/kernelpump/pdlpmodel.h](include/kernelpump/pdlpmodel.h),
  [include/kernelpump/scipmodel.h](include/kernelpump/scipmodel.h),
  [include/kernelpump/version.h.in](include/kernelpump/version.h.in),
  [include/kernelpump/xprsmodel.h](include/kernelpump/xprsmodel.h),
  [src/cpxmodel.cpp](src/cpxmodel.cpp), [src/feaspump.cpp](src/feaspump.cpp),
  [src/main.cpp](src/main.cpp), [src/pdlpmodel.cpp](src/pdlpmodel.cpp),
  [src/ranking.cpp](src/ranking.cpp), [src/scipmodel.cpp](src/scipmodel.cpp),
  [src/transformers.cpp](src/transformers.cpp), [src/xprsmodel.cpp](src/xprsmodel.cpp).

This README was also started from FeasPumpCollection's, and [extern/fmt](extern/fmt) was vendored
by FeasPumpCollection, but fmt has its own license (below).

Other vendored code keeps its own license: [extern/fmt](extern/fmt/LICENSE.rst) (MIT) and
[extern/feasibilityjump](extern/feasibilityjump/LICENSE) (MIT).

## References

<a id="1">[1]</a> 
M. Fischetti, F. Glover, and A. Lodi. The feasibility pump. Mathematical
Programming, 104(1):91–104, 2005.

<a id="2">[2]</a> 
L. Bertacco, M. Fischetti, and A. Lodi. A feasibility pump heuristic for
general mixed-integer problems. Discrete Optimization, 4(1):63–76, 2007.

<a id="3">[3]</a> 
T. Achterberg and T. Berthold. Improving the feasibility pump. Discrete
Optimization,     4(1):77–86, 2007.

<a id="4">[4]</a> 
M. Fischetti and D. Salvagnin. Feasibility pump 2.0. Mathematical Programming 
Computation, 1(2-3):201–222, 2009

<a id="5">[5]</a> 
Berthold, T., Mexi, G., Salvagnin, D.: Using multiple reference vectors and objective
scaling in the feasibility pump. EURO Journal on Computational Optimization
11, 100066

<a id="6">[6]</a> 
L. Assunção, S. Urrutia, and A. C. Santos. Kernel pump: Boosting the convergence of the
feasibility pump through a kernel search-based decomposition. Mathematical Programming
Computation, 2026. doi:10.1007/s12532-026-00333-2 
