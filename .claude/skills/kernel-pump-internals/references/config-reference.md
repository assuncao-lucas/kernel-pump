# Config reference

Config files live in `settings/all/config*.cfg` and are listed in `settings/settings_list.txt`.
Format is one `key=value` per line. Any key can be overridden on the command line:

```bash
./build/kp instance.mps --config settings/all/config16.cfg seed=3 kp.maxBucketSize=20
```

Parsing is `mergeConfig(args, gConfig())` in `src/main.cpp:61`; command-line values win.

## Trap: inert keys are still present

**Every config file contains the full `kp.*` and `fp.*` key set, including keys that the selected
`method` ignores.** Reading `config1.cfg` you will see a complete kernel-pump block, but it is
`method=feaspump`, so none of it does anything. Likewise `config18`/`config19` are `method=solver`
and ignore *both* `kp.*` and `fp.*`.

Before concluding that a key matters for a run, check `method=` first.

| `method=` | Honours |
| --- | --- |
| `solver` | only `timeLimit`, `mipPresolve`, `mipFeasEmphasis`, `multiThreading`, `printSol` |
| `feaspump` | the above + all `fp.*`; **all `kp.*` inert** |
| `fj` | the above + all `fj.*` + the four `fp.*` objective keys (see `fj.*` below); **all `kp.*` and every other `fp.*` key inert** |
| `kernelpump` | the above + all `fp.*` + all `kp.*` |

## Top-level keys

| Key | Default | Meaning |
| --- | --- | --- |
| `method` | *(none — throws)* | `solver` \| `kernelpump` \| the name of any registered feasibility heuristic, run standalone over the whole problem: `feaspump` or `fj`; `submip` refuses, since standalone it would duplicate `solver`. Case-insensitive; an unknown value throws and the message lists the registered names. |
| `solver` | `cpx` | Backend. Only `cpx` works; others throw unless compiled in. |
| `runName` | `default` | Goes into the output filename `s_<runName>_<prob>_<seed>.sol`. By convention the config name. |
| `seed` | `0` | Seeds the rounder and the ranker (and, for `fj`, every FJ solver run). The only source of run-to-run variation. |
| `timeLimit` | `1e20` | Global wall-clock budget in seconds, split across buckets by KP. |
| `solutionFolder` | `../solutions/test/` | Output directory. Must already exist. |
| `mipPresolve` | `1` | Presolve before pumping. See the presolve-mapping section of the main skill. |
| `mipFeasEmphasis` | `0` | `method=solver` only: CPLEX feasibility emphasis. |
| `multiThreading` | `0` | When 0, forces `Threads=1`. Experiments run single-threaded. |
| `modelLogging` | `0` | Solver log. Suppressed entirely under `-DSILENT_EXEC`. |
| `printSol` | `0` | Dump nonzero variable values to stdout. |
| `testset` | `unknown` | Free-form label, logged only. |

## `kp.*` — Kernel Pump

Read in `KernelPump::readConfig` (`src/kernelpump.cpp`).

### Kernel/bucket construction

| Key | Default | Meaning |
| --- | --- | --- |
| `kp.maxBucketSize` | `100` | Flat mode: size of the kernel and of each bucket. Ignored in layered mode. |
| `kp.numBucketLayers` | `10` | Layered mode: number of equal-width value layers. Realised bucket count is usually larger (layers subdivide by reduced-cost sign) and empty groups are dropped. |
| `kp.buildBucketsByRelaxationLayers` | `0` | `1` = layered mode, `0` = flat mode. |
| `kp.buildBucketsConsideringVariableDependency` | `0` | Also pull in binaries co-occurring in a constraint with LP value > 0. Costly: builds an O(n²) co-occurrence bitset matrix. |
| `kp.sortByFractionalPart` | `0` | `1` = order binaries by `\|round(v) − v\|` (most fractional last); `0` = order by raw LP value, descending. |
| `kp.tryEnforceFeasibilityInitialKernel` | `0` | Iteratively enlarge the initial kernel via CPLEX `feasopt` until its LP is feasible. |

### Objective used to *build* the kernel

These replace the objective of the cloned LP whose solution defines the ordering. Mutually
exclusive in practice; if none is set, the instance's own objective is used.

| Key | Default | Meaning |
| --- | --- | --- |
| `kp.buildKernelBasedOnNullObjective` | `0` | Objective ≡ 0 (pure feasibility; ordering then driven by reduced costs). |
| `kp.buildKernelBasedOnSumVarsObjective` | `0` | Objective = Σ binaries. |
| `kp.buildKernelBasedOnSumVarsObjectiveMaxSense` | `0` | Modifier on the above: MAX instead of MIN. |
| `kp.reverseObjectiveFunction` | `0` | Flip whatever sense resulted. |

### Kernel growth

| Key | Default | Meaning |
| --- | --- | --- |
| `kp.forceBucketVarsIntoKernel` | `0` | `1` = absorb the whole bucket into the kernel every iteration (monotone growth). `0` = absorb only binaries with `closest_frac > 0`. **All paper configs use 1.** |
| `kp.resetFPBasisAtNewPump` | `0` | `1` = each bucket's FP solves its own initial LP. `0` = warm-start from the best fractional point so far. |

### Which heuristic KP drives

| Key | Default | Meaning |
| --- | --- | --- |
| `kp.heuristic` | `feaspump` | Name of the `FeasibilityHeuristic` implementation KP drives per bucket, resolved through `HeuristicsFactory`. `feaspump` is the classical FP via the `FeasibilityPumpHeuristic` adapter. An unregistered name is rejected early in `src/main.cpp` (loudly, before the try/catch that `-DSILENT_EXEC` would mute) and the message lists the registered names. Registered: `feaspump`, `submip`, `fj`. Only the non-paper configs set it: 27–28 (`submip`), 31–33 and 35–37 (`fj`). |
| `kp.kernelRepairLpMethod` | `default` | Simplex method for the LPs solved while repairing the initial kernel (`kp.tryEnforceFeasibilityInitialKernel=1`). Same spellings as `fp.reOptMethod`: `default`→`'S'`, `primal`→`'P'`, `dual`→`'D'`, `barrier`→`'B'`. **Historical note:** these LPs used to call `FeasibilityPump::getReOptMethod()` *before* FP's `readConfig()` had run, so they always got the constructor default `'S'` regardless of `fp.reOptMethod`. This key makes the choice explicit; its default reproduces that `'S'` exactly, so no committed config changes behaviour. |

## `submip.*` — sub-MIP heuristic

Read in `SubMipHeuristic::readConfig` (`src/submip_heuristic.cpp`). Only consulted when
`kp.heuristic=submip`. **`method=submip` is refused**: standalone it would be `method=solver` capped
at `submip.nodeLimit`, i.e. the same search artificially limited, so use `method=solver` for a plain
first-feasible solve.

| Key | Default | Meaning |
| --- | --- | --- |
| `submip.nodeLimit` | `500` | Branch-and-bound node cap per invocation; `0` = unlimited. 500 follows Mexi, Berthold & Salvagnin (EJCO 2023) for sub-MIP stages inside FP. |
| `submip.feasEmphasis` | `1` | Sets `IntParam::Emphasis` — CPLEX feasibility emphasis, Gurobi `MIPFocus=1`. |

It has **no objective key of its own**: the sub-MIP solve is this heuristic's counterpart of FP's
initial LP, so it honours the same `fp.forceNullObjectiveInitialLP` /
`fp.forceSumVarsObjectiveInitialLP` / `fp.forceSumVarsObjectiveInitialLPMaxSense` /
`fp.reverseObjectiveFunction` switch, with the same precedence (null wins over sum-of-binaries).
That is what keeps KP⁻/KP⁺/KP⁺ᐟ⁻ meaning the same thing whichever heuristic is driving.

Two things that bite:

- **`kp.heuristic=submip` requires `kp.forceBucketVarsIntoKernel=1`** and refuses to run otherwise.
  A branch-and-bound call reports no closest-to-feasible point, so under selective absorption the
  kernel would never grow. The refusal is raised from `main.cpp`, before the try/catch that
  `-DSILENT_EXEC` mutes.
- **`# iterations` in the `.sol` file means branch-and-bound NODES** for a submip run, not pumping
  iterations. There is also no budget shared across buckets — unlike `fp.iterLimit`, each invocation
  gets a fresh node limit.

## `fj.*` — Feasibility Jump

Read in `FeasibilityJumpHeuristic::readConfig` (`src/fj_heuristic.cpp`). Consulted by `method=fj`
(standalone) and `kp.heuristic=fj` (per bucket). Spec: `docs/spec-fj-heuristic.md`.

| Key | Default | Meaning |
| --- | --- | --- |
| `fj.maxEffortNoImpr` | `1e8` | Effort without improvement before a stagnation stop (the FJ driver's value). Must be > 0. What happens next depends on `stopOnNoImprovement` and `fj.restarts`. |
| `fj.maxEffort` | `0` | Cap on total FJ effort per invocation (summed over restarts and slices); `0` = no cap, the wall clock decides. Effort-capped runs are reproducible; time-capped ones are not. |
| `fj.weightUpdateDecay` | `1.0` | `1.0` = additive constraint weights, as in the paper; `0.9999` = the driver's `-e` variant. In `(0, 1]`. |
| `fj.restarts` | `1` | After a stagnation stop with time left and `stopOnNoImprovement=false` (standalone, KP's last bucket): start a fresh FJ run with a new seed and fresh weights, warm-started from the best point so far. `0` = the stagnated run simply continues. |
| `fj.timeSlices` | `1` | **Standalone only** (refused under KP): split the time limit into this many equal slices, each a fresh warm-started run. The RQ3 control (`config34`). `0` is rejected on purpose — it is config34's "N not supplied" sentinel. |
| `fj.improve` | `0` | `0` stops at the first feasible point; `1` keeps improving the objective until stagnation or the time limit. Inside KP it only acts within the bucket that found the solution. |
| `fj.relaxContinuous` | `0` | The header's `relax_continuous` flag. With `1`, FJ ignores continuous columns in rows, so a point it finds usually fails the row check unless the continuous values happen to fit. |
| `fj.verbosity` | `0` | The header's log level; forced to 0 under `-DSILENT_EXEC`. |
| `fj.callbackEffort` | `500000` | Effort units between FJ's periodic callbacks, the only place the clock, Ctrl-C and stagnation are checked (upstream hardcodes 500 000). A test/tuning knob; measured overshoot at the default is ≈ 0.02 s. |

Like `submip`, it has **no objective key of its own**: FJ's objective comes from the same
`fp.forceNullObjectiveInitialLP` / `fp.forceSumVarsObjectiveInitialLP` /
`fp.forceSumVarsObjectiveInitialLPMaxSense` / `fp.reverseObjectiveFunction` chain, with the same
precedence. **But in FJ the objective has no effect before the first feasible point**, so with
`fj.improve=0` the chain changes nothing in the search: under `kp.heuristic=fj`, KP⁻ and KP⁺ differ
only through the kernel-building LP (`kp.*` keys).

Things that bite:

- **`# iterations` in the `.sol` file means FJ MOVES** (jumps) for an `fj` run, summed over all
  invocations. There is no budget shared across buckets; each invocation gets the driver's time limit.
- **`projection integrality gap` is a constraint violation, not a distance to integrality**, and
  `real integrality gap` is 0 on FJ's integral closest point. Neither is meaningful for `fj` runs, and
  `closest dist` values cannot be compared across heuristics.
- FJ cannot prove infeasibility: `progressed=false` only for an empty model or Ctrl-C.
- Presolve follows `mipPresolve` exactly as FP does; under Gurobi it reduces nothing and FJ works on
  the original model.

## `fp.*` — Feasibility Pump

Read in `FeasibilityPump::readConfig` (`src/feaspump.cpp:229`).

### Core

| Key | Default | Meaning |
| --- | --- | --- |
| `fp.frac2int` | `propround` | Rounder: `propround` (round-one-then-propagate) or `std` (independent threshold rounding). |
| `fp.ranker` | `FRAC` | Order in which `propround` rounds: `FRAC` (least fractional first, binaries before general integers), `LR`, `RND`. |
| `fp.alpha` | `0.0` | Initial weight of the original objective vs. the distance. `0.0` = pure distance (classical FP). |
| `fp.alphaFactor` | `0.9` | Per-iteration decay of alpha; snaps to 0 below `1e-4`. |
| `fp.integralityEps` | `1e-6` | Integrality tolerance. Overwritten at startup by the solver's own tolerance (`src/main.cpp:153`). |
| `fp.filterConstraints` | `1` | Drop numerically nasty rows from the propagator (all-continuous with coefficient dynamism > 10, or any row with dynamism > 1000). |
| `fp.randomizedRounding` | `1` | Randomise the rounding threshold instead of using 0.5. |

### Budgets and stopping

| Key | Default | Meaning |
| --- | --- | --- |
| `fp.iterLimit` | `100` | **Global** iteration budget. Under KP it is decremented across buckets, not reset — see the budget carry-over section of the main skill. |
| `fp.stage1IterLimit` | `50` | Stage-1 cap; also decremented across KP buckets. |
| `fp.stage2IterLimit` | `50` | Stage-2 cap; likewise. |
| `fp.stage1NoImprIterLimit` | `70` | Abort stage 1 after this many iterations without sufficient improvement. |
| `fp.stage2NoImprIterLimit` | `600` | Same for stage 2. |
| `fp.imprThreshold` | `0.9` | "Sufficient improvement" means new distance < `imprThreshold ×` best, so `0.9` ⇒ 10%. |
| `fp.doStage3` | `0` | Enable the stage-3 sub-MIP. Off in all paper configs. |
| `fp.lpIterMult` | `-1.0` | If > 0, caps simplex iterations per LP at `lpIterMult ×` root LP iterations (floor 10). Disabled by default. |

### Initial-LP objective (mirrors the `kp.*` kernel-objective block)

| Key | Default | Meaning |
| --- | --- | --- |
| `fp.forceNullObjectiveInitialLP` | `0` | Objective ≡ 0 for the initial LP. |
| `fp.forceSumVarsObjectiveInitialLP` | `0` | Objective = Σ binaries for the initial LP. |
| `fp.forceSumVarsObjectiveInitialLPMaxSense` | `0` | Modifier: MAX instead of MIN. |
| `fp.reverseObjectiveFunction` | `0` | Flip the resulting sense. |

### LP method

`fp.firstOptMethod` / `fp.reOptMethod` ∈ {`default`→`S`(simplex), `primal`→`P`, `dual`→`D`,
`barrier`→`B`}; an unknown value throws. Note KP's kernel-building LP always uses **dual**
simplex regardless of these (hardcoded, `src/kernelpump.cpp:264`), because barrier often returns
an optimal value without a usable primal solution.

### Experimental (not used by any paper config)

Present in the header and `readConfig`, but off in every config under `settings/all` that the
article uses. Confirm reachability before investing time in these branches:

`numIntegersObj`, `numFracsObj` (>1 ⇒ multiple reference vectors), `aggregateInts`,
`fracScaleFactor`, `intScaleFactor`, `harmonicWeights`, `exponDecayWeights`,
`lessViolatedIntegers`, `lessDistanceIntegers`, `bestObjIntegers`, `expObj`, `logisObj`,
`analcenterFP`, `walksatPerturbe`, `randomizeLP`, `penaltyObj`, `newScaleC`, `newScaleDelta`,
`avgFlips`, and the stage-3 family (`normalMIPStage3`, `newStage3`, `rensStage3`,
`rensClosestDistStage3`, `multirensStage3`, `stage3*`). Also `pdlpTol`,
`pdlpTolDecreaseFactor`, `pdlpWarmStart` — PDLP backend only, which is not production-ready.

## Config number → article name

From `README.md`, cross-checked against the config files.

| Config | Article | `method` | Kernel objective | FP initial-LP objective |
| --- | --- | --- | --- | --- |
| `config1` | FP\* | feaspump | — | original |
| `config3` | FP⁻ | feaspump | — | MIN Σx |
| `config20` | FP⁺ | feaspump | — | MAX Σx |
| `config16` | KP\* | kernelpump | original | original |
| `config17` | KP⁻ | kernelpump | MIN Σx | MIN Σx |
| `config21` | KP⁺ | kernelpump | MAX Σx | MAX Σx |
| `config23` | KP⁺ᐟ⁻ | kernelpump | MAX Σx | MIN Σx |
| `config24` | KP⁰ | kernelpump | null | null |
| `config19` | CPLEX_std | solver | — | — |
| `config18` | CPLEX_feas | solver (`mipFeasEmphasis=1`) | — | — |

So the superscript decodes as the objective driving kernel construction / the initial LP:
`*` = the instance's own objective, `⁻` = minimise Σ binaries, `⁺` = maximise Σ binaries,
`⁺ᐟ⁻` = maximise for the kernel but minimise inside the FP, `⁰` = null.

All KP configs above additionally share: `sortByFractionalPart=1`,
`tryEnforceFeasibilityInitialKernel=1`, `buildBucketsByRelaxationLayers=1`, `numBucketLayers=10`,
`maxBucketSize=10`, `forceBucketVarsIntoKernel=1`, `resetFPBasisAtNewPump=0`,
`buildBucketsConsideringVariableDependency=0`.

All FP and KP configs share: `fp.frac2int=propround`, `fp.alpha=0.0`, `fp.iterLimit=12000`,
`fp.stage1NoImprIterLimit=40`, `fp.stage2NoImprIterLimit=40`, `fp.imprThreshold=0.9`,
`fp.doStage3=0`, `fp.numFracsObj=1`, `fp.firstOptMethod=default`, `fp.reOptMethod=default`,
`timeLimit=3600`, `mipPresolve=1`.

### Not in the article: other inner heuristics

None of these is in `settings/settings_list.txt`, so the paper's reproduction script never runs them.

| Config | Name | Base | Change |
| --- | --- | --- | --- |
| `config26` | KP\*+submip | config16 | `kp.heuristic=submip` |
| `config27` | KP⁻+submip | config17 | `kp.heuristic=submip` |
| `config28` | KP⁺+submip | config21 | `kp.heuristic=submip` |
| `config29` | FJ | config1 | `method=fj`, first solution |
| `config30` | FJ-imp | config29 | `fj.improve=1` |
| `config31` | KP\*+FJ | config16 | `kp.heuristic=fj` |
| `config32` | KP⁻+FJ | config17 | `kp.heuristic=fj` |
| `config33` | KP⁺+FJ | config21 | `kp.heuristic=fj` |
| `config34` | FJ-restart | config29 | `fj.timeSlices=N` per instance and seed — **must be passed inline**; the file's `0` is refused. `script_run_experiments.sh` derives N from the config31 `.sol` (`--time-slices-from`). |
| `config35` | KP\*+FJ-imp | config31 | `fj.improve=1` |
| `config36` | KP⁻+FJ-imp | config32 | `fj.improve=1` |
| `config37` | KP⁺+FJ-imp | config33 | `fj.improve=1` |
| `config38` | KP\*+FJ-cold | config31 | `kp.resetFPBasisAtNewPump=1`: no warm start, each bucket starts FJ from the default point |
| `config39` | KP⁻+FJ-cold | config32 | `kp.resetFPBasisAtNewPump=1` |
| `config40` | KP⁺+FJ-cold | config33 | `kp.resetFPBasisAtNewPump=1` |

The FJ configs (29–40) are specified in `docs/spec-fj-heuristic.md` §4.4; the comparisons they
serve are in §5.1.

`TESTSET.md` documents the remaining numbered configs (config2, 4–15, 22, 25), which cover
intermediate variants and the multiple-reference-vector experiments. `config25` is `config16`
with the objective reversed. Note `settings/all/config12cfg` is missing its `.` — it will not
match a `*.cfg` glob.
