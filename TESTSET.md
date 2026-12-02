R-STOP-DP/r-stop-dp-r50_4.lp * outlier
R-STOP-DP/r-stop-dp-rc100_1.lp * outlier
collection/mining.mps * outlier
collection/2club200v15p5scn.mps
collection/8div-n59k10.mps
collection/academictimetablebig.mps
collection/neos-4332801-seret.mps
collection/ivu06.mps
benchmark/radiationm40-10-02.mps
benchmark/radiationm18-12-05.mps
benchmark/neos-3656078-kumeu.mps
benchmark/s100.mps
benchmark/s250r10.mps
benchmark/physiciansched6-2.mps
benchmark/neos-5049753-cuanza.mps
benchmark/mushroom-best.mps

configs:
config1: classical FP
config2: classical FP + more randomness in rounding
config3: classical FP with objective min sum x.
config4: classical KP (try enforce LP feas initial kernel and init each bucket with less fractional solution from previous buckets)
config5: classical KP with objective min sum x. 
config6: config4 without enforcing LP feasibility at first kernel
config7: config5 without enforcing LP feasibility at first kernel

config8: config1 + 3 multiple vector.
config9: config3 + 3 multiple vector.
config10: config4 + 3 multiple vector.
config11: config5 + 3 multiple vector.
config12: config6 + 3 multiple vector.
config13: config7 + 3 multiple vector.

config14: OFP 2.0 + 3 multiple vectors.
config15: kernel pump with OFP 2.0 + 3 multiple vector.

config16: config4 with sortByFractionalPart = 1
config17: config5 with sortByFractionalPart = 1

config18: cplex with emphasis in feasibility
config19: cplex without emphasis in feasibility

config20: classical FP with objective MAX sum x.
config21: config17 with objective MAX sum x.

config22: config5 with objective MAX sum x (sortByFractionalPart = 0).

config23: config17 with objective MAX sum x for the kernel generation, BUT min sum x in the objectives of the FPs

config24: config17 with Null objective in KP and FP.

config25: config16 with reversed objective function KP and FP.

Feasibility Jump (`fj`, docs/spec-fj-heuristic.md section 4.4). Not in settings_list.txt.

config29: FJ. config1 with method=fj: Feasibility Jump standalone, stopping at the first feasible point.
config30: FJ-imp. config29 with fj.improve=1 (keeps improving the objective after the first feasible point).
config31: KP*+FJ. config16 with kp.heuristic=fj.
config32: KP-+FJ. config17 with kp.heuristic=fj.
config33: KP++FJ. config21 with kp.heuristic=fj.
config34: FJ-restart, the RQ3 control. config29 with fj.timeSlices=N, N = FJ calls made by config31 on the same instance and seed; N must be passed inline (script_run_experiments.sh does it), the file's 0 is refused.
config35: KP*+FJ-imp. config31 with fj.improve=1.
config36: KP-+FJ-imp. config32 with fj.improve=1.
config37: KP++FJ-imp. config33 with fj.improve=1.
config38: KP*+FJ-cold. config31 with kp.resetFPBasisAtNewPump=1: no warm start between buckets, every FJ call starts from the default point.
config39: KP-+FJ-cold. config32 with kp.resetFPBasisAtNewPump=1.
config40: KP++FJ-cold. config33 with kp.resetFPBasisAtNewPump=1.
