# FJ pilot (E1) notes

- 2026-11-23 22:25: first launch discarded after 55 runs. `FeasibilityJumpHeuristic::buildProblem` read rows one
  at a time (`CPXgetrows` per row, O(m*nnz)), up to 55 min per R-STOP-DP run before FJ moved. Fixed with a
  bulk read; relaunched 22:33 with the fixed binary (sha256 1e662049b4c70e7a...). See spec section 6.5.
- 2026-11-24 00:40: some config31 runs end 6-23 s past 300 s (e.g. r-stop-dp C100_4_v2_d0.25_b5: 322.7 s).
  Not FJ: KP's own kernel/bucket construction takes 274-298 s of the 300 s on these instances, and the
  per-bucket heuristic init/presolve is not charged to the bucket budgets. Pre-existing KP behaviour, shared
  by config16/38 (the 3600 s KP* baseline on that instance also ended at 3612 s). Left as is: changing it
  would change the published method.
- 2026-11-24 03:41: pilot DONE. 1441/1441 runs wrote a .sol; no ERROR, no non-zero exit, none over 330 s.

## Results (300 s, seed 1; this machine, all five configs re-run here)

Solved:

| Config | MIPLIB (233) | R-STOP-DP (48) | TTP-PV (36) |
| --- | --- | --- | --- |
| config16 KP*        | 188 | 24 | not run |
| config29 FJ         | 154 | 41 | 0 |
| config31 KP*+FJ     | 152 | 36 | not run |
| config34 FJ-restart | 154 | 41 | not run |
| config38 KP*+FJ-cold| 154 | 38 | not run |

Exact McNemar + Holm (5 configs, 10 pairs per set) on success; Wilcoxon + Holm (results/src/wilcoxon_test.py) on
time over the instances both solved:

- RQ1 MIPLIB: KP* beats every FJ variant on success (e.g. 50 vs 16 only-solved against FJ, p_holm 3e-4).
  FJ is faster where both solve (median 0.25 s vs 0.49 s, p_holm 7e-7).
- RQ1 R-STOP-DP: FJ beats KP* (17 vs 0, p_holm 2e-4) and is faster on all 24 shared (0.9 s vs 59 s).
  KP*+FJ variants also beat KP* there (13-14 vs 0-1, p_holm <= 0.013).
- RQ3: FJ-restart solves exactly FJ's instances on both sets (FJ solves within its first slice, so slicing
  changes nothing). KP*+FJ vs FJ: no significant success difference (MIPLIB 10 vs 12, R-STOP-DP 1 vs 6), and
  KP*+FJ is significantly slower (p_holm <= 5e-9). Reading per spec 5.3: KP*+FJ <= FJ at 300 s.
- Warm start (31 vs 38): no significant success difference (MIPLIB 3 vs 5, R-STOP-DP 1 vs 3); cold is faster
  on R-STOP-DP (26 of 35 shared, p 2e-4). app1-1 was an extreme case, not the rule.
- Decomposition signal worth following: 5 MIPLIB instances FJ fails are solved by both KP*+FJ variants within
  the initial kernel or bucket 1 (sing326, sing44, supportcase26, nu25-pr12, s250r10): pinning the LP-zero
  binaries to 0 turns them into problems FJ solves in 0.005-16 s. ic97_potential, ns1208400 and s100 are solved
  by one KP*+FJ variant and by neither FJ nor KP*.
- TTP-PV: FJ solves none at 300 s; neither did any baseline at 300 s in the earlier runs (KP* needs ~600 s+).

## Add-on: config30 (FJ-imp, RQ2), 60 s, seed 1 — run_imp60.py, output in imp60/

Run 03:42-04:07 on the 195 MIPLIB + R-STOP-DP instances config29 solved; 188 solved (the other 7 needed more
than 60 s to reach a first feasible point), no errors.

- MIPLIB, primal gap vs results/bestKnownBounds.csv (wilcoxon_test.py, Holm over 3 pairs):
  FJ 0.73 -> FJ-imp 0.15 median gap (better on 111 of 113 differing, p_holm 1e-18). FJ-imp (60 s) also beats
  KP* (300 s, first solution): 0.16 vs 0.41, better on 81 vs 44, p_holm 2e-4. FJ first-solution is worse than
  KP* (0.72 vs 0.42, p_holm 7e-12).
- R-STOP-DP has no entries in bestKnownBounds.csv, so gap is measured against the best value any of the three
  found (relative only, no test run): FJ-imp is better than FJ on 39 of 41 (median 0.000 vs 0.941); FJ-imp vs
  KP* is 12-12 on the 24 shared, median 0.006 vs 0.120.
- So improvement mode costs nothing in success here (run only where FJ already succeeds) and fixes FJ's
  poor first-solution quality. Caveat: config30 had 60 s, the others stop at the first solution.

## Add-on: KP- / KP+ with FJ, warm and cold (run_kpvariants.py, progress_kpvariants.log)

Started 2026-11-24 09:43 (after a reboot; same frozen binary 1e662049b4c70e7a, same protocol: 300 s, seed 1,
MIPLIB + R-STOP-DP, 8 pinned P-cores). Configs in queue order: config32 KP-+FJ, config39 KP-+FJ-cold (new),
config33 KP++FJ, config40 KP++FJ-cold (new), then the baselines config17 KP- and config21 KP+ re-run here.

Batch DONE 2026-11-24 14:51: 1686/1686 runs, no ERROR, no non-zero exit.

### Results, all ten configs (300 s, seed 1, solved)

| Config | MIPLIB (233) | R-STOP-DP (48) |
| --- | --- | --- |
| config29 FJ | 154 | 41 |
| config16 KP* / config17 KP- / config21 KP+ (FP inside) | 188 / 188 / 190 | 24 / 48 / 41 |
| config31 / config38 KP*+FJ warm / cold | 152 / 154 | 36 / 38 |
| config32 / config39 KP-+FJ warm / cold | 152 / 153 | 46 / 46 |
| config33 / config40 KP++FJ warm / cold | 152 / 152 | 38 / 39 |

Exact McNemar, Holm over 15 pairs per set:
- MIPLIB: every KP+FJ variant loses to the same KP with FP (e.g. KP- 48 vs 12, p_holm 4e-5); none differs from FJ
  alone, and warm vs cold never differs.
- R-STOP-DP: KP*+FJ beats KP* (13-14 vs 0-1, p_holm <= 0.026) because KP* is weak there at 300 s; KP-+FJ and KP++FJ
  do not differ from their FP versions (FP 2-3 ahead); KP-+FJ beats FJ 5 vs 0 (p 0.06, p_holm 0.81, not significant).
- So FJ never beats FP as KP's inner heuristic in this pilot; the warm start never matters for success.
- MIPLIB instances solved only by a KP+FJ variant (not FJ alone, not KP*/KP-/KP+ with FP at 300 s):
  s100 (3 variants), cryptanalysiskb128n5obj16 (KP-+FJ only; CPLEX_feas failed it even at 3600 s in the old runs),
  fhnw-binpack4-48 (KP++FJ only). ic97_potential is solved by KP+ with FP (0.1 s).

## Add-on: FP* baseline (config1), all three sets (run_fpstar.py, progress_fpstar.log)

Started 2026-11-24 15:41, same frozen binary and protocol (300 s, seed 1, 8 pinned P-cores), MIPLIB +
R-STOP-DP + TTP-PV (317 runs), to compare FJ standalone (config29) with FP standalone under the same budget.

FP* batch DONE 2026-11-24 17:01: 317/317 runs, no ERROR, no non-zero exit, none over 330 s.

### FP* (config1) vs FJ (config29), 300 s, seed 1

| Set | FP* | FJ | only FP* / only FJ | McNemar p |
| --- | --- | --- | --- | --- |
| MIPLIB (233) | 188 (80.7%) | 154 (66.1%) | 51 / 17 | 4e-5 |
| R-STOP-DP (48) | 1 (2.1%) | 41 (85.4%) | 0 / 40 | 2e-12 |
| TTP-PV (36) | 0 | 0 | 0 / 0 | 1 |

- MIPLIB, on the 137 both solved: FJ faster on 110 (median 0.24 s vs 0.44 s, Wilcoxon p 2e-7); FP* better primal gap
  on 105 vs 27 (median 0.32 vs 0.70, p 4e-13).
- FP* = KP* = 188 on MIPLIB at 300 s on this machine (the old 3600 s FP* runs cut at 300 s gave 183).
- R-STOP-DP: FP* solves one instance, in 160 s; FJ solves it in 0.24 s.
