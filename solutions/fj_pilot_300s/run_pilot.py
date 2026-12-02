#!/usr/bin/env python3
"""
E1 pilot for the FJ heuristic (docs/spec-fj-heuristic.md section 5.4), reduced to fit an 11 h budget.

Runs a frozen copy of kp, seed 1, timeLimit=300, on 8 slots, each pinned to one physical P-core of the
i9-13950HX (logical CPUs 0,2,...,14; their hyperthread siblings and the E-cores stay idle).

Jobs are pulled from one queue in priority order, so a run cut short loses the least important part:
  1. config29 (FJ)              MIPLIB, R-STOP-DP, TTP-PV
  2. config31 -> config34       MIPLIB, R-STOP-DP (34 needs N from 31 on the same instance and seed,
                                 so the pair is one job)
  3. config38 (KP*+FJ-cold)     MIPLIB, R-STOP-DP
  4. config16 (KP*, baseline)   MIPLIB, R-STOP-DP
Within a group, instances go longest-expected first (KP* seed-1 time from miplib/r-stop-dp_5seeds_bugfix,
capped at 300 s) to shorten the tail.

config34's fj.timeSlices=N follows script_run_experiments.sh's time_slices_for() exactly.
Resumable: a job whose .sol files already exist is skipped. Progress: progress.log; kp output: logs/.
"""
import glob, os, re, subprocess, sys, threading, time, queue

ROOT = "/home/lucas/Documents/Research/kernel-pump"
OUT = os.path.join(ROOT, "solutions", "fj_pilot_300s")
KP = os.path.join(OUT, "kp")                      # frozen copy of build/kp
CFG = os.path.join(ROOT, "settings", "all")
INST = "/home/lucas/Downloads/instances"
SETS = {"miplib": "benchmark", "r-stop-dp": "R-STOP-DP", "ttp-pv": "traveling-tour-problem"}
CPUS = [0, 2, 4, 6, 8, 10, 12, 14]
TL, SEED = 300, 1

lock = threading.Lock()
def log(msg):
    with lock, open(os.path.join(OUT, "progress.log"), "a") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")

def instances(s):
    return [l.strip() for l in open(os.path.join(ROOT, "instances", s + ".txt")) if l.strip()]

def expected(s, inst):
    p = os.path.join(ROOT, "solutions", f"{s}_5seeds_bugfix", f"s_config16_{inst[:-4]}_1.sol")
    try:
        L = open(p).read().splitlines()
        t = float([l for l in L if l.startswith("total time")][0].split(":")[1])
        return min(t, TL) if L[0].strip() == "STATUS: FOUND INTEGER FEASIBLE" else TL
    except Exception:
        return TL

def sol(s, cfg, inst):
    return os.path.join(OUT, s, f"s_{cfg}_{inst[:-4]}_{SEED}.sol")

def time_slices_for(path):
    txt = open(path).read()
    last = re.search(r"^last bucket visited: *(-?\d+)", txt, re.M)
    first = re.search(r"^first bucket to iter pump: *(-?\d+)", txt, re.M)
    if not (last and first):
        return None
    last, first = int(last.group(1)), int(first.group(1))
    return 1 if (first < 0 or last < first) else last + 1 - first

def run_kp(cpu, s, cfg, inst, extra=()):
    if os.path.exists(sol(s, cfg, inst)):
        return True
    cmd = ["taskset", "-c", str(cpu), KP, os.path.join(INST, SETS[s], inst), "--config",
           os.path.join(CFG, cfg + ".cfg"), f"seed={SEED}", f"solutionFolder={os.path.join(OUT, s)}",
           f"timeLimit={TL}", *extra]
    t0 = time.time()
    with open(os.path.join(OUT, "logs", f"{s}_{cfg}_{inst[:-4]}.log"), "w") as lf:
        rc = subprocess.call(cmd, cwd=os.path.join(ROOT, "build"), stdout=lf, stderr=subprocess.STDOUT)
    ok = os.path.exists(sol(s, cfg, inst))
    status = "?"
    if ok:
        status = "SOLVED" if open(sol(s, cfg, inst)).readline().strip() == "STATUS: FOUND INTEGER FEASIBLE" else "failed"
    log(f"cpu{cpu:<2} {s:9s} {cfg:8s} {inst:45s} rc={rc} {status:6s} {time.time() - t0:7.1f}s {' '.join(extra)}")
    return ok

def job(cpu, j):
    group, s, inst = j
    if group == 2:
        if run_kp(cpu, s, "config31", inst):
            n = time_slices_for(sol(s, "config31", inst))
            if n is None:
                log(f"ERROR {s} {inst}: config31 .sol unreadable, config34 skipped")
            else:
                run_kp(cpu, s, "config34", inst, (f"fj.timeSlices={n}",))
        else:
            log(f"ERROR {s} {inst}: config31 wrote no .sol, config34 skipped")
    else:
        run_kp(cpu, s, {1: "config29", 3: "config38", 4: "config16"}[group], inst)

def main():
    os.makedirs(os.path.join(OUT, "logs"), exist_ok=True)
    for s in SETS:
        os.makedirs(os.path.join(OUT, s), exist_ok=True)
    plan = [(1, ["miplib", "r-stop-dp", "ttp-pv"]), (2, ["miplib", "r-stop-dp"]),
            (3, ["miplib", "r-stop-dp"]), (4, ["miplib", "r-stop-dp"])]
    q = queue.Queue()
    total = 0
    for g, sets in plan:
        jobs = [(g, s, i) for s in sets for i in instances(s)]
        jobs.sort(key=lambda j: -expected(j[1], j[2]))
        for j in jobs:
            q.put(j); total += 1
    log(f"START {total} jobs on cpus {CPUS}, timeLimit={TL}, seed={SEED}, kp={KP}")

    def worker(cpu):
        while True:
            try:
                j = q.get_nowait()
            except queue.Empty:
                return
            try:
                job(cpu, j)
            except Exception as e:
                log(f"ERROR cpu{cpu} {j}: {e!r}")
    ts = [threading.Thread(target=worker, args=(c,)) for c in CPUS]
    for t in ts: t.start()
    for t in ts: t.join()
    log("DONE")

if __name__ == "__main__":
    main()
