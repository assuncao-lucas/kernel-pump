#!/usr/bin/env python3
"""
E1 pilot add-on (RQ2): config30, FJ in improvement mode, 60 s, seed 1, on every MIPLIB and R-STOP-DP
instance that config29 (FJ, first solution) solved in the 300 s pilot (run_pilot.py). Improvement mode
never stops early, so each run takes the full 60 s. Same frozen binary (../kp), the same 8 pinned P-cores
and the same logging as run_pilot.py; output in imp60/.
"""
import glob, os, re, subprocess, sys, threading, time, queue

ROOT = "/home/lucas/Documents/Research/kernel-pump"
PILOT = os.path.join(ROOT, "solutions", "fj_pilot_300s")
OUT = os.path.join(PILOT, "imp60")
KP = os.path.join(PILOT, "kp")                    # the pilot's frozen binary
CFG = os.path.join(ROOT, "settings", "all")
INST = "/home/lucas/Downloads/instances"
SETS = {"miplib": "benchmark", "r-stop-dp": "R-STOP-DP", "ttp-pv": "traveling-tour-problem"}
CPUS = [0, 2, 4, 6, 8, 10, 12, 14]
TL, SEED = 60, 1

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
        run_kp(cpu, s, {1: "config29", 3: "config38", 4: "config16", 5: "config30"}[group], inst)

def main():
    os.makedirs(os.path.join(OUT, "logs"), exist_ok=True)
    for s in SETS:
        os.makedirs(os.path.join(OUT, s), exist_ok=True)
    q = queue.Queue()
    total = 0
    for s in ["miplib", "r-stop-dp"]:
        for i in instances(s):
            p = os.path.join(PILOT, s, f"s_config29_{i[:-4]}_{SEED}.sol")
            if os.path.exists(p) and open(p).readline().strip() == "STATUS: FOUND INTEGER FEASIBLE":
                q.put((5, s, i)); total += 1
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
