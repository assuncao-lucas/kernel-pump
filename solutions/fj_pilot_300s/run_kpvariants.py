#!/usr/bin/env python3
"""
E1 pilot add-on: KP- and KP+ with FJ as the per-bucket heuristic, with and without KP's warm start, plus
the KP-/KP+ baselines re-run at the same limit on this machine.

Same protocol as run_pilot.py (whose helpers it reuses): the pilot's frozen kp, seed 1, timeLimit=300,
MIPLIB + R-STOP-DP, 8 slots pinned to the physical P-cores, resumable, .sol files into the same
miplib/ and r-stop-dp/ folders. Queue in priority order, longest-expected first within a config:
  config32 KP-+FJ, config39 KP-+FJ-cold, config33 KP++FJ, config40 KP++FJ-cold, config17 KP-, config21 KP+
Progress: progress_kpvariants.log.
"""
import os, queue, threading, time
import run_pilot as rp

CONFIGS = ["config32", "config39", "config33", "config40", "config17", "config21"]
LOG = os.path.join(rp.OUT, "progress_kpvariants.log")

def log(msg):
    with rp.lock, open(LOG, "a") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")
rp.log = log  # run_kp() logs through the module-level name

def main():
    q = queue.Queue()
    total = 0
    for cfg in CONFIGS:
        jobs = [(s, i) for s in ["miplib", "r-stop-dp"] for i in rp.instances(s)]
        jobs.sort(key=lambda j: -rp.expected(j[0], j[1]))
        for s, i in jobs:
            q.put((cfg, s, i)); total += 1
    log(f"START {total} jobs on cpus {rp.CPUS}, timeLimit={rp.TL}, seed={rp.SEED}, kp={rp.KP}")

    def worker(cpu):
        while True:
            try:
                cfg, s, i = q.get_nowait()
            except queue.Empty:
                return
            try:
                rp.run_kp(cpu, s, cfg, i)
            except Exception as e:
                log(f"ERROR cpu{cpu} {cfg} {s} {i}: {e!r}")
    ts = [threading.Thread(target=worker, args=(c,)) for c in rp.CPUS]
    for t in ts: t.start()
    for t in ts: t.join()
    log("DONE")

if __name__ == "__main__":
    main()
