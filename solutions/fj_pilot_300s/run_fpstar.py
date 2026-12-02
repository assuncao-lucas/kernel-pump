#!/usr/bin/env python3
"""
E1 pilot add-on: FP* (config1) re-run as a baseline at the pilot's limit, on all three test sets, so FJ
standalone (config29) can be compared with FP standalone under the same budget and on the same machine.

Same protocol as run_pilot.py (whose helpers it reuses): the pilot's frozen kp, seed 1, timeLimit=300,
8 slots pinned to the physical P-cores, resumable, .sol files into miplib/, r-stop-dp/ and ttp-pv/.
Longest-expected first. Progress: progress_fpstar.log.
"""
import os, queue, threading, time
import run_pilot as rp

CONFIG = "config1"
LOG = os.path.join(rp.OUT, "progress_fpstar.log")

def log(msg):
    with rp.lock, open(LOG, "a") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S ") + msg + "\n")
rp.log = log  # run_kp() logs through the module-level name

def main():
    q = queue.Queue()
    jobs = [(s, i) for s in ["miplib", "r-stop-dp", "ttp-pv"] for i in rp.instances(s)]
    jobs.sort(key=lambda j: -rp.expected(j[0], j[1]))
    for s, i in jobs:
        q.put((s, i))
    log(f"START {len(jobs)} jobs ({CONFIG}) on cpus {rp.CPUS}, timeLimit={rp.TL}, seed={rp.SEED}, kp={rp.KP}")

    def worker(cpu):
        while True:
            try:
                s, i = q.get_nowait()
            except queue.Empty:
                return
            try:
                rp.run_kp(cpu, s, CONFIG, i)
            except Exception as e:
                log(f"ERROR cpu{cpu} {CONFIG} {s} {i}: {e!r}")
    ts = [threading.Thread(target=worker, args=(c,)) for c in rp.CPUS]
    for t in ts: t.start()
    for t in ts: t.join()
    log("DONE")

if __name__ == "__main__":
    main()
