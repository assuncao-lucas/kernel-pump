#!/usr/bin/env python3
"""
Pairwise Wilcoxon signed-rank tests with Holm correction, on time to first feasible solution or on
the primal gap (docs/spec-fj-heuristic.md section 5.5). The companion of McNemar_test.py, which
tests success; this tests time and quality on the instances both methods solved.

Reads the .sol files of a solutions folder directly:

    python3 results/src/wilcoxon_test.py solutions/<run> --configs config31 config34 config29 --metric time
    python3 results/src/wilcoxon_test.py solutions/<run> --configs config29 config30 --metric gap

  - one observation per (instance, seed), as in the McNemar tests (each seed counted separately);
  - each pair is tested only on the observations BOTH configs solved, and that count is reported,
    so a method that solves only easy instances cannot look better (section 5.2);
  - time: `total time (s)`. gap: |z - z*| / max(|z|, |z*|), 0 if both are 0, with z the
    `reopt value` and z* the objective in results/bestKnownBounds.csv (a trailing '*' is ignored;
    instances with no numeric z* are dropped from gap tests);
  - Holm's step-down correction over all pairs tested in one call, at --alpha (default 0.05);
  - zero differences are discarded (scipy's zero_method='wilcox'); the exact distribution is used
    for small samples without ties, the normal approximation otherwise (scipy's 'auto').

Requires numpy and scipy.
"""

import argparse
import csv
import glob
import itertools
import os
import re
import sys

import numpy as np
from scipy.stats import wilcoxon


def read_sol(path):
    rec = {}
    with open(path) as f:
        lines = f.read().splitlines()
    if not lines:
        return None
    rec["solved"] = lines[0].strip() == "STATUS: FOUND INTEGER FEASIBLE"
    for line in lines[1:]:
        if ":" in line:
            k, v = line.split(":", 1)
            try:
                rec[k.strip()] = float(v)
            except ValueError:
                pass
    return rec


def load_runs(folder, config):
    """{(instance, seed): record} for every s_<config>_<instance>_<seed>.sol in folder."""
    pat = re.compile(r"^s_" + re.escape(config) + r"_(.+)_(\d+)\.sol$")
    runs = {}
    for path in glob.glob(os.path.join(folder, "s_" + glob.escape(config) + "_*.sol")):
        m = pat.match(os.path.basename(path))
        if not m:
            continue
        rec = read_sol(path)
        if rec is not None:
            runs[(m.group(1), int(m.group(2)))] = rec
    return runs


def load_bounds(path):
    """{instance: best known objective}; instance keyed by file name without .mps(.gz)."""
    bounds = {}
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    for row in rows[1:]:
        if len(row) < 12:
            continue
        name = re.sub(r"\.mps(\.gz)?$", "", row[11].strip()) or row[0].strip()
        try:
            bounds[name] = float(row[10].strip().rstrip("*"))
        except ValueError:
            continue
    return bounds


def primal_gap(z, zstar):
    if z == 0.0 and zstar == 0.0:
        return 0.0
    return abs(z - zstar) / max(abs(z), abs(zstar))


def holm(pvalues):
    """Holm step-down adjusted p-values, in the input order."""
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: pvalues[i])
    adjusted = [0.0] * m
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (m - rank) * pvalues[i]))
        adjusted[i] = running
    return adjusted


def metric_value(rec, instance, metric, bounds):
    if metric == "time":
        return rec.get("total time (s)")
    z = rec.get("reopt value")
    zstar = bounds.get(instance)
    if z is None or zstar is None:
        return None
    return primal_gap(z, zstar)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("solutions", help="folder holding s_<config>_<instance>_<seed>.sol files")
    ap.add_argument("--configs", nargs="+", required=True, help="run names to compare pairwise (>= 2)")
    ap.add_argument("--metric", choices=["time", "gap"], required=True)
    ap.add_argument("--bounds", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bestKnownBounds.csv"))
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--out", help="also write the table as CSV to this file")
    args = ap.parse_args()

    if len(args.configs) < 2:
        ap.error("--configs needs at least two run names")
    bounds = load_bounds(args.bounds) if args.metric == "gap" else {}
    runs = {c: load_runs(args.solutions, c) for c in args.configs}
    for c, r in runs.items():
        if not r:
            print(f"warning: no .sol files for {c} in {args.solutions}", file=sys.stderr)

    rows = []
    for a, b in itertools.combinations(args.configs, 2):
        keys = sorted(k for k in set(runs[a]) & set(runs[b]) if runs[a][k]["solved"] and runs[b][k]["solved"])
        xa, xb = [], []
        for k in keys:
            va = metric_value(runs[a][k], k[0], args.metric, bounds)
            vb = metric_value(runs[b][k], k[0], args.metric, bounds)
            if va is not None and vb is not None:
                xa.append(va)
                xb.append(vb)
        xa, xb = np.array(xa), np.array(xb)
        d = xa - xb
        row = {
            "A": a, "B": b, "n_both_solved": len(xa), "n_nonzero_diff": int(np.count_nonzero(d)),
            "median_A": float(np.median(xa)) if len(xa) else float("nan"),
            "median_B": float(np.median(xb)) if len(xb) else float("nan"),
            "median_diff_A_minus_B": float(np.median(d)) if len(d) else float("nan"),
            "A_lower": int(np.sum(d < 0)), "B_lower": int(np.sum(d > 0)),
            "statistic": float("nan"), "p": float("nan"),
        }
        if row["n_nonzero_diff"] > 0:
            res = wilcoxon(xa, xb, zero_method="wilcox", alternative="two-sided")
            row["statistic"], row["p"] = float(res.statistic), float(res.pvalue)
        rows.append(row)

    tested = [i for i, r in enumerate(rows) if not np.isnan(r["p"])]
    adj = holm([rows[i]["p"] for i in tested])
    for r in rows:
        r["p_holm"] = float("nan")
        r["significant"] = False
    for i, p in zip(tested, adj):
        rows[i]["p_holm"] = p
        rows[i]["significant"] = p < args.alpha

    cols = ["A", "B", "n_both_solved", "n_nonzero_diff", "median_A", "median_B", "median_diff_A_minus_B",
            "A_lower", "B_lower", "statistic", "p", "p_holm", "significant"]
    print(f"Wilcoxon signed-rank, metric={args.metric}, Holm over {len(tested)} pair(s), alpha={args.alpha}")
    print(" | ".join(cols))
    for r in rows:
        print(" | ".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]) for c in cols))
    if args.out:
        with open(args.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            w.writerows({c: r[c] for c in cols} for r in rows)


if __name__ == "__main__":
    main()
