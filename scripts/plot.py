import csv
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Usage: python3 scripts/plot.py OUT_PREFIX timing.csv [more timing.csv ...]
#   python3 scripts/plot.py results/plots/one_node results/scaling_1node/timing.csv
#   python3 scripts/plot.py results/plots/nodes results/nodes_*/timing.csv
# All CSV files are merged. Runs whose counts did not match the known table are skipped.

STAGES = ["generate_s", "dedup_s", "refine_s", "certify_s", "nonhyperbolic_s"]


def load(paths):
    rows = defaultdict(dict)   # rows[crossings][cores] = fastest run
    for path in paths:
        with open(path) as f:
            for r in csv.DictReader(f):
                if r.get("match", "1") != "1":
                    continue
                n, cores = int(r["max_crossings"]), int(r["cores"])
                run = {k: float(v) for k, v in r.items() if k != "match"}
                if cores not in rows[n] or run["total_s"] < rows[n][cores]["total_s"]:
                    rows[n][cores] = run
    return rows


def scaling_plots(rows, prefix):
    fig1, ax1 = plt.subplots()
    fig2, ax2 = plt.subplots()
    fig3, ax3 = plt.subplots()
    base_label = None
    for n in sorted(rows):
        cores = sorted(rows[n])
        if len(cores) < 2:
            continue
        base = cores[0]
        times = [rows[n][c]["total_s"] for c in cores]
        speedup = [rows[n][base]["total_s"] / t for t in times]
        eff = [s / (c / base) for s, c in zip(speedup, cores)]
        base_label = "T(1) / T(p)" if base == 1 else f"T({base} cores) / T(p)"
        ax1.plot(cores, times, "o-", label=f"up to {n} crossings")
        ax2.plot(cores, speedup, "o-", label=f"up to {n} crossings")
        ax3.plot(cores, eff, "o-", label=f"up to {n} crossings")
        print(f"up to {n} crossings (baseline {base} cores)")
        for c, t, s, e in zip(cores, times, speedup, eff):
            print(f"  cores={c:5d} time={t:10.2f}s speedup={s:7.2f} efficiency={e:5.2f}")
    if base_label is None:
        print("not enough runs to plot")
        return
    lo = min(min(r) for r in rows.values())
    hi = max(max(r) for r in rows.values())
    ax2.plot([lo, hi], [1, hi / lo], "k--", label="ideal")
    ax3.axhline(1.0, color="k", linestyle="--", label="ideal")
    for ax, title in [(ax1, "Execution time"), (ax2, "Speedup"), (ax3, "Efficiency")]:
        ax.set_xscale("log", base=2)
        ax.set_xlabel("cores")
        ax.set_title(title)
        ax.legend()
        ax.grid(True, alpha=0.3)
    ax1.set_yscale("log")
    ax1.set_ylabel("seconds")
    ax2.set_yscale("log", base=2)
    ax2.set_ylabel(base_label)
    ax3.set_ylabel("speedup / (cores / baseline cores)")
    ax3.set_ylim(0, 1.2)
    fig1.savefig(prefix + "_time.png", dpi=150, bbox_inches="tight")
    fig2.savefig(prefix + "_speedup.png", dpi=150, bbox_inches="tight")
    fig3.savefig(prefix + "_efficiency.png", dpi=150, bbox_inches="tight")


def stage_plot(rows, prefix):
    sizes = [n for n in rows if len(rows[n]) >= 2]
    if not sizes:
        return
    n = max(sizes)
    cores = sorted(rows[n])
    fig, ax = plt.subplots()
    bottom = [0] * len(cores)
    for s in STAGES:
        vals = [rows[n][c][s] for c in cores]
        ax.bar([str(c) for c in cores], vals, bottom=bottom, label=s[:-2])
        bottom = [b + v for b, v in zip(bottom, vals)]
    ax.set_xlabel("cores")
    ax.set_ylabel("seconds")
    ax.set_title(f"Time per step, up to {n} crossings")
    ax.legend()
    fig.savefig(prefix + "_stages.png", dpi=150, bbox_inches="tight")


prefix = sys.argv[1]
os.makedirs(os.path.dirname(prefix) or ".", exist_ok=True)
rows = load(sys.argv[2:])
scaling_plots(rows, prefix)
stage_plot(rows, prefix)
print("wrote", prefix + "_*.png")
