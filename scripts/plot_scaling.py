#!/usr/bin/env python3
"""Plot the strong-scaling results written by scripts/scaling.sh.
Usage: python3 scripts/plot_scaling.py [results_dir] [sequence for the breakdown panels]"""
import csv, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = sys.argv[1] if len(sys.argv) > 1 else "scaling_results"
FOCUS = sys.argv[2] if len(sys.argv) > 2 else "O95229"
KEYS = ["total", "init", "run", "export", "compute_sum", "wait_sum"]

best = {}  # (seq, pin, threads) -> fastest of the repetitions
for r in csv.DictReader(open(f"{D}/scaling.csv")):
    k = (r["seq"], int(r["pin"]), int(r["threads"]))
    v = {x: float(r[x]) for x in KEYS}
    if k not in best or v["total"] < best[k]["total"]:
        best[k] = v
seqs = sorted({k[0] for k in best}, key=lambda s: best[(s, 1, 1)]["total"])
threads = sorted({k[2] for k in best})

fig, ax = plt.subplots(1, 3, figsize=(17, 5))

# (a) speedup, threads pinned one per physical core first
ax[0].plot(threads, threads, "--", color="gray", label="ideal")
for s in seqs:
    ax[0].plot(threads, [best[(s, 1, 1)]["total"] / best[(s, 1, t)]["total"] for t in threads], "o-", label=s)
ax[0].axvline(12, color="gray", lw=0.8, ls=":")
ax[0].text(12.3, 1, "12 physical cores\n(SMT beyond)", fontsize=8, color="gray")
ax[0].set(xlabel="threads", ylabel="speedup vs 1 thread", title="(a) Strong scaling (LD, lambda=2)")
ax[0].set_xticks(threads); ax[0].legend(); ax[0].grid(alpha=0.3)

# (b) where the core-seconds go: threads x wall time, split into its parts
b1 = best[(FOCUS, 1, 1)]
parts = {"useful work (1-thread compute time)": [], "slower compute (frequency / SMT / cache)": [],
         "waiting at the barrier": [], "serial sections": []}
for t in threads:
    b = best[(FOCUS, 1, t)]
    budget = t * b["total"]
    serial = (b["total"] - b["run"]) * t
    vals = [b1["compute_sum"], b["compute_sum"] - b1["compute_sum"], b["wait_sum"], serial]
    for name, v in zip(parts, vals):
        parts[name].append(100 * v / budget)
bottom = [0] * len(threads)
xs = range(len(threads))
for name, color in zip(parts, ["#4c72b0", "#dd8452", "#c44e52", "#8c8c8c"]):
    ax[1].bar(xs, parts[name], bottom=bottom, label=name, color=color)
    bottom = [a + b for a, b in zip(bottom, parts[name])]
ax[1].set_xticks(list(xs)); ax[1].set_xticklabels(threads)
ax[1].set(xlabel="threads", ylabel="% of threads x wall time", ylim=(0, 100),
          title=f"(b) Where the core time goes ({FOCUS})")
ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize=8)

# (c) effective parallelism of every anti-diagonal
for t in (12, 24):
    rows = list(csv.DictReader(open(f"{D}/diag_{FOCUS}_p{t}.csv")))
    k = [int(r["k"]) for r in rows]
    par = [float(r["compute_sum"]) / float(r["wall"]) for r in rows]
    w = 9  # moving average, single anti-diagonals are noisy
    sm = [sum(par[max(0, i - w):i + w + 1]) / len(par[max(0, i - w):i + w + 1]) for i in range(len(par))]
    ax[2].plot(k, sm, label=f"{t} threads")
    ax[2].axhline(t, color="gray", lw=0.6, ls="--")
ax[2].set(xlabel="anti-diagonal k = j - i", ylabel="busy threads (compute time / wall time)",
          title=f"(c) Parallelism per anti-diagonal ({FOCUS})")
ax[2].legend(); ax[2].grid(alpha=0.3)

fig.tight_layout()
fig.savefig(f"{D}/scaling.png", dpi=130)
print(f"wrote {D}/scaling.png")
