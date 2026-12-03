"""Plot v06 figures from results.json (no re-simulation)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


d = json.load(open("results.json"))
profiles = ["A", "B", "C", "F"]
labels = {"A": "A\nelderly, slow", "B": "B\npost-op residual", "C": "C\nmetastatic, fast", "F": "F\nyoung, long-term"}

def by_dim(pk, reg, sched, dim, val):
    combos = d["grid"][pk][f"{reg}_sched{sched}"]["by_combo"]
    if dim == "ici":
        sel = [c for k, c in combos.items() if k.startswith(f"ici{val}_")]
    elif dim == "beta":
        sel = [c for k, c in combos.items() if f"_beta{val}_" in k]
    return sel

def mean(sel, key):
    return float(np.mean([c[key] for c in sel]))

fig, axes = plt.subplots(2, 2, figsize=(12, 9))
fig.suptitle("v06 Sugar drug + PD-1/PD-L1 inhibitor: immune toxicity cancels checkpoint benefit (16,176 sims)", fontsize=12)

# Panel 1: tolerable closure, sugar vs triple, ici 0 vs 0.9, continuous
ax = axes[0, 0]
x = np.arange(len(profiles)); w = 0.2
for i, (reg, e) in enumerate([("sugar", 0.0), ("sugar", 0.9), ("triple", 0.0), ("triple", 0.9)]):
    vals = [mean(by_dim(pk, reg, 2, "ici", e), "tolerable_closure_90d") for pk in profiles]
    ax.bar(x + (i - 1.5) * w, vals, w, label=f"{reg} ICI={e}")
ax.set_xticks(x); ax.set_xticklabels([labels[p] for p in profiles])
ax.set_ylabel("Tolerable closure, day 90")
ax.set_ylim(0, 0.30); ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)
ax.set_title("(a) Tolerable closure: adding ICI does not help (continuous)")

# Panel 2: closure by beta_T, sugar continuous
ax = axes[0, 1]
for pk in profiles:
    vals = [mean(by_dim(pk, "sugar", 2, "beta", b), "closure_90d") for b in [0.3, 0.6, 1.0]]
    ax.plot([0.3, 0.6, 1.0], vals, marker="o", label=labels[pk].replace("\n", " "))
ax.set_xlabel("Sugar effect on T cells, beta_T"); ax.set_ylabel("Closure day 90 (sugar only)")
ax.set_ylim(0, 1.05); ax.legend(fontsize=8); ax.grid(alpha=0.3)
ax.set_title("(b) Higher beta_T, lower closure: sugar kills T cells")

# Panel 3: T-cell toxicity by beta_T (pooled A/B/C/F, sugar cont, all ICI)
ax = axes[1, 0]
tr, ts, act = [], [], []
for b in [0.3, 0.6, 1.0]:
    sel = []
    for pk in profiles:
        sel += by_dim(pk, "sugar", 2, "beta", b)
    tr.append(mean(sel, "T_ratio_mean_90d")); ts.append(mean(sel, "T_suppressed_frac_90d")); act.append(mean(sel, "act_60_90_mean"))
x = np.arange(3); w = 0.25
ax.bar(x - w, tr, w, label="T90/Tc90 (relative T level)")
ax.bar(x, ts, w, label="Fraction with T suppressed >50%")
ax.bar(x + w, act, w, label="T activity a_T (mean, days 60-90)")
ax.set_xticks(x); ax.set_xticklabels(["beta_T=0.3\nlow", "0.6\nmid", "1.0\nhigh"])
ax.set_ylim(0, 1.6); ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)
ax.set_title("(c) Immune toxicity: T cells nearly extinct at beta_T=1.0")

# Panel 4: ICI delta on closure by beta_T (sugar cont), per profile
ax = axes[1, 1]
for pk in profiles:
    deltas = []
    for b in [0.3, 0.6, 1.0]:
        c0 = mean(by_dim(pk, "sugar", 2, "beta", b), "closure_90d")  # not ici-split; recompute below
        sel0 = [c for k, c in d["grid"][pk]["sugar_sched2"]["by_combo"].items()
                if k.startswith("ici0.0_") and f"_beta{b}_" in k]
        sel9 = [c for k, c in d["grid"][pk]["sugar_sched2"]["by_combo"].items()
                if k.startswith("ici0.9_") and f"_beta{b}_" in k]
        deltas.append(mean(sel9, "closure_90d") - mean(sel0, "closure_90d"))
    ax.plot([0.3, 0.6, 1.0], deltas, marker="s", label=labels[pk].replace("\n", " "))
ax.axhline(0, color="k", lw=0.8)
ax.set_xlabel("beta_T"); ax.set_ylabel("Closure gain, ICI 0.9 minus 0")
ax.legend(fontsize=8); ax.grid(alpha=0.3)
ax.set_title("(d) ICI benefit vanishes as beta_T rises")

plt.tight_layout(rect=[0, 0, 1, 0.96])
plt.savefig("fig_v06_immune_tradeoff.png", dpi=150)
print("WROTE fig_v06_immune_tradeoff.png")
# print numbers used
print("panel3 Tratio", [round(v, 2) for v in tr], "Tsupp", [round(v, 2) for v in ts], "act", [round(v, 2) for v in act])
