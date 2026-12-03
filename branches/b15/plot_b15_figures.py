"""b15 绘图：图 1 三方比较（180 天可耐受闭环）；图 2 消融 delta。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(_HERE, "results.json")))
PROFS = ["A", "B", "C", "D", "E", "F"]

# ---------------- 图 1：三方比较（180 天） ----------------
fig, axes = plt.subplots(2, 2, figsize=(11, 8), sharey=True)
fig.suptitle("b15: triple vs double (best fixed) vs single titration\n"
             "tolerable closure, 180 days (%)", fontsize=13)
panels = [("IDH", "R4"), ("IDH", "R25"), ("KRAS_IDH", "R4"), ("KRAS_IDH", "R25")]
x = np.arange(6)
w = 0.26
for ax, (gk, dk) in zip(axes.flat, panels):
    trip = [r["main"][p][gk][dk]["titration"]["tolerable_closure_180d"] * 100 for p in PROFS]
    best = [max(r["main"][p][gk][dk]["continuous"]["tolerable_closure_180d"],
                r["main"][p][gk][dk]["5on2off"]["tolerable_closure_180d"]) * 100 for p in PROFS]
    sing = [r["single_titration"][p][gk]["tolerable_closure_180d"] * 100 for p in PROFS]
    ax.bar(x - w, best, w, label="double (best fixed)", color="#8da9c4")
    ax.bar(x, trip, w, label="TRIPLE (+titration)", color="#c98a2e")
    ax.bar(x + w, sing, w, label="single titration (R1)", color="#9db89a")
    ax.set_xticks(x); ax.set_xticklabels(PROFS)
    ax.set_title(f"{'IDH single' if gk == 'IDH' else 'KRAS+IDH double'} — {dk}")
    ax.set_ylim(0, 105); ax.axhline(50, color="gray", lw=0.8, ls="--")
    ax.grid(axis="y", alpha=0.3)
    for v, xx in zip(trip, x):
        ax.text(xx, v + 2, f"{v:.0f}", ha="center", fontsize=8)
axes[0, 0].legend(fontsize=9, loc="lower left")
for ax in axes[1, :]:
    ax.set_xlabel("profile")
for ax in axes[:, 0]:
    ax.set_ylabel("tolerable closure 180d (%)")
plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig(os.path.join(_HERE, "b15_fig1_three_way_180d.png"), dpi=150)
plt.close()

# ---------------- 图 2：消融 delta（triple − best fixed），90 天与 180 天 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 5), sharey=True)
fig.suptitle("b15 ablation: triple minus best-fixed double (pp)\n"
             "positive = titration adds; negative = titration harms", fontsize=12)
labels, d90, d180 = [], [], []
for gk in ["IDH", "KRAS_IDH"]:
    for dk in ["R4", "R25"]:
        for p in PROFS:
            a = r["ablation"][p][gk][dk]
            labels.append(f"{p}\n{gk[:4]}\n{dk}")
            d90.append(a["delta_triple_minus_best_fixed_pp_90d"])
            d180.append(a["delta_triple_minus_best_fixed_pp_180d"])
y = np.arange(len(labels))
for ax, d, ttl in [(axes[0], d90, "90 days"), (axes[1], d180, "180 days")]:
    colors = ["#2e7d32" if v >= 5 else ("#c62828" if v <= -5 else "#9e9e9e") for v in d]
    ax.barh(y, d, color=colors)
    ax.axvline(0, color="black", lw=0.8)
    ax.axvline(5, color="#2e7d32", lw=0.8, ls="--")
    ax.axvline(-5, color="#c62828", lw=0.8, ls="--")
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=7)
    ax.set_title(ttl); ax.set_xlabel("delta (pp)")
    ax.grid(axis="x", alpha=0.3)
    ax.set_xlim(-22, 40)
axes[0].invert_yaxis()
plt.tight_layout(rect=[0, 0, 1, 0.92])
plt.savefig(os.path.join(_HERE, "b15_fig2_ablation_delta.png"), dpi=150)
plt.close()
print("wrote b15_fig1_three_way_180d.png, b15_fig2_ablation_delta.png")
