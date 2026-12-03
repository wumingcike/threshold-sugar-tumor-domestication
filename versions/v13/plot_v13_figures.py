"""v13 绘图：图 1 分画像×基因型可耐受闭环（持续给药，通用对照为菱形）；
图 2 C 画像 K 扫格——三基因型的可耐受闭环随 K 倍数的变化（alt 取均值）。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(HERE, "results.json"), encoding="utf-8"))

plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

PROFILES = ["A", "B", "C", "D", "E", "F"]
GENOS = ["KRAS", "IDH", "TP53"]
COLORS = {"KRAS": "#c0392b", "IDH": "#2471a3", "TP53": "#d4ac0d"}

# ---------------- 图 1 ----------------
fig, ax = plt.subplots(figsize=(10, 5.2))
x = np.arange(len(PROFILES))
w = 0.24
for i, g in enumerate(GENOS):
    vals = [r["main_triple"][p][g]["continuous"]["tolerable_closure_90d"] * 100
            for p in PROFILES]
    ax.bar(x + (i - 1) * w, vals, w, label=g, color=COLORS[g], edgecolor="white")
gen = [r["generic_triple_control"][p]["continuous"]["tolerable_closure_90d"] * 100
       for p in PROFILES]
ax.plot(x, gen, "kD", ms=6, label="generic triple control (v4 sampling)")
# v4 原报告最佳线 31.6%（A 画像 5给2停）
ax.axhline(31.6, color="gray", ls="--", lw=1)
ax.text(5.55, 33.0, "v4 best 31.6%", ha="right", fontsize=8, color="gray")
ax.set_xticks(x)
ax.set_xticklabels([f"{p}\n{desc}" for p, desc in zip(
    PROFILES, ["elderly slow", "post-op residual", "metastatic fast",
               "liver/kidney", "low-tox only", "young long-term"])], fontsize=8)
ax.set_ylabel("Tolerable closure, 90d (%)")
ax.set_title("v13: tolerable closure by profile x genotype (triple, continuous)\n"
             "IDH wins at 90d in slow profiles; KRAS is toxicity-locked everywhere",
             fontsize=11)
ax.set_ylim(0, 62)
ax.legend(fontsize=8, ncol=4, loc="upper left")
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "v13_fig1_tolerable_by_genotype.png"), dpi=150)
plt.close(fig)

# ---------------- 图 2 ----------------
fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
for ax, pk, title in ((axes[0], "C", "Profile C (metastatic, fast)"),
                      (axes[1], "A", "Profile A (elderly, slow)")):
    for g in GENOS:
        kms = [0.5, 0.75, 1.0, 1.5, 2.0]
        vals = [r["K_alt_sweep"][g][pk][f"Kx{km}_dalt+0.00"]["tolerable_closure_90d"] * 100
                for km in kms]
        clos = [r["K_alt_sweep"][g][pk][f"Kx{km}_dalt+0.00"]["closure_90d"] * 100
                for km in kms]
        ax.plot(kms, vals, "o-", color=COLORS[g], label=f"{g} tolerable")
        ax.plot(kms, clos, "s--", color=COLORS[g], alpha=0.45, ms=4,
                label=f"{g} closure")
    ax.set_xlabel("K multiplier (x genotype median K)")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
    ax.set_xticks(kms)
axes[0].set_ylabel("Rate, 90d (%)")
axes[0].legend(fontsize=7, loc="center left")
fig.suptitle("v13 K-sweep (alt at genotype median, triple, continuous):\n"
             "KRAS tolerable rises with K (toxicity-bound); IDH collapses with K; "
             "TP53 is an inverted-U window", fontsize=10)
fig.tight_layout(rect=[0, 0, 1, 0.90])
fig.savefig(os.path.join(HERE, "v13_fig2_K_sweep.png"), dpi=150)
plt.close(fig)
print("wrote v13_fig1_tolerable_by_genotype.png, v13_fig2_K_sweep.png")
