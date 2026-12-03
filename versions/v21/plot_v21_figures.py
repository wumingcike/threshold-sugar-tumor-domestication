"""v21 绘图：图1 分画像可耐受闭环（90天/180天）×时序；图2 剂量网格。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json")))

plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

PROFILES = ["A", "B", "C", "D", "E", "F"]
PLABEL = {"A": "A elderly", "B": "B residual", "C": "C metastatic",
          "D": "D organ dysf.", "E": "E low-tox", "F": "F young"}
ARMS = [("triple_only_s3", "Triple only\n(no RT)", "#7f7f7f"),
        ("sync_conv50_s3", "Sync\n+ conv 50 Gy", "#1f77b4"),
        ("sugar_first_conv50_s3", "Sugar-first\n+ conv 50 Gy", "#2ca02c"),
        ("rt_first_conv50_s3", "RT-first\n+ conv 50 Gy", "#d62728")]

# ---------------- 图1：分画像可耐受闭环，90天 vs 180天 ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
for ax, day in zip(axes, (90, 180)):
    key = f"tolerable_closure_{day}d"
    x = np.arange(len(PROFILES))
    w = 0.20
    for i, (arm, label, color) in enumerate(ARMS):
        vals = [r["M1_main"][pk][arm][key] * 100 for pk in PROFILES]
        ax.bar(x + (i - 1.5) * w, vals, w, label=label, color=color)
    ax.set_xticks(x)
    ax.set_xticklabels([PLABEL[p] for p in PROFILES], fontsize=9)
    ax.set_title(f"Tolerable closure, day {day} (5on2off, conv 2 Gy x 25)", fontsize=11)
    ax.set_ylim(0, 62)
    ax.set_ylabel("Tolerable closure (%)", fontsize=10)
    ax.grid(axis="y", alpha=0.3)
    ax.axhline(50, color="k", ls="--", lw=0.8, alpha=0.5)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
axes[0].legend(fontsize=8, loc="upper left")
fig.suptitle("v21: RT + triple drug - tolerable closure by profile x sequence (n=150/arm)", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUTDIR, "v21_fig1_tol_by_profile_sequence.png"), dpi=150)
plt.close(fig)

# ---------------- 图2：剂量网格（C画像bp有利切片，持续给药） ----------------
schemes = ["conv30", "conv50", "conv60", "hypo30", "hypo24", "hypo40"]
slabels = {"conv30": "Conv\n2 Gy x 15\n30 Gy", "conv50": "Conv\n2 Gy x 25\n50 Gy",
           "conv60": "Conv\n2 Gy x 30\n60 Gy", "hypo30": "Hypo\n6 Gy x 5\n30 Gy",
           "hypo24": "Hypo\n8 Gy x 3\n24 Gy", "hypo40": "Hypo\n8 Gy x 5\n40 Gy"}
seqs = [("sync", "Sync", "#1f77b4"), ("sugar_first", "Sugar-first", "#2ca02c"),
        ("rt_first", "RT-first", "#d62728")]
fig, ax = plt.subplots(figsize=(11, 5))
x = np.arange(len(schemes))
w = 0.24
for i, (seq, label, color) in enumerate(seqs):
    vals = [r["M2_dose_grid"][f"{seq}_{sch}_s2"]["tolerable_closure_90d"] * 100
            for sch in schemes]
    ax.bar(x + (i - 1) * w, vals, w, label=label, color=color)
    for xi, v in zip(x + (i - 1) * w, vals):
        ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", fontsize=8)
bed3 = [r["RT_schemes_BED"][s]["BED3_Gy"] for s in schemes]
bed10 = [r["RT_schemes_BED"][s]["BED10_Gy"] for s in schemes]
ax.set_xticks(x)
ax.set_xticklabels([f"{slabels[s]}\nBED10 {b10:.0f} / BED3 {b3:.0f}"
                    for s, b10, b3 in zip(schemes, bed10, bed3)], fontsize=8.5)
ax.set_ylabel("Tolerable closure (%), day 90", fontsize=10)
ax.set_title("v21 dose grid: tolerable closure vs fractionation (profile-C favourable slice, n=9/cell)",
             fontsize=11)
ax.set_ylim(0, 68)
ax.grid(axis="y", alpha=0.3)
ax.legend(fontsize=9)
for spine in ("top", "right"):
    ax.spines[spine].set_visible(False)
ax.annotate("Hypo 8 Gy x 5: BED3 = 147 > 100,\nlate-toxicity flag on, tolerable closure = 0",
            xy=(5, 2), xytext=(3.2, 52), fontsize=9,
            arrowprops=dict(arrowstyle="->", color="red"), color="red")
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v21_fig2_dose_grid.png"), dpi=150)
plt.close(fig)
print("wrote figures")
