"""v16 绘图：从 results.json 读数（不重跑模拟）。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))
M = r["main"]
Rs = [1, 4, 10, 25]
DKS = ["R1", "R4", "R10", "R25"]
plt.rcParams.update({"font.size": 10, "axes.unicode_minus": False})

# ---- 图1：IDH 180 天崩塌随 R 的变化（90 天虚线 vs 180 天实线）----
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
groups = [("B", "continuous", "B post-op residual (continuous)"),
          ("D", "continuous", "D hepatic/renal impairment (continuous)"),
          ("E", "continuous", "E low-toxicity-tolerant (continuous)"),
          ("A", "5on2off", "A elderly frail (5on2off)")]
for ax, day, title in [(axes[0], 90, "Tolerable closure, 90 d"),
                       (axes[1], 180, "Tolerable closure, 180 d (primary endpoint)")]:
    for pk, sch, lab in groups:
        y = [M[pk]["IDH"][dk][sch][f"tolerable_closure_{day}d"] * 100 for dk in DKS]
        ax.plot(Rs, y, marker="o", label=lab)
    ax.set_xscale("log")
    ax.set_xticks(Rs); ax.set_xticklabels(["R=1", "R=4", "R=10", "R=25"])
    ax.axhline(50, color="grey", ls="--", lw=1)
    ax.set_ylim(0, 105); ax.set_ylabel("Tolerable closure (%)")
    ax.set_title(title); ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
fig.suptitle("Fig 1 v16: IDH 180-day collapse vs R — R=4 lifts 90 d only; R=10 stabilises 180 d",
             fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUTDIR, "v16_fig1_idh_collapse_vs_R.png"), dpi=150)
plt.close(fig)

# ---- 图2：KRAS 解锁（持续给药，180 天 = 90 天，逃逸恒为 0）----
fig, ax = plt.subplots(figsize=(10, 4.6))
profs = ["A", "B", "C", "D", "E", "F"]
x = np.arange(len(profs))
w = 0.25
for i, dk in enumerate(["R1", "R4", "R25"]):
    y = [M[pk]["KRAS"][dk]["continuous"]["tolerable_closure_180d"] * 100 for pk in profs]
    ax.bar(x + (i - 1) * w, y, w, label=f"{dk} (E_T,E_N)={r['delivery'][dk]['E_T'], r['delivery'][dk]['E_N']}")
ax.axhline(50, color="red", ls="--", lw=1, label="50% line")
ax.set_xticks(x)
ax.set_xticklabels(["A elderly frail", "B post-op residual", "C metastatic fast",
                    "D hepatic/renal", "E low-toxicity", "F young long-term"])
ax.set_ylabel("Tolerable closure, 180 d (%)")
ax.set_ylim(0, 105)
ax.set_title("Fig 2 v16: KRAS unlock (continuous) — R=4: none cross 50%; R=25: all profiles >50%")
ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v16_fig2_kras_unlock.png"), dpi=150)
plt.close(fig)

# ---- 图3：180 天可耐受闭环 ≥50% 的格子数随 R 变化（18 格/给药方式）----
fig, ax = plt.subplots(figsize=(8, 4.2))
for sch, lab in [("continuous", "continuous"), ("5on2off", "5on2off")]:
    for day, ls in [(90, "-"), (180, "--")]:
        cnt = [sum(1 for pk in "ABCDEF" for gk in ("KRAS", "IDH", "TP53")
                   if M[pk][gk][dk][sch][f"tolerable_closure_{day}d"] >= 0.5)
               for dk in DKS]
        ax.plot(Rs, cnt, marker="o", ls=ls,
                label=f"{lab} {day} d")
ax.set_xscale("log"); ax.set_xticks(Rs); ax.set_xticklabels(["R=1", "R=4", "R=10", "R=25"])
ax.set_ylim(0, 18.5); ax.set_ylabel("Cells >=50% (of 18: 6 profiles x 3 genotypes)")
ax.set_title("Fig 3 v16: cells over 50% — at R=25, 18/18 cells cross at both 90 d and 180 d")
ax.legend(fontsize=9); ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v16_fig3_cells_over_50.png"), dpi=150)
plt.close(fig)
print("WROTE 3 figures")
