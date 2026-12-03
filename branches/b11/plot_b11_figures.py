"""b11 figures. Data: results.json (this branch, 5on2off = sched3 unless noted).
Fig1: per-profile recovery curves at R=4/10/25 — c-only (d=0.5) vs d-only
  (c=0.1) plotted against improvement step number (0=moderate baseline,
  1=first step, 2=second step, 3=c-only third step), with the 80%-of-mild
  threshold as a dotted line.
Fig2: cost-effectiveness — total pp gained by improving c fully
  (0.1->0.01 at d=0.5) vs improving d fully (0.5->0.9 at c=0.1),
  per profile, one panel per R.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json")))
G = r["G1_cross"]
PROFILES = ["A", "B", "C", "D", "E", "F"]
LABELS = {"A": "A 老年体弱", "B": "B 术后残留", "C": "C 转移快生长",
          "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期"}
C_GRID = [0.1, 0.05, 0.02, 0.01]
D_GRID = [0.5, 0.7, 0.9]


def T(pk, R, c, d, s=3):
    return G[pk][f"R{R}"][f"c{c:g}"][f"d{d:g}"][f"sched{s}"]["tolerable_closure_90d"] * 100


plt.rcParams.update({"font.size": 9})
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

# ---------------- Fig 1: recovery curves ----------------
fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharey=True)
for ax, pk in zip(axes.flat, PROFILES):
    for R, color, marker in [(4, "#8c8c8c", "o"), (10, "#2c7fb8", "s"), (25, "#c0392b", "^")]:
        inf = r["recovery_inflection"][pk][f"R{R}_sched3"]
        thr = inf["threshold_80pct_of_mild"] * 100
        # c-only: steps 0..3 (c = 0.1, 0.05, 0.02, 0.01 at d=0.5)
        c_vals = [T(pk, R, c, 0.5) for c in C_GRID]
        ax.plot(range(4), c_vals, color=color, marker=marker, ls="-",
                label=f"R={R} 降c" if pk == "A" else None)
        # d-only: steps 0..2 (d = 0.5, 0.7, 0.9 at c=0.1)
        d_vals = [T(pk, R, 0.1, d) for d in D_GRID]
        ax.plot(range(3), d_vals, color=color, marker=marker, ls="--",
                label=f"R={R} 升d" if pk == "A" else None)
        ax.axhline(thr, color=color, ls=":", lw=0.8, alpha=0.6)
    ax.set_title(f"{LABELS[pk]}")
    ax.set_xticks(range(4))
    ax.set_xticklabels(["基线\n(0.1,0.5)", "第1步", "第2步", "第3步\n(仅降c)"])
    ax.set_ylim(-3, 102)
    ax.grid(alpha=0.3)
    if pk in ("A", "D"):
        ax.set_ylabel("可耐受闭环 % (90天, 5给2停)")
fig.suptitle("b11 图1：单轴改进的恢复曲线 —— 实线=降c (d=0.5固定)，虚线=升d (c=0.1固定)\n"
             "点线=该画像该R档轻度场景 (c=0.02,d=0.9) 的80%；横轴步数对齐第1/2步比较",
             fontsize=11)
handles, labels = axes.flat[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=6, frameon=False)
fig.tight_layout(rect=[0, 0.05, 1, 0.93])
fig.savefig(os.path.join(OUTDIR, "b11_fig1_recovery_curves.png"), dpi=150)
plt.close(fig)

# ---------------- Fig 2: cost-effectiveness ----------------
fig, axes = plt.subplots(1, 3, figsize=(12, 4.5), sharey=True)
x = range(len(PROFILES))
w = 0.38
for ax, R in zip(axes, (4, 10, 25)):
    c_tot = [r["cost_effectiveness"][pk][f"R{R}_sched3"]["c_total_pp_0.1_to_0.01_at_d0.5"]
             for pk in PROFILES]
    d_tot = [r["cost_effectiveness"][pk][f"R{R}_sched3"]["d_total_pp_0.5_to_0.9_at_c0.1"]
             for pk in PROFILES]
    ax.bar([i - w / 2 for i in x], c_tot, w, label="降c全程 (0.1→0.01)", color="#c0392b")
    ax.bar([i + w / 2 for i in x], d_tot, w, label="升d全程 (0.5→0.9)", color="#2c7fb8")
    ax.set_title(f"R={R}")
    ax.set_xticks(list(x))
    ax.set_xticklabels(PROFILES)
    ax.grid(axis="y", alpha=0.3)
    ax.set_ylim(0, 82)
    for i, (cv, dv) in enumerate(zip(c_tot, d_tot)):
        ax.text(i - w / 2, cv + 1.5, f"{cv:.0f}", ha="center", fontsize=8)
        ax.text(i + w / 2, dv + 1.5, f"{dv:.0f}", ha="center", fontsize=8)
axes[0].set_ylabel("可耐受闭环回升 (百分点, 90天, 5给2停)")
fig.suptitle("b11 图2：性价比 —— c 全程改进 vs d 全程改进换回的百分点数\n"
             "（“一步/全程”是人为对等的比较口径，不是真实成本相等；无成本数据）",
             fontsize=11)
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False)
fig.tight_layout(rect=[0, 0.06, 1, 0.88])
fig.savefig(os.path.join(OUTDIR, "b11_fig2_cost_effectiveness.png"), dpi=150)
plt.close(fig)
print("WROTE b11_fig1_recovery_curves.png, b11_fig2_cost_effectiveness.png")
