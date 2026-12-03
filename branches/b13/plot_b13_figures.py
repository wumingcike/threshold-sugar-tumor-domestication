"""b13 绘图：联合 vs 单前药 vs 单靶向（分画像、分 pH）；配对 Δ 带标准误。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json")))
P = ["A", "B", "C", "D", "E", "F"]
PLABEL = ["A\nelderly frail", "B\npost-op residual", "C\nfast metastatic", "D\norgan dysfunction", "E\nlow-tox tolerance", "F\nyoung long-term"]


def tol(store, key, sched=3, day=90):
    return [store[key]["profiles"][pk][f"sched{sched}"][f"tolerable_closure_{day}d"] * 100
            for pk in P]


plt.rcParams["font.sans-serif"] = ["Noto Serif CJK SC", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

# ---------------- 图 1：分画像可耐受闭环（90 天，5给2停），pH 6.5 / pH 6.8 ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
arms65 = [
    ("baseline", r["G0_baseline"], "baseline", "#999999"),
    ("prodrug only", r["S1_prodrug_only"], "pH6.5", "#2c7fb8"),
    ("targeted R4", r["S2_targeted_only"], "R4", "#7fcdbb"),
    ("targeted R10", r["S2_targeted_only"], "R10", "#41b6c4"),
    ("combined R4", r["C1_combined_capped"], "R4_pH6.5", "#e34a33"),
    ("combined R10", r["C1_combined_capped"], "R10_pH6.5", "#a50f15"),
]
arms68 = [
    ("baseline", r["G0_baseline"], "baseline", "#999999"),
    ("prodrug only", r["S1_prodrug_only"], "pH6.8", "#2c7fb8"),
    ("targeted R4", r["S2_targeted_only"], "R4", "#7fcdbb"),
    ("targeted R10", r["S2_targeted_only"], "R10", "#41b6c4"),
    ("combined R4", r["C1_combined_capped"], "R4_pH6.8", "#e34a33"),
    ("combined R10", r["C1_combined_capped"], "R10_pH6.8", "#a50f15"),
]
for ax, arms, title in ((axes[0], arms65, "pH 6.5 (strongly acidified)"),
                        (axes[1], arms68, "pH 6.8 (weakly acidified)")):
    x = np.arange(len(P))
    w = 0.13
    for i, (label, store, key, color) in enumerate(arms):
        vals = tol(store, key)
        ax.bar(x + (i - 2.5) * w, vals, w, label=label, color=color)
    ax.axhline(50, color="k", ls="--", lw=0.9)
    ax.text(5.45, 51.5, "50% usable line", ha="right", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(PLABEL, fontsize=8)
    ax.set_ylim(0, 105)
    ax.set_title(title, fontsize=11)
    ax.set_ylabel("Tolerable closure, 90d, 5on2off (%)")
    ax.grid(axis="y", alpha=0.3)
axes[0].legend(fontsize=8, loc="upper left", framealpha=0.9)
fig.suptitle("b13: prodrug (enzyme h=5) + targeted delivery — tolerable closure by profile",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUTDIR, "b13_fig1_tol_by_profile.png"), dpi=150)
plt.close(fig)

# ---------------- 图 2：配对 Δ（联合 − 较优单亲本臂），5给2停，90 天 ----------------
fig, ax = plt.subplots(figsize=(10, 5))
groups = [("R4_pH6.5_sched3", "R4, pH 6.5"), ("R10_pH6.5_sched3", "R10, pH 6.5"),
          ("R4_pH6.8_sched3", "R4, pH 6.8"), ("R10_pH6.8_sched3", "R10, pH 6.8")]
x = np.arange(len(P))
w = 0.20
colors = ["#2c7fb8", "#41b6c4", "#e34a33", "#a50f15"]
for i, (key, label) in enumerate(groups):
    row = r["paired_delta"][key]
    d = [row[pk]["delta_vs_best_single_arm_pp"] for pk in P]
    se = [row[pk]["delta_vs_best_single_arm_se_pp"] for pk in P]
    ax.bar(x + (i - 1.5) * w, d, w, yerr=se, capsize=3, label=label, color=colors[i])
ax.axhline(0, color="k", lw=0.9)
ax.set_xticks(x)
ax.set_xticklabels(PLABEL, fontsize=9)
ax.set_ylabel("Paired Δ vs best single-parent arm (pp ± paired SE)")
ax.set_title("b13: combined − best single parent (tolerable closure, 90d, 5on2off)\n"
             "positive = combination beats its best parent; error bars = paired SE",
             fontsize=11)
ax.legend(fontsize=9)
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b13_fig2_paired_delta.png"), dpi=150)
plt.close(fig)

# ---------------- 图 3：pH 6.8 崩盘的分解——闭环 / 逃逸 / 毒性 ----------------
fig, axes = plt.subplots(1, 3, figsize=(13, 4.5), sharey=True)
panels = [
    ("closure_90d", "Closure 90d (%)", r["S1_prodrug_only"], "pH6.8"),
    ("escape_90d", "Escape 90d (%)", r["S1_prodrug_only"], "pH6.8"),
    ("N_toxic_frac", "Toxicity 90d (%)", r["S1_prodrug_only"], "pH6.8"),
]
arms = [
    ("prodrug only", r["S1_prodrug_only"], "pH6.8", "#2c7fb8"),
    ("targeted R4", r["S2_targeted_only"], "R4", "#7fcdbb"),
    ("targeted R10", r["S2_targeted_only"], "R10", "#41b6c4"),
    ("combined R4", r["C1_combined_capped"], "R4_pH6.8", "#e34a33"),
    ("combined R10", r["C1_combined_capped"], "R10_pH6.8", "#a50f15"),
]
for ax, (field, title, _, _) in zip(axes, panels):
    x = np.arange(len(P))
    w = 0.16
    for i, (label, store, key, color) in enumerate(arms):
        vals = [store[key]["profiles"][pk]["sched3"][field] * 100 for pk in P]
        ax.bar(x + (i - 2) * w, vals, w, label=label, color=color)
    ax.set_xticks(x)
    ax.set_xticklabels(P, fontsize=9)
    ax.set_title(title, fontsize=11)
    ax.set_ylim(0, 105)
    ax.grid(axis="y", alpha=0.3)
axes[0].set_ylabel("%, 90d, 5on2off")
fig.text(0.5, -0.01, "Profiles: A elderly frail, B post-op residual, C fast metastatic, "
         "D organ dysfunction, E low-tox tolerance, F young long-term",
         ha="center", fontsize=8)
axes[0].legend(fontsize=8, loc="upper right", framealpha=0.9)
fig.suptitle("b13: pH 6.8 — decomposition of the collapse (closure / escape / toxicity)",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUTDIR, "b13_fig3_pH68_decomposition.png"), dpi=150)
plt.close(fig)
print("WROTE 3 figures")
