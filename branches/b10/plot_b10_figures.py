"""b10 figures: (1) tolerable closure by profile, full combo vs best singles;
(2) ablation waterfall (mean delta pp when one component is removed)."""
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))
PROFS = ["A", "B", "C", "D", "E", "F"]
LABELS = {"A": "A\n老年体弱", "B": "B\n术后残留", "C": "C\n转移快生长",
          "D": "D\n肝肾不全", "E": "E\n低毒耐受", "F": "F\n年轻长期"}

plt.rcParams.update({"font.size": 10, "axes.unicode_minus": False,
                       "font.family": "sans-serif",
                       "font.sans-serif": ["Noto Serif CJK JP", "Noto Sans CJK JP", "DejaVu Sans"]})

# ---- Fig 1: tolerable closure 90d by profile ----
fig, ax = plt.subplots(figsize=(9.5, 4.6))
arms = [("FULL-R25", "FULL-R25\n全联合(前药档)", "#7a5c00"),
        ("FULL-R4", "FULL-R4\n全联合(现实档)", "#c9a227"),
        ("COMP-v16-R25", "v16单支 R25\n递送×基因型", "#4a6fa5"),
        ("COMP-v09-R4", "v09单支 R4\n递送", "#9aa5b1")]
x = np.arange(len(PROFS))
w = 0.19
for i, (key, label, color) in enumerate(arms):
    vals = [r["profile_means"][key]["tolerable_closure_90d"][pk] * 100 for pk in PROFS]
    ax.bar(x + (i - 1.5) * w, vals, w, label=label, color=color,
           edgecolor="white", linewidth=0.5)
    for xi, v in zip(x + (i - 1.5) * w, vals):
        ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", va="bottom", fontsize=7.5)
ax.axhline(50, color="#888888", linestyle="--", linewidth=0.8)
ax.text(5.45, 51.5, "50% 线", ha="right", va="bottom", fontsize=8, color="#666666")
ax.set_xticks(x)
ax.set_xticklabels([LABELS[p] for p in PROFS])
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_ylim(0, 112)
ax.set_title("b10 图1：顶层联合 vs 最好单支——分画像可耐受闭环（90天，两基因型均值）")
ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16),
          ncol=4, frameon=False)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b10_fig1_tol_by_profile.png"), dpi=150)
plt.close(fig)

# ---- Fig 2: ablation deltas (mean pp, 90d) ----
fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2), sharey=True)
for ax, base in zip(axes, ["FULL-R4", "FULL-R25"]):
    abl = r["ablation"][base]
    names, deltas = [], []
    for key, label in [("remove_prodrug", "去前药\n(酶切 h=5)"),
                       ("remove_delivery", "去递送\n(v09)"),
                       ("remove_genotype_stratification", "去基因型\n分层"),
                       ("remove_titration", "去滴定\n(N反馈)")]:
        if key in abl:
            names.append(label)
            deltas.append(abl[key]["mean_delta_tol90_pp"])
    colors = ["#b03a2e" if d < -5 else "#d4a017" if d < 0 else "#7a7a7a"
              for d in deltas]
    bars = ax.bar(np.arange(len(names)), deltas, 0.55, color=colors,
                  edgecolor="white")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.axhline(-5, color="#888888", linestyle="--", linewidth=0.8)
    ax.text(-0.45, -6.2, "±5pp 噪声线", ha="left", fontsize=7.5,
            color="#666666")
    for b, d in zip(bars, deltas):
        ax.text(b.get_x() + b.get_width() / 2, d - 2.5, f"{d:+.1f}pp",
                ha="center", va="top", fontsize=9, fontweight="bold")
    ax.set_xticks(np.arange(len(names)))
    ax.set_xticklabels(names, fontsize=9)
    full = abl["full_mean_tol90"] * 100
    ax.set_title(f"{base}（基底均值 {full:.1f}%）\n去掉一个部件后的变化", fontsize=10)
    ax.set_ylabel("可耐受闭环 90天变化 (百分点)")
    ax.set_ylim(-45, 8)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle("b10 图2：消融对照——联合收益主要来自哪个部件（六画像均值，90天）",
             fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(OUTDIR, "b10_fig2_ablation.png"), dpi=150)
plt.close(fig)
print("wrote b10_fig1_tol_by_profile.png, b10_fig2_ablation.png")
