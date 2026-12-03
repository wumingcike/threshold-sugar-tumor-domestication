"""b09 figures: Fig 1 tolerable closure by profile (90 d / 180 d);
Fig 2 180-day discount and 1-week delay cost.
Labels are English (DejaVu Sans has no CJK glyphs; sibling branches
use English labels for the same reason)."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))

PROFILES = ["A", "B", "C", "D", "E", "F"]
LABELS = {
    "A": "A elderly",
    "B": "B post-op",
    "C": "C metastatic",
    "D": "D hepatic/renal",
    "E": "E low-tox",
    "F": "F young",
}
ARMS_FIG1 = [
    ("C_5on2", "Fixed 5on2off\n(v21 best)", "#8a8a8a"),
    ("T_N140", "Combined N-feedback M140", "#1f77b4"),
    ("T_N115", "Combined N-feedback M115", "#7fb3d5"),
    ("T_H", "Combined H-feedback", "#d62728"),
    ("T_N140_delay", "Combined N140 + 1-wk delay", "#ff9f9f"),
]

plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

# ---------------- Fig 1: tolerable closure by profile, 90 d vs 180 d ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
x = np.arange(len(PROFILES))
w = 0.16
for ax, day in zip(axes, (90, 180)):
    for i, (arm, lab, col) in enumerate(ARMS_FIG1):
        vals = [r["S1_main"][p][arm][f"tolerable_closure_{day}d"] * 100
                for p in PROFILES]
        ax.bar(x + (i - 2) * w, vals, w, label=lab, color=col,
               edgecolor="white", linewidth=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels([LABELS[p] for p in PROFILES], fontsize=9)
    ax.set_title(f"Tolerable closure, {day} d (n=200/arm)", fontsize=11)
    ax.set_ylabel("Tolerable closure (%)", fontsize=10)
    ax.set_ylim(0, 75)
    ax.grid(axis="y", alpha=0.3)
    ax.axhline(50, color="k", linestyle="--", linewidth=0.8, alpha=0.4)
axes[0].legend(fontsize=8, loc="upper left", framealpha=0.9)
fig.suptitle("b09: RT-first (50 Gy) + titration maintenance vs fixed maintenance, by profile",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUTDIR, "b09_fig1_tol_by_profile.png"), dpi=150)
plt.close(fig)

# ---------------- Fig 2: 180-day discount and delay cost ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
x = np.arange(len(PROFILES))
w = 0.22
for i, (arm, lab, col) in enumerate([
        ("C_5on2", "Fixed 5on2off", "#8a8a8a"),
        ("T_N140", "Combined N140", "#1f77b4"),
        ("T_H", "Combined H-feedback", "#d62728")]):
    vals = [(r["S1_main"][p][arm]["tolerable_closure_90d"]
             - r["S1_main"][p][arm]["tolerable_closure_180d"]) * 100
            for p in PROFILES]
    axes[0].bar(x + (i - 1) * w, vals, w, label=lab, color=col,
                edgecolor="white", linewidth=0.5)
axes[0].axhline(0, color="k", linewidth=0.8)
axes[0].set_xticks(x)
axes[0].set_xticklabels([LABELS[p] for p in PROFILES], fontsize=9)
axes[0].set_title("90-to-180 d loss in tolerable closure (pp; lower is better)", fontsize=11)
axes[0].set_ylabel("Loss (pp)", fontsize=10)
axes[0].grid(axis="y", alpha=0.3)
axes[0].legend(fontsize=9)
for i, day in enumerate((90, 180)):
    vals = [r["delta_table"][p][f"delay_cost_N140_pp_{day}d"] for p in PROFILES]
    axes[1].bar(x + (i - 0.5) * w, vals, w, label=f"Delay cost, {day} d",
                color="#1f77b4" if day == 90 else "#7fb3d5",
                edgecolor="white", linewidth=0.5)
axes[1].axhline(0, color="k", linewidth=0.8)
axes[1].set_xticks(x)
axes[1].set_xticklabels([LABELS[p] for p in PROFILES], fontsize=9)
axes[1].set_title("Cost of 1-week delay on N140 (pp; negative = loss)", fontsize=11)
axes[1].set_ylabel("Cost (pp)", fontsize=10)
axes[1].grid(axis="y", alpha=0.3)
axes[1].legend(fontsize=9)
fig.suptitle("b09: Is the 180-day discount repaired? What does a 1-week delay cost?",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUTDIR, "b09_fig2_discount_and_delay.png"), dpi=150)
plt.close(fig)
print("WROTE b09_fig1_tol_by_profile.png, b09_fig2_discount_and_delay.png")
