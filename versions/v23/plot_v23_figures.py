"""v23 figures: Fig1 tolerable closure by profile x arm (S1); Fig2 K-split grid (S2)."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json")))

plt.rcParams.update({"font.size": 10, "axes.unicode_minus": False})

# ---------------- Fig 1 ----------------
arms = ["fixed_cont", "fixed_5on2off", "fixed_lowdose",
        "titr_tox_aggr_M115", "titr_tox_aggr_M140", "titr_H_aggr"]
labels = ["fixed\ncont.", "fixed\n5on2off", "fixed\nlow-dose",
          "titr tox\naggr M115", "titr tox\naggr M140", "titr H\naggr"]
profiles = ["A", "B", "C", "D", "E", "F"]
colors = ["#8c8c8c", "#b0b0b0", "#d9c27a", "#7ba7c9", "#1f5fa8", "#c96a3b"]

fig, ax = plt.subplots(figsize=(10, 4.6))
x = np.arange(len(profiles))
w = 0.13
for i, arm in enumerate(arms):
    vals = [r["S1_profiles"][p][arm]["tolerable_closure_90d"] * 100 for p in profiles]
    ax.bar(x + (i - 2.5) * w, vals, w, label=labels[i].replace("\n", " "),
           color=colors[i], edgecolor="white", linewidth=0.5)
ax.axhline(31.6, color="#1f5fa8", linestyle="--", linewidth=1)
ax.text(5.55, 33.0, "v4 best: A 5on2off 31.6%", ha="right", va="bottom",
        fontsize=9, color="#1f5fa8")
ax.set_xticks(x)
ax.set_xticklabels(["A\nold frail\nslow", "B\npost-op\nresidual", "C\nmetastatic\nfast",
                    "D\norgan\nimpair.", "E\nlow-tox\ntolerance", "F\nyoung\nlong-term"])
ax.set_ylabel("Tolerable closed-loop, 90 d (%)")
ax.set_ylim(0, 58)
ax.set_title("v23 Fig 1 — Tolerable closed-loop by profile: titration vs fixed dosing (n=500/profile/arm)")
ax.legend(ncol=3, fontsize=8.5, loc="upper left", frameon=False)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v23_fig1_tol_by_profile.png"), dpi=150)
plt.close(fig)

# ---------------- Fig 2 ----------------
arms2 = ["fixed_cont", "fixed_lowdose", "titr_tox_aggr_M140", "titr_H_aggr"]
labels2 = ["fixed cont.", "fixed low-dose", "titr tox aggr M140", "titr H aggr"]
colors2 = ["#8c8c8c", "#d9c27a", "#1f5fa8", "#c96a3b"]
Ks = [0.05, 0.15, 0.30]
fig, ax = plt.subplots(figsize=(8.5, 4.4))
x = np.arange(len(Ks))
w = 0.18
for i, arm in enumerate(arms2):
    vals = []
    for K in Ks:
        cell = [r["S2_grid_K_alt"][p][f"K{K}_alt{a}"][arm]["tolerable_closure_90d"]
                for p in profiles for a in [0.0, 0.1, 0.2]]
        vals.append(np.mean(cell) * 100)
    ax.bar(x + (i - 1.5) * w, vals, w, label=labels2[i], color=colors2[i],
           edgecolor="white", linewidth=0.5)
ax.set_xticks(x)
ax.set_xticklabels(["K = 0.05\n(toxic corner)", "K = 0.15\n(titration window)", "K = 0.30\n(already clean)"])
ax.set_ylabel("Tolerable closed-loop, 90 d (%)\n(mean over 6 profiles x alt 0/0.1/0.2)")
ax.set_ylim(0, 78)
ax.set_title("v23 Fig 2 — Deterministic grid: where titration helps, and where it cannot (S2)")
ax.legend(fontsize=9, loc="upper left", frameon=False)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v23_fig2_K_split.png"), dpi=150)
plt.close(fig)
print("wrote v23_fig1_tol_by_profile.png and v23_fig2_K_split.png")
