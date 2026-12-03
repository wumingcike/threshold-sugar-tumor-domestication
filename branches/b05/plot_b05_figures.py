"""b05 figures: read results.json, draw Fig1 (S1 by profile) and Fig2 (S3 robustness)."""
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["axes.unicode_minus"] = False

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))
PROFILES = ["A", "B", "C", "D", "E", "F"]
PLABEL = ["A\nelderly, slow", "B\npost-op residual", "C\nmetastatic, fast",
          "D\nliver/kidney impair.", "E\nlow-tox only", "F\nyoung, long-term"]

# ---------------- Fig 1: S1 tolerable closure 90d by profile ----------------
fig, ax = plt.subplots(figsize=(10, 5.2))
arms = [("best_fixed", "best fixed dosing", "#9aa0a6"),
        ("rule_H", "H feedback", "#d95f02"),
        ("rule_N", "N feedback", "#1b9e77"),
        ("rule_dual_cons", "H+N dual (consensus)", "#7570b3")]
x = np.arange(len(PROFILES))
w = 0.19
for i, (key, label, color) in enumerate(arms):
    if key == "best_fixed":
        vals = [max(r["S1_profiles"][pk][a]["tolerable_closure_90d"]
                    for a in ["fixed_cont", "fixed_5on2off", "fixed_lowdose"])
                for pk in PROFILES]
    else:
        vals = [r["S1_profiles"][pk][key]["tolerable_closure_90d"] * 100
                for pk in PROFILES]
        vals = [v for v in vals]
    if key == "best_fixed":
        vals = [v * 100 for v in vals]
    bars = ax.bar(x + (i - 1.5) * w, vals, w, label=label, color=color)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 1.0, f"{v:.1f}",
                ha="center", va="bottom", fontsize=7.5)
ax.set_xticks(x)
ax.set_xticklabels(PLABEL, fontsize=9)
ax.set_ylabel("Tolerable closure, 90 d (%)", fontsize=10)
ax.set_title("b05 Fig 1: titration rules vs best fixed dosing, by profile (n=500/arm, weekly exact)",
             fontsize=11)
ax.set_ylim(0, 60)
ax.legend(fontsize=9, loc="upper right")
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b05_fig1_rules_by_profile.png"), dpi=150)
plt.close(fig)

# ---------------- Fig 2: S3 robustness (mean tol90 across profiles) ----------------
pert_labels = ["clean\n(weekly exact)", "noise \u00b110%", "noise \u00b120%",
               "1-week delay", "monthly", "combined\n(noise+monthly+delay)"]
pert_keys = [None, "noise10", "noise20", "delay1wk", "monthly", "combined"]
rules = [("rule_H", "H feedback", "#d95f02"),
         ("rule_N", "N feedback", "#1b9e77"),
         ("rule_dual_cons", "H+N dual (consensus)", "#7570b3"),
         ("rule_dual_consrv", "H+N dual (conservative)", "#b3b3b3")]
fig, ax = plt.subplots(figsize=(10, 5.2))
x = np.arange(len(pert_labels))
w = 0.19
for i, (key, label, color) in enumerate(rules):
    vals = []
    for pk_key in pert_keys:
        if pk_key is None:
            vals.append(float(np.mean(
                [r["S1_profiles"][pk][key]["tolerable_closure_90d"]
                 for pk in PROFILES])) * 100)
        else:
            vals.append(r["S3_summary_mean_tol90"][key]["perturbations"][pk_key]
                        ["mean_tol90"] * 100)
    bars = ax.bar(x + (i - 1.5) * w, vals, w, label=label, color=color)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.7, f"{v:.1f}",
                ha="center", va="bottom", fontsize=7.5)
ax.set_xticks(x)
ax.set_xticklabels(pert_labels, fontsize=9)
ax.set_ylabel("Mean tolerable closure, 90 d (%), 6 profiles", fontsize=10)
ax.set_title("b05 Fig 2: robustness — mean tolerable closure under realistic perturbations",
             fontsize=11)
ax.set_ylim(0, 38)
ax.legend(fontsize=9, loc="upper right")
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b05_fig2_robustness.png"), dpi=150)
plt.close(fig)
print("WROTE b05_fig1_rules_by_profile.png, b05_fig2_robustness.png")
