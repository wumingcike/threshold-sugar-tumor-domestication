"""b07 figures: fig1 tolerable closure by cancer x profile (90d bars, 180d dots);
fig2 (a) cancer-modifier effect vs genotype-weighted prediction, (b) 360d durability."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(OUTDIR, "results.json"), encoding="utf-8") as f:
    R = json.load(f)

CANCERS = ["lung", "liver", "colorectal", "prostate"]
CLABEL = {"lung": "肺癌", "liver": "肝癌", "colorectal": "结直肠癌", "prostate": "前列腺癌"}
COLORS = {"lung": "#c0392b", "liver": "#d4851a", "colorectal": "#2e6da4", "prostate": "#1e7d4f"}
PROFILES = ["A", "B", "C", "D", "E", "F"]
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]  # JP 名注册，含简体字形
plt.rcParams["axes.unicode_minus"] = False

# ---------------- fig1 ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
for ax, sched, title in zip(axes, ("continuous", "5on2off"),
                            ("持续给药", "5给2停")):
    x = np.arange(len(PROFILES))
    w = 0.19
    for i, ck in enumerate(CANCERS):
        tol90 = [R["main_cancer_R4"][ck][pk][sched]["tolerable_closure_90d"] * 100
                 for pk in PROFILES]
        tol180 = [R["main_cancer_R4"][ck][pk][sched]["tolerable_closure_180d"] * 100
                  for pk in PROFILES]
        ax.bar(x + (i - 1.5) * w, tol90, w, label=CLABEL[ck], color=COLORS[ck])
        ax.scatter(x + (i - 1.5) * w, tol180, s=18, color="white",
                   edgecolors="black", linewidths=0.7, zorder=3)
    ax.axhline(50, color="gray", linestyle="--", linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels(["A\n老年慢生长", "B\n术后残留", "C\n转移快生长",
                        "D\n肝肾不全", "E\n低毒耐受", "F\n年轻长期"])
    ax.set_title(f"{title}：可耐受闭环（%）")
    ax.set_ylim(0, 88)
    ax.grid(axis="y", alpha=0.3)
axes[0].set_ylabel("可耐受闭环 (%)")
axes[0].legend(fontsize=8, loc="upper left", framealpha=0.9)
fig.suptitle("b07 图1：三药+R4 递送下四癌种 × 六画像的可耐受闭环\n"
             "柱 = 90天，白点 = 180天；虚线 = 50% 线", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.90])
fig.savefig(os.path.join(OUTDIR, "b07_fig1_tol_by_cancer.png"), dpi=150)
plt.close(fig)

# ---------------- fig2 ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
ax = axes[0]
x = np.arange(len(PROFILES))
w = 0.19
for i, ck in enumerate(CANCERS):
    eff = [R["decomposition"][ck][pk]["continuous"]["modifier_effect_pp_90d"]
           for pk in PROFILES]
    ax.bar(x + (i - 1.5) * w, eff, w, label=CLABEL[ck], color=COLORS[ck])
ax.axhline(0, color="black", linewidth=1)
ax.axhspan(-5, 5, color="gray", alpha=0.15)
ax.set_xticks(x)
ax.set_xticklabels(PROFILES)
ax.set_xlabel("患者画像")
ax.set_ylabel("修正效应 (百分点)：癌种实测 − 基因型加权预测")
ax.set_title("(a) 癌种级修正的增量效应（持续给药，90天）\n灰带 = ±5pp 噪声线")
ax.grid(axis="y", alpha=0.3)
ax.legend(fontsize=8)

ax = axes[1]
days = [90, 180, 270, 360]
for key, label, ls in [
        ("prostate_B_continuous", "前列腺 B 持续", "-"),
        ("prostate_D_continuous", "前列腺 D 持续", "-"),
        ("prostate_F_continuous", "前列腺 F 持续", "-"),
        ("lung_B_continuous", "肺 B 持续", "--"),
        ("liver_B_5on2off", "肝 B 5给2停", "--")]:
    row = R["durability_360d"][key]
    ax.plot(days, [row[f"tol_{d}d"] * 100 for d in days],
            marker="o", linestyle=ls, label=label)
ax.axhline(50, color="gray", linestyle="--", linewidth=1)
ax.set_xticks(days)
ax.set_xlabel("天")
ax.set_ylabel("可耐受闭环 (%)")
ax.set_title("(b) 360天耐久复核：可耐受闭环 90→360天")
ax.grid(alpha=0.3)
ax.legend(fontsize=8)
fig.suptitle("b07 图2：癌种分层是否多提供信息 + 360天耐久性", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.90])
fig.savefig(os.path.join(OUTDIR, "b07_fig2_modifier_and_durability.png"), dpi=150)
plt.close(fig)
print("wrote figures")
