"""b14 绘图: 图 1 分画像主比较; 图 2 稳健性 (递送是否让滴定更抗扰动)。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))
S1 = r["S1_profiles"]
PROFILES = ["A", "B", "C", "D", "E", "F"]
plt.rcParams["font.family"] = "Noto Sans CJK JP"  # 同一 TTC 含简体字形
plt.rcParams["axes.unicode_minus"] = False

# ---------------- 图 1: 分画像可耐受闭环 90 天 ----------------
arms = [
    ("titr_N_R1", "单滴定\n(N反馈, R1)", "#8a8a8a"),
    ("fixed_5on2off_R4", "单递送 R4\n(固定5给2停)", "#c9a227"),
    ("fixed_5on2off_R10", "单递送 R10\n(固定5给2停)", "#7a5c00"),
    ("titr_N_R4", "联合 R4\n(滴定+递送)", "#2e7d6f"),
    ("titr_N_R10", "联合 R10\n(滴定+递送)", "#123f38"),
]
x = np.arange(len(PROFILES))
w = 0.16
fig, ax = plt.subplots(figsize=(11, 5.2))
for i, (key, label, color) in enumerate(arms):
    vals = [S1[pk][key]["tolerable_closure_90d"] * 100 for pk in PROFILES]
    ax.bar(x + (i - 2) * w, vals, w, label=label, color=color)
    for xi, v in zip(x + (i - 2) * w, vals):
        ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", va="bottom", fontsize=7)
ax.axhline(50, color="#b00", ls="--", lw=1)
ax.text(5.6, 51, "50% 线", color="#b00", fontsize=8, ha="right")
ax.set_xticks(x)
ax.set_xticklabels(["A\n老年体弱", "B\n术后残留", "C\n转移快生长",
                    "D\n肝肾不全", "E\n低毒耐受", "F\n年轻长期"])
ax.set_ylabel("可耐受闭环 90 天 (%)")
ax.set_ylim(0, 100)
ax.set_title("b14 图 1: 联合 vs 单滴定 vs 单递送 —— 分画像可耐受闭环 (90 天, n=500/臂)")
ax.legend(fontsize=8, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.14))
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b14_fig1_joint_vs_single.png"), dpi=150)
plt.close(fig)

# ---------------- 图 2: 稳健性 ----------------
summ = r["S2_summary_mean_tol90"]
labels = ["干净\n(每周测)", "延迟 1 周", "每月测一次"]
fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
# 左: 六画像平均可耐受闭环随扰动变化
ax = axes[0]
x = np.arange(3)
w = 0.24
for i, dk in enumerate(["R1", "R4", "R10"]):
    s = summ[f"titr_N_{dk}"]
    vals = [s["clean_mean_tol90"] * 100,
            s["perturbations"]["delay1wk"]["mean_tol90"] * 100,
            s["perturbations"]["monthly"]["mean_tol90"] * 100]
    ax.bar(x + (i - 1) * w, vals, w, label=f"titr_N {dk}",
           color=["#8a8a8a", "#2e7d6f", "#123f38"][i])
    for xi, v in zip(x + (i - 1) * w, vals):
        ax.text(xi, v + 1.2, f"{v:.1f}", ha="center", va="bottom", fontsize=8)
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylabel("六画像平均可耐受闭环 90 天 (%)")
ax.set_ylim(0, 80)
ax.set_title("(a) 扰动下的绝对值: 联合仍最高,\n但掉幅更大 (R1 -8.7pp → R4 -10.8pp)")
ax.legend(fontsize=8)
# 右: 扰动后联合 vs 干净固定递送 (同一 R 档)
ax = axes[1]
cats = ["R4\n延迟1周", "R4\n每月测", "R10\n延迟1周", "R10\n每月测"]
joint = [summ["titr_N_R4"]["perturbations"]["delay1wk"]["mean_tol90"] * 100,
         summ["titr_N_R4"]["perturbations"]["monthly"]["mean_tol90"] * 100,
         summ["titr_N_R10"]["perturbations"]["delay1wk"]["mean_tol90"] * 100,
         summ["titr_N_R10"]["perturbations"]["monthly"]["mean_tol90"] * 100]
fixed_clean = [np.mean([S1[pk]["fixed_5on2off_R4"]["tolerable_closure_90d"]
                        for pk in PROFILES]) * 100] * 2 + \
              [np.mean([S1[pk]["fixed_5on2off_R10"]["tolerable_closure_90d"]
                        for pk in PROFILES]) * 100] * 2
x = np.arange(4)
ax.bar(x - 0.18, joint, 0.36, label="扰动后联合 (滴定+递送)", color="#2e7d6f")
ax.bar(x + 0.18, fixed_clean, 0.36, label="干净固定递送 (无滴定)", color="#c9a227")
for xi, v in zip(x - 0.18, joint):
    ax.text(xi, v + 1.2, f"{v:.1f}", ha="center", va="bottom", fontsize=8)
for xi, v in zip(x + 0.18, fixed_clean):
    ax.text(xi, v + 1.2, f"{v:.1f}", ha="center", va="bottom", fontsize=8)
ax.set_xticks(x)
ax.set_xticklabels(cats)
ax.set_ylabel("六画像平均可耐受闭环 90 天 (%)")
ax.set_ylim(0, 80)
ax.set_title("(b) 扰动后联合 vs 干净固定递送:\n延迟一周吃掉滴定的全部增量 (R10 档 -10.1pp)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b14_fig2_robustness.png"), dpi=150)
plt.close(fig)
print("wrote b14_fig1_joint_vs_single.png, b14_fig2_robustness.png")
