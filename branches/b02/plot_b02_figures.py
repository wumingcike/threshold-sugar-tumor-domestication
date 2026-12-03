"""分支 b02 绘图：图 1 R-ladder 曲线；图 2 R=10 拆分对照。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np

for _p in ("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
           "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"):
    if os.path.exists(_p):
        fm.fontManager.addfont(_p)
# 注：matplotlib 只读 TTC 的第一个 face，注册名为 "Noto Sans CJK JP"，
# 同一套 CJK 字形，包含本图用的简体中文。
plt.rcParams["font.family"] = "Noto Sans CJK JP"

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams["axes.unicode_minus"] = False

r = json.load(open(os.path.join(HERE, "results.json"), encoding="utf-8"))

R_ORDER = [1, 2, 4, 6, 10, 15, 25, 50, 100]
NEW_R = {2, 6, 10, 15}
LABELS = {
    "A": "A 老年体弱慢生长", "B": "B 术后残留", "C": "C 转移快生长",
    "D": "D 肝肾功能不全", "E": "E 只能耐受低毒", "F": "F 年轻长期控制",
}
COLORS = {"A": "#8B6914", "B": "#1f77b4", "C": "#d62728",
          "D": "#2ca02c", "E": "#9467bd", "F": "#ff7f0e"}

# ---------------- 图 1：可耐受闭环随 R 的变化 ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
for ax, sched, title in ((axes[0], 2, "持续给药"), (axes[1], 3, "5给2停")):
    for pk in "ABCDEF":
        ys = [r["ladder_profiles"][pk][f"R{R}"][f"sched{sched}"]
              ["tolerable_closure_90d"] * 100 for R in R_ORDER]
        ax.plot(R_ORDER, ys, "-o", ms=5, lw=1.6, color=COLORS[pk],
                label=LABELS[pk], markerfacecolor="white", markeredgewidth=1.6)
        # 新档（R=2,6,10,15）用实心大圆点标出
        xs_new = [R for R in R_ORDER if R in NEW_R]
        ys_new = [r["ladder_profiles"][pk][f"R{R}"][f"sched{sched}"]
                  ["tolerable_closure_90d"] * 100 for R in xs_new]
        ax.plot(xs_new, ys_new, "o", ms=7, color=COLORS[pk])
    ax.axhline(50, color="gray", ls="--", lw=1)
    ax.axhline(40, color="gray", ls=":", lw=1)
    ax.text(1.05, 51.5, "50%", fontsize=9, color="gray")
    ax.text(1.05, 41.5, "40%", fontsize=9, color="gray")
    ax.set_xscale("log")
    ax.set_xticks(R_ORDER)
    ax.set_xticklabels([str(x) for x in R_ORDER])
    ax.set_xlabel("选择性比 R = E_T / E_N（对数轴）")
    ax.set_title(title)
    ax.set_ylim(0, 105)
    ax.grid(True, which="major", alpha=0.25)
axes[0].set_ylabel("可耐受闭环 90天（%）")
axes[1].legend(fontsize=9, loc="lower right", framealpha=0.9)
fig.suptitle("b02：分画像可耐受闭环随 R 的变化（每点 n=300；实心点为本分支新档 R=2, 6, 10, 15）",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(HERE, "b02_fig1_tol_vs_R.png"), dpi=150)
plt.close(fig)

# ---------------- 图 2：R=10 三拆分对照 ----------------
splits = [("R10_ET5_EN0.5", "(5, 0.5)\nv09 D3 重 E_T"),
          ("R10_interp", "(3.16, 0.316)\nb02 插值"),
          ("R10_ET2_EN0.2", "(2, 0.2)\n重 E_N")]
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
x = np.arange(6)
w = 0.26
for ax, sched, title in ((axes[0], 2, "持续给药"), (axes[1], 3, "5给2停")):
    for i, (key, lab) in enumerate(splits):
        ys = [r["decomp_R10_profiles"][pk][key][f"sched{sched}"]
              ["tolerable_closure_90d"] * 100 for pk in "ABCDEF"]
        ax.bar(x + (i - 1) * w, ys, w, label=lab)
    ax.axhline(50, color="gray", ls="--", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels(list("ABCDEF"))
    ax.set_xlabel("患者画像")
    ax.set_title(title)
    ax.set_ylim(0, 100)
    ax.grid(axis="y", alpha=0.25)
axes[0].set_ylabel("可耐受闭环 90天（%）")
axes[1].legend(fontsize=9, loc="lower right", framealpha=0.9)
fig.suptitle("b02：同一 R=10，三种 (E_T, E_N) 拆分的可耐受闭环——R 本身解释不了结果",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(HERE, "b02_fig2_R10_decomposition.png"), dpi=150)
plt.close(fig)
print("WROTE b02_fig1_tol_vs_R.png, b02_fig2_R10_decomposition.png")
