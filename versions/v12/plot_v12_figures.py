"""绘图：读 results.json / v12_grid.npz，不重跑模拟。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager
for _f in ["/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
           "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"]:
    font_manager.fontManager.addfont(_f)
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["font.family"] = "Noto Sans CJK JP"
plt.rcParams["axes.unicode_minus"] = False

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))
g = np.load(os.path.join(OUTDIR, "v12_grid.npz"))

PROFILES = ["A", "B", "C", "D", "E", "F"]
ARMS = [("dual_auto", "糖+自噬 0.6", "#2c6e8f"),
        ("dual_ferro_fsp0", "糖+GPX4 0.6\nFSP1=0", "#b07a2a"),
        ("dual_ferro_fsp03", "糖+GPX4 0.6\nFSP1=0.3", "#c98a3a"),
        ("dual_ferro_fsp06", "糖+GPX4 0.6\nFSP1=0.6", "#e0aa6a"),
        ("combo_auto_ferro_fsp03", "糖+自噬+GPX4\nFSP1=0.3", "#7a4a8f"),
        ("triple_v4", "v4 三药\n(糖+自噬+FAO)", "#3a7d44")]
P1 = r["P1_profiles_continuous"]

# ---------- 图 1：分画像可耐受闭环（持续给药，90 天） ----------
fig, ax = plt.subplots(figsize=(11, 5.2))
x = np.arange(len(PROFILES))
w = 0.13
for i, (key, label, color) in enumerate(ARMS):
    vals = [P1[pk][key]["tolerable_closure_90d"] * 100 for pk in PROFILES]
    ax.bar(x + (i - 2.5) * w, vals, w, label=label, color=color)
    for xi, v in zip(x + (i - 2.5) * w, vals):
        if v >= 5:
            ax.text(xi, v + 0.8, f"{v:.1f}", ha="center", va="bottom", fontsize=6.5)
ax.set_xticks(x)
ax.set_xticklabels(["A\n老年慢生长", "B\n术后残留", "C\n转移快生长",
                    "D\n肝肾不全", "E\n低毒耐受", "F\n年轻长期"])
ax.set_ylabel("可耐受闭环 90 天 (%)")
ax.set_title("v12 分画像可耐受闭环（持续给药，n=500/臂）\n"
             "铁死亡在任何画像、任何 FSP1 档都不如自噬抑制；叠加臂也不如 v4 三药",
             fontsize=11)
ax.set_ylim(0, 32)
ax.legend(fontsize=7.5, ncol=3, loc="upper right")
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "fig1_v12_profiles.png"), dpi=150)
plt.close(fig)

# ---------- 图 2：(a) FSP1 剂量反应（C、F 画像闭环/可耐受）+ (b) 网格 K 分层 ----------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
ax = axes[0]
fsp = [0.0, 0.3, 0.6]
fsp_keys = ["dual_ferro_fsp0", "dual_ferro_fsp03", "dual_ferro_fsp06"]
for pk, marker, color in (("C", "o", "#a33c2a"), ("F", "s", "#2c6e8f")):
    cl = [P1[pk][k]["closure_90d"] * 100 for k in fsp_keys]
    to = [P1[pk][k]["tolerable_closure_90d"] * 100 for k in fsp_keys]
    ax.plot(fsp, cl, marker=marker, color=color, linestyle="-",
            label=f"{pk} 画像 闭环")
    ax.plot(fsp, to, marker=marker, color=color, linestyle="--",
            label=f"{pk} 画像 可耐受闭环")
# 自噬对照水平线（与 FSP1 无关）
ax.axhline(P1["C"]["dual_auto"]["closure_90d"] * 100, color="#a33c2a",
           linestyle=":", alpha=0.6, label="C 自噬对照闭环 42.0%")
ax.axhline(P1["F"]["dual_auto"]["closure_90d"] * 100, color="#2c6e8f",
           linestyle=":", alpha=0.6, label="F 自噬对照闭环 60.4%")
ax.set_xlabel("FSP1 代偿系数")
ax.set_ylabel("90 天 (%)")
ax.set_title("(a) FSP1 吃掉铁死亡收益\n(C、F 画像，持续给药)", fontsize=10)
ax.set_xticks(fsp)
ax.legend(fontsize=7)
ax.grid(alpha=0.3)

ax = axes[1]
# 网格 K 分层：铁死亡 eff0.6/fsp0.3（持续）vs v4 三药报告值（网格）
ks = ["0.05", "0.15", "0.30"]
ferro_cl, ferro_tol = [], []
for K in (0.05, 0.15, 0.30):
    m = (g["grid_K"] == K) & (g["grid_sched"] == 2) & \
        (g["grid_eff_ferro"] == 0.6) & (g["grid_fsp1"] == 0.3)
    ferro_cl.append(g["grid_closure90"][m].mean() * 100)
    ferro_tol.append(g["grid_tol90"][m].mean() * 100)
triple_cl = [100.0, 100.0, 66.7]   # v4 报告网格值（round4 §4.1）
triple_tol = [0.0, 0.0, 66.7]
x = np.arange(3)
w = 0.2
ax.bar(x - 1.5 * w, ferro_cl, w, label="铁死亡 闭环", color="#b07a2a")
ax.bar(x - 0.5 * w, ferro_tol, w, label="铁死亡 可耐受", color="#e0aa6a")
ax.bar(x + 0.5 * w, triple_cl, w, label="v4 三药 闭环", color="#3a7d44")
ax.bar(x + 1.5 * w, triple_tol, w, label="v4 三药 可耐受", color="#8fbf8f")
ax.set_xticks(x)
ax.set_xticklabels([f"K={k}" for k in ks])
ax.set_ylabel("网格 90 天 (%)")
ax.set_title("(b) 网格 K 分层：铁死亡打不开 K=0.30\n"
             "（每格 n=3，慎读；三药值为 v4 报告）", fontsize=10)
ax.legend(fontsize=7)
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "fig2_v12_fsp1_K.png"), dpi=150)
plt.close(fig)
print("WROTE fig1_v12_profiles.png fig2_v12_fsp1_K.png")
