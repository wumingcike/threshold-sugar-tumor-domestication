"""辅线绘图：图1 K 窗口 365 天曲线；图2 A 画像专属方案。数据只读 aux_results.json。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "Noto Sans CJK JP"  # matplotlib 字体库只索引到 JP 变体；统一汉字，字形通用
plt.rcParams["axes.unicode_minus"] = False

_HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(_HERE, "aux_results.json"), encoding="utf-8") as f:
    D = json.load(f)

KS = [0.12, 0.17, 0.23, 0.30, 0.35, 0.42, 0.50, 0.60]
KLAB = ["0.12", "0.17", "0.23", "0.3", "0.35", "0.42", "0.5", "0.6"]
PROFILES = ["A", "B", "C", "D", "E", "F"]
COLORS = {"A": "#8c8c8c", "B": "#1f77b4", "C": "#d62728", "D": "#2ca02c",
          "E": "#ff7f0e", "F": "#9467bd"}
NAMES = {"A": "A 老年体弱", "B": "B 术后残留", "C": "C 转移快生长",
         "D": "D 肝肾功能不全", "E": "E 低毒耐受", "F": "F 年轻长期控制"}

# ---- 图1：超过双亲 pp vs K（R4 5给2停，365 天，n=500/臂）----
fig, ax = plt.subplots(figsize=(9.5, 5.2))
ax.axhspan(0.17, 0.42, color="#ffe9a8", alpha=0.45, zorder=0)
ax.text(0.295, 68, "B–F 公共窗口\nK∈[0.17, 0.42]（365 天）", ha="center", va="top",
        fontsize=9, color="#7a5b00")
ax.axhline(5, color="black", lw=1.2, ls="--")
ax.axhline(0, color="black", lw=0.8)
ax.text(0.615, 7.5, "超过双亲 ≥5pp 线", fontsize=8, ha="right")
for pk in PROFILES:
    ys = [D["K_curve_365_R4_5on2off"][pk][k]["beats_both_pp"] for k in KLAB]
    ax.plot(KS, ys, "o-", color=COLORS[pk], label=NAMES[pk], lw=1.8, ms=5)
ax.set_xlabel("固定 K 值（KRAS+IDH 双突变，几何平均组合规则，其余参数 = b03 mid 抽样）")
ax.set_ylabel("超过最好单亲（可耐受闭环，365 天，百分点）")
ax.set_title("图1  K 窗口再加密：365 天 R4 5给2停，超过双亲 vs K（n=500/臂）",
             fontsize=11)
ax.set_xlim(0.10, 0.62)
ax.set_ylim(-70, 75)
ax.legend(ncol=3, fontsize=8.5, loc="lower left")
ax.grid(alpha=0.25)
fig.tight_layout()
fig.savefig(os.path.join(_HERE, "aux_figures", "aux_fig1_K_window_365.png"), dpi=150)
plt.close(fig)

# ---- 图2：A 画像专属方案（K=0.30，365 天，R4 5给2停基线对照）----
order = ["baseline_R4_5on2off", "R10_5on2off", "R50_5on2off", "R4_3on4off",
         "R4_5on9off", "R4_5on2off_dose0.7", "R4_5on2off_dose0.5", "R25_3on4off"]
labels = ["基线\nR4 5给2停", "换递送\nR10", "换递送\n假设 R50", "换给药\n3给4停",
          "换给药\n5给9停", "减量\nS0=0.7", "减量\nS0=0.5", "R25+\n3给4停"]
combo = [D["section_c_A_rescue"][v]["by_K"]["0.3"]["tol365"] * 100 for v in order]
parent = [D["section_c_A_rescue"][v]["best_parent_tol365"] * 100 for v in order]
beats = [D["section_c_A_rescue"][v]["by_K"]["0.3"]["beats_both_pp"] for v in order]
fig, ax = plt.subplots(figsize=(9.5, 5.0))
x = range(len(order))
ax.bar([i - 0.19 for i in x], combo, width=0.38, label="KRAS+IDH 双突变",
       color="#d62728")
ax.bar([i + 0.19 for i in x], parent, width=0.38, label="最好单亲（同条件）",
       color="#8c8c8c")
for i, b in enumerate(beats):
    ax.text(i, max(combo[i], parent[i]) + 2.5, f"{b:+.1f}pp",
            ha="center", fontsize=9,
            color="#1a7a1a" if b >= 5 else "#555555",
            fontweight="bold" if b >= 5 else "normal")
ax.axhline(100, color="black", lw=0.8, ls=":")
ax.set_xticks(list(x))
ax.set_xticklabels(labels, fontsize=9)
ax.set_ylabel("可耐受闭环 365 天（%）")
ax.set_title("图2  A 画像专属方案：K=0.30，365 天（n=500/臂；仅减量 S0=0.5 过 +5pp 线）",
             fontsize=11)
ax.set_ylim(0, 112)
ax.legend(fontsize=9)
ax.grid(axis="y", alpha=0.25)
fig.tight_layout()
fig.savefig(os.path.join(_HERE, "aux_figures", "aux_fig2_A_rescue.png"), dpi=150)
plt.close(fig)
print("figures done")
