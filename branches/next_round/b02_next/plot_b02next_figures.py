"""b02_next 绘图：图 1 E_N 全图；图 2 E_N vs R 定量比较；图 3 C 画像保 E_T。"""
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
plt.rcParams["font.family"] = "Noto Sans CJK JP"
plt.rcParams["axes.unicode_minus"] = False

HERE = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(HERE, "results.json"), encoding="utf-8"))

LABELS = {"A": "A 老年体弱慢生长", "B": "B 术后残留", "C": "C 转移快生长",
          "D": "D 肝肾功能不全", "E": "E 只能耐受低毒", "F": "F 年轻长期控制"}
COLORS = {"A": "#8B6914", "B": "#1f77b4", "C": "#d62728",
          "D": "#2ca02c", "E": "#9467bd", "F": "#ff7f0e"}
EN_GRID = [0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.65, 0.80, 1.00]


def tol(pk, et, en, sched):
    return r["arms"][pk][f"ET{et:g}_EN{en:g}_s{sched}"]["tolerable_closure_90d"] * 100


# ---------------- 图 1：E_N 全图（E_T=5 固定），三种办法的 E_N 区间 ----------------
fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.4), sharey=True)
for ax, sched, title in ((axes[0], 2, "持续给药（E_T=5 固定）"),
                         (axes[1], 3, "5给2停（E_T=5 固定）")):
    # 三种办法的 E_N 区间（v09 假设范围）
    ax.axvspan(0.5, 1.0, color="#d62728", alpha=0.06)
    ax.axvspan(0.2, 0.5, color="#1f77b4", alpha=0.08)
    ax.axvspan(0.1, 0.5, color="#2ca02c", alpha=0.05)
    ax.text(0.70, 102, "转运体\nE_N 0.5–1.0", ha="center", va="top", fontsize=8, color="#a02020")
    ax.text(0.32, 102, "前药\nE_N 0.2–0.5", ha="center", va="top", fontsize=8, color="#1f4e79")
    ax.text(0.14, 102, "靶向\nE_N 0.1–0.5", ha="center", va="top", fontsize=8, color="#1a6b1a")
    ax.axvline(0.2, color="gray", ls=":", lw=1)
    ax.text(0.2, 4, "E_N=0.2\n（前药上限）", fontsize=8, color="gray", ha="right", va="bottom")
    for pk in "ABCDEF":
        ys = [tol(pk, 5.0, en, sched) for en in EN_GRID]
        ax.plot(EN_GRID, ys, "-o", ms=4.5, lw=1.6, color=COLORS[pk],
                label=LABELS[pk], markerfacecolor="white", markeredgewidth=1.5)
    ax.axhline(50, color="gray", ls="--", lw=1)
    ax.axhline(80, color="gray", ls="--", lw=1)
    ax.text(0.052, 52, "50%", fontsize=9, color="gray")
    ax.text(0.052, 82, "80%", fontsize=9, color="gray")
    ax.set_xscale("log")
    ax.set_xlim(0.045, 1.1)
    ax.set_ylim(0, 108)
    ax.set_xlabel("E_N（正常组织暴露系数，越小越好）")
    ax.set_title(title, fontsize=11)
    ax.grid(True, alpha=0.25)
axes[0].set_ylabel("90 天可耐受闭环（%）")
axes[1].legend(fontsize=8.5, loc="lower left", framealpha=0.9)
fig.suptitle("图 1：E_N 全图——以 E_N 为第一横轴（E_T=5 固定，每点 n=300）",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(HERE, "b02next_fig1_EN_map.png"), dpi=150)
plt.close(fig)

# ---------------- 图 2：E_N vs R 定量比较（5给2停） ----------------
fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))
# 左：固定 R=10，三种拆分（分组柱）
ax = axes[0]
splits = [(5.0, 0.50, "(5, 0.5)\n重 E_T"), (3.1622776601683795, 0.31622776601683794, "(3.16, 0.32)\n均衡"),
          (2.0, 0.20, "(2, 0.2)\n重 E_N")]
x = np.arange(6)
w = 0.26
for i, (et, en, lab) in enumerate(splits):
    ys = [tol(pk, et, en, 3) for pk in "ABCDEF"]
    ax.bar(x + (i - 1) * w, ys, w, label=f"R=10 {lab}")
ax.axhline(50, color="gray", ls="--", lw=1)
ax.set_xticks(x)
ax.set_xticklabels(["A", "B", "C", "D", "E", "F"])
ax.set_ylabel("90 天可耐受闭环（%）")
ax.set_title("固定 R=10、只变拆分（5给2停）\n同一 R，三种拆分结果不同", fontsize=11)
ax.legend(fontsize=8.5)
ax.grid(True, axis="y", alpha=0.25)
ax.set_ylim(0, 100)
# 右：固定 E_N 变 R——六画像均值 ± 极差带
ax = axes[1]
for en, ets, color, lab in (
        (0.20, [1.0, 2.0, 3.0, 5.0, 10.0], "#1f77b4", "固定 E_N=0.2（R 5→50）"),
        (0.50, [1.0, 2.0, 5.0], "#d62728", "固定 E_N=0.5（R 2→10）")):
    Rs = [et / en for et in ets]
    mat = np.array([[tol(pk, et, en, 3) for et in ets] for pk in "ABCDEF"])
    ax.plot(Rs, mat.mean(axis=0), "-o", ms=5, lw=1.8, color=color, label=lab)
    ax.fill_between(Rs, mat.min(axis=0), mat.max(axis=0), color=color, alpha=0.15)
ax.axhline(50, color="gray", ls="--", lw=1)
ax.axhline(80, color="gray", ls="--", lw=1)
ax.set_xlabel("R = E_T / E_N")
ax.set_ylabel("90 天可耐受闭环（%）")
ax.set_title("固定 E_N、只升 R（5给2停）\n实线=六画像均值，色带=画像极差", fontsize=11)
ax.legend(fontsize=8.5)
ax.grid(True, alpha=0.25)
ax.set_ylim(0, 100)
fig.suptitle("图 2：降 E_N 与升 R 的定量比较（每点 n=300）", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(HERE, "b02next_fig2_EN_vs_R.png"), dpi=150)
plt.close(fig)

# ---------------- 图 3：C 画像保 E_T ----------------
fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), sharey=True)
ET_GRID = [1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0]
for ax, en, title in ((axes[0], 0.50, "C 画像：E_N=0.5 不动，只升 E_T"),
                      (axes[1], 0.20, "C 画像：E_N=0.2 不动，只升 E_T")):
    for sched, ls, lab in ((3, "-", "可耐受闭环 5给2停"), (2, "--", "可耐受闭环 持续")):
        ys = [tol("C", et, en, sched) for et in ET_GRID]
        ax.plot(ET_GRID, ys, ls + "o", ms=5, lw=1.8, color="#d62728",
                label=lab, markerfacecolor="white", markeredgewidth=1.6)
    clo = [r["arms"]["C"][f"ET{et:g}_EN{en:g}_s3"]["closure_90d"] * 100 for et in ET_GRID]
    esc = [r["arms"]["C"][f"ET{et:g}_EN{en:g}_s3"]["escape_90d"] * 100 for et in ET_GRID]
    ax.plot(ET_GRID, clo, "-s", ms=4, lw=1.2, color="#1f77b4", label="闭环 5给2停")
    ax.plot(ET_GRID, esc, "-^", ms=4, lw=1.2, color="#ff7f0e", label="L 逃逸 5给2停")
    ax.axhline(50, color="gray", ls="--", lw=1)
    ax.axhline(80, color="gray", ls="--", lw=1)
    ax.text(1.05, 52, "50%", fontsize=9, color="gray")
    ax.text(1.05, 82, "80%", fontsize=9, color="gray")
    ax.axvline(10, color="gray", ls=":", lw=1)
    ax.text(10.4, 103, "E_T=10（v09 上限）", fontsize=8, color="gray", ha="left", va="top")
    ax.set_xscale("log")
    ax.set_xlim(0.9, 17)
    ax.set_ylim(0, 105)
    ax.set_xlabel("E_T（肿瘤富集系数）")
    ax.set_title(title, fontsize=11)
    ax.grid(True, alpha=0.25)
axes[0].set_ylabel("90 天（%）")
axes[0].legend(fontsize=8.5, loc="lower right", framealpha=0.9)
fig.suptitle("图 3：C 画像保 E_T 专项——E_T 升到 15 的收益（每点 n=300）", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(HERE, "b02next_fig3_C_rescue_ET.png"), dpi=150)
plt.close(fig)

print("WROTE 3 figures")
