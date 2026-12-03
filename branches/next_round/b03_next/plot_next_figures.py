"""绘图：b03 下一轮深化。数据全部读 results.json，不重跑模拟。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(_HERE, "results.json"), encoding="utf-8") as f:
    R = json.load(f)

PROFILES = ["A", "B", "C", "D", "E", "F"]
LABELS = {"A": "A 老年慢", "B": "B 术后残留", "C": "C 转移快",
          "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期"}
COLORS = {"A": "#8c564b", "B": "#1f77b4", "C": "#d62728",
          "D": "#ff7f0e", "E": "#9467bd", "F": "#2ca02c"}
KGRID = R["K_fixed_grid"]
DAYS = [90, 180, 270, 365]

plt.rcParams.update({"font.size": 10, "axes.grid": True,
                     "grid.alpha": 0.3, "figure.dpi": 150,
                     "font.sans-serif": ["Noto Sans CJK JP", "DejaVu Sans"],
                     "axes.unicode_minus": False})

# ---------- 图 1：固定-K 扫描——超过双亲的 pp 数 vs K（倒 U 形窗） ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
for ax, sched, title in ((axes[0], "5on2off", "R4，5给2停，180 天"),
                         (axes[1], "continuous", "R4，持续给药，180 天")):
    for pk in PROFILES:
        row = R["k_scan_vs_parents"][f"{pk}_R4_{sched}_180d"]
        y = [row["by_K"][str(k)]["beats_both_pp"] for k in KGRID]
        ax.plot(KGRID, y, marker="o", ms=4, label=LABELS[pk], color=COLORS[pk])
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(5, color="gray", lw=0.8, ls="--")
    ax.axhspan(5, 65, color="green", alpha=0.06)
    for k, lab in ((0.12, "KRAS中位\n0.12"), (0.23, "双突变\n几何平均 0.23"),
                   (0.42, "IDH中位\n0.42")):
        ax.axvline(k, color="gray", lw=0.7, ls=":")
        ax.text(k, -58, lab, ha="center", va="bottom", fontsize=7.5, color="gray")
    ax.set_xscale("log")
    ax.set_xlim(0.045, 1.0)
    ax.set_ylim(-72, 65)
    ax.set_xlabel("固定 K（双突变阈值）")
    ax.set_title(title)
    ax.text(0.05, 58, "超过双亲 ≥5pp 的区域", fontsize=8, color="green")
axes[0].set_ylabel("KRAS+IDH 可耐受闭环 − 最好单亲（pp）")
axes[0].legend(fontsize=8, loc="lower left", ncol=2)
fig.suptitle("图 1：K 扫描——双突变优势只在倒 U 形窗内成立（180 天，R4）", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(_HERE, "b03_next_fig1_K_window.png"))
plt.close(fig)

# ---------- 图 2：(a) 耐久性；(b) 365 天四组合对照 ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
ax = axes[0]
for pk in PROFILES:
    s = R["kras_idh_mid"][pk]["R4"]["5on2off"]
    ax.plot(DAYS, [s[f"tolerable_closure_{d}d"] * 100 for d in DAYS],
            marker="o", ms=4, label=LABELS[pk] + "（KRAS+IDH）", color=COLORS[pk])
# 对照：IDH 单 B 画像的崩塌（虚线）
for pk, ls in (("B", "--"), ("D", "--")):
    s = R["single_parents"]["IDH"][pk]["R4"]["5on2off"]
    ax.plot(DAYS, [s[f"tolerable_closure_{d}d"] * 100 for d in DAYS],
            marker="x", ms=4, ls=ls, color=COLORS[pk],
            label=f"IDH 单 {pk}（对照，崩塌）")
ax.set_xlabel("天数")
ax.set_ylabel("可耐受闭环（%）")
ax.set_title("(a) 耐久性：KRAS+IDH 到 365 天不崩\n（R4，5给2停）")
ax.set_ylim(0, 105)
ax.legend(fontsize=7.5, loc="lower left", ncol=2)

ax = axes[1]
combos = [("kras_idh_mid", "KRAS+IDH"), ("tp53_kras", "TP53+KRAS"),
          ("idh_tp53", "IDH+TP53"), ("triple", "三突变")]
x = np.arange(len(PROFILES))
w = 0.18
for i, (ckey, lab) in enumerate(combos):
    vals = [R[ckey][pk]["R4"]["5on2off"]["tolerable_closure_365d"] * 100
            for pk in PROFILES]
    ax.bar(x + (i - 1.5) * w, vals, width=w, label=lab)
best_parent = [max(R["single_parents"][g][pk]["R4"]["5on2off"]["tolerable_closure_365d"]
                   for g in ("KRAS", "IDH", "TP53")) * 100 for pk in PROFILES]
ax.plot(x, best_parent, "kD-", ms=4, label="最好单亲")
ax.set_xticks(x)
ax.set_xticklabels(PROFILES)
ax.set_xlabel("画像")
ax.set_ylabel("可耐受闭环 365 天（%）")
ax.set_title("(b) 365 天：四个组合 vs 最好单亲\n（R4，5给2停）")
ax.set_ylim(0, 105)
ax.legend(fontsize=8, loc="upper left")
fig.suptitle("图 2：270/365 天耐久性与四组合对照", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(_HERE, "b03_next_fig2_durability.png"))
plt.close(fig)
print("wrote figures")
