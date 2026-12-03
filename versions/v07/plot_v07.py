"""v07 绘图：图 1 两幅。
左：画像随机抽样（每臂 n=100）90 天可耐受闭环率，分方案。
右：节律网格（每格 n=12：4 画像 × 3 alt）按 K 分层的可耐受闭环率，
    连续 vs 节律 d12——显示 K=0.15 的窄窗增益与 K=0.30 的疗效丢失。
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
_fp = font_manager.FontProperties(fname="/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
plt.rcParams["font.family"] = _fp.get_name()
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json")))

profiles = ["A", "B", "C", "D", "E", "F"]
labels = {"A": "A 老年慢生长", "B": "B 术后残留", "C": "C 转移快生长",
          "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期控制"}
regs = [("continuous", "持续给药", "#8a6d3b"),
        ("5on2off", "5给2停", "#1f77b4"),
        ("circadian_d12", "节律给药 Δ12h", "#2ca02c"),
        ("pulse_2x_3d", "脉冲 2x/3天", "#d62728"),
        ("pulse_3x_7d", "脉冲 3x/7天", "#9467bd")]

fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))

# ---- 左图：随机抽样可耐受闭环 ----
ax = axes[0]
x = np.arange(len(profiles))
w = 0.16
for i, (key, name, color) in enumerate(regs):
    vals = [r["profiles_random"][p][key]["tolerable_closure_90d"] * 100 for p in profiles]
    ax.bar(x + (i - 2) * w, vals, w, label=name, color=color)
ax.set_xticks(x)
ax.set_xticklabels([labels[p] for p in profiles], fontsize=9)
ax.set_ylabel("90天可耐受闭环率 (%)")
ax.set_ylim(0, 37)
ax.set_title("(a) 画像随机抽样：可耐受闭环率（每臂 n=100，三药基底）", fontsize=11)
ax.legend(fontsize=8, loc="upper right", frameon=False)
ax.spines[["top", "right"]].set_visible(False)
ax.axhline(31.6, color="gray", ls="--", lw=1)
ax.text(-0.4, 32.6, "v4 最佳 31.6%", ha="left", fontsize=8, color="gray")

# ---- 右图：节律网格按 K 分层 ----
import collections
agg = collections.defaultdict(lambda: {"n": 0, "tol": 0, "cl": 0})
for k, v in r["grid_circadian"].items():
    segs = k.split("_")
    K = segs[1]
    reg = "circadian_d12" if "d12" in k else ("continuous" if "continuous" in k else None)
    if reg is None:
        continue
    a = agg[(K, reg)]
    a["n"] += 1
    a["tol"] += v["tolerable_closure_90d"]
    a["cl"] += v["closure_90d"]
ax = axes[1]
Ks = ["K0.05", "K0.15", "K0.3"]
x = np.arange(len(Ks))
w = 0.35
for i, (reg, name, color) in enumerate([("continuous", "连续给药", "#8a6d3b"),
                                        ("circadian_d12", "节律给药 Δ12h", "#2ca02c")]):
    tol = [agg[(K, reg)]["tol"] / agg[(K, reg)]["n"] * 100 for K in Ks]
    cl = [agg[(K, reg)]["cl"] / agg[(K, reg)]["n"] * 100 for K in Ks]
    ax.bar(x + (i - 0.5) * w, tol, w, label=name + "（可耐受）", color=color)
    ax.plot(x + (i - 0.5) * w, cl, "o", color=color, ms=5)
ax.plot([], [], "o", color="black", label="圆点 = 闭环率（含毒性）")
ax.set_xticks(x)
ax.set_xticklabels(["K=0.05", "K=0.15", "K=0.30"])
ax.set_ylabel("可耐受闭环率 (%)")
ax.set_ylim(0, 105)
ax.set_title("(b) 节律网格按 K 分层（每格 n=12，单点格 n=1）", fontsize=11)
ax.legend(fontsize=8, loc="lower left", frameon=False)
ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v07_fig1_tolerable_closure.png"), dpi=150)
print("saved v07_fig1_tolerable_closure.png")
