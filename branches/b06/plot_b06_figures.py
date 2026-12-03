"""分支 b06 绘图：从 results.json 生成 3 张图（不重跑模拟）。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json")))
PROFILES = ["A", "B", "C", "D", "E", "F"]
LABELS = {"A": "A 老年体弱", "B": "B 术后残留", "C": "C 转移快生长",
          "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期"}
SCEN = [("mild", "轻度\nc=0.02, d=0.9"), ("moderate", "中度\nc=0.1, d=0.5"),
        ("severe", "重度\nc=0.2, d=0.3")]
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK SC", "Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

# ---------- 图 1：三档压力场景 x R=4/25，分画像可耐受闭环（5给2停） ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
for ax, R in zip(axes, (4, 25)):
    x = np.arange(6)
    w = 0.24
    for i, (sk, lab) in enumerate(SCEN):
        vals = [r["G1_scenarios"][p][sk][f"R{R}"]["sched3"]["tolerable_closure_90d"] * 100
                for p in PROFILES]
        ax.bar(x + (i - 1) * w, vals, w, label=lab)
    ax.axhline(50, color="red", ls="--", lw=1, label="50% 线")
    ax.set_xticks(x)
    ax.set_xticklabels([LABELS[p] for p in PROFILES], fontsize=9)
    ax.set_title(f"R={R}，5给2停", fontsize=11)
    ax.set_ylim(0, 105)
    ax.set_ylabel("可耐受闭环 90 天 (%)")
    ax.grid(axis="y", alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")
fig.suptitle("b06 图1：三档压力场景下分画像可耐受闭环（每臂 n=200）", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUTDIR, "b06_fig1_scenarios.png"), dpi=150)
plt.close(fig)

# ---------- 图 2：载体改进——c 从 0.1 降到 0.05 / 0.02 / 0（d=0.5，5给2停） ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
cvals = [0.1, 0.05, 0.02, 0.0]
for ax, R in zip(axes, (4, 25)):
    for p in PROFILES:
        vals = []
        for c in cvals:
            if c == 0.1:
                v = r["G1_scenarios"][p]["moderate"][f"R{R}"]["sched3"]["tolerable_closure_90d"]
            else:
                v = r["G2_carrier_improvement"][p][f"c{c:g}"][f"R{R}"]["sched3"]["tolerable_closure_90d"]
            vals.append(v * 100)
        marker = "o" if p in ("A", "E") else "s"
        lw = 2.2 if p in ("A", "E") else 1.4
        ax.plot(cvals, vals, marker=marker, lw=lw, label=LABELS[p])
    ax.axhline(50, color="red", ls="--", lw=1)
    ax.set_title(f"R={R}，d=0.5 固定，5给2停", fontsize=11)
    ax.set_xlabel("载体毒性系数 c")
    ax.set_ylabel("可耐受闭环 90 天 (%)")
    ax.set_ylim(-5, 105)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="best")
fig.suptitle("b06 图2：载体改进（c 降低）时可耐受闭环的回升——A、E 画像是断崖式恢复", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUTDIR, "b06_fig2_carrier_improvement.png"), dpi=150)
plt.close(fig)

# ---------- 图 3：临界扫描——max_R 可耐受闭环随 c（d=0.5）与随 d（c=0.1）的变化 ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), sharey=True)
cgrid = [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4]
ax = axes[0]
for p in PROFILES:
    vals = [r["G3_c_critical"]["by_profile"][p][f"c{c:g}"]["max_over_R"] * 100 for c in cgrid]
    ax.plot(cgrid, vals, marker="o", lw=1.6, label=LABELS[p])
ax.axhline(50, color="red", ls="--", lw=1)
ax.set_title("c 临界：d=0.5 固定，max_R 可耐受闭环", fontsize=11)
ax.set_xlabel("载体毒性系数 c")
ax.set_ylabel("max_R 可耐受闭环 90 天 (%)")
ax.set_ylim(-5, 105)
ax.grid(alpha=0.3)
ax.legend(fontsize=8, loc="best")
dgrid = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1]
ax = axes[1]
for p in PROFILES:
    vals = [r["G4_d_critical"]["by_profile"][p][f"d{d:g}"]["max_over_R"] * 100 for d in dgrid]
    ax.plot(dgrid, vals, marker="s", lw=1.6, label=LABELS[p])
ax.axhline(50, color="red", ls="--", lw=1)
ax.set_title("d 临界：c=0.1 固定，max_R 可耐受闭环", fontsize=11)
ax.set_xlabel("核心灌注折扣 d")
ax.grid(alpha=0.3)
ax.legend(fontsize=8, loc="best")
fig.suptitle("b06 图3：临界值扫描（5给2停，R∈{1,4,10,25} 取最优）", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(os.path.join(OUTDIR, "b06_fig3_critical_values.png"), dpi=150)
plt.close(fig)

print("WROTE 3 figures")
