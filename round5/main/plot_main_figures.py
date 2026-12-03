"""Round 5 主线绘图：读 main_results.json，画 3 张图。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(HERE, "main_figures")
os.makedirs(FIGDIR, exist_ok=True)
r = json.load(open(os.path.join(HERE, "main_results.json"), encoding="utf-8"))

plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})
PROF = ["A", "B", "C", "D", "E", "F"]
PROF_LABEL = {"A": "A elderly frail", "B": "B post-op residual",
              "C": "C fast metastatic", "D": "D hepatic/renal impairment",
              "E": "E low-toxicity only", "F": "F young long-term"}
COLORS = {"A": "#b03030", "B": "#2a7f2a", "C": "#7a4a9e", "D": "#2a6f8f",
          "E": "#c07a1a", "F": "#555555"}

# ---------------- 图 1：全现实关卡 ----------------
combos = r["section_A"]["combos"]
def K(c, d, h, en):
    return f"c{c}_d{d}_h{h}_EN{en}"

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
# 左：h=4, d=0.5 时，均值 tol365 随 c 变化，分 E_N 四线
cvals = [0.0, 0.05, 0.1, 0.2, 0.3]
for en, mk in [(0.1, "o"), (0.2, "s"), (0.35, "^"), (0.5, "D")]:
    ys = [combos[K(c, 0.5, 4, en)]["mean_tol365"] * 100 for c in cvals]
    ax[0].plot(cvals, ys, marker=mk, label=f"E_N={en}")
ax[0].axhline(80, color="gray", ls="--", lw=1)
ax[0].axhline(50, color="gray", ls=":", lw=1)
ax[0].set_xlabel("carrier toxicity c")
ax[0].set_ylabel("mean tolerable closure, 365d (%)")
ax[0].set_title("(a) h=4, d=0.5: mean vs c, by E_N")
ax[0].legend(fontsize=9)
ax[0].set_ylim(0, 100)
# 右：最好肿瘤角（h=6, E_N=0.1, d=0.9）下，分画像 tol365 随 c 变化
for pk in PROF:
    ys = [combos[K(c, 0.9, 6, 0.1)]["profiles"][pk]["tol365"] * 100 for c in cvals]
    ax[1].plot(cvals, ys, marker="o", color=COLORS[pk], label=PROF_LABEL[pk])
ax[1].axhline(80, color="gray", ls="--", lw=1)
ax[1].axhline(50, color="gray", ls=":", lw=1)
ax[1].set_xlabel("carrier toxicity c")
ax[1].set_ylabel("tolerable closure, 365d (%)")
ax[1].set_title("(b) best tumour corner (h=6, E_N=0.1, d=0.9)")
ax[1].legend(fontsize=8, loc="lower left")
ax[1].set_ylim(0, 105)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "main_fig1_gates.png"), dpi=150)
print("wrote main_fig1_gates.png")

# ---------------- 图 2：c 阈值曲线（C 节） ----------------
fig, ax = plt.subplots(figsize=(8.5, 4.6))
for pk in PROF:
    series = r["section_C"]["by_profile"][pk]
    xs = [d["c"] for d in series]
    ys = [d["tol365"] * 100 for d in series]
    ax.plot(xs, ys, marker="o", color=COLORS[pk], label=PROF_LABEL[pk])
ax.axhline(80, color="gray", ls="--", lw=1, label="80% line")
ax.axhline(50, color="gray", ls=":", lw=1, label="50% line")
ax.set_xlabel("carrier toxicity c (fixed 5on2off, R4, h=5, E_N coupled, d=1)")
ax.set_ylabel("tolerable closure, 365d (%)")
ax.set_title("c-threshold scan: tolerable closure at 365d vs carrier toxicity c")
ax.legend(fontsize=9, ncol=2)
ax.set_ylim(-5, 105)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "main_fig2_c_thresholds.png"), dpi=150)
print("wrote main_fig2_c_thresholds.png")

# ---------------- 图 3：给药形态对比（D 节） ----------------
D = r["section_D"]["arms"]
dosings = ["CONT", "5ON2OFF", "6ON1OFF", "3ON1OFF", "4ON3OFF", "2ON1OFF", "TITR"]
labels = ["continuous", "5on2off", "6on1off", "3on1off", "4on3off", "2on1off", "titration"]
clean = [D[f"{d}_clean"]["mean_tol365"] * 100 for d in dosings]
mod = [D[f"{d}_moderate_c0.1_d0.5"]["mean_tol365"] * 100 for d in dosings]
x = np.arange(len(dosings))
fig, ax = plt.subplots(figsize=(9.5, 4.6))
w = 0.38
ax.bar(x - w / 2, clean, w, label="clean (c=0, d=1)", color="#2a6f8f")
ax.bar(x + w / 2, mod, w, label="moderate pressure (c=0.1, d=0.5)", color="#c07a1a")
ax.axhline(80, color="gray", ls="--", lw=1)
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=20, ha="right")
ax.set_ylabel("mean tolerable closure, 365d (%)")
ax.set_title("Dosing-form comparison on the dual-component base (R4, h=5)")
ax.legend(fontsize=9)
ax.set_ylim(0, 105)
for xi, v in zip(x - w / 2, clean):
    ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", fontsize=8)
for xi, v in zip(x + w / 2, mod):
    ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "main_fig3_dosing.png"), dpi=150)
print("wrote main_fig3_dosing.png")
