"""v08 figures: read results.json (no re-simulation)."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(HERE, "results.json"), encoding="utf-8"))
P1 = r["P1_profiles_continuous"]
P2 = r["P2_profiles_5on2off"]
G1K = r["G1_by_K_continuous_linear"]
PROFS = ["A", "B", "C", "D", "E", "F"]
LABELS = {"A": "A 老年慢生长", "B": "B 术后残留", "C": "C 转移快生长",
          "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期"}

from matplotlib import font_manager
for _f in ["/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
           "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"]:
    font_manager.fontManager.addfont(_f)
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["font.family"] = "Noto Sans CJK JP"
plt.rcParams["axes.unicode_minus"] = False

# ---- Fig 1: (a) tolerable closure by profile; (b) dose-response vs eff_g ----
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
ax = axes[0]
x = np.arange(len(PROFS)); w = 0.26
tri = [P1[p]["triple_linear"]["tolerable_closure_90d"] * 100 for p in PROFS]
q6l = [P1[p]["quad_g0.6_linear"]["tolerable_closure_90d"] * 100 for p in PROFS]
q6r = [P1[p]["quad_g0.6_rms"]["tolerable_closure_90d"] * 100 for p in PROFS]
ax.bar(x - w, tri, w, label="三药 (v4, 线性毒性)", color="#8c8c8c")
ax.bar(x, q6l, w, label="四药 g=0.6 (线性毒性)", color="#b03a2e")
ax.bar(x + w, q6r, w, label="四药 g=0.6 (次线性 rms 毒性)", color="#2e86ab")
ax.set_xticks(x); ax.set_xticklabels([LABELS[p] for p in PROFS], fontsize=9)
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_title("(a) 持续给药：四药 vs 三药可耐受闭环 (n=500/画像)", fontsize=11)
ax.set_ylim(0, 35); ax.legend(fontsize=8.5); ax.grid(axis="y", alpha=0.3)
for i, p in enumerate(PROFS):
    ax.text(i - w, tri[i] + 0.8, f"{tri[i]:.1f}", ha="center", fontsize=8)
    ax.text(i, q6l[i] + 0.8, f"{q6l[i]:.1f}", ha="center", fontsize=8)
    ax.text(i + w, q6r[i] + 0.8, f"{q6r[i]:.1f}", ha="center", fontsize=8)

ax = axes[1]
for p, mk in [("A", "o"), ("B", "s"), ("C", "^"), ("E", "D"), ("F", "v")]:
    arms = ["triple_linear", "quad_g0.3_linear", "quad_g0.6_linear", "quad_g0.9_linear"]
    ys = [P1[p][a]["tolerable_closure_90d"] * 100 for a in arms]
    ax.plot([0, 0.3, 0.6, 0.9], ys, marker=mk, label=LABELS[p])
ax.set_xlabel("第四药药效 eff_g (GLS 抑制强度)")
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_title("(b) 剂量反应：加 GLS 越强，可耐受闭环不升反降\n(持续给药，线性毒性；A 在 g≥0.3、E 在 g≥0.6 时跌至 0)", fontsize=11)
ax.set_ylim(0, 35); ax.legend(fontsize=8.5); ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig1_v08_profiles.png"), dpi=150)
plt.close(fig)

# ---- Fig 2: grid K-split + efficacy cube ----
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
ax = axes[0]
Ks = [0.05, 0.15, 0.30]
x = np.arange(len(Ks)); w = 0.26
for j, eg in enumerate([0.0, 0.6, 0.9]):
    tol = [G1K[f"K{K}_g{eg}"]["tolerable_closure_90d"] * 100 for K in Ks]
    clo = [G1K[f"K{K}_g{eg}"]["closure_90d"] * 100 for K in Ks]
    ax.bar(x + (j - 1) * w, tol, w, label=f"可耐受闭环 g={eg}")
    ax.plot(x + (j - 1) * w, clo, "k_", markersize=0)
ax.set_xticks(x); ax.set_xticklabels([f"K={K}" for K in Ks])
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_title("(a) 网格按 K 分层 (持续，线性毒性；每格 n=4)\n四药的收益只来自 K=0.30 这一格", fontsize=11)
ax.set_ylim(0, 110); ax.legend(fontsize=8.5, loc="upper left"); ax.grid(axis="y", alpha=0.3)
for j, eg in enumerate([0.0, 0.6, 0.9]):
    for i, K in enumerate(Ks):
        v = G1K[f"K{K}_g{eg}"]["tolerable_closure_90d"] * 100
        ax.text(i + (j - 1) * w, v + 2, f"{v:.0f}", ha="center", fontsize=8)

ax = axes[1]
G2 = r["G2_aggregated"]
combos = ["a0.0_f0.0_g0.0", "a0.0_f0.0_g0.6", "a0.0_f0.6_g0.0", "a0.0_f0.6_g0.6",
          "a0.6_f0.0_g0.0", "a0.6_f0.0_g0.6", "a0.6_f0.6_g0.0", "a0.6_f0.6_g0.6"]
names = ["单药", "糖+GLS", "糖+FAO", "糖+FAO+GLS",
         "糖+自噬", "糖+自噬+GLS", "三药", "四药"]
clo = [G2[c]["closure_90d"] * 100 for c in combos]
tol = [G2[c]["tolerable_closure_90d"] * 100 for c in combos]
xx = np.arange(len(combos))
ax.bar(xx - 0.2, clo, 0.4, label="闭环", color="#5b7fa6")
ax.bar(xx + 0.2, tol, 0.4, label="可耐受闭环", color="#2e86ab")
ax.set_xticks(xx); ax.set_xticklabels(names, fontsize=8.5, rotation=20, ha="right")
ax.set_ylabel("90天 (%)")
ax.set_title("(b) 药效组合立方 (持续，线性毒性；每组合 n=6 格)\nGLS 只在它是唯一第二药时有效", fontsize=11)
ax.set_ylim(0, 110); ax.legend(fontsize=8.5); ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig2_v08_grid.png"), dpi=150)
plt.close(fig)
print("WROTE fig1_v08_profiles.png, fig2_v08_grid.png")
