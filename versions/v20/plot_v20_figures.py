"""v20 figures: read results.json (no re-simulation)."""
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
G1K = r["G1_by_K_continuous"]
PROFS = ["A", "B", "C", "D", "E", "F"]
LABELS = {"A": "A 老年慢生长", "B": "B 术后残留", "C": "C 转移快生长",
          "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期"}

from matplotlib import font_manager
for _f in ["/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
           "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"]:
    if os.path.exists(_f):
        font_manager.fontManager.addfont(_f)
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["font.family"] = "Noto Sans CJK JP"
plt.rcParams["axes.unicode_minus"] = False

# ---- Fig 1: profiles + dose response ----
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
ax = axes[0]
x = np.arange(len(PROFS)); w = 0.26
tri = [P1[p]["triple_v4"]["tolerable_closure_90d"] * 100 for p in PROFS]
trn = [P1[p]["trans_t0.6_b0.05"]["tolerable_closure_90d"] * 100 for p in PROFS]
enz = [P1[p]["enzyme_g0.6"]["tolerable_closure_90d"] * 100 for p in PROFS]
ax.bar(x - w, tri, w, label="三药 (v4)", color="#8c8c8c")
ax.bar(x, trn, w, label="转运 t=0.6 (beta_t=0.05)", color="#2e86ab")
ax.bar(x + w, enz, w, label="酶抑制 g=0.6 (v08, beta_g=0.15)", color="#b03a2e")
ax.set_xticks(x); ax.set_xticklabels([LABELS[p] for p in PROFS], fontsize=9)
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_title("(a) 持续给药：转运 vs 酶 vs 三药 (n=500/画像)\n转运只在 C 画像微升，A 画像大跌", fontsize=11)
ax.set_ylim(0, 35); ax.legend(fontsize=8.5); ax.grid(axis="y", alpha=0.3)
for i in range(len(PROFS)):
    ax.text(i - w, tri[i] + 0.8, f"{tri[i]:.1f}", ha="center", fontsize=8)
    ax.text(i, trn[i] + 0.8, f"{trn[i]:.1f}", ha="center", fontsize=8)
    ax.text(i + w, enz[i] + 0.8, f"{enz[i]:.1f}", ha="center", fontsize=8)

ax = axes[1]
for p, mk in [("A", "o"), ("B", "s"), ("C", "^"), ("E", "D"), ("F", "v")]:
    arms = ["triple_split", "trans_t0.3_b0.05", "trans_t0.6_b0.05", "trans_t0.9_b0.05"]
    ys = [P1[p][a]["tolerable_closure_90d"] * 100 for a in arms]
    ax.plot([0, 0.3, 0.6, 0.9], ys, marker=mk, label=LABELS[p])
ax.set_xlabel("ASCT2 转运抑制药效 eff_t")
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_title("(b) 剂量反应：转运越强，A/E 画像可耐受闭环越低\n(持续给药，beta_t=0.05；A 在 t=0.9 时跌至 0)", fontsize=11)
ax.set_ylim(0, 35); ax.legend(fontsize=8.5); ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig1_v20_profiles.png"), dpi=150)
plt.close(fig)

# ---- Fig 2: grid K-split + efficacy cube ----
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
ax = axes[0]
Ks = [0.05, 0.15, 0.30]
x = np.arange(len(Ks)); w = 0.26
# tolerable at eff 0.6, continuous; baselines: transport t0 (split triple), enzyme g0 (v4 triple)
for j, (key, lab, col) in enumerate([
        ("t0.0", "转运基线 (分拆三药)", "#8c8c8c"),
        ("t0.6", "转运 t=0.6", "#2e86ab"),
        ("g0.6", "酶抑制 g=0.6", "#b03a2e")]):
    tol = [G1K[f"K{K}_{key}"]["tolerable_closure_90d"] * 100 for K in Ks]
    ax.bar(x + (j - 1) * w, tol, w, label=lab, color=col)
    for i, K in enumerate(Ks):
        ax.text(i + (j - 1) * w, tol[i] + 2, f"{tol[i]:.0f}", ha="center", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels([f"K={K}" for K in Ks])
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_title("(a) 网格按 K 分层 (持续给药；每格 n=4)\n收益只来自 K=0.30，且酶抑制绝对值更高", fontsize=11)
ax.set_ylim(0, 115); ax.legend(fontsize=8.5, loc="upper left"); ax.grid(axis="y", alpha=0.3)

ax = axes[1]
G2 = r["G2_aggregated"]
combos = ["mono", "fao_only", "trans_only", "fao_trans",
          "auto_only", "auto_trans", "triple_split", "quad_trans", "quad_enzyme"]
names = ["单药", "糖+FAO", "糖+转运", "糖+FAO+转运",
         "糖+自噬", "糖+自噬+转运", "分拆三药", "四药-转运", "四药-酶"]
clo = [G2[c]["closure_90d"] * 100 for c in combos]
tol = [G2[c]["tolerable_closure_90d"] * 100 for c in combos]
xx = np.arange(len(combos))
ax.bar(xx - 0.2, clo, 0.4, label="闭环", color="#5b7fa6")
ax.bar(xx + 0.2, tol, 0.4, label="可耐受闭环", color="#2e86ab")
ax.set_xticks(xx); ax.set_xticklabels(names, fontsize=8.5, rotation=25, ha="right")
ax.set_ylabel("90天 (%)")
ax.set_title("(b) 药效组合立方 (持续给药；每组合 n=6 格)\n四药-酶 100%/33.3% > 四药-转运 83.3%/16.7%", fontsize=11)
ax.set_ylim(0, 115); ax.legend(fontsize=8.5); ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig2_v20_grid.png"), dpi=150)
plt.close(fig)
print("WROTE fig1_v20_profiles.png, fig2_v20_grid.png")
