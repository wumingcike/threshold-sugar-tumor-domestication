"""v22 figures: (1) per-profile tolerable closure, continuous, multiplicative form;
(2) grid: tolerable closure by HK2 eff and PKM2 mode + K-split for dual_inh, both forms.
Data read from results.json (no re-simulation)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
plt.rcParams["font.family"] = "Noto Sans CJK JP"
plt.rcParams["axes.unicode_minus"] = False

R = json.load(open("results.json"))
P = R["V22_P_profiles_continuous_mult"]
profiles = ["A", "B", "C", "D", "E", "F"]
arms = ["mono", "hk06", "pkm_inh06", "pkm_act06", "dual_inh", "dual_act", "triple_v4"]
labels = {"mono": "糖单药", "hk06": "糖+HK2", "pkm_inh06": "糖+PKM2抑制",
          "pkm_act06": "糖+PKM2激活", "dual_inh": "糖+HK2+PKM2抑制",
          "dual_act": "糖+HK2+PKM2激活", "triple_v4": "v4三药基准"}
colors = {"mono": "#999999", "hk06": "#7ba7c9", "pkm_inh06": "#4a7fb5",
          "pkm_act06": "#c9a227", "dual_inh": "#b03030", "dual_act": "#e07020",
          "triple_v4": "#2e6b34"}

fig, ax = plt.subplots(figsize=(11, 5.2))
x = np.arange(len(profiles))
w = 0.11
for i, a in enumerate(arms):
    vals = [P[pk][a]["tolerable_closure_90d"] * 100 for pk in profiles]
    ax.bar(x + (i - 3) * w, vals, w, label=labels[a], color=colors[a])
ax.set_xticks(x)
ax.set_xticklabels([f"{pk}画像" for pk in profiles])
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_title("v22 分画像可耐受闭环（持续给药，相乘形式，n=250/臂）\n双堵-抑制只在 B 画像打平三药，A/E 画像归零")
ax.set_ylim(0, 38)
ax.axhline(31.6, color="#2e6b34", ls="--", lw=1)
ax.text(5.45, 32.5, "v4最佳 31.6%（A, 5给2停）", ha="right", fontsize=8, color="#2e6b34")
ax.legend(fontsize=8, ncol=2, loc="upper left")
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig("v22_fig1_profiles.png", dpi=150)
print("wrote v22_fig1_profiles.png")

G = R["V22_G_grid"]
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
# left: grid tolerable closure by HK2 eff, PKM2 mode, mult, continuous
for pm, lab, c in [(0, "PKM2 无", "#999999"), (1, "PKM2 抑制", "#b03030"), (2, "PKM2 激活", "#c9a227")]:
    vals = [G["mult"][f"hk{eh}_pkm{pm}_s2"]["tolerable_closure_90d"] * 100 for eh in (0.0, 0.3, 0.6, 0.9)]
    axes[0].plot((0.0, 0.3, 0.6, 0.9), vals, "o-", label=lab, color=c)
axes[0].set_xlabel("HK2 抑制药效 eff_hk")
axes[0].set_ylabel("可耐受闭环 90天 (%)")
axes[0].set_title("网格：HK2 剂量 × PKM2 档\n（相乘，持续，n=9/格）")
axes[0].set_ylim(-2, 38)
axes[0].legend(fontsize=8)
axes[0].grid(alpha=0.3)
# right: K-split, dual_inh only, mult vs add, tolerable closure
ks = ["0.05", "0.15", "0.3"]
mult = [G["mult"]["by_K_cont"][f"K{k}_dual_inh_only"]["tolerable_closure_90d"] * 100 for k in ks]
add = [G["add"]["by_K_cont"][f"K{k}_dual_inh_only"]["tolerable_closure_90d"] * 100 for k in ks]
xx = np.arange(3)
axes[1].bar(xx - 0.18, mult, 0.36, label="相乘", color="#b03030")
axes[1].bar(xx + 0.18, add, 0.36, label="相加", color="#4a7fb5")
axes[1].set_xticks(xx)
axes[1].set_xticklabels([f"K={k}" for k in ks])
axes[1].set_ylabel("可耐受闭环 90天 (%)")
axes[1].set_title("网格：双堵-抑制按 K 分层\n（持续；全部可耐受收益只来自 K=0.30）")
axes[1].set_ylim(0, 110)
axes[1].legend(fontsize=8)
axes[1].grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig("v22_fig2_grid.png", dpi=150)
print("wrote v22_fig2_grid.png")
