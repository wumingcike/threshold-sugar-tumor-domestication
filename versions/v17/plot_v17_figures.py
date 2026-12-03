"""v17 绘图：图1 分画像可耐受闭环（五臂对照）；图2 FASN vs FAO 直接对照 + K 分层。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
plt.rcParams["font.family"] = "Noto Sans CJK JP"
plt.rcParams["axes.unicode_minus"] = False
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
res = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))

profiles = ["A", "B", "C", "D", "E", "F"]
arms = ["mono", "dual_fao", "dual_fasn", "triple_v4", "triple_fasn"]
labels = {"mono": "糖单药", "dual_fao": "糖+FAO", "dual_fasn": "糖+FASN",
          "triple_v4": "v4三药\n(糖+自噬+FAO)", "triple_fasn": "糖+自噬+FASN"}
colors = {"mono": "#9e9e9e", "dual_fao": "#2e7d32", "dual_fasn": "#c62828",
          "triple_v4": "#1565c0", "triple_fasn": "#ef6c00"}

fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))

# ---- 图1：分画像可耐受闭环 ----
ax = axes[0]
x = np.arange(len(profiles))
w = 0.16
for i, arm in enumerate(arms):
    vals = [res["V17_P_profiles_continuous"][p][arm]["tolerable_closure_90d"] * 100
            for p in profiles]
    ax.bar(x + (i - 2) * w, vals, w, label=labels[arm], color=colors[arm])
ax.axhline(31.6, color="#1565c0", ls="--", lw=1)
ax.text(0.05, 33.2, "v4最佳 31.6%（A, 5给2停）", ha="left", fontsize=8, color="#1565c0")
ax.set_xticks(x)
ax.set_xticklabels(["A\n老年慢生长", "B\n术后残留", "C\n转移快生长",
                    "D\n肝肾不全", "E\n低毒耐受", "F\n年轻长期"])
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_title("图1 分画像可耐受闭环：FASN 臂全面落后于 FAO 臂", fontsize=11)
ax.set_ylim(0, 38)
ax.legend(fontsize=8, loc="upper right")
ax.grid(axis="y", alpha=0.3)

# ---- 图2：左半：dual 对照；右半：K 分层 ----
ax = axes[1]
# 左：dual_fasn vs dual_fao 可耐受闭环（分画像）
x2 = np.arange(len(profiles))
w2 = 0.35
vfao = [res["V17_P_profiles_continuous"][p]["dual_fao"]["tolerable_closure_90d"] * 100
        for p in profiles]
vfasn = [res["V17_P_profiles_continuous"][p]["dual_fasn"]["tolerable_closure_90d"] * 100
         for p in profiles]
ax.bar(x2 - w2 / 2, vfao, w2, label="糖+FAO（堵氧化）", color="#2e7d32")
ax.bar(x2 + w2 / 2, vfasn, w2, label="糖+FASN（堵合成）", color="#c62828")
ax.set_xticks(x2)
ax.set_xticklabels(profiles)
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_title("图2 FASN vs FAO 直接对照：FAO 在 6/6 画像胜出", fontsize=11)
ax.set_ylim(0, 32)
ax.legend(fontsize=8)
ax.grid(axis="y", alpha=0.3)
for i, (a, b) in enumerate(zip(vfao, vfasn)):
    ax.text(i, max(a, b) + 1.0, f"FAO 胜\n+{a - b:.1f}pp", ha="center", fontsize=7.5, color="#2e7d32")

plt.tight_layout()
plt.savefig(os.path.join(OUTDIR, "v17_fig1_tolerable_fasn_vs_fao.png"), dpi=150)
print("WROTE v17_fig1_tolerable_fasn_vs_fao.png")

# ---- 图2（单独一张）：K 分层 + 剂量饱和 ----
fig2, axes2 = plt.subplots(1, 2, figsize=(12, 4.8))
ax = axes2[0]
Ks = ["K0.05", "K0.15", "K0.3"]
xk = np.arange(len(Ks))
for arm, col, lab in [("triple_v4", "#1565c0", "v4三药"),
                      ("triple_fasn", "#ef6c00", "糖+自噬+FASN"),
                      ("dual_fasn", "#c62828", "糖+FASN"),
                      ("dual_fao", "#2e7d32", "糖+FAO")]:
    vals = [res["V17_G_grid"]["by_K_cont"][arm][k]["closure_90d"] * 100 for k in Ks]
    ax.plot(xk, vals, "o-", color=col, label=lab)
ax.set_xticks(xk)
ax.set_xticklabels(["K=0.05", "K=0.15", "K=0.30"])
ax.set_ylabel("闭环 90天 (%)，网格 r=1.0 持续给药")
ax.set_title("K 分层：FASN 打不开 K=0.30 这个唯一不毒格", fontsize=11)
ax.set_ylim(-5, 105)
ax.legend(fontsize=8)
ax.grid(alpha=0.3)
ax.annotate("v4三药在 K=0.30\n闭环 66.7% 且毒性 0%", xy=(2, 66.7), xytext=(0.35, 82),
            fontsize=8, color="#1565c0",
            arrowprops=dict(arrowstyle="->", color="#1565c0"))

ax = axes2[1]
effs = ["eff0.0", "eff0.3", "eff0.6", "eff0.9"]
xe = np.arange(len(effs))
cl = [res["V17_G_grid"]["by_eff_fasn_cont"][e]["closure_90d"] * 100 for e in effs]
tol = [res["V17_G_grid"]["by_eff_fasn_cont"][e]["tolerable_closure_90d"] * 100 for e in effs]
ax.plot(xe, cl, "o-", color="#c62828", label="闭环")
ax.plot(xe, tol, "s--", color="#9e9e9e", label="可耐受闭环")
ax.set_xticks(xe)
ax.set_xticklabels(["eff=0", "eff=0.3", "eff=0.6", "eff=0.9"])
ax.set_ylabel("90天 (%)，网格")
ax.set_title("FASN 剂量反应：eff 0.3 后即饱和，可耐受恒为 0", fontsize=11)
ax.set_ylim(-5, 105)
ax.legend(fontsize=8)
ax.grid(alpha=0.3)

plt.tight_layout()
plt.savefig(os.path.join(OUTDIR, "v17_fig2_K_split_dose.png"), dpi=150)
print("WROTE v17_fig2_K_split_dose.png")
