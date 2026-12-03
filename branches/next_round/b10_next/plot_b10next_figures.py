"""绘图：b10-next 深化报告的图（3 张）。
图 1：R 档曲线（固定基底与滴定基底，均值 + 分画像）。
图 2：v15 两道关与鲁棒性（滴定基底 vs 固定基底在同一压力下的对照）。
图 3：消融再确认与往上叠（滴定 / 基因型分层）。
数据全部来自 results.json（真跑结果，不手写数字）。
"""

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))
pm = r["profile_means"]
PROFILES = ["A", "B", "C", "D", "E", "F"]
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3,
                     "axes.unicode_minus": False,
                     "font.family": "sans-serif",
                     "font.sans-serif": ["Noto Serif CJK JP", "Noto Sans CJK JP",
                                         "DejaVu Sans"]})

# ---------------- 图 1：R 档曲线 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
Rs = [2, 4, 6, 10]
for base, arms, marker, label in [
        ("fixed", ["F-R2", "F-R4", "F-R6", "F-R10"], "o", "固定 5给2停"),
        ("titrated", ["T-R2", "T-R4", "T-R6", "T-R10"], "s", "N 反馈滴定")]:
    y = [pm[a]["mean_tol90_all_profiles"] * 100 for a in arms]
    y180 = [pm[a]["mean_tol180_all_profiles"] * 100 for a in arms]
    ax.plot(Rs, y, marker=marker, label=f"{label}（90 天）")
    ax.plot(Rs, y180, marker=marker, linestyle="--", alpha=0.6,
            label=f"{label}（180 天）")
ax.set_xlabel("递送档 R（v09 档位）")
ax.set_ylabel("六画像均值可耐受闭环（%）")
ax.set_title("(a) R 档曲线：R=2 已站住，R=4 后边际递减")
ax.set_ylim(80, 100)
ax.set_xticks(Rs)
ax.legend(fontsize=8, loc="lower right")
ax.annotate("R4→R6 +1.0pp\nR6→R10 +0.0pp", xy=(6, 96.8), xytext=(6.6, 90.5),
            fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.8))
ax.annotate("R2→R4 +6.1pp", xy=(3, 92.8), xytext=(2.1, 84.5),
            fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.8))

ax = axes[1]
x = np.arange(6)
w = 0.2
for i, arm in enumerate(["F-R2", "F-R4", "F-R6", "F-R10"]):
    y = [pm[arm]["tolerable_closure_90d"][p] * 100 for p in PROFILES]
    ax.bar(x + (i - 1.5) * w, y, w, label=arm.replace("F-", "R"))
ax.set_xticks(x)
ax.set_xticklabels([f"{p}" for p in PROFILES])
ax.set_xlabel("画像")
ax.set_ylabel("可耐受闭环 90 天（%）")
ax.set_title("(b) 分画像：固定基底各 R 档（90 天）")
ax.set_ylim(0, 105)
ax.legend(fontsize=8, ncol=4, loc="lower left")
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b10next_fig1_Rcurve.png"), dpi=150)
plt.close(fig)

# ---------------- 图 2：两道关与鲁棒性 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
labels = ["干净\nT-R4", "噪声\nσ=0.15", "噪声\nσ=0.30", "延迟\n1 周", "噪声+延迟",
          "c=0.05", "c=0.1", "中度\nc0.1+d0.5", "重度\nc0.3+d0.2"]
arms = ["T-R4", "T-R4-noise015", "T-R4-noise030", "T-R4-delay",
        "T-R4-noise-delay", None, "T-R4-c01", "T-R4-mod", "T-R4-severe"]
vals = []
for a in arms:
    if a is None:
        vals.append(r["supplementary"]["profile_means"]["T-R4-c005"]
                    ["mean_tol90_all_profiles"] * 100)
    else:
        vals.append(pm[a]["mean_tol90_all_profiles"] * 100)
colors = ["#2c7fb0"] + ["#7fcdbb"] * 4 + ["#f03b20"] * 4
ax.bar(range(len(labels)), vals, color=colors)
ax.set_xticks(range(len(labels)))
ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel("六画像均值可耐受闭环 90 天（%）")
ax.set_title("(a) 滴定基底 T-R4：噪声/延迟小，载体毒性 c 致命")
ax.set_ylim(0, 105)
for i, v in enumerate(vals):
    ax.text(i, v + 1.5, f"{v:.0f}", ha="center", fontsize=8)

ax = axes[1]
x = np.arange(6)
w = 0.2
titr = [pm["T-R4-mod"]["tolerable_closure_90d"][p] * 100 for p in PROFILES]
fixed = [pm["F-R4-mod"]["tolerable_closure_90d"][p] * 100 for p in PROFILES]
clean_t = [pm["T-R4"]["tolerable_closure_90d"][p] * 100 for p in PROFILES]
clean_f = [pm["F-R4"]["tolerable_closure_90d"][p] * 100 for p in PROFILES]
ax.bar(x - 1.5 * w, clean_t, w, label="滴定基底·干净", color="#2c7fb0", alpha=0.45)
ax.bar(x - 0.5 * w, clean_f, w, label="固定基底·干净", color="#7fcdbb", alpha=0.45)
ax.bar(x + 0.5 * w, titr, w, label="滴定基底·中度压力", color="#f03b20")
ax.bar(x + 1.5 * w, fixed, w, label="固定基底·中度压力", color="#fd8d3c")
ax.set_xticks(x)
ax.set_xticklabels(PROFILES)
ax.set_xlabel("画像")
ax.set_ylabel("可耐受闭环 90 天（%）")
ax.set_title("(b) 同一道中度压力：滴定基底崩（A/E→0），固定基底站住")
ax.set_ylim(0, 105)
ax.legend(fontsize=8, loc="lower left")
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b10next_fig2_gates.png"), dpi=150)
plt.close(fig)

# ---------------- 图 3：消融再确认与往上叠 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
abl = r["ablation"]
cats = ["去前药\n(T-R4)", "去递送\n(T-R4)", "去前药\n(T-R10)", "去递送\n(T-R10)",
        "去前药\n(F-R4)", "去递送\n(F-R4)"]
vals = [abl["T-R4"]["remove_prodrug"]["delta_tol90"]["mean_pp"],
        abl["T-R4"]["remove_delivery"]["delta_tol90"]["mean_pp"],
        abl["T-R10"]["remove_prodrug"]["delta_tol90"]["mean_pp"],
        abl["T-R10"]["remove_delivery"]["delta_tol90"]["mean_pp"],
        abl["F-R4"]["remove_prodrug"]["delta_tol90"]["mean_pp"],
        abl["F-R4"]["remove_delivery"]["delta_tol90"]["mean_pp"]]
colors = ["#f03b20" if v < -20 else "#fd8d3c" for v in vals]
ax.bar(range(len(cats)), vals, color=colors)
ax.axhline(0, color="k", lw=0.8)
ax.axhline(-5, color="k", linestyle="--", lw=0.8)
ax.text(5.6, -7, "噪声线 ±5pp", fontsize=8, ha="right")
ax.set_xticks(range(len(cats)))
ax.set_xticklabels(cats, fontsize=8)
ax.set_ylabel("可耐受闭环 90 天变化（百分点）")
ax.set_title("(a) 消融再确认：前药 −34~−39pp，递送 −8~−10pp")
for i, v in enumerate(vals):
    ax.text(i, v - 2.5, f"{v:.1f}", ha="center", fontsize=8)

ax = axes[1]
st = r["stacking"]
cats = ["滴定叠在\n双部件 R4", "滴定叠在\n双部件 R10", "滴定叠在\n仅递送 R4\n(90 天)", "滴定叠在\n仅递送 R4\n(180 天)", "基因型分层\n叠在双部件\n(固定 R4)", "基因型分层\n叠在双部件\n(滴定 R4)"]
vals = [st["titration_on_dual_R4"]["mean_pp"],
        st["titration_on_dual_R10"]["mean_pp"],
        st["titration_on_delivery_only_R4"]["mean_pp"],
        st["titration_on_delivery_only_R4_180d"]["mean_pp"],
        st["genotype_on_dual_fixed_R4"]["mean_pp"],
        st["genotype_on_dual_titrated_R4"]["mean_pp"]]
colors = ["#7fcdbb" if abs(v) < 5 else ("#2c7fb0" if v > 0 else "#f03b20")
          for v in vals]
ax.bar(range(len(cats)), vals, color=colors)
ax.axhline(0, color="k", lw=0.8)
ax.axhline(5, color="k", linestyle="--", lw=0.8)
ax.axhline(-5, color="k", linestyle="--", lw=0.8)
ax.set_ylim(-7, 13.5)
ax.set_xticks(range(len(cats)))
ax.set_xticklabels(cats, fontsize=8)
ax.set_ylabel("可耐受闭环变化（百分点，均值）")
ax.set_title("(b) 往上叠：滴定与分层在双部件上都是 wash")
for i, v in enumerate(vals):
    y = v + (0.8 if v >= 0 else -1.8)
    ax.text(i, y, f"{v:+.1f}", ha="center", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b10next_fig3_ablation_stacking.png"), dpi=150)
plt.close(fig)
print("WROTE 3 figures")
