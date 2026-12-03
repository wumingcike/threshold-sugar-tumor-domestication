"""v18 绘图：图1 分画像可耐受闭环（配对比较）；图2 A 画像营养不良 + 给药对齐/错开。"""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
_FP = font_manager.FontProperties(fname="/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
plt.rcParams["font.family"] = _FP.get_name()
import numpy as np

R = json.load(open("results.json"))
OUT = "."

profiles = ["A", "B", "C", "D", "E", "F"]
labels = {"A": "A 老年慢生长", "B": "B 术后残留", "C": "C 转移快生长",
          "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期"}

def paired_cont(pk):
    return R["V18_B0p_paired_baseline_n150"][pk]["sched2"]["tolerable_closure_90d"]

def cyc_central(pk):
    if pk in R["V18_B1_factorial_cyclic"]:
        return R["V18_B1_factorial_cyclic"][pk]["drop0.2_prot0.3_dalt0.15"]["tolerable_closure_90d"]
    return R["V18_B7_DF_central"][pk]["tolerable_closure_90d"]

def cr_central(pk):
    if pk in R["V18_B2_CR"]:
        return R["V18_B2_CR"][pk]["CR_central_d0.2_p0.3_a0.15"]["tolerable_closure_90d"]
    return np.nan

def cr_strong(pk):
    if pk in R["V18_B2_CR"]:
        return R["V18_B2_CR"][pk]["CR_strong_d0.4_p0.6_a0.15"]["tolerable_closure_90d"]
    return np.nan

# ---------------- 图 1 ----------------
fig, ax = plt.subplots(figsize=(10.5, 4.8))
x = np.arange(len(profiles))
w = 0.19
series = [
    ("无禁食（三药，配对基线）", [paired_cont(p) * 100 for p in profiles], "#8a8a8a"),
    ("周期禁食 FMD 中央参数", [cyc_central(p) * 100 for p in profiles], "#2e86c1"),
    ("持续轻度热量限制 CR 中央", [cr_central(p) * 100 if not np.isnan(cr_central(p)) else 0 for p in profiles], "#1e8449"),
    ("CR 强角落（drop 0.4 + 保护 0.6）", [cr_strong(p) * 100 if not np.isnan(cr_strong(p)) else 0 for p in profiles], "#b7950b"),
]
for i, (lab, vals, col) in enumerate(series):
    ax.bar(x + (i - 1.5) * w, vals, w, label=lab, color=col)
ax.axhline(31.6, color="#c0392b", linestyle="--", linewidth=1.2,
           label="v4 最佳 31.6%（A 画像 5给2停）")
ax.set_xticks(x)
ax.set_xticklabels([labels[p] for p in profiles], fontsize=10)
ax.set_ylabel("可耐受闭环 90 天（%）", fontsize=11)
ax.set_title("v18 图1：禁食对可耐受闭环的净效应（持续给药，n=150/臂，配对比较；D、F 只有前两臂）",
             fontsize=12)
ax.set_ylim(0, 42)
ax.legend(fontsize=9, ncol=2, loc="upper left")
ax.grid(axis="y", alpha=0.3)
for spine in ["top", "right"]:
    ax.spines[spine].set_visible(False)
fig.tight_layout()
fig.savefig(f"{OUT}/v18_fig1_tolerable_by_profile.png", dpi=150)
print("fig1 saved")

# ---------------- 图 2 ----------------
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4.6))

# (a) A 画像：营养不良系数对可耐受闭环的影响（周期禁食中央参数）
malns = [0.0, 0.02, 0.04]
a_cont = [R["V18_B3_ablation"]["A"]["full"]["tolerable_closure_90d"] * 100,
          R["V18_B6_malnutrition_A_drug"]["drug_cyclic_central_maln0.02_sched2"]["tolerable_closure_90d"] * 100,
          R["V18_B6_malnutrition_A_drug"]["drug_cyclic_central_maln0.04_sched2"]["tolerable_closure_90d"] * 100]
a_5on2 = [R["V18_B4_dosing_alignment"]["A"]["5on2off"]["tolerable_closure_90d"] * 100,
          R["V18_B6_malnutrition_A_drug"]["drug_cyclic_central_maln0.02_sched3"]["tolerable_closure_90d"] * 100,
          R["V18_B6_malnutrition_A_drug"]["drug_cyclic_central_maln0.04_sched3"]["tolerable_closure_90d"] * 100]
xx = np.arange(3)
a1.bar(xx - 0.2, a_cont, 0.4, label="持续给药", color="#2e86c1")
a1.bar(xx + 0.2, a_5on2, 0.4, label="5给2停", color="#1e8449")
a1.set_xticks(xx)
a1.set_xticklabels(["maln=0", "maln=0.02/d", "maln=0.04/d"], fontsize=10)
a1.set_ylabel("A 画像可耐受闭环 90 天（%）", fontsize=10)
a1.set_title("(a) A 画像：禁食营养不良吃掉收益", fontsize=11)
a1.set_ylim(0, 32)
a1.legend(fontsize=9)
a1.grid(axis="y", alpha=0.3)
for spine in ["top", "right"]:
    a1.spines[spine].set_visible(False)

# (b) 给药对齐 / 错开（周期禁食中央参数，n=150/臂）
profs4 = ["A", "B", "C", "E"]
arms = [("continuous", "持续", "#8a8a8a"),
        ("5on2off", "5给2停", "#2e86c1"),
        ("offset", "错开（恢复期给药）", "#1e8449"),
        ("aligned", "对齐（只禁食日给药）", "#c0392b")]
x2 = np.arange(len(profs4))
w2 = 0.19
for i, (key, lab, col) in enumerate(arms):
    if key == "continuous":
        vals = [R["V18_B1_factorial_cyclic"][p]["drop0.2_prot0.3_dalt0.15"]["tolerable_closure_90d"] * 100 for p in profs4]
    else:
        vals = [R["V18_B4_dosing_alignment"][p][key]["tolerable_closure_90d"] * 100 for p in profs4]
    a2.bar(x2 + (i - 1.5) * w2, vals, w2, label=lab, color=col)
a2.set_xticks(x2)
a2.set_xticklabels([labels[p] for p in profs4], fontsize=10)
a2.set_ylabel("可耐受闭环 90 天（%）", fontsize=10)
a2.set_title("(b) 给药与禁食周期对齐 / 错开", fontsize=11)
a2.set_ylim(0, 38)
a2.legend(fontsize=8.5)
a2.grid(axis="y", alpha=0.3)
for spine in ["top", "right"]:
    a2.spines[spine].set_visible(False)
fig.tight_layout()
fig.savefig(f"{OUT}/v18_fig2_A_malnutrition_alignment.png", dpi=150)
print("fig2 saved")
