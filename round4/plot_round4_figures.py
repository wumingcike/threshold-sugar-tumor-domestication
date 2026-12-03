"""第四轮绘图：4 张图，全部取自 round4_results.json（已核对过的数字）。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(OUTDIR, "round4_figures")
os.makedirs(FIGDIR, exist_ok=True)

from matplotlib import font_manager as _fm
for _p in ["/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
           "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"]:
    try:
        _fm.fontManager.addfont(_p)
    except Exception as _e:  # noqa: BLE001
        print("font add failed", _p, _e)
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "Noto Sans CJK SC", "DejaVu Sans"]
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["axes.unicode_minus"] = False

R = json.load(open(os.path.join(OUTDIR, "round4_results.json")))
PROF_LABELS = {
    "A": "A\n老年体弱\n慢生长",
    "B": "B\n术后残留",
    "C": "C\n转移快生长",
    "D": "D\n肝肾功能不全",
    "E": "E\n低毒耐受",
    "F": "F\n年轻长期控制",
}

# ---------- 图 1：分患者画像——单药 / 双药 / 三药的闭环与可耐受闭环 ----------
fig, axes = plt.subplots(1, 2, figsize=(13, 5))
regs = ["mono", "dual_auto", "dual_fao", "triple"]
reg_names = ["单药", "双药-自噬", "双药-FAO", "三药"]
colors = ["#8a8a8a", "#c9a86a", "#7fb069", "#b03a2e"]
x = np.arange(6)
w = 0.19
for ax, key, title in [(axes[0], "closure_90d", "90天闭环率（分患者画像，持续给药）"),
                       (axes[1], "tolerable_closure_90d", "90天可耐受闭环率（闭环且无毒性）")]:
    for i, reg in enumerate(regs):
        vals = [R["R4_2_profiles_continuous"][pk][reg][key] * 100
                for pk in ["A", "B", "C", "D", "E", "F"]]
        ax.bar(x + (i - 1.5) * w, vals, w, label=reg_names[i], color=colors[i])
    ax.set_xticks(x)
    ax.set_xticklabels([PROF_LABELS[pk] for pk in ["A", "B", "C", "D", "E", "F"]], fontsize=9)
    ax.set_ylabel("%")
    ax.set_title(title, fontsize=11)
    ax.set_ylim(0, 105)
    ax.legend(fontsize=9)
    ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "round4_fig1_profiles.png"), dpi=150)
plt.close(fig)

# ---------- 图 2：网格——K 分层：单药 vs 三药的闭环与可耐受闭环 ----------
# 网格数字（r=1.0，持续给药；已用 round4_grid.npz 核对）：
# mono:   K=0.05 闭环 66.7% 毒性 100% 可耐受 0%；K=0.15 闭环 33.3% 毒性 100% 可耐受 0%；
#         K=0.30 闭环 0% 毒性 0% 可耐受 0%
# triple: K=0.05 闭环 100% 毒性 100% 可耐受 0%；K=0.15 闭环 100% 毒性 100% 可耐受 0%；
#         K=0.30 闭环 66.7% 毒性 0% 可耐受 66.7%
fig, ax = plt.subplots(figsize=(9, 5))
ks = ["K=0.05\n（阈值很低）", "K=0.15", "K=0.30\n（阈值较高）"]
mono_cl = [66.7, 33.3, 0.0]
tri_cl = [100.0, 100.0, 66.7]
mono_tol = [0.0, 0.0, 0.0]
tri_tol = [0.0, 0.0, 66.7]
tox = [100.0, 100.0, 0.0]
xx = np.arange(3)
w = 0.2
ax.bar(xx - 1.5 * w, mono_cl, w, label="单药闭环", color="#8a8a8a")
ax.bar(xx - 0.5 * w, tri_cl, w, label="三药闭环", color="#b03a2e")
ax.bar(xx + 0.5 * w, mono_tol, w, label="单药可耐受闭环", color="#d5d5d5", hatch="//")
ax.bar(xx + 1.5 * w, tri_tol, w, label="三药可耐受闭环", color="#c9a86a", hatch="//")
ax.plot(xx, tox, "ko--", label="毒性率（与方案无关，只由K决定）")
ax.set_xticks(xx)
ax.set_xticklabels(ks)
ax.set_ylabel("%")
ax.set_ylim(0, 112)
ax.set_title("三药没有让低K角落变安全——它是把可闭环范围推进到了K=0.30\n（单药在那里闭环为0，三药66.7%，且毒性为0）", fontsize=11)
ax.legend(fontsize=9)
ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "round4_fig2_K_split.png"), dpi=150)
plt.close(fig)

# ---------- 图 3：减瘤后维持（C 画像） ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
arms = ["C_full_mono", "C_full_triple", "C_surgery_triple",
        "C_surgery_mono", "C_chemo_triple", "C_chemo_nodrug"]
names = ["直接单药", "直接三药", "手术+三药", "手术+单药", "化疗减瘤+三药", "化疗减瘤\n（不维持）"]
deb = R["R4_3_debulking"]
cl = [deb[a]["closure_90d"] * 100 for a in arms]
tol = [deb[a]["tolerable_closure_90d"] * 100 for a in arms]
shr = [deb[a]["shrink30_H_lt_015"] * 100 for a in arms]
xx = np.arange(len(arms))
axes[0].bar(xx - 0.2, cl, 0.4, label="闭环90天", color="#b03a2e")
axes[0].bar(xx + 0.2, tol, 0.4, label="可耐受闭环90天", color="#c9a86a")
axes[0].set_xticks(xx)
axes[0].set_xticklabels(names, fontsize=9)
axes[0].set_ylabel("%")
axes[0].set_title("减瘤只给闭环加约1个百分点", fontsize=11)
axes[0].legend(fontsize=9)
axes[0].grid(axis="y", alpha=0.3)
axes[1].bar(xx, shr, 0.6, color="#7fb069")
axes[1].set_xticks(xx)
axes[1].set_xticklabels(names, fontsize=9)
axes[1].set_ylabel("%")
axes[1].set_title("30天缩瘤率（H<0.15）：单药本身已能快速压住H", fontsize=11)
axes[1].grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "round4_fig3_debulking.png"), dpi=150)
plt.close(fig)

# ---------- 图 4：鲁棒性——F 画像单因素扰动（闭环率相对基线的变化） ----------
fig, axes = plt.subplots(1, 2, figsize=(12, 5))
rob = R["R4_4_robustness"]
base_F = rob["F"]["baseline_triple"]["closure_90d"] * 100
base_F_tol = rob["F"]["baseline_triple"]["tolerable_closure_90d"] * 100
labels = ["K×0.7", "K×1.5", "alt-0.1", "alt+0.1", "药效×0.8",
          "生长×0.75", "生长×1.25", "正常摄取+0.1", "清除×0.7*", "清除×1.5*",
          "最坏角落"]
keys = ["K_x0.7", "K_x1.5", "alt_minus0.1", "alt_plus0.1", "eff_x0.8",
        "r_x0.75", "r_x1.25", "uN_plus0.1", "kelim_x0.7", "kelim_x1.5",
        "worst_corner_all_adverse"]
d_cl = [(rob["F"][k]["closure_90d"] * 100 - base_F) for k in keys]
d_tol = [(rob["F"][k]["tolerable_closure_90d"] * 100 - base_F_tol) for k in keys]
y = np.arange(len(labels))
axes[0].barh(y, d_cl, color=["#b03a2e" if v < 0 else "#7fb069" for v in d_cl])
axes[0].axvline(0, color="k", linewidth=0.8)
axes[0].set_yticks(y)
axes[0].set_yticklabels(labels, fontsize=9)
axes[0].set_xlabel("闭环率变化（百分点），基线70.5%")
axes[0].set_title("F画像：单因素扰动对闭环率的影响", fontsize=11)
axes[0].grid(axis="x", alpha=0.3)
axes[1].barh(y, d_tol, color=["#b03a2e" if v < 0 else "#7fb069" for v in d_tol])
axes[1].axvline(0, color="k", linewidth=0.8)
axes[1].set_yticks(y)
axes[1].set_yticklabels(labels, fontsize=9)
axes[1].set_xlabel("可耐受闭环率变化（百分点），基线13.5%")
axes[1].set_title("F画像：同一扰动对可耐受闭环的影响（更脆弱）", fontsize=11)
axes[1].grid(axis="x", alpha=0.3)
fig.suptitle("*清除率扰动在持续给药下恒为零（血浆浓度恒为S0）；5给2停下重测仅±1个百分点，见报告。",
             fontsize=9)
fig.tight_layout(rect=[0, 0.03, 1, 0.95])
fig.savefig(os.path.join(FIGDIR, "round4_fig4_robustness.png"), dpi=150)
plt.close(fig)

print("WROTE 4 figures to", FIGDIR)
