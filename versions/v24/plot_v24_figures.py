"""v24 绘图：图1 分画像可耐受闭环对照；图2 漏网机制（残留构成 + 覆盖率刀锋）。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = json.load(open("results.json"))
PROFS = ["A", "B", "C", "D", "E", "F"]
LAB = {"A": "A\n老年体弱", "B": "B\n术后残留", "C": "C\n转移快生长",
       "D": "D\n肝肾不全", "E": "E\n低毒耐受", "F": "F\n年轻长期"}

plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

# ---------- 图1：可耐受闭环 90 天对照（单发病灶） ----------
fig, ax = plt.subplots(figsize=(10, 5.2))
series = [
    ("L1_best 局部最强\n(E_T=10, E_N=0.05, f=0.9, 每周)", "L1_best", "#c0392b"),
    ("L2_mid 局部中档\n(E_T=5, E_N=0.1, f=0.7, 每周)", "L2_mid", "#e67e22"),
    ("L3_weak 局部最弱\n(E_T=2, E_N=0.2, f=0.5, 每周)", "L3_weak", "#2980b9"),
    ("全身三药对照\n(5给2停)", None, "#7f8c8d"),
    ("v09 R=4 档\n(5给2停)", None, "#27ae60"),
]
x = np.arange(len(PROFS))
w = 0.16
for i, (label, arm, color) in enumerate(series):
    vals = []
    for pk in PROFS:
        if arm is not None:
            vals.append(100 * R["G2_profiles_local"][pk][arm]["solitary"]["tolerable_closure_90d"])
        elif "全身三药" in label:
            vals.append(100 * R["G3_controls"][pk]["D0_systemic_triple"]["sched3"]["tolerable_closure_90d"])
        else:
            vals.append(100 * R["G3_controls"][pk]["D2_v09_R4"]["sched3"]["tolerable_closure_90d"])
    ax.bar(x + (i - 2) * w, vals, w, label=label, color=color)
ax.axhline(50, color="k", ls="--", lw=1)
ax.text(5.6, 51, "50% 线", fontsize=9, ha="right")
ax.set_xticks(x)
ax.set_xticklabels([LAB[p] for p in PROFS], fontsize=10)
ax.set_ylabel("可耐受闭环 90 天 (%)", fontsize=11)
ax.set_ylim(0, 72)
ax.set_title("v24 图1：局部给药 vs 全身给药 — 分画像可耐受闭环 90 天（单发局部病灶，n=100/臂）",
             fontsize=12)
ax.legend(fontsize=8.5, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig("v24_fig1_tol_vs_control.png", dpi=150)
print("saved v24_fig1_tol_vs_control.png")

# ---------- 图2：漏网机制 ----------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.6))
# (a) 90 天残留构成（L2_mid，H 均值）
comp = R["diagnostics_posthoc"]["residual_composition_90d"]
cats = ["A_solitary", "A_metastatic", "C_solitary", "C_metastatic"]
labels = ["A 单发", "A 多发转移", "C 单发", "C 多发转移"]
hinj = [comp[c]["H_inj_mean"] for c in cats]
hdist = [comp[c]["H_dist_mean"] for c in cats]
hmet = [comp[c]["H_met_mean"] for c in cats]
xx = np.arange(len(cats))
ax1.bar(xx, hinj, 0.6, label="注射区 H 残留", color="#27ae60")
ax1.bar(xx, hdist, 0.6, bottom=hinj, label="远端区 H 残留", color="#e67e22")
ax1.bar(xx, hmet, 0.6, bottom=np.array(hinj) + np.array(hdist),
        label="转移灶 H 残留", color="#c0392b")
ax1.set_xticks(xx)
ax1.set_xticklabels(labels, fontsize=10)
ax1.set_ylabel("90 天 H 残留均值", fontsize=11)
ax1.set_title("(a) 残留全在没打到药的地方\n(L2_mid：注射区残留 ≈ 0)", fontsize=11)
ax1.legend(fontsize=9)
ax1.spines[["top", "right"]].set_visible(False)

# (b) f_inj 扫：覆盖率刀锋（A 画像，L2_mid 其余参数固定）
sweep = R["diagnostics_posthoc"]["A_f_inj_sweep_solitary"]
fis = [0.5, 0.7, 0.9, 1.0]
tols = [100 * sweep[f"f_inj={fi}"]["tolerable_closure_90d"] for fi in fis]
ax2.plot(fis, tols, "o-", color="#c0392b", lw=2)
ax2.axhline(50, color="k", ls="--", lw=1)
ax2.axvline(1.0, color="#c0392b", ls=":", lw=1)
for fi, tv in zip(fis, tols):
    ax2.annotate(f"{tv:.0f}%", (fi, tv), textcoords="offset points",
                 xytext=(0, 8), ha="center", fontsize=10)
ax2.set_xlabel("注射区占比 f_inj", fontsize=11)
ax2.set_ylabel("可耐受闭环 90 天 (%)", fontsize=11)
ax2.set_title("(b) 覆盖率刀锋：f_inj<1 全军覆没\nf_inj=1.0 时跳到 87%", fontsize=11)
ax2.set_ylim(0, 100)
ax2.spines[["top", "right"]].set_visible(False)

fig.suptitle("v24 图2：局部给药的漏网机制 — 注射区全灭，结局由没打到药的区域决定",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig("v24_fig2_leak_mechanism.png", dpi=150)
print("saved v24_fig2_leak_mechanism.png")
