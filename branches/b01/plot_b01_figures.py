"""b01 绘图：图1 可耐受闭环随 R 的变化（单机制曲线 + 组合臂落点）；
图2 组合相对最优单亲本的配对增益（5给2停，带配对标准误）。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = json.load(open("results.json"))
P = R["profiles"]
PROFS = ["A", "B", "C", "D", "E", "F"]
LAB = {"A": "A 老年体弱", "B": "B 术后残留", "C": "C 转移快生长",
       "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期"}

from matplotlib import font_manager as _fm
for _p in ["/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
           "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"]:
    try:
        _fm.fontManager.addfont(_p)
    except Exception as e:
        print("addfont failed:", _p, e)
# 注：.ttc 在 matplotlib 里注册为 "Noto Sans CJK JP"（首个字重面），汉字字形与 SC 通用
plt.rcParams["font.family"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["font.size"] = 9

# ---------------- 图1：单机制曲线 + 组合臂 ----------------
fig, axes = plt.subplots(2, 3, figsize=(11, 6.5), sharex=True, sharey=True)
singles = ["S0_baseline", "Sa_hi", "Sb_mid", "Sb_hi", "Sc_mid", "Sc_hi"]
combos = {"A1": ("o", "tab:blue"), "A2": ("s", "tab:blue"),
          "A3": ("D", "tab:blue"), "B1": ("s", "tab:green"),
          "B2": ("D", "tab:green"), "C1": ("s", "tab:red"),
          "C2": ("D", "tab:red")}
for ax, pk in zip(axes.flat, PROFS):
    xs = [R["arms"][a]["R"] for a in singles]
    ys = [P[pk][a]["sched3"]["tolerable_closure_90d"] * 100 for a in singles]
    ax.plot(xs, ys, "-o", color="black", ms=4, lw=1.2, label="单机制 (v09 D档)")
    for a, (mk, col) in combos.items():
        ax.plot(R["arms"][a]["R"], P[pk][a]["sched3"]["tolerable_closure_90d"] * 100,
                marker=mk, color=col, ms=6 if mk == "D" else 5,
                linestyle="none", markerfacecolor="none" if mk == "D" else col,
                markeredgewidth=1.4)
    # 诊断臂 C2u（R=1250）用空心星标在右端
    ax.plot(1250, P[pk]["C2u"]["sched3"]["tolerable_closure_90d"] * 100,
            marker="*", color="gray", ms=11, linestyle="none",
            markerfacecolor="none", markeredgewidth=1.2)
    ax.set_xscale("log")
    ax.set_xlim(0.8, 2000)
    ax.set_ylim(0, 105)
    ax.axhline(50, color="gray", lw=0.8, ls="--")
    ax.set_title(LAB[pk])
    ax.grid(True, alpha=0.3)
    ax.set_xlabel("R = E_T / E_N (log)")
    ax.set_ylabel("可耐受闭环 90天 (%)")
axes.flat[0].legend(loc="lower right", fontsize=8)
# 手动图例说明组合标记
fig.text(0.5, 0.01,
         "组合臂：○ A1 (a×b, R=8)  ■ A2/B1/C1 (R=16，三者数值相同)  ◆ A3/B2/C2 (R=100，与单机制 Sc_hi 数值相同)  ☆ C2u 诊断臂 (R=1250)\n"
         "给药：5给2停；每点 n=200；虚线为 50% 线。",
         ha="center", fontsize=8)
fig.suptitle("b01 图1：组合臂落在单机制 R 曲线上，没有超出曲线的协同", fontsize=11)
fig.tight_layout(rect=[0, 0.05, 1, 0.95])
fig.savefig("b01_fig1_tol_vs_R.png", dpi=150)
plt.close(fig)

# ---------------- 图2：配对 Δ ----------------
fig, ax = plt.subplots(figsize=(10, 5.2))
arms = ["A1", "A2", "A3", "B1", "B2", "C1", "C2"]
parents = {"A1": "Sa_hi", "A2": "Sa_hi", "A3": "Sb_hi", "B1": "Sa_hi",
           "B2": "Sc_mid", "C1": "Sa_hi", "C2": "Sb_hi"}
x = np.arange(len(arms))
w = 0.13
colors = plt.cm.tab10.colors
for i, pk in enumerate(PROFS):
    d = np.array([R["paired_delta_vs_best_single_parent"][a][pk]["sched3"]
                  ["delta_tolerable_closure_90d"] * 100 for a in arms])
    se = np.array([R["paired_delta_vs_best_single_parent"][a][pk]["sched3"]
                   ["se_tolerable_closure_90d"] * 100 for a in arms])
    ax.bar(x + (i - 2.5) * w, d, w, yerr=se, capsize=2,
           label=LAB[pk],
           color=colors[i], error_kw={"elinewidth": 0.8})
ax.axhline(0, color="black", lw=0.9)
ax.set_xticks(x)
ax.set_xticklabels([f"{a}\n(R={R['arms'][a]['R']:.0f}，亲本 {parents[a]})" for a in arms],
                   fontsize=8)
ax.set_ylabel("配对 Δ 可耐受闭环 90天（百分点，组合 − 最优单亲本）")
ax.set_title("b01 图2：中档组合相对单亲本有真实增益，高档组合增益归零（5给2停，n=200/臂）")
ax.legend(fontsize=8, ncol=6, loc="upper right")
ax.grid(True, axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig("b01_fig2_paired_delta.png", dpi=150)
plt.close(fig)
print("wrote b01_fig1_tol_vs_R.png, b01_fig2_paired_delta.png")
