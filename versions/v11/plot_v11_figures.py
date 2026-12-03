"""v11 绘图:图1 分画像可耐受闭环随抗血管生成药效的变化;
图2 机制消融 + 血管正常化窗口开/关对照。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

OUTDIR = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))

PROF_LABEL = {"A": "A 老年慢生长", "B": "B 术后残留", "C": "C 转移快生长",
              "D": "D 肝肾功能不全", "E": "E 低毒耐受", "F": "F 年轻长期控制"}
COLORS = {"A": "#8B6914", "B": "#2E7D32", "C": "#C62828",
          "D": "#6A1B9A", "E": "#1565C0", "F": "#EF6C00"}

# ---------------- 图1 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
a_main = [0.0, 0.3, 0.6, 0.9]
a_fine = [0.15, 0.45]
for ax, sched, title in ((axes[0], 2, "持续给药 (n=150/臂)"),
                         (axes[1], 3, "5给2停 (n=150/臂)")):
    for pk in "ABCDEF":
        y = [R["G2_profiles"][pk][f"a{a}_sched{sched}"]["tolerable_closure_90d"] for a in a_main]
        ax.plot(a_main, y, "o-", color=COLORS[pk], lw=1.8, ms=5, label=PROF_LABEL[pk])
        yf = [R["G3_window_profiles"][pk][f"window_on_a{a}_sched{sched}"]["tolerable_closure_90d"]
              for a in a_fine]
        ax.plot(a_fine, yf, "o", color=COLORS[pk], ms=5, mfc="white", mew=1.6)
    ax.axhline(0, color="grey", lw=0.6)
    ax.set_title(title, fontsize=11)
    ax.set_xlabel("抗血管生成药效 a", fontsize=10)
    ax.set_xlim(-0.05, 0.95)
    ax.set_ylim(-0.02, 0.42)
    ax.grid(alpha=0.3)
axes[0].set_ylabel("可耐受闭环 90天", fontsize=10)
axes[0].legend(fontsize=8, loc="upper right", framealpha=0.9)
fig.suptitle("图1 v11:可耐受闭环随抗血管生成药效 a 的变化(三药骨架上加 VEGF 抑制)\n"
             "实心点=G2 主臂(n=150);空心点=G3 窗口细扫 a=0.15/0.45(n=100,窗口开启)",
             fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.90])
fig.savefig(os.path.join(OUTDIR, "v11_fig1_tol_vs_a.png"), dpi=150)
plt.close(fig)

# ---------------- 图2 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
# (a) G1 消融:持续给药,a=0.6,闭环与可耐受闭环
variants = ["full_window_on", "full_window_off", "growth_only",
            "delivery_only", "hypoxia_only", "growth_plus_delivery"]
labels = ["全效应\n(窗口开)", "全效应\n(窗口关)", "仅生长\n减慢",
          "仅递送\n下降", "仅缺氧*\n(见注)", "生长+递送\n(无缺氧)"]
clos = [R["G1_ablation_grid"][v]["a0.6_sched2"]["closure_90d"] for v in variants]
tol = [R["G1_ablation_grid"][v]["a0.6_sched2"]["tolerable_closure_90d"] for v in variants]
x = np.arange(len(variants))
w = 0.38
ax = axes[0]
ax.bar(x - w/2, clos, w, label="闭环 90天", color="#455A64")
ax.bar(x + w/2, tol, w, label="可耐受闭环 90天", color="#C9A227")
ax.axhline(1.0, color="grey", ls="--", lw=0.8)
ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8.5)
ax.set_ylim(0, 1.1); ax.set_ylabel("比例", fontsize=10)
ax.set_title("(a) G1 消融分解:网格,持续给药,a=0.6\n(每格 n=9,K×alt 汇总;基线 a=0 时闭环 1.00/可耐受 0.33)",
             fontsize=10)
ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)
# (b) 窗口开/关:a=0.3 可耐受闭环差值(开-关),分画像
pks = list("ABCDEF")
d_cont = [R["G2_profiles"][pk]["a0.3_sched2"]["tolerable_closure_90d"]
          - R["G4_window_off_a03"][pk]["a0.3_sched2"]["tolerable_closure_90d"] for pk in pks]
d_52 = [R["G2_profiles"][pk]["a0.3_sched3"]["tolerable_closure_90d"]
        - R["G4_window_off_a03"][pk]["a0.3_sched3"]["tolerable_closure_90d"] for pk in pks]
ax = axes[1]
y = np.arange(len(pks))
ax.barh(y + 0.2, d_cont, 0.38, label="持续给药", color="#455A64")
ax.barh(y - 0.2, d_52, 0.38, label="5给2停", color="#C9A227")
ax.axvline(0, color="k", lw=0.8)
ax.set_yticks(y); ax.set_yticklabels([PROF_LABEL[p] for p in pks], fontsize=9)
ax.set_xlabel("可耐受闭环差值 (窗口开 − 窗口关),百分点", fontsize=9)
ax.set_title("(b) 血管正常化窗口检验:a=0.3\n窗口开(G2,n=150)减窗口关(G4,n=100,同批种子前100例)",
             fontsize=10)
ax.legend(fontsize=8); ax.grid(axis="x", alpha=0.3)
fig.suptitle("图2 v11:机制消融与窗口检验(*仅缺氧臂因缺氧由灌注 g 派生,关递送后缺氧恒为 0,该臂为空操作,见报告)",
             fontsize=10)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(OUTDIR, "v11_fig2_ablation_window.png"), dpi=150)
plt.close(fig)
print("WROTE figures")
