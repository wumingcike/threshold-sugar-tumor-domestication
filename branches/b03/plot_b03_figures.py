"""b03 绘图：图1 双突变 vs 单突变（180 天可耐受闭环，持续给药）；
图2 IDH 的 R 档梯子（E_T 与 E_N 分解）。数据来自 results.json + v16 results.json。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
r = json.load(open(os.path.join(HERE, "results.json"), encoding="utf-8"))
v16 = json.load(open(os.path.join(ROOT, "versions", "v16", "results.json"),
                     encoding="utf-8"))

PROFILES = ["A", "B", "C", "D", "E", "F"]
plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

# ---------------- 图1：双突变 vs 单突变 ----------------
fig, axes = plt.subplots(2, 2, figsize=(11, 8), sharey=True)
fig.suptitle("b03 Fig1: Double mutants vs single mutants "
             "(tolerable closure, 180d, continuous)", fontsize=12)
x = np.arange(6)
w = 0.24
for row, dk in enumerate(("R4", "R25")):
    # (a) KRAS+IDH
    ax = axes[row, 0]
    mid = [r["kras_idh"][pk]["mid"][dk]["continuous"]["tolerable_closure_180d"] * 100
           for pk in PROFILES]
    kmin = [min(r["kras_idh_ksens"][pk][kr][dk]["continuous"]["tolerable_closure_180d"]
                for kr in ("kras", "idh")) * 100 for pk in PROFILES]
    kmax = [max(r["kras_idh_ksens"][pk][kr][dk]["continuous"]["tolerable_closure_180d"]
                for kr in ("kras", "idh")) * 100 for pk in PROFILES]
    kr_s = [v16["main"][pk]["KRAS"][dk]["continuous"]["tolerable_closure_180d"] * 100
            for pk in PROFILES]
    id_s = [v16["main"][pk]["IDH"][dk]["continuous"]["tolerable_closure_180d"] * 100
            for pk in PROFILES]
    ax.bar(x - w, kr_s, w, label="KRAS single (v16)", color="#c0392b", alpha=0.85)
    ax.bar(x, id_s, w, label="IDH single (v16)", color="#2980b9", alpha=0.85)
    ax.bar(x + w, mid, w, label="KRAS+IDH mid", color="#27ae60", alpha=0.9)
    klo = [min(mid[i], kmin[i]) for i in range(6)]
    khi = [max(mid[i], kmax[i]) for i in range(6)]
    ax.errorbar(x + w, mid, yerr=[np.array(mid) - np.array(klo),
                                  np.array(khi) - np.array(mid)],
                fmt="none", ecolor="black", elinewidth=1.2, capsize=3,
                label="K-rule range (mid, K=kras, K=idh)")
    ax.axhline(50, color="gray", ls="--", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(PROFILES)
    ax.set_title(f"(a) KRAS+IDH, {dk} (whiskers = K-rule range)")
    ax.set_ylabel("tolerable closure 180d (%)")
    ax.set_ylim(0, 105)
    if row == 0:
        ax.legend(fontsize=8, loc="upper left")
    # (b) TP53+KRAS
    ax = axes[row, 1]
    dbl = [r["tp53_kras"][pk][dk]["continuous"]["tolerable_closure_180d"] * 100
           for pk in PROFILES]
    tp_s = [v16["main"][pk]["TP53"][dk]["continuous"]["tolerable_closure_180d"] * 100
            for pk in PROFILES]
    ax.bar(x - w, kr_s, w, label="KRAS single (v16)", color="#c0392b", alpha=0.85)
    ax.bar(x, tp_s, w, label="TP53 single (v16)", color="#8e44ad", alpha=0.85)
    ax.bar(x + w, dbl, w, label="TP53+KRAS", color="#e67e22", alpha=0.9)
    ax.axhline(50, color="gray", ls="--", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(PROFILES)
    ax.set_title(f"(b) TP53+KRAS, {dk}")
    ax.set_ylim(0, 105)
    if row == 0:
        ax.legend(fontsize=8, loc="upper left")
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(os.path.join(HERE, "b03_fig1_double_mutants.png"), dpi=150)
plt.close(fig)

# ---------------- 图2：IDH 的 R 档梯子 ----------------
# R 档按 (E_T, E_N) 排序：R1(1,1.0) R2(2,1.0) R4(2,0.5) R8(2,0.25)
# R10(5,0.5) R25(5,0.2) R50(5,0.10)
order = ["R1", "R2", "R4", "R8", "R10", "R25", "R50"]
et = {"R1": 1, "R2": 2, "R4": 2, "R8": 2, "R10": 5, "R25": 5, "R50": 5}
en = {"R1": 1.0, "R2": 1.0, "R4": 0.5, "R8": 0.25, "R10": 0.5, "R25": 0.2, "R50": 0.10}
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
fig.suptitle("b03 Fig2: IDH R-rung ladder — E_T gates closure, E_N buys tolerability "
             "(continuous)", fontsize=11)
for ax, pk in zip(axes, ("B", "A")):
    row = r["idh_R_ladder"][f"{pk}_continuous"]
    tol180 = [row[dk]["tol180"] * 100 for dk in order]
    cl180 = [row[dk]["closure180"] * 100 for dk in order]
    tox = [row[dk]["toxic"] * 100 for dk in order]
    xx = np.arange(len(order))
    ax.plot(xx, cl180, "o-", color="#c0392b", label="closure 180d")
    ax.plot(xx, tol180, "s-", color="#27ae60", label="tolerable closure 180d")
    ax.plot(xx, tox, "^-", color="#7f8c8d", label="toxicity")
    ax.axhline(50, color="gray", ls="--", lw=0.8)
    ax.set_xticks(xx)
    ax.set_xticklabels([f"{dk} ({et[dk]}, {en[dk]})" for dk in order],
                       fontsize=8, rotation=35, ha="right")
    ax.set_ylim(0, 105)
    ax.set_ylabel("rate (%)")
    ax.set_title(f"IDH + profile {pk} (continuous)")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.25)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(HERE, "b03_fig2_idh_R_ladder.png"), dpi=150)
plt.close(fig)
print("figures written")
