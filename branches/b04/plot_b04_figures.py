"""b04 绘图：图1 h×化学；图2 泄漏扫 + pH 扫。数据来自 results.json。"""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

R = json.load(open("results.json"))
PROF = ["A", "B", "C", "D", "E", "F"]
CHEM = {"hydrazone": ("hydrazone", "tab:blue", "o"),
        "acetal": ("acetal", "tab:orange", "s"),
        "enzyme": ("enzyme", "tab:green", "^")}
HS = [2, 3, 5, 6]

plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

# ---- 图1：可耐受闭环随 h 变化（5给2停，六画像均值；阴影=画像范围） ----
fig, ax = plt.subplots(figsize=(8.5, 5.2))
for chem, (label, color, marker) in CHEM.items():
    means, lo, hi = [], [], []
    for h in HS:
        t = [R["G1_main"][f"{chem}_h{h}"]["profiles"][p]["sched3"]
             ["tolerable_closure_90d"] for p in PROF]
        means.append(np.mean(t)); lo.append(np.min(t)); hi.append(np.max(t))
    ax.plot(HS, means, marker=marker, color=color, lw=2, label=label + " (mean)")
    ax.fill_between(HS, lo, hi, color=color, alpha=0.15)
    # 滴定臂（最优 h 处用空心菱形标出）
    bh = R["best_h_by_chem"][chem]
    key = [k for k in R["T1_titrated_dose"] if k.startswith(chem)][0]
    t = [R["T1_titrated_dose"][key]["profiles"][p]["sched3"]
         ["tolerable_closure_90d"] for p in PROF]
    ax.plot([bh], [np.mean(t)], marker="D", ms=9, mfc="white", mec=color,
            mew=2, color=color)
ax.axhline(0.5, color="grey", ls="--", lw=1, label="50% line")
g0 = np.mean([R["G0_baseline_no_prodrug"][p]["sched3"]["tolerable_closure_90d"]
              for p in PROF])
ax.axhline(g0, color="red", ls=":", lw=1.5, label=f"no-prodrug baseline (mean {g0:.2f})")
ax.set_xticks(HS); ax.set_xlabel("pH activation Hill steepness h")
ax.set_ylabel("tolerable closure 90d (5on/2off, mean of 6 profiles)")
ax.set_title("b04 Fig1: tolerable closure vs h, by prodrug chemistry (pH 6.5, A=5)\n"
             "shaded = min-max across 6 profiles; open diamond = titrated dose (E_T_avg=2) at best h")
ax.set_ylim(0, 1.02); ax.legend(fontsize=8, loc="upper left"); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig("b04_fig1_tol_vs_h.png", dpi=150); plt.close(fig)

# ---- 图2：左=泄漏扫（最优 h），右=pH 扫（最优 h） ----
fig, axes = plt.subplots(1, 2, figsize=(11, 5.0))
leaks = [0.0, 0.02, 0.05, 0.08, 0.10, 0.15, 0.20, 0.30]
ax = axes[0]
for chem, (label, color, marker) in CHEM.items():
    means = []
    for lk in leaks:
        t = [R["L1_leak_sweep"][chem]["by_leak"][f"leak{lk:g}"]["profiles"][p]
             ["tolerable_closure_90d"] for p in PROF]
        means.append(np.mean(t))
    ax.plot(leaks, means, marker=marker, color=color, lw=2,
            label=f"{label} (h={R['best_h_by_chem'][chem]})")
    # 原生泄漏点
    nl = R["chemistry_params"][chem]["leak_native"]
    ax.plot([nl], [np.interp(nl, leaks, means)], marker="*", ms=13,
            color=color, mec="black", mew=0.5)
ax.axhline(0.5, color="grey", ls="--", lw=1)
ax.axhline(g0, color="red", ls=":", lw=1.5)
ax.set_xlabel("leak (non-specific activation in normal tissue)")
ax.set_ylabel("tolerable closure 90d (5on/2off, mean of 6 profiles)")
ax.set_title("(a) Leak sweep at best h\nstar = native leak of that chemistry")
ax.legend(fontsize=8); ax.grid(alpha=0.3); ax.set_ylim(0, 1.02)

ax = axes[1]
for chem, (label, color, marker) in CHEM.items():
    h = R["best_h_by_chem"][chem]
    xs, ys = [6.5], [np.mean([R["G1_main"][f"{chem}_h{h}"]["profiles"][p]["sched3"]
                              ["tolerable_closure_90d"] for p in PROF])]
    for pH_T in (6.2, 6.8):
        t = [R["P1_pH_sweep"][chem]["by_pH"][f"pH{pH_T}"]["profiles"][p]
             ["tolerable_closure_90d"] for p in PROF]
        xs.append(pH_T); ys.append(np.mean(t))
    order = np.argsort(xs)
    ax.plot(np.array(xs)[order], np.array(ys)[order], marker=marker,
            color=color, lw=2, label=f"{label} (h={h})")
ax.axhline(0.5, color="grey", ls="--", lw=1)
ax.axhline(g0, color="red", ls=":", lw=1.5)
ax.set_xlabel("tumour pH pH_T")
ax.set_ylabel("tolerable closure 90d (5on/2off, mean of 6 profiles)")
ax.set_title("(b) Tumour-pH sweep at best h\n(pH 6.5 = main grid; 6.2/6.8 = P1)")
ax.legend(fontsize=8); ax.grid(alpha=0.3); ax.set_ylim(0, 1.02)
fig.suptitle("b04 Fig2: leak and tumour-pH sensitivity (fixed dose A=5)")
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig("b04_fig2_leak_pH.png", dpi=150); plt.close(fig)
print("figures written")
