"""v09 绘图：图1 分画像可耐受闭环随选择性比 R 的变化；图2 机制分解与 K 分层。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

OUT = "/home/hatch/workspace/tumor-threshold-sim/versions/v09"
r = json.load(open(f"{OUT}/results.json"))

R_vals = [1, 2, 4, 10, 25, 50, 100]
DK = ["D0_baseline", "D1_enrich2", "D2_selective", "D3_prodrug_lo",
      "D4_prodrug_hi", "D5_target_med", "D6_target_hi"]
PROF = {"A": "A 老年体弱慢生长", "B": "B 术后残留", "C": "C 转移快生长",
        "D": "D 肝肾功能不全", "E": "E 低毒耐受", "F": "F 年轻长期控制"}
V4_TOL = {"A": 25.4, "B": 24.4, "C": 12.2, "D": 13.6, "E": 12.2, "F": 15.0}

# ---------------- 图1 ----------------
fig, axes = plt.subplots(2, 3, figsize=(13, 8), sharex=True, sharey=True)
fig.suptitle("v09 图1：可耐受闭环（90天）随肿瘤/正常选择性比 R = E_T/E_N 的变化\n"
             "三药 + 递送；每点 n=200；实线=持续给药，虚线=5给2停；灰色虚线=50% 线",
             fontsize=12)
for ax, pk in zip(axes.flat, ["A", "B", "C", "D", "E", "F"]):
    for sched, ls, lab in ((2, "-", "持续"), (3, "--", "5给2停")):
        tol = [r["G2_profiles"][pk][dk][f"sched{sched}"]["tolerable_closure_90d"] * 100
               for dk in DK]
        ax.plot(R_vals, tol, marker="o", ls=ls, label=lab)
    ax.axhline(50, color="grey", ls=":", lw=1)
    ax.axhline(V4_TOL[pk], color="red", ls="-.", lw=1, label=f"v4 三药 {V4_TOL[pk]}%")
    ax.set_xscale("log")
    ax.set_xticks(R_vals)
    ax.set_xticklabels(["1", "2", "4", "10", "25", "50", "100"])
    ax.set_title(PROF[pk])
    ax.set_ylim(-3, 103)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
for ax in axes[1]:
    ax.set_xlabel("选择性比 R = E_T / E_N（对数轴）")
for ax in axes[:, 0]:
    ax.set_ylabel("可耐受闭环 90天 (%)")
plt.tight_layout(rect=[0, 0, 1, 0.94])
plt.savefig(f"{OUT}/v09_fig1_tol_vs_R.png", dpi=150)
plt.close()

# ---------------- 图2 ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
fig.suptitle("v09 图2：两个杠杆的分离——E_T 只抬闭环，E_N 才降毒性（网格，持续给药）",
             fontsize=12)

# (a) 机制分解
dec = r["G1_delivery_grid"]["decomposition_cont"]
ax = axes[0]
labels = ["E_T=1\n(基线)", "E_T=2", "E_T=5", "E_T=10"]
enrich_tol = [dec[f"pure_enrich_E_T{e:g}"]["tolerable_closure_90d"] * 100 for e in (1, 2, 5, 10)]
enrich_cl = [dec[f"pure_enrich_E_T{e:g}"]["closure_90d"] * 100 for e in (1, 2, 5, 10)]
enrich_tx = [dec[f"pure_enrich_E_T{e:g}"]["N_toxic_frac"] * 100 for e in (1, 2, 5, 10)]
x = np.arange(4)
w = 0.25
ax.bar(x - w, enrich_cl, w, label="闭环", color="#4C72B0")
ax.bar(x, enrich_tol, w, label="可耐受闭环", color="#55A868")
ax.bar(x + w, enrich_tx, w, label="毒性", color="#C44E52")
ax.set_xticks(x)
ax.set_xticklabels(["纯富集\nE_T=1, E_N=1", "纯富集\nE_T=2, E_N=1",
                    "纯富集\nE_T=5, E_N=1", "纯富集\nE_T=10, E_N=1"])
ax.set_ylabel("%")
ax.set_title("(a) 只提高肿瘤浓度 E_T：闭环 88.9%→100%，\n但毒性钉在 66.7%，可耐受只到 33.3%")
ax.set_ylim(0, 110)
ax.legend(fontsize=9)
ax.grid(True, axis="y", alpha=0.3)

# (b) 纯降正常摄取
ax = axes[1]
labels2 = ["E_N=1.0", "E_N=0.5", "E_N=0.2", "E_N=0.1"]
spar_tol = [dec[f"pure_sparing_E_N{e:g}"]["tolerable_closure_90d"] * 100 for e in (1.0, 0.5, 0.2, 0.1)]
spar_cl = [dec[f"pure_sparing_E_N{e:g}"]["closure_90d"] * 100 for e in (1.0, 0.5, 0.2, 0.1)]
spar_tx = [dec[f"pure_sparing_E_N{e:g}"]["N_toxic_frac"] * 100 for e in (1.0, 0.5, 0.2, 0.1)]
ax.bar(x - w, spar_cl, w, label="闭环", color="#4C72B0")
ax.bar(x, spar_tol, w, label="可耐受闭环", color="#55A868")
ax.bar(x + w, spar_tx, w, label="毒性", color="#C44E52")
ax.set_xticks(x)
ax.set_xticklabels(["纯降正常摄取\nE_T=1, E_N=1.0", "纯降正常摄取\nE_T=1, E_N=0.5",
                    "纯降正常摄取\nE_T=1, E_N=0.2", "纯降正常摄取\nE_T=1, E_N=0.1"])
ax.set_ylabel("%")
ax.set_title("(b) 只降低正常组织浓度 E_N：闭环不动（88.9%），\n毒性 66.7%→0%，可耐受 22.2%→88.9%")
ax.set_ylim(0, 110)
ax.legend(fontsize=9)
ax.grid(True, axis="y", alpha=0.3)
plt.tight_layout(rect=[0, 0, 1, 0.92])
plt.savefig(f"{OUT}/v09_fig2_decomposition.png", dpi=150)
plt.close()

# ---------------- 图3：K 分层 ----------------
fig, ax = plt.subplots(figsize=(10, 5.5))
fig.suptitle("v09 图3：按阈值 K 分层——递送在哪个 K 值上起作用（网格，持续给药，每格 n=3）",
             fontsize=12)
byK = r["G1_delivery_grid"]["by_K_cont"]
xs = np.arange(3)
w = 0.18
series = [("D0 基线 (1, 1.0)", 1.0, 1.0, "#8c8c8c"),
          ("D2 选择性 (2, 0.5)", 2.0, 0.5, "#4C72B0"),
          ("D4 前药强 (5, 0.2)", 5.0, 0.2, "#55A868"),
          ("D6 靶向强 (10, 0.1)", 10.0, 0.1, "#C44E52")]
for i, (lab, et, en, col) in enumerate(series):
    vals = [byK[f"K{K}_E_T{et:g}_E_N{en:g}"]["tolerable_closure_90d"] * 100
            for K in (0.05, 0.15, 0.30)]
    ax.bar(xs + (i - 1.5) * w, vals, w, label=lab, color=col)
ax.set_xticks(xs)
ax.set_xticklabels(["K = 0.05（低阈值，高毒区）", "K = 0.15", "K = 0.30（高阈值，无毒区）"])
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_ylim(0, 110)
ax.legend(fontsize=9)
ax.grid(True, axis="y", alpha=0.3)
ax.set_title("K=0.05 时只有 E_N≤0.2 才能出现可耐受闭环（毒性 100%→0% 的刀锋翻转）；\n"
             "K=0.15 时 E_N≤0.5 即够；K=0.30 时递送只靠 E_T 把闭环从 67% 抬到 100%")
plt.tight_layout(rect=[0, 0, 1, 0.90])
plt.savefig(f"{OUT}/v09_fig3_K_split.png", dpi=150)
plt.close()
print("figures written")
