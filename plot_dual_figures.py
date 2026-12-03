"""双药模拟绘图。读取 simulate_dual.py 产生的 scan_data_dual.npz 与 results_dual.json。
不编造数据；所有点均来自已跑的模拟。"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
for _fp in ["/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
            "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"]:
    try:
        fm.fontManager.addfont(_fp)
    except Exception:
        pass

BASE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(BASE, "simulation_figures")
os.makedirs(FIGDIR, exist_ok=True)

plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3,
                       "font.family": "Noto Sans CJK JP", "axes.unicode_minus": False})
plt.rcParams["axes.prop_cycle"] = plt.cycler(color=["#c0392b", "#2471a3", "#229954",
                                                     "#7d3c98", "#b7950b"])

sys.path.insert(0, BASE)
from simulate_dual import single_trajectory_dual, SCHED_NAMES

d = np.load(os.path.join(BASE, "scan_data_dual.npz"))
res = json.load(open(os.path.join(BASE, "results_dual.json"), encoding="utf-8"))

# ---------------- 图1：随机抽样 单药 vs 双药 ----------------
bins = [("eff2<0.05\n(近似单药)", res["random_dual_stratified"]["eff2_eq_0_bin"]),
        ("0.05–0.3", res["random_dual_stratified"]["eff2_0.05_0.3"]),
        ("0.3–0.6", res["random_dual_stratified"]["eff2_0.3_0.6"]),
        ("0.6–0.9", res["random_dual_stratified"]["eff2_0.6_0.9"]),
        ("≥0.85", res["random_dual_stratified"]["eff2_ge_0.9_bin"])]
labels = [b[0] for b in bins]
ns = [b[1]["n"] for b in bins]
closure = [b[1]["closure_90d"] for b in bins]
escape = [b[1]["escape_90d"] for b in bins]
toxic = [b[1]["N_toxic_frac"] for b in bins]
x = np.arange(len(labels)); w = 0.25
fig, ax = plt.subplots(figsize=(9, 4.2))
ax.bar(x - w, closure, w, label="90天闭环成立", color="#229954")
ax.bar(x, escape, w, label="90天L逃逸接管", color="#c0392b")
ax.bar(x + w, toxic, w, label="正常细胞毒性", color="#2471a3")
for i, n in enumerate(ns):
    ax.text(i, 1.02, f"n={n}", ha="center", va="bottom", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_ylim(0, 1.12); ax.set_ylabel("比例")
ax.set_title("双药图1：随机抽样1600次——单药 vs 双药（90天终点）\n双药把闭环从1.3%抬到约6%，逃逸从32.5%降到约19%，毒性无明显上升")
ax.legend(fontsize=9, loc="upper right")
fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "dual_fig1_mono_vs_dual.png"), dpi=150)
plt.close(fig)

# ---------------- 图2：eff2 扫描曲线（扫描G） ----------------
g = res["scanG_by_eff2"]
eff2s = [float(k) for k in sorted(g.keys(), key=float)]
cl = [g[str(e)]["closure_90d"] for e in eff2s]
es = [g[str(e)]["escape_90d"] for e in eff2s]
tx = [g[str(e)]["N_toxic_frac"] for e in eff2s]
curve = res["scanG_eff2_curve_K015_alt02"]
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
ax.plot(eff2s, cl, "o-", lw=2, label="闭环成立", color="#229954")
ax.plot(eff2s, es, "s-", lw=2, label="L逃逸", color="#c0392b")
ax.plot(eff2s, tx, "^-", lw=2, label="N毒性", color="#2471a3")
ax.set_xlabel("eff2（替代燃料阻断分数）"); ax.set_ylabel("比例")
ax.set_title("(a) 乐观角落聚合：闭环50%→63%\n(K=0.05–0.3, alt=0–0.2, 持续/5给2停, 每点n=30)")
ax.legend(fontsize=9); ax.set_ylim(-0.05, 1.05)
ax = axes[1]
for s, lab, mk in [(2, "持续给药", "o"), (3, "5给2停", "s")]:
    ys = [curve[f"sched{s}_eff2_{e}"]["closure_90d"] for e in
          [0.0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.9]]
    ax.plot([0.0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.9], ys, mk + "-", lw=2, label=lab)
ax.set_xlabel("eff2"); ax.set_ylabel("90天闭环比例")
ax.set_title("(b) 单点切片 K=0.15, alt=0.2：\n持续给药在eff2≥0.3处刀锋翻转，5给2停全程0%（每点n=1，慎读）")
ax.legend(fontsize=9); ax.set_ylim(-0.05, 1.05)
fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "dual_fig2_eff2_curve.png"), dpi=150)
plt.close(fig)

# ---------------- 图3：给药方式 × 单药/双药（随机抽样） ----
sched_labels = ["7天", "14天", "持续", "5给2停", "7给7停"]
sched_keys = ["sched_7d", "sched_14d", "sched_cont", "sched_5on2off", "sched_7on7off"]
rs = res["random_dual_stratified"]
cl_s = [rs[k]["closure_90d"] for k in sched_keys]
es_s = [rs[k]["escape_90d"] for k in sched_keys]
tx_s = [rs[k]["N_toxic_frac"] for k in sched_keys]
# 持续给药内单药 vs 双药
cont_mono = rs["sched_cont_eff2_lt03"]; cont_dual = rs["sched_cont_eff2_ge06"]
five_mono = rs["sched_5on2off_eff2_ge06"]  # 仅双药组有现成统计，单药组用F扫描补充
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
ax = axes[0]
x = np.arange(len(sched_labels)); w = 0.25
ax.bar(x - w, cl_s, w, label="闭环", color="#229954")
ax.bar(x, es_s, w, label="L逃逸", color="#c0392b")
ax.bar(x + w, tx_s, w, label="N毒性", color="#2471a3")
ax.set_xticks(x); ax.set_xticklabels(sched_labels)
ax.set_ylabel("比例"); ax.set_ylim(0, 1.05)
ax.set_title("(a) 随机抽样：给药方式决定成败\n7给7停闭环0%，持续给药闭环15.3%但逃逸43.6%")
ax.legend(fontsize=9)
ax = axes[1]
cats = ["持续\n单药\n(eff2<0.3)", "持续\n双药\n(eff2≥0.6)", "5给2停\n双药\n(eff2≥0.6)"]
vals_cl = [cont_mono["closure_90d"], cont_dual["closure_90d"], five_mono["closure_90d"]]
vals_es = [cont_mono["escape_90d"], cont_dual["escape_90d"], five_mono["escape_90d"]]
vals_tx = [cont_mono["N_toxic_frac"], cont_dual["N_toxic_frac"], five_mono["N_toxic_frac"]]
x = np.arange(len(cats)); w = 0.25
ax.bar(x - w, vals_cl, w, label="闭环", color="#229954")
ax.bar(x, vals_es, w, label="L逃逸", color="#c0392b")
ax.bar(x + w, vals_tx, w, label="N毒性", color="#2471a3")
ax.set_xticks(x); ax.set_xticklabels(cats, fontsize=9)
ax.set_ylabel("比例"); ax.set_ylim(0, 1.05)
ax.set_title("(b) 随机抽样持续给药内：单药→双药\n闭环8.4%→21.1%，逃逸55.1%→31.2%，毒性32.7%→27.5%")
ax.legend(fontsize=9)
for i, (a, b, c) in enumerate(zip(vals_cl, vals_es, vals_tx)):
    ax.text(i, 1.0, f"n={[cont_mono['n'], cont_dual['n'], five_mono['n']][i]}",
            ha="center", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "dual_fig3_schedules.png"), dpi=150)
plt.close(fig)

# ---------------- 图4：K × alt 热图（持续给药，eff2=0 vs 0.6） ----
hm = res["scanF_heatmap_cont"]
Ks = [0.05, 0.15, 0.30]; alts = [0.0, 0.10, 0.20, 0.40]
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for ax, e in zip(axes, [0.0, 0.6]):
    M = np.array([[hm[f"eff2_{e}_K_{K}_alt_{a}"]["closure_90d"] for a in alts] for K in Ks])
    im = ax.imshow(M, vmin=0, vmax=1, cmap="RdYlGn", aspect="auto")
    ax.set_xticks(range(len(alts))); ax.set_xticklabels([str(a) for a in alts])
    ax.set_yticks(range(len(Ks))); ax.set_yticklabels([str(K) for K in Ks])
    ax.set_xlabel("替代燃料基线 alt"); ax.set_ylabel("阈值 K")
    ax.set_title(f"{'单药 eff2=0' if e == 0.0 else '双药 eff2=0.6'}（持续给药，每格n=1）")
    for i in range(len(Ks)):
        for j in range(len(alts)):
            ax.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center",
                    color="white" if M[i, j] < 0.5 else "black", fontsize=11, fontweight="bold")
fig.colorbar(im, ax=axes, label="90天闭环比例", shrink=0.85)
fig.suptitle("双药图4：双药沿 alt 轴拓宽了闭环区（alt≤0.2→≤0.4），但沿 K 轴没有拓宽（K=0.3 全灭）")
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(FIGDIR, "dual_fig4_heatmap.png"), dpi=150)
plt.close(fig)

# ---------------- 图5：典型轨迹（单药逃逸 vs 双药闭环 vs 间歇失败 vs 慢生长） ----
base = {"K": 0.15, "n": 4, "u_L": 0.30, "u_N": 0.20, "alt": 0.2,
        "c_L": 1.0, "mu": 1e-3}
cases = [
    ("(a) 单药·持续：H被压住，L接管", dict(base, eff2=0.0, sched=2)),
    ("(b) 双药·持续：H与L均被压住，闭环", dict(base, eff2=0.6, sched=2)),
    ("(c) 双药·5给2停：停药期H回升，L接管", dict(base, eff2=0.6, sched=3)),
    ("(d) 慢生长·单药·持续：H被压住，L不起", dict(base, eff2=0.0, sched=2, r_scale=0.25)),
]
fig, axes = plt.subplots(1, 4, figsize=(15, 3.6), sharey=True)
for ax, (title, P) in zip(axes, cases):
    t, H, L, N, CH, S, E2 = single_trajectory_dual(P)
    ax.plot(t, H, color="#c0392b", lw=2, label="H 高代谢克隆")
    ax.plot(t, L, color="#2471a3", lw=2, label="L 低代谢克隆")
    ax.plot(t, N, color="#229954", lw=1.5, ls="--", label="N 正常细胞")
    ax.axhline(0.15, color="gray", ls=":", lw=1)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("天"); ax.set_xlim(0, 120); ax.set_ylim(0, 1.05)
axes[0].set_ylabel("种群（归一化）")
axes[0].legend(fontsize=8, loc="upper right")
fig.suptitle("双药图5：典型轨迹（K=0.15, alt=0.2, n=4）——双药只在持续给药时把 L 也压住")
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(FIGDIR, "dual_fig5_trajectories.png"), dpi=150)
plt.close(fig)

print("WROTE dual_fig1..5")
