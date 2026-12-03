"""生成模拟论文的图。读取 simulate.py 产生的 scan_data.npz 与 results_summary.json。
不编造数据；所有点均来自已跑的模拟。
"""
import json
import os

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

import sys
sys.path.insert(0, BASE)
from simulate import single_trajectory

# ---------------- 图1：三类典型轨迹 ----------------
cases = [
    ("(a) 7天给药：停药后H反弹", {"K": 0.5, "n": 2, "u_L": 0.3, "u_N": 0.2, "alt": 0.3, "c_L": 1.0, "mu": 1e-3, "T_dose": 7.0}),
    ("(b) 持续给药：H被压住，L接管", {"K": 0.2, "n": 4, "u_L": 0.2, "u_N": 0.1, "alt": 0.3, "c_L": 1.0, "mu": 1e-3, "T_dose": 120.0}),
    ("(c) 乐观角落：连续+alt=0+K=0.2，闭环成立", {"K": 0.2, "n": 4, "u_L": 0.3, "u_N": 0.1, "alt": 0.0, "c_L": 1.0, "mu": 1e-3, "T_dose": 120.0}),
]
fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
for ax, (title, P) in zip(axes, cases):
    t, H, L, N, CH, S = single_trajectory(P)
    ax.axvspan(0, min(P["T_dose"], 120), color="gold", alpha=0.15, label="给药期")
    ax.plot(t, H, color="#c0392b", lw=2, label="H 高代谢克隆")
    ax.plot(t, L, color="#e67e22", lw=2, label="L 低代谢克隆")
    ax.plot(t, N, color="#7f8c8d", lw=1.5, ls="--", label="N 正常增殖细胞")
    ax.axhline(0.15, color="#c0392b", lw=0.8, ls=":")
    ax.set_title(title, fontsize=10)
    ax.set_xlabel("时间 (天)")
    ax.set_xlim(0, 120); ax.set_ylim(0, 1.0)
axes[0].set_ylabel("种群（归一化 carrying capacity）")
axes[0].legend(fontsize=8, loc="upper left")
fig.suptitle("图1 典型时间轨迹：三种结局（虚线 0.15 为 L 接管 / H 抑制判定线）", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(FIGDIR, "fig1_trajectories.png"), dpi=200)
plt.close(fig)

# ---------------- 图2：乐观角落热图（扫描 E） ----------------
d = np.load(os.path.join(BASE, "scan_data.npz"))
summary = json.load(open(os.path.join(BASE, "results_summary.json")))
# 从 results_summary 的 scanE_by_alt / by_K 只能得边际；热图用原始网格重算：
# scan_data.npz 未存 E 全量，故此处直接用 simulate 重新跑 E 网格的快照（180 次，快速）
from simulate import build_scan_E, simulate_batch, metrics_from_snap, SNAP_DAYS
Pe = build_scan_E()
rese = simulate_batch(Pe)
idx90 = SNAP_DAYS.index(90)
mme = metrics_from_snap(rese, Pe, idx90)
alts = [0.0, 0.05, 0.10, 0.20]
Ks = [0.05, 0.10, 0.15, 0.20, 0.30]
heat = np.zeros((len(alts), len(Ks)))
for i, a in enumerate(alts):
    for j, K in enumerate(Ks):
        msk = (Pe["alt"] == a) & (Pe["K"] == K)
        heat[i, j] = mme["closure"][msk].mean()
fig, ax = plt.subplots(figsize=(7, 4.2))
im = ax.imshow(heat, cmap="RdYlGn", vmin=0, vmax=1, aspect="auto")
ax.set_xticks(range(len(Ks))); ax.set_xticklabels([str(k) for k in Ks])
ax.set_yticks(range(len(alts))); ax.set_yticklabels([str(a) for a in alts])
ax.set_xlabel("阈值 K（越小越容易抑制 H，也越容易伤 N）")
ax.set_ylabel("替代燃料分数 alt（0=完全依赖葡萄糖）")
ax.set_title("图2 乐观角落（连续给药，n=2/4/8、u_L=0.2/0.3/0.5 平均）\n90 天闭环成立比例：仅低 K + 低 alt 的角落才高")
for i in range(len(alts)):
    for j in range(len(Ks)):
        ax.text(j, i, f"{heat[i, j]:.2f}", ha="center", va="center", fontsize=10,
                color="white" if heat[i, j] < 0.4 else "black")
fig.colorbar(im, ax=ax, label="90 天闭环比例")
fig.tight_layout()
fig.savefig(os.path.join(FIGDIR, "fig2_heatmap_optimistic_corner.png"), dpi=200)
plt.close(fig)

# ---------------- 图3：停药后反弹 + 给药时长分组 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.0))
# 左：H 轨迹（7天 vs 14天 vs 连续，同一参数）
ax = axes[0]
for lab, Td, ls in [("7天给药", 7.0, "-"), ("14天给药", 14.0, "--"), ("持续给药", 120.0, ":")]:
    P = {"K": 0.5, "n": 2, "u_L": 0.3, "u_N": 0.2, "alt": 0.3, "c_L": 1.0, "mu": 1e-3, "T_dose": Td}
    t, H, L, N, CH, S = single_trajectory(P)
    ax.plot(t, H, lw=2, ls=ls, label=f"{lab}：H")
ax.axhline(0.15, color="gray", lw=0.8, ls=":")
ax.set_xlabel("时间 (天)"); ax.set_ylabel("H（高代谢克隆）")
ax.set_title("(a) 同一参数下停药后 H 反弹\n(K=0.5, n=2, alt=0.3)")
ax.set_xlim(0, 120); ax.set_ylim(0, 1.0); ax.legend(fontsize=9)
# 右：随机抽样按给药时长分组的 90 天结局
ax = axes[1]
strat = summary["random_stratified"]
labels = ["7天", "14天", "持续"]
closure = [strat["dose_7d"]["closure_90d"], strat["dose_14d"]["closure_90d"], strat["dose_continuous"]["closure_90d"]]
escape = [strat["dose_7d"]["escape_90d"], strat["dose_14d"]["escape_90d"], strat["dose_continuous"]["escape_90d"]]
x = np.arange(len(labels)); w = 0.35
ax.bar(x - w/2, closure, w, label="闭环成立（H抑+L未接管）", color="#27ae60")
ax.bar(x + w/2, escape, w, label="L 逃逸接管", color="#e67e22")
for i, (c, e) in enumerate(zip(closure, escape)):
    ax.text(i - w/2, c + 0.02, f"{c:.1%}", ha="center", fontsize=9)
    ax.text(i + w/2, e + 0.02, f"{e:.1%}", ha="center", fontsize=9)
ax.set_xticks(x); ax.set_xticklabels(labels)
ax.set_ylabel("90 天比例（随机抽样 2500 次）")
ax.set_title("(b) 给药越长，H 越受抑，但 L 越容易接管")
ax.set_ylim(0, 0.65); ax.legend(fontsize=8)
fig.suptitle("图3 停药反弹与给药时长两难", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(FIGDIR, "fig3_rebound_and_duration.png"), dpi=200)
plt.close(fig)

# ---------------- 图4：正常毒性窗口 + 替代燃料 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.0))
# 左：扫描 C，K vs N 谷值均值（毒性分数在该扫描中恒为 0，见正文说明原因；
# 故此处画更敏感的 N 谷值：N 初值 0.60，谷值越低说明抑制越重）
ax = axes[0]
ck = summary["scanC_by_K"]
ks = np.array([float(k) for k in ck.keys()])
ntr = np.array([ck[k]["N_trough_mean"] for k in ck.keys()])
ax.semilogx(ks, ntr, "o-", color="#c0392b", lw=2)
ax.axhline(0.60, color="gray", lw=0.8, ls="--", label="N 初值 0.60")
ax.axhline(0.30, color="gray", lw=0.8, ls=":", label="毒性判定线 0.5×N0=0.30")
ax.set_xlabel("阈值 K（对数轴）"); ax.set_ylabel("N 谷值均值（前30天最低）")
ax.set_title("(a) K 越低，N 被压得越低\n(扫描 C：7天给药，n=1/2/4，u_N=0.1–0.8)")
ax.set_ylim(0.25, 0.65); ax.legend(fontsize=8)
# 右：扫描 E，alt vs 闭环/逃逸
ax = axes[1]
ea = summary["scanE_by_alt"]
alts_e = [float(k) for k in ea.keys()]
cl_e = [ea[k]["closure_90d"] for k in ea.keys()]
es_e = [ea[k]["escape_90d"] for k in ea.keys()]
x = np.arange(len(alts_e)); w = 0.35
ax.bar(x - w/2, cl_e, w, label="闭环成立", color="#27ae60")
ax.bar(x + w/2, es_e, w, label="L 逃逸", color="#e67e22")
ax.set_xticks(x); ax.set_xticklabels([str(a) for a in alts_e])
ax.set_xlabel("替代燃料分数 alt"); ax.set_ylabel("90 天比例")
ax.set_title("(b) 替代燃料越高，闭环越难\n(乐观角落：连续给药，低 K)")
ax.set_ylim(0, 0.85); ax.legend(fontsize=9)
fig.suptitle("图4 治疗窗：K 与替代燃料的双重挤压", fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(FIGDIR, "fig4_toxicity_window.png"), dpi=200)
plt.close(fig)

print("figures written to", FIGDIR)
for f in sorted(os.listdir(FIGDIR)):
    print(" -", f, os.path.getsize(os.path.join(FIGDIR, f)), "bytes")
