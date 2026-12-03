"""v05 绘图：从 results.json / v05_grid.npz 读取，不重跑模拟。"""
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
pass  # CJK font unavailable; English labels used

OUTDIR = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(OUTDIR, "results.json")))
prof = d["V05_profiles"]
v4 = d["v4_triple_reference_tolerable_closure_90d_continuous"]

profiles = ["A", "B", "C", "D", "E", "F"]
effs = [0.0, 0.3, 0.6, 0.9]
colors = ["#8a8a8a", "#c9a227", "#b56a00", "#7a1f1f"]

# ---- 图 1：分画像可耐受闭环（持续给药）vs v4 三药参考 ----
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
ax = axes[0]
x = np.arange(len(profiles))
w = 0.19
for i, e in enumerate(effs):
    vals = [prof[p]["continuous"][f"eff{e}"]["tolerable_closure_90d"] * 100 for p in profiles]
    ax.bar(x + (i - 1.5) * w, vals, w, label=f"MCT eff={e}", color=colors[i])
v4vals = [v4[p] * 100 for p in profiles]
ax.plot(x, v4vals, "s--", color="#1f4e79", ms=6, lw=1.5, label="v4 triple (continuous, tolerable)")
ax.set_xticks(x); ax.set_xticklabels(profiles)
ax.set_ylabel("Tolerable closure, 90d (%)")
ax.set_title("(a) Tolerable closure: MCT+sugar vs v4 triple (continuous)")
ax.set_ylim(0, 36); ax.legend(fontsize=8, loc="upper right"); ax.grid(axis="y", alpha=0.3)

ax = axes[1]
for i, e in enumerate(effs):
    vals = [prof[p]["continuous"][f"eff{e}"]["closure_90d"] * 100 for p in profiles]
    ax.bar(x + (i - 1.5) * w, vals, w, label=f"MCT eff={e}", color=colors[i])
ax.set_xticks(x); ax.set_xticklabels(profiles)
ax.set_ylabel("Closure, 90d (%)")
ax.set_title("(b) Closure: MCT does suppress H, at the cost in (a)")
ax.set_ylim(0, 105); ax.legend(fontsize=8, loc="upper left"); ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v05_fig1_profiles_tolerable_vs_closure.png"), dpi=150)
plt.close(fig)

# ---- 图 2：网格 K 分层（r=1.0，持续给药）+ 毒性 ----
g = np.load(os.path.join(OUTDIR, "v05_grid.npz"))
fig, axes = plt.subplots(1, 2, figsize=(12, 4.6))
ax = axes[0]
Ks = [0.05, 0.15, 0.30]
x = np.arange(len(Ks))
for i, e in enumerate(effs):
    vals = []
    for K in Ks:
        key = f"eff{e}_K{K}"
        vals.append(d["V05_grid"]["by_eff_K_cont_r1"][key]["closure_90d"] * 100)
    ax.bar(x + (i - 1.5) * w, vals, w, label=f"MCT eff={e}", color=colors[i])
ax.set_xticks(x); ax.set_xticklabels(["K=0.05", "K=0.15", "K=0.30"])
ax.set_ylabel("Closure, 90d (%)")
ax.set_title("(a) Grid: K=0.30 row is 0% closure at every MCT level")
ax.set_ylim(0, 100); ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)

ax = axes[1]
for i, e in enumerate(effs):
    vals = []
    for K in Ks:
        key = f"eff{e}_K{K}"
        vals.append(d["V05_grid"]["by_eff_K_cont_r1"][key]["N_toxic_frac"] * 100)
    ax.bar(x + (i - 1.5) * w, vals, w, label=f"MCT eff={e}", color=colors[i])
ax.set_xticks(x); ax.set_xticklabels(["K=0.05", "K=0.15", "K=0.30"])
ax.set_ylabel("Toxicity (%)")
ax.set_title("(b) Grid: toxicity 100% at K<=0.15, independent of MCT")
ax.set_ylim(0, 105); ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v05_fig2_grid_K_split.png"), dpi=150)
plt.close(fig)
print("figures written")
