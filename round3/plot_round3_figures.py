"""第三轮绘图：6 张图。标签用英文（避免中文字体问题），图注见报告。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(BASE, "round3_figures")
os.makedirs(FIGDIR, exist_ok=True)
d = json.load(open(os.path.join(BASE, "round3_results.json")))

plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

# ---------------- Fig1: spatial ----------------
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
gs = ["0.1", "0.2", "0.4"]
sp = [d["S1_spatial"]["by_gcore"][g]["closure_90d"] for g in gs]
ax[0].bar([0, 1, 2], sp, color="#c0392b", label="Spatial model")
ax[0].axhline(d["S1_spatial"]["matched_ODE_closure_90d"], color="#2c3e50",
              linestyle="--", label="Matched ODE (no space): 4.2%")
ax[0].set_xticks([0, 1, 2]); ax[0].set_xticklabels(["g=0.1", "g=0.2", "g=0.4"])
ax[0].set_ylabel("Closure at day 90")
ax[0].set_title("(a) Closure by core perfusion factor g")
ax[0].legend(fontsize=8)
z = np.load(os.path.join(BASE, "round3_spatial.npz"))
share = z["Hcore90"] / np.maximum(z["H90_sp"], 1e-9)
ax[1].hist(share, bins=12, color="#2980b9", edgecolor="white")
ax[1].axvline(0.5, color="k", linestyle="--")
ax[1].set_xlabel("Core share of total H at day 90")
ax[1].set_ylabel("Runs")
ax[1].set_title("(b) Core holds ~49% of residual tumour mass")
fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "round3_fig1_spatial.png"), dpi=150)
plt.close(fig)

# ---------------- Fig2: mechanisms ----------------
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
mechs = ["GLS", "FAO", "OXPHOS", "Autophagy"]
cl = [d["D1_mech_random"]["by_mech"][m]["closure_90d"] for m in mechs]
es = [d["D1_mech_random"]["by_mech"][m]["escape_90d"] for m in mechs]
tx = [d["D1_mech_random"]["by_mech"][m]["toxic"] for m in mechs]
x = np.arange(4); w = 0.25
ax[0].bar(x - w, cl, w, label="Closure", color="#27ae60")
ax[0].bar(x, es, w, label="Escape", color="#c0392b")
ax[0].bar(x + w, tx, w, label="N toxicity", color="#f39c12")
ax[0].set_xticks(x); ax[0].set_xticklabels(mechs)
ax[0].set_ylabel("Fraction at day 90")
ax[0].set_title("(a) 2nd-drug mechanism (random, n=400 each)")
ax[0].legend(fontsize=8)
hi = [d["D1_mech_random"]["by_mech_eff2_split"][f"{m}_eff2>=0.6"]["closure_90d"] for m in mechs]
lo = [d["D1_mech_random"]["by_mech_eff2_split"][f"{m}_eff2<0.3"]["closure_90d"] for m in mechs]
ax[1].bar(x - w, lo, w, label="eff2 < 0.3", color="#95a5a6")
ax[1].bar(x, hi, w, label="eff2 >= 0.6", color="#27ae60")
ax[1].set_xticks(x); ax[1].set_xticklabels(mechs)
ax[1].set_ylabel("Closure at day 90")
ax[1].set_title("(b) Strong 2nd drug (eff2>=0.6) vs weak")
ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "round3_fig2_mechanisms.png"), dpi=150)
plt.close(fig)

# ---------------- Fig3: variant n x K ----------------
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ns = [1.0, 2.0, 4.0, 8.0, 16.0]
cl_n = [d["D2_variant"]["by_n"][str(n)]["closure_90d"] for n in ns]
es_n = [d["D2_variant"]["by_n"][str(n)]["escape_90d"] for n in ns]
ax[0].plot(ns, cl_n, "o-", color="#27ae60", label="Closure")
ax[0].plot(ns, es_n, "s--", color="#c0392b", label="Escape")
ax[0].set_xscale("log"); ax[0].set_xticks(ns); ax[0].set_xticklabels(["1", "2", "4", "8", "16"])
ax[0].set_xlabel("Hill steepness n")
ax[0].set_ylabel("Fraction at day 90")
ax[0].set_title("(a) Steeper Hill helps, with diminishing returns")
ax[0].legend(fontsize=8)
Ks = [0.05, 0.10, 0.20, 0.30, 0.50]
M = np.zeros((len(ns), len(Ks)))
for i, nv in enumerate(ns):
    for j, Kv in enumerate(Ks):
        # average over eff2/alt cells in by_n_K (each cell is mean of 3 alt x 2 eff2... actually
        # by_n_K aggregates the 6 runs sharing (n,K); use it directly)
        M[i, j] = d["D2_variant"]["by_n_K"][f"n{nv}_K{Kv}"]["closure_90d"]
im = ax[1].imshow(M, cmap="Greens", vmin=0, vmax=1, aspect="auto")
ax[1].set_xticks(range(len(Ks))); ax[1].set_xticklabels(Ks)
ax[1].set_yticks(range(len(ns))); ax[1].set_yticklabels(["1", "2", "4", "8", "16"])
ax[1].set_xlabel("Threshold K"); ax[1].set_ylabel("Hill n")
ax[1].set_title("(b) Closure heatmap (n x K)")
for i in range(len(ns)):
    for j in range(len(Ks)):
        ax[1].text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=8,
                   color="white" if M[i, j] > 0.5 else "black")
fig.colorbar(im, ax=ax[1], shrink=0.8)
fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "round3_fig3_variant.png"), dpi=150)
plt.close(fig)

# ---------------- Fig4: theory (adaptive + steering) ----------------
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
x = np.arange(3); w = 0.35
ax[0].bar(x - w / 2, [d["T1_adaptive"]["closure_90d"],
                      d["T1_adaptive"]["fixed_control"]["closure_90d"], 0.0], w,
          color="#27ae60", label="Closure")
ax[0].bar(x + w / 2, [d["T1_adaptive"]["escape_90d"],
                      d["T1_adaptive"]["fixed_control"]["escape_90d"], 0.0], w,
          color="#c0392b", label="Escape")
ax[0].set_xticks(x); ax[0].set_xticklabels(["Adaptive", "Fixed\ncontinuous", ""])
ax[0].set_ylabel("Fraction at day 90")
ax[0].set_title("(a) Adaptive dosing: 1.8% vs fixed 14.2%\n(exposure saved only 8.6%)")
ax[0].legend(fontsize=8)
ax[1].bar([0, 1], [d["T2_steering"]["closure_90d"],
                   d["T2_steering"]["simultaneous_control"]["closure_90d"]],
          color=["#e67e22", "#27ae60"])
ax[1].bar([0, 1], [d["T2_steering"]["escape_90d"],
                   d["T2_steering"]["simultaneous_control"]["escape_90d"]],
          bottom=[d["T2_steering"]["closure_90d"],
                  d["T2_steering"]["simultaneous_control"]["closure_90d"]],
          color="#c0392b", alpha=0.7)
ax[1].set_xticks([0, 1]); ax[1].set_xticklabels(["Steering\n(low-dose first)", "Simultaneous\ndual from day 0"])
ax[1].set_ylabel("Fraction at day 90 (closure + escape stacked)")
ax[1].set_title("(b) Evolutionary steering: 20.8% vs 27.1%")
fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "round3_fig4_theory.png"), dpi=150)
plt.close(fig)

# ---------------- Fig5: PK/PD ----------------
fig, ax = plt.subplots(1, 1, figsize=(7, 4.5))
Ks = np.array([0.05, 0.1, 0.2, 0.3, 0.5, 1.0])
tum = np.array([d["S3_summary_Km5"][str(k)]["S_req_tumor_mM"] for k in Ks])
grid = d["S3_PKPD"]["grid"]
br01 = np.array([[x for x in grid if x["K_norm"] == k and x["Km_S"] == 5.0 and x["p_bbb"] == p][0]["S_req_brain_mM"]
                 for k in Ks for p in [0.1]])
br03 = np.array([[x for x in grid if x["K_norm"] == k and x["Km_S"] == 5.0 and x["p_bbb"] == p][0]["S_req_brain_mM"]
                 for k in Ks for p in [0.3]])
ax.semilogy(Ks, tum, "o-", label="Peripheral tumour (p_bbb=1)")
ax.semilogy(Ks, br03, "s--", label="Brain, p_bbb=0.3")
ax.semilogy(Ks, br01, "^-.", label="Brain, p_bbb=0.1")
ax.axhline(5.0, color="r", linestyle="--", label="Safety line: 5 mM (doubles blood sugar)")
ax.set_xlabel("Normalised threshold K")
ax.set_ylabel("Required plasma modified-sugar (mM, log scale)")
ax.set_title("PK/PD: plasma concentration needed to reach threshold")
ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "round3_fig5_pkpd.png"), dpi=150)
plt.close(fig)

# ---------------- Fig6: stochastic ----------------
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
sets = d["S2_stochastic_sets"]
labels = [f"S{i}\nK={s['K']}, alt={s['alt']}" for i, s in enumerate(sets)]
sc = [s["closure_90d"] for s in sets]
oc = [1.0 if s["ODE_closure_90d"] else 0.0 for s in sets]
x = np.arange(len(sets))
ax[0].bar(x - 0.2, oc, 0.4, label="ODE predicts closure", color="#95a5a6")
ax[0].bar(x + 0.2, sc, 0.4, label="Stochastic closure (100 reps)", color="#27ae60")
ax[0].set_xticks(x); ax[0].set_xticklabels(labels, fontsize=7)
ax[0].set_ylabel("Closure at day 90")
ax[0].set_title("(a) ODE vs stochastic: agreement on 8/8 sets")
ax[0].legend(fontsize=8)
ext = [s["H_extinct_frac"] for s in sets]
esc = [s["escape_90d"] for s in sets]
ax[1].bar(x - 0.2, ext, 0.4, label="H extinct by drift", color="#2980b9")
ax[1].bar(x + 0.2, esc, 0.4, label="L takeover (escape)", color="#c0392b")
ax[1].set_xticks(x); ax[1].set_xticklabels(labels, fontsize=7)
ax[1].set_ylabel("Fraction of replicates")
ax[1].set_title("(b) H extinction is common, but L still takes over")
ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "round3_fig6_stochastic.png"), dpi=150)
plt.close(fig)

print("figures done:", sorted(os.listdir(FIGDIR)))
