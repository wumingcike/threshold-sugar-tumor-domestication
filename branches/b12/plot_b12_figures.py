"""b12 figures: (1) IDH growth split + holiday-rebound gating;
(2) decomposition: genotype vs growth ranges and eta2."""
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json")))
m = r["main"]
PROFS = ["A", "B", "C", "D", "E", "F"]
GROW = ["slow", "mid", "fast"]
GCOL = {"slow": "#2c7fb8", "mid": "#7fcdbb", "fast": "#f03b20"}

plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False})

# ---------------- Fig 1 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
# left: IDH continuous, tol90 bars + tol180 dots
ax = axes[0]
x = np.arange(len(PROFS))
w = 0.25
for i, gr in enumerate(GROW):
    t90 = [m[pk]["IDH"][gr]["continuous"]["tolerable_closure_90d"] * 100 for pk in PROFS]
    t180 = [m[pk]["IDH"][gr]["continuous"]["tolerable_closure_180d"] * 100 for pk in PROFS]
    ax.bar(x + (i - 1) * w, t90, w, color=GCOL[gr], label=f"IDH-{gr} 90d")
    ax.scatter(x + (i - 1) * w, t180, s=28, color="white",
               edgecolors="black", linewidths=0.8, zorder=3)
ax.set_xticks(x)
ax.set_xticklabels([f"{p}" for p in PROFS])
ax.set_ylabel("tolerable closure (%)")
ax.set_title("IDH: growth splits the genotype\n(continuous, R=4; dot = 180d)")
ax.set_ylim(0, 100)
ax.legend(fontsize=8, loc="upper right")
ax.text(0.02, 0.04, "KRAS: identical at all 3 growth levels\n(closure saturated at 100%, tox-bound)",
        transform=ax.transAxes, fontsize=8, color="#555555")
# right: 5on2off holiday rebound, C + F profiles, KRAS & TP53
ax = axes[1]
x = np.arange(4)
labels = ["C-KRAS", "C-TP53", "F-TP53", "F-KRAS"]
series = [("C", "KRAS"), ("C", "TP53"), ("F", "TP53"), ("F", "KRAS")]
for i, gr in enumerate(GROW):
    t90 = [m[pk][gk][gr]["5on2off"]["tolerable_closure_90d"] * 100 for pk, gk in series]
    t180 = [m[pk][gk][gr]["5on2off"]["tolerable_closure_180d"] * 100 for pk, gk in series]
    ax.bar(x + (i - 1) * w, t90, w, color=GCOL[gr], label=f"{gr} 90d")
    ax.scatter(x + (i - 1) * w, t180, s=28, color="white",
               edgecolors="black", linewidths=0.8, zorder=3)
ax.set_xticks(x)
ax.set_xticklabels(labels)
ax.set_ylabel("tolerable closure (%)")
ax.set_title("5on2off: holiday rebound is growth-gated\n(dot = 180d)")
ax.set_ylim(0, 100)
ax.legend(fontsize=8, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b12_fig1_idh_split_and_rebound.png"), dpi=150)
plt.close(fig)

# ---------------- Fig 2 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
# left: genotype range vs growth range (continuous 90d), per profile
ax = axes[0]
x = np.arange(len(PROFS))
grange, wrange = [], []
for pk in PROFS:
    d = r["decomposition"][f"{pk}_continuous_90d"]
    grange.append(d["geno_range_mean_pp"])
    wrange.append(d["growth_range_mean_pp"])
ax.bar(x - w / 2, grange, w, color="#7a5195", label="genotype range (mean over growth)")
ax.bar(x + w / 2, wrange, w, color="#ef8a62", label="growth range (mean over genotype)")
ax.set_xticks(x)
ax.set_xticklabels(PROFS)
ax.set_ylabel("range (pp)")
ax.set_title("Stratification strength: range\n(continuous, 90d, tolerable closure)")
ax.legend(fontsize=8, loc="upper right")
for xi, (g, wv) in enumerate(zip(grange, wrange)):
    ax.text(xi - w / 2, g + 1, f"{g:.0f}", ha="center", fontsize=8)
    ax.text(xi + w / 2, wv + 1, f"{wv:.0f}", ha="center", fontsize=8)
# right: eta2 stacked, mean over 12 combos + worst/best combos
ax = axes[1]
keys = ["mean (12 combos)", "B_cont_90d", "B_5on2off_90d", "A_cont_90d", "C_cont_90d"]
eg, ew, ei = [], [], []
import numpy as np
vals = list(r["decomposition"].values())
eg.append(float(np.mean([v["eta2_genotype"] for v in vals])))
ew.append(float(np.mean([v["eta2_growth"] for v in vals])))
ei.append(float(np.mean([v["eta2_interaction"] for v in vals])))
for k in ["B_continuous_90d", "B_5on2off_90d", "A_continuous_90d", "C_continuous_90d"]:
    v = r["decomposition"][k]
    eg.append(v["eta2_genotype"]); ew.append(v["eta2_growth"]); ei.append(v["eta2_interaction"])
x = np.arange(len(keys))
ax.bar(x, eg, w * 2.4, color="#7a5195", label="genotype")
ax.bar(x, ew, w * 2.4, bottom=eg, color="#ef8a62", label="growth")
ax.bar(x, ei, w * 2.4, bottom=np.array(eg) + np.array(ew), color="#cccccc", label="interaction")
ax.set_xticks(x)
ax.set_xticklabels(keys, rotation=18, ha="right", fontsize=8)
ax.set_ylabel("share of variance across 9 cells")
ax.set_title("Two-way variance split (eta2)\ninteraction = IDH-slow synergy")
ax.set_ylim(0, 1.05)
ax.legend(fontsize=8, loc="upper right")
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "b12_fig2_decomposition.png"), dpi=150)
plt.close(fig)
print("figures written")
