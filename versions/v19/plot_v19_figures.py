"""Draw figures for v19 from results.json (no re-simulation)."""
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUTDIR = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(OUTDIR, "results.json")))

PROFILES = ["A", "B", "C", "D", "E", "F"]
PLABEL = {"A": "A elderly/slow", "B": "B post-op MRD", "C": "C metastatic/fast",
          "D": "D hepatic/renal", "E": "E low-tox only", "F": "F young/long-term"}
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3})

# ---------------- Fig 1: tolerable closure vs h, by leak (5on2off, pH 6.5, A=5) ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
for ax, sched, title in zip(axes, ("sched3", "sched2"),
                            ("5on2off (pH 6.5, fixed dose A=5)", "Continuous (pH 6.5, fixed dose A=5)")):
    x = np.arange(6)
    w = 0.25
    # line plot: one line per leak, x = h
    for lk, mk, lbl in ((0.0, "o", "leak 0"), (0.05, "s", "leak 0.05"), (0.1, "^", "leak 0.1")):
        for pk in PROFILES:
            vals = [r["G2_profiles"][pk][f"pH6.5_h{h}_leak{lk}"][sched]["tolerable_closure_90d"] * 100
                    for h in (1, 2, 4)]
            ax.plot([1, 2, 4], vals, marker=mk, lw=1.2, alpha=0.85, label=f"{PLABEL[pk]}·{lbl}" if pk == "A" else None)
    # baseline G0 (no prodrug) as horizontal markers per profile
    for pk in PROFILES:
        b = r["G0_baseline_no_prodrug"][pk][sched]["tolerable_closure_90d"] * 100
        ax.plot([0.85], [b], marker="x", ms=8, color="black")
    ax.axhline(50, color="red", ls="--", lw=1.2, label="50% line")
    ax.set_xticks([1, 2, 4])
    ax.set_xlabel("pH sensitivity h (Hill steepness)")
    ax.set_ylabel("Tolerable closure, 90 d (%)")
    ax.set_title(title)
    ax.set_ylim(0, 105)
    ax.legend(fontsize=8, loc="upper left", ncol=2)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v19_fig1_tol_vs_h.png"), dpi=150)
plt.close(fig)

# ---------------- Fig 2: mechanism — activation curves + E_N / R_eff ----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
ax = axes[0]
pH = np.linspace(5.8, 7.8, 400)
for h, mk in ((1, "-"), (2, "--"), (4, ":")):
    act = 1 / (1 + 10 ** (h * (pH - 7.0)))
    ax.plot(pH, act, mk, lw=2, label=f"h={h}")
for p, lbl in ((6.5, "tumor pH 6.5"), (7.4, "normal pH 7.4")):
    ax.axvline(p, color="grey", ls=":", lw=1.2)
    ax.text(p, 1.03, lbl, ha="center", fontsize=9)
ax.set_xlabel("pH")
ax.set_ylabel("Activation fraction act(pH)")
ax.set_title("pH activation curves (pH50=7.0, assumed)")
ax.set_ylim(-0.05, 1.12)
ax.legend()
ax = axes[1]
hs = [1, 2, 4]
for lk, mk in ((0.0, "o"), (0.05, "s"), (0.1, "^")):
    R = [r["G2_profiles"]["A"][f"pH6.5_h{h}_leak{lk}"]["coeffs"]["R_eff"] for h in hs]
    EN = [r["G2_profiles"]["A"][f"pH6.5_h{h}_leak{lk}"]["coeffs"]["E_N"] for h in hs]
    ax.plot(hs, R, marker=mk, lw=2, label=f"R_eff, leak {lk}")
    ax2 = ax.twinx()
ax.set_xlabel("pH sensitivity h")
ax.set_ylabel("Effective selectivity R_eff = E_T/E_N")
ax.set_yscale("log")
ax.set_xticks(hs)
ax.set_title("R_eff vs h and leak (pH 6.5, A=5)")
ax.legend(fontsize=9)
ax.axhline(4, color="red", ls="--", lw=1.2)
ax.text(1.05, 4.3, "v09 R=4 level", color="red", fontsize=9)
# annotate E_N on the same panel
for lk in (0.0, 0.05, 0.1):
    EN = [r["G2_profiles"]["A"][f"pH6.5_h{h}_leak{lk}"]["coeffs"]["E_N"] for h in hs]
    ax.text(4.15, [r["G2_profiles"]["A"][f"pH6.5_h{h}_leak{lk}"]["coeffs"]["R_eff"] for h in hs][2] * 0.9,
            f"leak {lk}: E_N={EN[0]:.2f} to {EN[2]:.2f}", fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v19_fig2_mechanism.png"), dpi=150)
plt.close(fig)

# ---------------- Fig 3: dose decides the threshold (S2/S3) + pH50 (S4) ----------------
fig, axes = plt.subplots(1, 3, figsize=(14, 4.4))
ax = axes[0]
# S2: A=2 vs A=5, h=2/4, leak 0.05, 5on2off, profiles A & E
for pk, mk in (("A", "o"), ("E", "s")):
    for A, ls in ((2.0, "-"), (5.0, "--")):
        vals = [r["S2_dose_A"][pk][f"A{A:g}_h{h}"]["sched3"]["tolerable_closure_90d"] * 100
                for h in (2, 4)]
        ax.plot([2, 4], vals, marker=mk, ls=ls, lw=1.8,
                label=f"{PLABEL[pk]}, A={A:g}")
ax.axhline(50, color="red", ls="--", lw=1.2)
ax.set_xticks([2, 4])
ax.set_xlabel("pH sensitivity h")
ax.set_ylabel("Tolerable closure, 90 d (%)")
ax.set_title("Dose decides the threshold (S2, 5on2off, leak 0.05)")
ax.set_ylim(0, 105)
ax.legend(fontsize=8)
ax = axes[1]
# S3: titrated dose, 5on2off, profiles A/B/C/E
for pk, mk in (("A", "o"), ("B", "s"), ("C", "^"), ("E", "D")):
    vals = [r["S3_titrated_dose"][pk][f"titrated_h{h}"]["sched3"]["tolerable_closure_90d"] * 100
            for h in (1, 2, 4)]
    ax.plot([1, 2, 4], vals, marker=mk, lw=1.8, label=PLABEL[pk])
ax.axhline(50, color="red", ls="--", lw=1.2)
ax.set_xticks([1, 2, 4])
ax.set_xlabel("pH sensitivity h")
ax.set_ylabel("Tolerable closure, 90 d (%)")
ax.set_title("Titrated-dose arm S3 (E_T_avg=2, 5on2off, leak 0.05)")
ax.set_ylim(0, 105)
ax.legend(fontsize=8)
ax = axes[2]
# S4: pH50 sensitivity, h=2, leak 0.05, 5on2off
for pk, mk in (("A", "o"), ("E", "s")):
    vals = [r["S4_pH50"][pk][f"pH50_{p}"]["sched3"]["tolerable_closure_90d"] * 100
            for p in (6.8, 7.0, 7.2)]
    ax.plot([6.8, 7.0, 7.2], vals, marker=mk, lw=1.8, label=PLABEL[pk])
ax.axhline(50, color="red", ls="--", lw=1.2)
ax.set_xlabel("Switch midpoint pH50 (assumed)")
ax.set_ylabel("Tolerable closure, 90 d (%)")
ax.set_title("pH50 sensitivity S4 (h=2, 5on2off, leak 0.05)")
ax.set_ylim(0, 105)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "v19_fig3_dose_pH50.png"), dpi=150)
plt.close(fig)
print("WROTE 3 figures")
