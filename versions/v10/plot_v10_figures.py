"""v10 绘图：分画像可耐受闭环（糖单药 vs 糖+精氨酸剥夺，ASS1 缺失/正常分开）
与药效扫描曲线。数据来自 results.json（真跑结果，不手写数字）。"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(OUTDIR, "results.json"), encoding="utf-8"))
PROFILES = ["A", "B", "C", "D", "E", "F"]
LABELS = {
    "A": "A\nslow elderly", "B": "B\npost-op residual", "C": "C\nfast metastatic",
    "D": "D\nliver/kidney", "E": "E\nlow-tox only", "F": "F\nyoung long-term",
}
# v4 三药最佳可耐受闭环（round4_report.md §4.2，持续给药；A、F 取 5给2停更优值）
V4_TRIPLE_BEST = {"A": 0.316, "B": 0.244, "C": 0.122, "D": 0.136, "E": 0.122, "F": 0.174}

plt.rcParams.update({"font.sans-serif": ["Noto Serif CJK SC", "DejaVu Sans"], "axes.unicode_minus": False})

# ---------------- 图 1：分画像可耐受闭环 ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for ax, ass1 in zip(axes, ["deficient", "normal"]):
    x = np.arange(len(PROFILES))
    w = 0.36
    mono = [max(R["V10_2_profiles"][p][ass1]["sugar_only"][s]["tolerable_closure_90d"]
                for s in ["continuous", "5on2off"]) for p in PROFILES]
    arg = [max(R["V10_2_profiles"][p][ass1]["sugar_plus_arg"][s]["tolerable_closure_90d"]
               for s in ["continuous", "5on2off"]) for p in PROFILES]
    v4 = [V4_TRIPLE_BEST[p] for p in PROFILES]
    ax.bar(x - w / 2, np.array(mono) * 100, w, label="sugar only", color="#9db8c9")
    ax.bar(x + w / 2, np.array(arg) * 100, w, label="sugar + Arg deprivation (eff 0.6)",
           color="#c0392b")
    ax.plot(x, np.array(v4) * 100, "D", color="#7d6608", markersize=5,
            label="v4 triple best (ref)")
    ax.set_xticks(x)
    ax.set_xticklabels([LABELS[p] for p in PROFILES], fontsize=8.5, rotation=28, ha="right")
    ax.set_ylabel("tolerable closure 90d (%)", fontsize=10)
    ax.set_title("ASS1-deficient" if ass1 == "deficient" else "ASS1-normal",
                 fontsize=11)
    ax.set_ylim(0, 36)
    ax.grid(axis="y", alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")
fig.suptitle("v10: tolerable closure 90d by profile (best of continuous / 5on2off, n=250/arm)\n"
             "Arginine deprivation adds most in profile A; v4 triple still leads everywhere",
             fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(OUTDIR, "v10_fig1_profiles.png"), dpi=150)
plt.close(fig)

# ---------------- 图 2：药效扫描（A、C 缺失型） ----------------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
effs = [0.0, 0.3, 0.6, 0.9]
for ax, pk in zip(axes, ["A", "C"]):
    for sched, style, lab in [("continuous", "-o", "tolerable, continuous"),
                              ("5on2off", "--s", "tolerable, 5on2off")]:
        tol = [R["V10_3_eff_sweep"][pk][f"eff{e}"][sched]["tolerable_closure_90d"] * 100
               for e in effs]
        ax.plot(effs, tol, style, label=lab)
    esc = [R["V10_3_eff_sweep"][pk][f"eff{e}"]["continuous"]["escape_90d"] * 100
           for e in effs]
    tox = [R["V10_3_eff_sweep"][pk][f"eff{e}"]["continuous"]["N_toxic_frac"] * 100
           for e in effs]
    ax.plot(effs, esc, "-^", color="#7d6608", label="escape, continuous")
    ax.plot(effs, tox, ":x", color="#555555", label="toxicity, continuous")
    ax.set_xlabel("ADI-PEG20-like efficacy eff_arg", fontsize=10)
    ax.set_xticks(effs)
    ax.set_title(f"profile {pk} (ASS1-deficient)", fontsize=11)
    ax.set_ylim(0, 100)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="best")
axes[0].set_ylabel("rate 90d (%)", fontsize=10)
fig.suptitle("v10: efficacy sweep in ASS1-deficient tumours (n=250/arm)\n"
             "A saturates at eff 0.6; C barely moves — L escape stays dominant",
             fontsize=11)
fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(os.path.join(OUTDIR, "v10_fig2_eff_sweep.png"), dpi=150)
plt.close(fig)
print("WROTE v10_fig1_profiles.png, v10_fig2_eff_sweep.png")
