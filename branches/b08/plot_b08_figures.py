"""b08 figures: dose x fractionation tolerable closure (90d/180d) + 180d retention.
Reads branches/b08/results.json (39,600 sims)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as _fm
for _p in ("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
           "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"):
    try:
        _fm.fontManager.addfont(_p)
    except Exception:
        pass
plt.rcParams["font.family"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

HERE = os.path.dirname(os.path.abspath(__file__))
r = json.load(open(os.path.join(HERE, "results.json")))
M = r["M1_main"]
PROFILES = ["A", "B", "C", "D", "E", "F"]
LABELS = {"A": "A\n老年体弱", "B": "B\n术后残留", "C": "C\n转移快生长",
          "D": "D\n肝肾不全", "E": "E\n低毒耐受", "F": "F\n年轻长期"}
SCHEMES = ["conv30", "conv50", "conv70", "hypo30", "hypo50", "hypo70"]
SCH_LABELS = ["常规\n30 Gy", "常规\n50 Gy", "常规\n70 Gy", "大分割\n30 Gy", "大分割\n50 Gy", "大分割\n70 Gy"]
COLORS = ["#8fa8c8", "#2e6da4", "#c0392b", "#e0a458", "#d35400", "#7b241c"]

# ---- Fig 1: tolerable closure by dose x fractionation, rt_first 5on2off, 90d vs 180d ----
fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
for ax, day, title in ((axes[0], 90, "90 天可耐受闭环（先放后糖，5给2停）"),
                       (axes[1], 180, "180 天可耐受闭环（先放后糖，5给2停）")):
    x = np.arange(len(PROFILES))
    w = 0.13
    for i, sch in enumerate(SCHEMES):
        vals = [M[pk][f"rt_first_{sch}_s3"][f"tolerable_closure_{day}d"] for pk in PROFILES]
        ax.bar(x + (i - 2.5) * w, vals, w, label=SCH_LABELS[i], color=COLORS[i],
               edgecolor="white", linewidth=0.4)
    ax.set_xticks(x)
    ax.set_xticklabels([LABELS[p] for p in PROFILES], fontsize=9)
    ax.set_title(title, fontsize=11)
    ax.set_ylim(0, 0.65)
    ax.set_ylabel("可耐受闭环率" if day == 90 else "")
    ax.grid(axis="y", alpha=0.3)
    ax.text(0.98, 0.96, "70 Gy 三档可耐受闭环均为 0\n（BED3 116.7 / 216.7 / 303.3 > 100，晚期毒性线）",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.5,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#c0392b", alpha=0.9))
axes[0].legend(fontsize=8, ncol=3, loc="upper left")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "b08_fig1_tol_by_dose_fractionation.png"), dpi=150)
plt.close(fig)

# ---- Fig 2: 90d -> 180d evaporation for the viable arms (B/D/E responders + F) ----
fig, ax = plt.subplots(figsize=(11, 4.8))
arms = [("conv30", "常规 30 Gy"), ("hypo30", "大分割 30 Gy"), ("conv50", "常规 50 Gy")]
show = ["B", "D", "E", "F"]
x = np.arange(len(show) * len(arms))
w = 0.38
vals90, vals180 = [], []
for pk in show:
    for sch, _ in arms:
        vals90.append(M[pk][f"rt_first_{sch}_s3"]["tolerable_closure_90d"])
        vals180.append(M[pk][f"rt_first_{sch}_s3"]["tolerable_closure_180d"])
vals90 = np.array(vals90); vals180 = np.array(vals180)
ax.bar(x - w / 2, vals90, w, label="90 天", color="#2e6da4", edgecolor="white")
ax.bar(x + w / 2, vals180, w, label="180 天", color="#e0a458", edgecolor="white")
for i, (v90, v180) in enumerate(zip(vals90, vals180)):
    ret = v180 / v90 if v90 > 0 else float("nan")
    ax.text(i, max(v90, v180) + 0.02, f"保留 {ret:.0%}" if v90 > 0 else "—",
            ha="center", fontsize=8.5)
ax.set_xticks(x)
ax.set_xticklabels([f"{pk} · {lab.replace('常规 ', '常规').replace('大分割 ', '大分割')}" for pk in show for _, lab in arms],
                   fontsize=8.5, rotation=30, ha="right")
ax.set_ylim(0, 0.68)
ax.set_ylabel("可耐受闭环率")
ax.set_title("先放后糖 + 5给2停：90 天收益到 180 天剩多少（可行剂量档）", fontsize=11)
ax.grid(axis="y", alpha=0.3)
ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "b08_fig2_retention_180d.png"), dpi=150)
plt.close(fig)
print("figures written")
