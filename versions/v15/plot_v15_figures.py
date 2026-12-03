"""v15 绘图：图1 R=4 分画像可耐受闭环随 (c,d) 场景的变化；图2 c×d 热图（R=4 vs R=25）；
图3 机制分解——灌注吃闭环、载体吃耐受（A、F 画像）。"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

OUT = "/home/hatch/workspace/tumor-threshold-sim/versions/v15"
r = json.load(open(f"{OUT}/results.json"))
G = r["G2_profiles"]
PROF = {"A": "A 老年体弱", "B": "B 术后残留", "C": "C 转移快生长",
        "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期"}
V09_TOL_3 = {"A": 50.5, "B": 54.0, "C": 45.0, "D": 57.0, "E": 42.0, "F": 59.0}

def tol(pk, R, c, d, sched=3):
    return G[pk][f"R{R}"][f"c{c:g}"][f"d{d:g}"][f"sched{sched}"]["tolerable_closure_90d"] * 100

# ---------------- 图1：R=4, 5给2停，分画像 × 场景 ----------------
scenarios = [(0, 1.0, "v09 原模型\nc=0, d=1.0"),
             (0, 0.8, "仅灌注轻度\nd=0.8"),
             (0, 0.5, "仅灌注中度\nd=0.5"),
             (0.1, 1.0, "仅载体轻度\nc=0.1"),
             (0.1, 0.5, "两者中度\nc=0.1, d=0.5"),
             (0.3, 0.2, "两者重度\nc=0.3, d=0.2")]
fig, ax = plt.subplots(figsize=(13, 6))
x = np.arange(6)
w = 0.13
colors = ["#2c6e3f", "#7fb069", "#c9a227", "#d95d39", "#8e2f32", "#4a4a4a"]
for i, (c, d, lab) in enumerate(scenarios):
    vals = [tol(pk, 4, c, d) for pk in "ABCDEF"]
    ax.bar(x + (i - 2.5) * w, vals, w, label=lab, color=colors[i])
ax.axhline(50, color="grey", ls=":", lw=1.5, label="50% 线")
ax.set_xticks(x)
ax.set_xticklabels([PROF[p] for p in "ABCDEF"])
ax.set_ylabel("可耐受闭环 90天 (%)")
ax.set_ylim(0, 105)
ax.set_title("v15 图1：R=4 + 5给2停，可耐受闭环随载体毒性 c 与灌注折扣 d 的变化\n"
             "v09 结论（4/6 画像 >50%）只在最左侧两档成立；中度组合压力下 0/6 画像过 50%",
             fontsize=12)
ax.legend(fontsize=8.5, ncol=3, loc="upper right")
ax.grid(True, axis="y", alpha=0.3)
plt.tight_layout()
plt.savefig(f"{OUT}/v15_fig1_R4_scenarios.png", dpi=150)
plt.close()

# ---------------- 图2：c×d 热图，R=4 vs R=25（5给2停，六画像平均 + 过 50% 画像数） ----
fig, axes = plt.subplots(1, 2, figsize=(12, 5.0))
fig.suptitle("v15 图2：载体毒性 × 灌注限制联合热图——R=4 崩塌，R=25 只能部分救回",
             fontsize=12)
for ax, R in zip(axes, (4, 25)):
    mean_tol = np.zeros((3, 4))
    counts = np.zeros((3, 4), dtype=int)
    for i, c in enumerate([0.0, 0.1, 0.3]):
        for j, d in enumerate([1.0, 0.8, 0.5, 0.2]):
            vals = [tol(pk, R, c, d) for pk in "ABCDEF"]
            mean_tol[i, j] = np.mean(vals)
            counts[i, j] = sum(1 for v in vals if v >= 50)
    im = ax.imshow(mean_tol, vmin=0, vmax=100, cmap="RdYlGn")
    for i in range(3):
        for j in range(4):
            ax.text(j, i, f"{mean_tol[i, j]:.0f}%\n({counts[i, j]}/6)",
                    ha="center", va="center", fontsize=11,
                    color="black" if mean_tol[i, j] > 40 else "white")
    ax.set_xticks(range(4))
    ax.set_xticklabels(["d=1.0", "d=0.8", "d=0.5", "d=0.2"])
    ax.set_yticks(range(3))
    ax.set_yticklabels(["c=0", "c=0.1", "c=0.3"])
    ax.set_xlabel("灌注折扣 d（越小核心药越少）")
    ax.set_title(f"R={R}，5给2停：六画像平均可耐受闭环\n括号内为过 50% 的画像数", fontsize=11)
axes[0].set_ylabel("载体毒性系数 c")
plt.subplots_adjust(left=0.07, right=0.88, top=0.82, bottom=0.12, wspace=0.25)
cax = fig.add_axes([0.90, 0.12, 0.02, 0.70])
fig.colorbar(im, cax=cax, label="平均可耐受闭环 (%)")
plt.savefig(f"{OUT}/v15_fig2_heatmap.png", dpi=150)
plt.close()

# ---------------- 图3：机制分解（A、F 画像，5给2停）----------------
fig, axes = plt.subplots(1, 2, figsize=(13, 5.5), sharey=True)
scen3 = [(0, 1.0, "v09\nc=0,d=1"), (0, 0.5, "仅灌注\nd=0.5"),
         (0, 0.2, "仅灌注\nd=0.2"), (0.1, 1.0, "仅载体\nc=0.1"),
         (0.1, 0.5, "两者\nc=0.1,d=0.5"), (0.3, 0.2, "两者\nc=0.3,d=0.2")]
for ax, pk in zip(axes, ("A", "F")):
    cl, es, tx = [], [], []
    for c, d, _ in scen3:
        s = G[pk]["R4"][f"c{c:g}"][f"d{d:g}"]["sched3"]
        cl.append(s["closure_90d"] * 100)
        es.append(s["escape_90d"] * 100)
        tx.append(s["N_toxic_frac"] * 100)
    x = np.arange(len(scen3))
    w = 0.25
    ax.bar(x - w, cl, w, label="闭环率", color="#2c6e3f")
    ax.bar(x, es, w, label="逃逸率", color="#d95d39")
    ax.bar(x + w, tx, w, label="毒性率", color="#8e2f32")
    ax.set_xticks(x)
    ax.set_xticklabels([s[2] for s in scen3], fontsize=9)
    ax.set_title(f"{PROF[pk]}：R=4，5给2停", fontsize=11)
    ax.set_ylim(0, 105)
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=9)
axes[0].set_ylabel("90天发生率 (%)")
fig.suptitle("v15 图3：两道关吃掉的是不同的东西——灌注吃闭环（逃逸升）、载体吃耐受（毒性升）",
             fontsize=12)
plt.tight_layout(rect=[0, 0, 1, 0.93])
plt.savefig(f"{OUT}/v15_fig3_decomposition.png", dpi=150)
plt.close()
print("FIGURES DONE")
