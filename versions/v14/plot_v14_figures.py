"""v14 绘图：图1 分画像可耐受闭环；图2 C 画像分解 + A 画像反弹。"""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
_FP = font_manager.FontProperties(fname="/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")
plt.rcParams["font.family"] = _FP.get_name()
import numpy as np

R = json.load(open("results.json"))
OUT = "."

profiles = ["A", "B", "C", "D", "E", "F"]
labels = {"A": "A 老年慢生长", "B": "B 术后残留", "C": "C 转移快生长",
          "D": "D 肝肾不全", "E": "E 低毒耐受", "F": "F 年轻长期"}
arms = [("noS_triple", "无 S 三药基线", "#8a8a8a"),
        ("S03_ox0", "+S, 无 OXPHOS", "#c0392b"),
        ("S03_ox06", "+S + OXPHOS 0.6", "#2e86c1"),
        ("S03_ox09", "+S + OXPHOS 0.9", "#1e8449")]

# ---------------- 图 1 ----------------
fig, ax = plt.subplots(figsize=(10.5, 4.6))
x = np.arange(len(profiles))
w = 0.19
for i, (key, lab, col) in enumerate(arms):
    vals = [R["V14_P_profiles_continuous"][p][key]["tolerable_closure_90d"] * 100
            for p in profiles]
    ax.bar(x + (i - 1.5) * w, vals, w, label=lab, color=col)
ax.axhline(31.6, color="#b7950b", linestyle="--", linewidth=1.2,
           label="v4 最佳 31.6%（A 画像 5给2停）")
ax.set_xticks(x)
ax.set_xticklabels([labels[p] for p in profiles], fontsize=10)
ax.set_ylabel("可耐受闭环 90 天（%）", fontsize=11)
ax.set_title("v14 图1：加干细胞 S 与 OXPHOS 抑制后的可耐受闭环（持续给药，n=200/臂）",
             fontsize=12)
ax.set_ylim(0, 46)
ax.legend(fontsize=9, ncol=2, loc="upper left")
ax.grid(axis="y", alpha=0.3)
for spine in ["top", "right"]:
    ax.spines[spine].set_visible(False)
fig.tight_layout()
fig.savefig(f"{OUT}/v14_fig1_tolerable_by_profile.png", dpi=150)
print("fig1 saved")

# ---------------- 图 2 ----------------
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4.4))

# (a) C 画像闭环分解：杀 S 的贡献（持续给药）
c = R["V14_P_profiles_continuous"]["C"]
cats = ["无 S\n三药基线", "+S\n无 OXPHOS", "+S + OX\n0.6（杀 S）",
        "+S + OX\n0.6（不杀 S）", "+S + OX\n0.9（杀 S）", "+S + OX\n0.9（不杀 S）"]
keys = ["noS_triple", "S03_ox0", "S03_ox06", "S03_ox06_nokill",
        "S03_ox09", "S03_ox09_nokill"]
cl = [c[k]["closure_90d"] * 100 for k in keys]
tol = [c[k]["tolerable_closure_90d"] * 100 for k in keys]
xx = np.arange(len(cats))
a1.bar(xx - 0.2, cl, 0.4, label="闭环 90 天", color="#2e86c1")
a1.bar(xx + 0.2, tol, 0.4, label="可耐受闭环", color="#1e8449")
a1.set_xticks(xx)
a1.set_xticklabels(cats, fontsize=9)
a1.set_ylabel("比例（%）", fontsize=11)
a1.set_title("(a) C 画像：OXPHOS 的收益多少来自杀 S？", fontsize=11)
a1.set_ylim(0, 85)
a1.legend(fontsize=9)
a1.grid(axis="y", alpha=0.3)
for spine in ["top", "right"]:
    a1.spines[spine].set_visible(False)

# (b) A 画像停药反弹（90 天停药 -> 180 天）
rb = R["V14_R_rebound"]["A"]
cats2 = ["无 S\n三药", "+S\n无 OXPHOS", "+S + OX\n0.6（杀 S）",
         "+S + OX\n0.6（不杀 S）", "+S + OX\n0.9（杀 S）"]
keys2 = ["noS_triple", "S03_ox0", "S03_ox06", "S03_ox06_nokill", "S03_ox09"]
vals2 = [rb[k]["rebound_180d_among_closed"] * 100 for k in keys2]
cols2 = ["#8a8a8a", "#c0392b", "#1e8449", "#e67e22", "#1e8449"]
a2.bar(np.arange(len(cats2)), vals2, 0.55, color=cols2)
a2.set_xticks(np.arange(len(cats2)))
a2.set_xticklabels(cats2, fontsize=9)
a2.set_ylabel("90 天闭环者中 180 天反弹比例（%）", fontsize=10)
a2.set_title("(b) A 画像：S 是停药反弹的种子库", fontsize=11)
a2.set_ylim(0, 105)
a2.grid(axis="y", alpha=0.3)
for spine in ["top", "right"]:
    a2.spines[spine].set_visible(False)

fig.suptitle("v14 图2：干细胞 S 的两处漏网——C 画像 90 天逃逸与 A 画像停药反弹",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(f"{OUT}/v14_fig2_C_decomposition_A_rebound.png", dpi=150)
print("fig2 saved")
