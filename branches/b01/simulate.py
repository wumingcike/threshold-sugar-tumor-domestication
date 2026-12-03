"""
分支 b01：v09 递送机制组合（transporter selectivity × prodrug × targeted）
================================================================================
定位：本文件是“假说 + 计算建模”研究的分支工作，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

父版本：v09（versions/v09/）。基础模型逐字沿用 v09（即 v4 三药 +
V09-1 递送模块）：H/L/N 的 ODE、Hill 阈值 K、替代燃料 alt、H→L 突变、
三药效应（自噬 0.30*E2a*I；FAO：alt*(1-0.7*E2f)，L 额外死亡 0.10*E2f、
H 0.03*E2f）、毒性线性叠加、画像定义（A-F）、终点定义（90 天闭环 /
可耐受闭环 / 逃逸 / 毒性）、采样框（K ~ loguniform(0.05, 1.0)，
n ~ U(2, 8)，u_L ~ U(0.10, 0.60)，u_N ~ U(0.05, 0.60)，
alt ~ U(0, 0.80)，c_L ~ U(0.5, 1.5)，mu ~ loguniform(1e-5, 1e-2)）、
三药药效 eff_auto = eff_fao = 0.6、给药方式持续与 5 给 2 停。
唯一新增内容是 B01-1 组合递送模块（见下）。

想法一句话：v09 证明单机制递送能把可耐受闭环抬到 50% 以上，但每个机制
都有自己的天花板（转运体 R≤4、前药 R≤25、靶向 R≤100 且后两者已标
“非常乐观”）；本分支问：把两个机制叠起来，R 能不能继续往上叠、
可耐受闭环能不能继续往上走——还是撞上同一个平台，边际递减到零？

----------------------------------------------------------------------
B01-1 组合规则（核心假设，必须先写清）
----------------------------------------------------------------------
单机制 i 由一对系数定义：(E_Ti, E_Ni)，选择性比 R_i = E_Ti / E_Ni。
两个机制先后作用于同一分子：组织分布 → 微环境激活 → 膜转运摄取，
是串联的过滤步骤。因此主规则取“独立串联过滤”：

  主规则 P（乘积规则，乐观上界）：
      E_T = E_T1 * E_T2 ，  E_N = E_N1 * E_N2 ，  R = R1 * R2
  但加两道硬上限，理由见下：
      E_T ≤ 10 ：v09 已把 E_T=10 标为“非常乐观、无先例”（纳米粒肿瘤
                 蓄积相对游离药通常只有约 2–3 倍）；组合不能靠乘出
                 E_T=25、50 来赢，那是把乐观假设再乘一遍。
      E_N ≥ 0.1：v09 已把 E_N=0.1（正常摄取降 90%）标为“对葡萄糖
                 类似物没有先例”；组合不能靠乘出 E_N=0.02、0.01 来赢。
  这两道上限是本分支最重要的方法学决定：没有它们，乘积规则会给出
  R=400、R=2500 这种荒谬数字，组合“必胜”就成了同义反复。
  上限命中时记为“封顶/触底”，该组合臂与单机制高档退化为同一
  (E_T, E_N)，结果必然相同——这本身就是一个结论（见报告 §4.4）。

  敏感性规则 S（加性超额规则，保守对照）：
      E_T = 1 + (E_T1-1) + (E_T2-1) ，同样封顶 10；
      E_N = 1 - [(1-E_N1) + (1-E_N2)] ，同样触底 0.1。
  即：肿瘤富集的“超额部分”相加而不是相乘；正常组织“少掉的
  份额”相加而不是相乘。规则 S 模拟两种机制部分走同一条通路、
  不能完全独立叠加的情形。如果主规则 P 与规则 S 给出同样的
  平台结论，则结论不由“怎么叠加”这一假设驱动。

  对照规则 U（无上限乘积，仅 1 个诊断臂）：
      C2 组合去掉两道上限：E_T=25，E_N=0.02，R=1250。
  这不是一个候选方案，是归谬检验：用来量“模型本身有没有天花板”。
  若 R=1250 也只比 R=100 高一点，说明平台是模型内生的；若它冲到
  ~100%，说明 v09 的高数字全靠上限假设兜底，组合的“胜利”只是
  参数外推的胜利。该臂在报告中单独标注，不计入组合档位比较。

三种组合（任务书指定）：
  (a) 转运体选择性 + 前药激活
  (b) 转运体选择性 + 靶向递送
  (c) 前药激活 + 靶向递送

单机制父档（v09 D 档原样重跑，同种子、同分母作对照）：
  S0 基线      (1, 1.0) R=1    v4 三药对照
  Sa_hi       (2, 0.5) R=4    (a) 转运体选择性上限
  Sb_lo       (2, 0.5) R=4    (b) 前药下限（与 Sa_hi 数值重合，机制不同）
  Sb_mid      (5, 0.5) R=10   (b) 前药中段（v09 D3 数值）
  Sb_hi       (5, 0.2) R=25   (b) 前药上限（v09 D4）
  Sc_mid      (5, 0.1) R=50   (c) 靶向中段（v09 D5）
  Sc_hi       (10, 0.1) R=100 (c) 靶向上限（v09 D6，非常乐观）
  注：Sb_lo 与 Sa_hi 数值相同但机制归属不同，在模型里是同一个臂；
  只跑一次，两个名字共享结果，并在报告中明说。

组合臂（主规则 P；E_T/E_N 栏为封顶/触底后的实际值）：
  (a) 转运体 × 前药：
    A1 a_mid(1.5,0.75) × b_lo(2,0.5)   → (3.0, 0.375) R=8
    A2 a_hi (2,0.5)    × b_lo(2,0.5)   → (4.0, 0.25)  R=16
    A3 a_hi (2,0.5)    × b_hi(5,0.2)   → (10, 0.1)    R=100（E_T 封顶、E_N 触底）
  (b) 转运体 × 靶向：
    B1 a_hi (2,0.5)    × c_lo(2,0.5)   → (4.0, 0.25)  R=16
    B2 a_hi (2,0.5)    × c_mid(5,0.1)  → (10, 0.1)    R=100（E_T 封顶、E_N 触底）
    B3 a_hi (2,0.5)    × c_hi(10,0.1)  → (10, 0.1)    R=100（退化：与 B2 同臂，不重跑）
  (c) 前药 × 靶向：
    C1 b_lo (2,0.5)    × c_lo(2,0.5)   → (4.0, 0.25)  R=16
    C2 b_hi (5,0.2)    × c_mid(5,0.1)  → (10, 0.1)    R=100（E_T 封顶、E_N 触底）
    C3 b_hi (5,0.2)    × c_hi(10,0.1)  → (10, 0.1)    R=100（退化：与 C2 同臂，不重跑）
  规则 S 对照臂（只跑三个高档，看结论是否随叠加规则改变）：
    A3s (6.0, 0.1) R=60；B2s (6.0, 0.1) R=60；C2s (9.0, 0.1) R=90
  诊断臂：C2u (25, 0.02) R=1250（无上限乘积，归谬检验）

参数来源标注：
- 单机制系数范围全部沿用 v09 §2.2：(a) 的 R≤4 有 FDG-PET 肿瘤/肝
  SUV 比约 2–5 倍的文献量级支撑（paper_full.md §2.11），其余
  （前药 E_T=5、靶向 E_T=10、E_N=0.1）v09 已自标假设/非常乐观，
  本分支不重复论证、不新增任何文献数字。
- 组合规则（乘积 / 加性超额）与两道上限（E_T≤10、E_N≥0.1）是
  本分支新增的建模假设，没有实测数据支撑；报告如实标注。
- 不编造实验数据：没有任何体外/体内实测摄取比、激活比被引入。

扫描设计（B01-2）：
- 画像随机抽样：6 画像 × 17 个独立臂 × 2 种给药 × 200 次 = 40,800 次。
  17 个独立臂 = 6 个单机制（S0、Sa_hi、Sb_mid、Sb_hi、Sc_mid、Sc_hi；
  Sb_lo 与 Sa_hi 同臂）+ 7 个组合主规则臂（A1、A2、A3、B1、B2、C1、C2）
  + 3 个规则 S 对照臂（A3s、B2s、C2s）+ 1 个诊断臂（C2u）。
  B3、C3 因封顶退化为 B2、C2 的同一 (E_T,E_N)，不重跑、不计入总数，
  在报告中列为退化臂。
- 同画像、同给药方式下所有臂共用同一批 200 个抽样参数（与 v09 同种子、
  同偏移量），因此臂间差值是配对差值：报告组合相对最优单亲本的
  配对 Δ 及其标准误（配对差的标准差 / √n），而不是两个独立比例
  之差——n=200 时独立比例差的标准误约 5 个百分点，会把小增益
  误判为信号；配对口径下标准误通常 <2 个百分点。
- 合计 40,800 次模拟。

诚实性声明：
- 不挑参数角落：全部结论用全画像抽样（K、alt、u_N 全分布），
  不用网格单点切片；组合高档的“胜利”若只来自封顶后的 R=100，
  报告将判为退化而非增益。
- R=25/100 已自标“非常乐观”，组合臂里 R=100 的档位继承同一标注，
  不因“两个机制叠加”就变得现实——两个未经证实的假设相乘，
  不确定性是相乘，不是相抵。
- 模型未计入：递送载体本身毒性（v15 的 c 关）、肿瘤核心灌注限制
  （v15 的 d 关）、两种机制联用的新毒性/新相互作用（例如靶向载体
  改变前药激活环境）。真实组合收益只会比本分支更低。
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数（逐字沿用 v09/v4） ----------------
R_H = 0.9
R_L = 0.45
R_N = 0.40
D_H = 0.05
D_L = 0.05
D_N = 0.05
KCAP = 1.0
K_N = 1.0
K_C = 1.0
K_ELIM_STD = np.log(2) / 0.5
TAU2 = 0.5 / np.log(2)
BETA_A = 0.15
BETA_F = 0.10
S0_STD = 1.0

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

# ---------------- 患者画像（逐字沿用 v4/v09） ----------------
PROFILES = {
    "A": dict(label="A_老年体弱慢生长_低负荷",
              r_scale=0.25, H0=0.02, L0=0.001, N0=0.50,
              tox_f1=0.70, tox_f2=0.85, k_elim_factor=1.0, S0=1.0),
    "B": dict(label="B_术后微小残留病灶",
              r_scale=0.50, H0=0.005, L0=0.0005, N0=0.60,
              tox_f1=0.50, tox_f2=0.70, k_elim_factor=1.0, S0=1.0),
    "C": dict(label="C_转移性快生长_高负荷_需快速缩瘤",
              r_scale=1.00, H0=0.30, L0=0.010, N0=0.60,
              tox_f1=0.50, tox_f2=0.70, k_elim_factor=1.0, S0=1.0),
    "D": dict(label="D_肝肾功能不全_清除慢",
              r_scale=0.50, H0=0.08, L0=0.002, N0=0.50,
              tox_f1=0.65, tox_f2=0.80, k_elim_factor=0.5, S0=1.0),
    "E": dict(label="E_合并症多_只能耐受低毒方案",
              r_scale=0.50, H0=0.08, L0=0.002, N0=0.60,
              tox_f1=0.80, tox_f2=0.90, k_elim_factor=1.0, S0=1.0),
    "F": dict(label="F_年轻体健_要求长期控制",
              r_scale=0.75, H0=0.08, L0=0.002, N0=0.60,
              tox_f1=0.50, tox_f2=0.70, k_elim_factor=1.0, S0=1.0),
}

# ---------------- 组合规则 ----------------
E_T_CAP = 10.0   # v09 非常乐观上限；组合不得超过
E_N_FLOOR = 0.1  # v09 无先例下限；组合不得低于


def combine_product(m1, m2):
    """主规则 P：独立串联过滤，乘积 + 封顶/触底。m = (E_T, E_N)。"""
    et = min(m1[0] * m2[0], E_T_CAP)
    en = max(m1[1] * m2[1], E_N_FLOOR)
    capped = (m1[0] * m2[0] > E_T_CAP) or (m1[1] * m2[1] < E_N_FLOOR)
    return (et, en), capped


def combine_additive(m1, m2):
    """敏感性规则 S：超额相加 + 封顶/触底。"""
    et = min(1.0 + (m1[0] - 1.0) + (m2[0] - 1.0), E_T_CAP)
    en = max(1.0 - ((1.0 - m1[1]) + (1.0 - m2[1])), E_N_FLOOR)
    capped = (1.0 + (m1[0] - 1.0) + (m2[0] - 1.0) > E_T_CAP) or \
             (1.0 - ((1.0 - m1[1]) + (1.0 - m2[1])) < E_N_FLOOR)
    return (et, en), capped


# 单机制父档的数值见 ARMS（沿用 v09 D 档）；组合臂的父机制对为：
#   a_mid (1.5, 0.75) R=2、a_hi (2.0, 0.5) R=4、b_lo (2.0, 0.5) R=4、
#   b_hi (5.0, 0.2) R=25、c_lo (2.0, 0.5) R=4、c_mid (5.0, 0.1) R=50、
#   c_hi (10.0, 0.1) R=100。

# 独立臂定义：arm -> (E_T, E_N, 说明)
ARMS = {
    # --- 单机制对照（v09 D 档原样；Sb_lo 与 Sa_hi 同臂，只列一次）---
    "S0_baseline": (1.0, 1.0, "无递送（v4 三药对照）R=1"),
    "Sa_hi": (2.0, 0.5, "单机制 (a) 转运体选择性上限 R=4"),
    "Sb_mid": (5.0, 0.5, "单机制 (b) 前药弱 R=10（v09 D3）"),
    "Sb_hi": (5.0, 0.2, "单机制 (b) 前药强 R=25（v09 D4）"),
    "Sc_mid": (5.0, 0.1, "单机制 (c) 靶向中 R=50（v09 D5）"),
    "Sc_hi": (10.0, 0.1, "单机制 (c) 靶向强 R=100（v09 D6，非常乐观）"),
    # --- 组合 (a) 转运体 × 前药，主规则 P ---
    "A1": (3.0, 0.375, "组合 (a) a_mid×b_lo，主规则 P，R=8"),
    "A2": (4.0, 0.25, "组合 (a) a_hi×b_lo，主规则 P，R=16"),
    "A3": (10.0, 0.1, "组合 (a) a_hi×b_hi，主规则 P，R=100（E_T 封顶、E_N 触底）"),
    # --- 组合 (b) 转运体 × 靶向，主规则 P ---
    "B1": (4.0, 0.25, "组合 (b) a_hi×c_lo，主规则 P，R=16"),
    "B2": (10.0, 0.1, "组合 (b) a_hi×c_mid，主规则 P，R=100（E_T 封顶、E_N 触底）"),
    # --- 组合 (c) 前药 × 靶向，主规则 P ---
    "C1": (4.0, 0.25, "组合 (c) b_lo×c_lo，主规则 P，R=16"),
    "C2": (10.0, 0.1, "组合 (c) b_hi×c_mid，主规则 P，R=100（E_T 封顶、E_N 触底）"),
    # --- 规则 S 对照（加性超额）---
    "A3s": (6.0, 0.1, "组合 (a) a_hi×b_hi，规则 S，R=60"),
    "B2s": (6.0, 0.1, "组合 (b) a_hi×c_mid，规则 S，R=60"),
    "C2s": (9.0, 0.1, "组合 (c) b_hi×c_mid，规则 S，R=90"),
    # --- 诊断臂：无上限乘积（归谬检验，不计入组合档位）---
    "C2u": (25.0, 0.02, "诊断：C2 去掉上限，E_T=25、E_N=0.02，R=1250（荒谬检验）"),
}
# 退化臂（封顶后与已跑臂同一 (E_T,E_N)，不重跑）：
DEGENERATE = {
    "B3": ("B2", "组合 (b) a_hi×c_hi，主规则 P：未封顶 (20, 0.05) R=400，"
                 "封顶后 (10, 0.1) 与 B2 同臂"),
    "C3": ("C2", "组合 (c) b_hi×c_hi，主规则 P：未封顶 (50, 0.02) R=2500，"
                 "封顶后 (10, 0.1) 与 C2 同臂"),
    "Sb_lo": ("Sa_hi", "单机制 (b) 前药下限 (2, 0.5) R=4，数值与 Sa_hi 相同"),
}
ARM_ORDER = list(ARMS.keys())
# 每个组合臂的最优单亲本（用于配对 Δ）：取两个父机制中 R 较高的那个单机制臂
BEST_SINGLE_PARENT = {
    "A1": "Sa_hi", "A2": "Sa_hi", "A3": "Sb_hi",
    "B1": "Sa_hi", "B2": "Sc_mid",
    "C1": "Sa_hi", "C2": "Sb_hi",
    "A3s": "Sb_hi", "B2s": "Sc_mid", "C2s": "Sb_hi",
}


def hill(C, K, n):
    Cn = np.power(np.maximum(C, 0.0), n)
    Kn = np.power(K, n)
    return Cn / (Kn + Cn)


def sched_on(t, code):
    t = np.asarray(t, dtype=float)
    code = np.asarray(code)
    on = np.zeros(np.broadcast(t, code).shape, dtype=bool)
    on = np.where(code == 2, True, on)
    day = np.floor(t)
    on = np.where(code == 3, (day % 7) < 5, on)
    return on


def simulate_batch(P, bp):
    """向量化 Euler 积分（180 天），v4 三药 + V09-1 递送模块（逐字沿用 v09）。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f = P["eff_fao"] * bp.get("eff_scale", 1.0)
    sched = P["sched"].astype(int)
    E_T = P["E_T"]; E_N = P["E_N"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m)
    S_cur = np.full(m, S0)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    N_trough = N.copy()
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        CH += DT * (E_T * S_cur - K_C * CH)
        CL += DT * (uL * E_T * S_cur - K_C * CL)
        CN += DT * (uN * E_N * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f, 0.0)
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H
        dN = rN * tox_factor * (1 - IN) * N * (1 - N / K_N) - D_N * N
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        dHc = rH * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = rL * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
        dNc = rN * Nc * (1 - Nc / K_N) - D_N * Nc
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "N_trough": N_trough}


def metrics(res, bp, day):
    idx = SNAP_DAYS.index(day)
    H = res["H"][idx]; L = res["L"][idx]; Hc = res["Hc"][idx]
    H_supp = (H < 0.15) & (H < 0.3 * np.maximum(Hc, 1e-9))
    L_take = (L >= 0.15) & (L > H)
    closure = H_supp & (~L_take)
    idx30 = SNAP_DAYS.index(30)
    N30 = res["N"][idx30]; Nc30 = res["Nc"][idx30]
    f1 = bp.get("tox_f1", 0.50); f2 = bp.get("tox_f2", 0.70)
    N0 = bp.get("N0", 0.60)
    toxic = (res["N_trough"] < f1 * N0) | (N30 < f2 * np.maximum(Nc30, 1e-9))
    return {"closure": closure, "H_supp": H_supp, "L_take": L_take,
            "toxic": toxic, "tolerable_closure": closure & (~toxic),
            "H": H, "L": L, "Hc": Hc}


def build_profile_random(profile_key, n=200, seed=20261203):
    """画像随机抽样，种子与偏移量逐字沿用 v09（同批参数，同分母对照）。"""
    _off = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}[profile_key]
    r = np.random.default_rng(seed + _off)
    K = np.exp(r.uniform(np.log(0.05), np.log(1.0), n))
    nn = r.uniform(2.0, 8.0, n)
    uL = r.uniform(0.10, 0.60, n)
    uN = r.uniform(0.05, 0.60, n)
    alt = r.uniform(0.0, 0.80, n)
    cL = r.uniform(0.5, 1.5, n)
    mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
    return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
            "c_L": cL, "mu": mu}


def profile_bp(profile_key):
    prof = PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}


def run_arm(base_P, bp, arm_key, sched):
    et, en, _ = ARMS[arm_key]
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), et)
    P["E_N"] = np.full(len(base_P["K"]), en)
    res = simulate_batch(P, bp)
    m90 = metrics(res, bp, 90)
    m180 = metrics(res, bp, 180)
    summ = {
        "arm": arm_key, "E_T": et, "E_N": en, "R": float(et / en),
        "n": int(len(base_P["K"])), "sched": int(sched),
        "closure_90d": float(m90["closure"].mean()),
        "tolerable_closure_90d": float(m90["tolerable_closure"].mean()),
        "escape_90d": float(m90["L_take"].mean()),
        "toxic_90d": float(m90["toxic"].mean()),
        "closure_180d": float(m180["closure"].mean()),
        "tolerable_closure_180d": float(m180["tolerable_closure"].mean()),
        "escape_180d": float(m180["L_take"].mean()),
        "H_mean_90d": float(m90["H"].mean()),
        "L_mean_90d": float(m90["L"].mean()),
    }
    bools = {"tol90": m90["tolerable_closure"], "clo90": m90["closure"],
             "esc90": m90["L_take"], "tox90": m90["toxic"],
             "tol180": m180["tolerable_closure"]}
    return summ, bools


def paired_delta(a, b):
    """配对差值 a-b（同一批抽样参数）：均值与标准误。"""
    d = a.astype(float) - b.astype(float)
    n = len(d)
    return float(d.mean()), float(d.std(ddof=1) / np.sqrt(n)) if n > 1 else 0.0


def main():
    # --- 先验算组合规则，写入结果供核对 ---
    rule_check = {}
    for m1n, m2n in [(("a_hi", (2.0, 0.5)), ("b_hi", (5.0, 0.2))),
                     (("a_hi", (2.0, 0.5)), ("c_mid", (5.0, 0.1))),
                     (("b_hi", (5.0, 0.2)), ("c_mid", (5.0, 0.1)))]:
        (n1, m1), (n2, m2) = m1n, m2n
        (etp, enp), capp = combine_product(m1, m2)
        (ets, ens), caps = combine_additive(m1, m2)
        rule_check[f"{n1}x{n2}"] = {
            "product": {"E_T": etp, "E_N": enp, "R": etp / enp,
                        "capped": bool(capp),
                        "uncapped": {"E_T": m1[0] * m2[0], "E_N": m1[1] * m2[1],
                                     "R": (m1[0] * m2[0]) / (m1[1] * m2[1])}},
            "additive": {"E_T": ets, "E_N": ens, "R": ets / ens,
                         "capped": bool(caps)},
        }
    print("组合规则验算：")
    for k, v in rule_check.items():
        print(f"  {k}: P={v['product']}  S={v['additive']}")

    results = {
        "branch": "b01",
        "parent_version": "v09",
        "idea": "v09 递送机制组合：转运体选择性 × 前药 × 靶向递送",
        "combination_rules": {
            "P_product": "E_T=E_T1*E_T2, E_N=E_N1*E_N2, 封顶 E_T<=10, 触底 E_N>=0.1（主规则）",
            "S_additive": "E_T=1+(E_T1-1)+(E_T2-1), E_N=1-[(1-E_N1)+(1-E_N2)], 同样封顶/触底（敏感性对照）",
            "U_uncapped": "仅诊断臂 C2u：去掉上限，E_T=25, E_N=0.02, R=1250（归谬检验）",
            "caps_rationale": "E_T=10 与 E_N=0.1 是 v09 自标的非常乐观/无先例上限；"
                              "无上限时乘积给出 R=400/2500，组合必胜成同义反复。",
        },
        "arms": {k: {"E_T": v[0], "E_N": v[1], "R": v[0] / v[1], "note": v[2]}
                 for k, v in ARMS.items()},
        "degenerate_arms_not_rerun": DEGENERATE,
        "rule_check": rule_check,
        "n_per_arm": 200,
    }

    total = 0
    profiles_out = {}
    # 保存配对布尔数组，供绘图与复核
    store = {}

    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=200)
        bp = profile_bp(pk)
        profiles_out[pk] = {}
        store[pk] = {}
        for arm in ARM_ORDER:
            profiles_out[pk][arm] = {}
            store[pk][arm] = {}
            for sched in (2, 3):
                s, bools = run_arm(base_P, bp, arm, sched)
                profiles_out[pk][arm][f"sched{sched}"] = s
                store[pk][arm][sched] = bools
                total += s["n"]
                print(f"[{pk} {arm:10s} sched{sched}] R={s['R']:7.1f} "
                      f"closure90={s['closure_90d']:.3f} tol90={s['tolerable_closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} toxic={s['toxic_90d']:.3f} "
                      f"tol180={s['tolerable_closure_180d']:.3f}")

    results["profiles"] = profiles_out

    # --- 配对 Δ：每个组合臂相对其最优单亲本（同批参数，同给药方式）---
    paired = {}
    for combo, parent in BEST_SINGLE_PARENT.items():
        paired[combo] = {}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            paired[combo][pk] = {}
            for sched in (2, 3):
                d_tol, se_tol = paired_delta(store[pk][combo][sched]["tol90"],
                                             store[pk][parent][sched]["tol90"])
                d_clo, se_clo = paired_delta(store[pk][combo][sched]["clo90"],
                                             store[pk][parent][sched]["clo90"])
                d_tox, se_tox = paired_delta(store[pk][combo][sched]["tox90"],
                                             store[pk][parent][sched]["tox90"])
                d_esc, se_esc = paired_delta(store[pk][combo][sched]["esc90"],
                                             store[pk][parent][sched]["esc90"])
                paired[combo][pk][f"sched{sched}"] = {
                    "best_single_parent": parent,
                    "delta_tolerable_closure_90d": d_tol,
                    "se_tolerable_closure_90d": se_tol,
                    "delta_closure_90d": d_clo,
                    "se_closure_90d": se_clo,
                    "delta_toxic_90d": d_tox,
                    "se_toxic_90d": se_tox,
                    "delta_escape_90d": d_esc,
                    "se_escape_90d": se_esc,
                }
    results["paired_delta_vs_best_single_parent"] = paired

    # --- 规则 P vs 规则 S：同一组合、两种叠加规则的差 ---
    rule_compare = {}
    for p_arm, s_arm in [("A3", "A3s"), ("B2", "B2s"), ("C2", "C2s")]:
        rule_compare[f"{p_arm}_vs_{s_arm}"] = {}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            rule_compare[f"{p_arm}_vs_{s_arm}"][pk] = {}
            for sched in (2, 3):
                d, se = paired_delta(store[pk][p_arm][sched]["tol90"],
                                     store[pk][s_arm][sched]["tol90"])
                rule_compare[f"{p_arm}_vs_{s_arm}"][pk][f"sched{sched}"] = {
                    "delta_tol90_P_minus_S": d, "se": se}
    results["rule_P_vs_S"] = rule_compare

    # --- 诊断臂 C2u vs 单机制最高档 Sc_hi（R=100）---
    diag = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        diag[pk] = {}
        for sched in (2, 3):
            d, se = paired_delta(store[pk]["C2u"][sched]["tol90"],
                                 store[pk]["Sc_hi"][sched]["tol90"])
            diag[pk][f"sched{sched}"] = {"delta_tol90_C2u_minus_Sc_hi": d, "se": se}
    results["diagnostic_uncapped_C2u_vs_Sc_hi"] = diag

    # --- 汇总：每组合臂的最佳可耐受闭环（分画像，取两种给药中较高者）---
    best = {}
    for arm in ARM_ORDER:
        best[arm] = {}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            t2 = profiles_out[pk][arm]["sched2"]["tolerable_closure_90d"]
            t3 = profiles_out[pk][arm]["sched3"]["tolerable_closure_90d"]
            best[arm][pk] = {"continuous": t2, "5on2off": t3,
                             "best_of_two": max(t2, t3)}
    results["best_tolerable_closure_by_arm_profile"] = best

    # --- 过 50% 的画像数（每臂、每给药）---
    over50 = {}
    for arm in ARM_ORDER:
        over50[arm] = {}
        for sched, sname in [(2, "continuous"), (3, "5on2off")]:
            cnt = sum(1 for pk in ["A", "B", "C", "D", "E", "F"]
                      if profiles_out[pk][arm][f"sched{sched}"]["tolerable_closure_90d"] >= 0.50)
            over50[arm][sname] = cnt
    results["profiles_over_50pct_tolerable_closure"] = over50

    results["total_simulations_b01"] = int(total)
    results["v09_reference"] = {
        "note": "v09 单机制重跑对照（本分支 S0/Sa_hi/Sb_mid/Sb_hi/Sc_mid/Sc_hi，"
                "n=200/臂，同种子）与 v09 原报告（n=200/臂）应基本一致，"
                "差异在抽样波动内；v09 原报告数见 versions/v09/version_report.md §3.3。",
        "v09_tol90_continuous": {"A": {"R4": 43.0, "R10": 43.0, "R25": 65.5,
                                        "R50": 89.5, "R100": 89.5},
                                  "B": {"R4": 58.5, "R10": 64.5, "R25": 88.5,
                                        "R50": 97.5, "R100": 99.0},
                                  "C": {"R4": 45.5, "R10": 61.0, "R25": 88.5,
                                        "R50": 97.5, "R100": 100.0},
                                  "D": {"R4": 56.5, "R10": 61.0, "R25": 88.0,
                                        "R50": 97.5, "R100": 97.5},
                                  "E": {"R4": 34.0, "R10": 44.0, "R25": 79.0,
                                        "R50": 95.0, "R100": 96.5},
                                  "F": {"R4": 56.5, "R10": 66.0, "R25": 89.0,
                                        "R50": 99.0, "R100": 99.5}},
    }

    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)

    # 保存配对布尔数组供复核
    npz = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for arm in ARM_ORDER:
            for sched in (2, 3):
                for kk, vv in store[pk][arm][sched].items():
                    npz[f"{pk}_{arm}_s{sched}_{kk}"] = vv
    np.savez(os.path.join(OUTDIR, "b01_booleans.npz"), **npz)
    print("WROTE results.json; TOTAL b01 =", total)
    return results


if __name__ == "__main__":
    main()
