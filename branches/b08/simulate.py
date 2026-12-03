"""
阈值糖代谢驯化疗法 — 分支 b08（从 v21 分出）：放疗剂量、分割与时序扫描
============================================================================
定位：本文件是“假说 + 计算建模”研究的第 21 版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：放疗是“杀伤”、糖药是“刹车”，两者时序配合可能互补——
糖药先刹车可能增敏放疗（糖酵解受抑削弱 DNA 修复的能量供应），放疗
先杀伤可能给糖药留下一个更小的残留病灶去维持，同步则两者同时作用。

基础模型：逐字沿用 v4 三药模型（round4_simulate.py）：
  H 高代谢克隆 / L 低代谢逃逸克隆 / N 正常增殖细胞；Hill 阈值抑制 +
  logistic 竞争 + H→L 突变；R_H=0.9/d, R_L=0.45/d, R_N=0.40/d, D=0.05；
  三药 = 糖药 + 自噬抑制（0.30*E2a*I）+ FAO 抑制（alt*0.7，附加死亡）；
  eff_auto = eff_fao = 0.6；画像 A–F 定义与 v4 相同；终点定义与 v4 相同
  （90 天闭环：H<0.15 且 H<0.3×对照、L 未接管；可耐受闭环 = 闭环且非毒性）。

[V21-1] 放疗模块（本轮唯一新增机制）：
  线性二次模型（linear-quadratic, LQ）：每次分割照射后种群瞬时乘以
  存活分数 SF_X = exp(-alpha_X*d - beta_X*d^2)，d 为单次剂量（Gy）。
  参数（见报告 §2.2 参数来源表）：
    H：alpha=0.30 /Gy, beta=0.03 /Gy^2（alpha/beta=10 Gy，肿瘤典型值，
       文献量级：多数实体瘤 alpha/beta ≈ 10 Gy）。
    L：alpha=0.18 /Gy, beta=0.018 /Gy^2（alpha/beta=10 Gy，但绝对敏感性
       低——假设：低代谢/静止样克隆相对放疗抗拒，乏氧与低增殖均降低
       放疗敏感性；未见针对本假说 L 克隆的公开数据，按假设处理）。
    N：alpha=0.20 /Gy, beta=0.02 /Gy^2（alpha/beta=10 Gy，早期反应
       正常增殖组织量级；未见公开数据，按假设处理）。
  增敏假设（V21-1a，核心待检验假设，未见公开数据）：
    糖药抑制的细胞放疗更敏感：alpha_eff_X = alpha_X * (1 + sens*I_X)，
    I_X 为该细胞当时的 Hill 抑制分数，sens=0.5（主分析）。即糖药把某
    细胞刹得越狠，它吃放疗时死得越多。机制类比：糖酵解受抑削弱 DNA
    修复的能量供应（假设，无直接实测）。sens=0 对照臂单独检验该假设
    的贡献（§3.5）。
  分割方案（V21-1b）：
    常规分割：2 Gy × 15 / 25 / 30 次（总剂量 30 / 50 / 60 Gy），周一至
      周五给（day%7 < 5），第 0 天起。
    大分割：6 Gy × 5 次（30 Gy）、8 Gy × 3 次（24 Gy）、8 Gy × 5 次
      （40 Gy），隔日给（第 0、2、4、…天）。8 Gy×3 类比 SBRT 量级。
  正常组织晚期毒性以 BED3 = n*d*(1+d/3) 计（alpha/beta=3 Gy，晚期
  正常组织文献典型值）；BED3 > 100 Gy3 判放疗晚期毒性（阈值取 60 Gy
  常规分割对应的 BED3=100 Gy3，属假设性参考线，见报告 §2.2）。

[V21-1c] 正常组织照射野修正（标定修正，见报告 §2.3——第一版模型
  把克隆存活分数直接作用于全部 N 池，导致常规分割 50 Gy/25 次下
  N 谷值均值 ≈ 0.000、放疗毒性 100%，与“常规分割是临床标准耐受
  方案”这一已知事实矛盾，属于模型误标定，不是发现）：
  N 池分照射野内（Nin，占比 phi=0.4）与野外（Nout，占比 0.6）两
  亚池：放疗只杀 Nin（肿瘤与野内正常组织全在照射野内）；糖药是
  全身给药，对两亚池的抑制相同；两亚池共享 logistic 竞争因子
  (1 − N_total/K_N)，无放疗/无药时总量动力学与 v4 单池完全相同。
  phi=0.4 为假设（真实值因瘤种/部位而异）；phi=0.2/0.6 敏感性臂
  见 M6。野内急性毒性（黏膜炎、肺炎、纤维化等局部毒性）不在本
  模型的全身 N 池内，须以 BED3 与临床数据另行判断（见报告局限性）。

[V21-2] 时序三臂（药物起止时间不同，放疗时间随之移动）：
  sync（同步）：药物第 0 天起，放疗第 0 天起。
  sugar_first（先糖后放）：药物第 0 天起，放疗第 14 天起（14 天糖药
    预处理，I_H 在首次照射时已达稳态），药物全程继续。
  rt_first（先放后糖）：放疗第 0 天起，药物在末次分割次日开始
    （常规分割第 33 天，大分割第 5/9 天），药物此后维持至 180 天。
  对照臂：triple_only（v4 三药，无放疗）、rt_only（放疗单药，无药物）。
  给药方式：持续（2）与 5 给 2 停（3），5 给 2 停的周模式按药物开始
  日计（floor(t-drug_start)%7 < 5），以保证先放后糖臂的周末停药仍
  有意义。

[V21-3] 毒性分离（配对设计，同一批随机参数跑全部臂）：
  药物毒性：v4 定义，但窗口锚定在药物开始日（药物开始后 30 天内
    N 谷值 < f1×N0，或药物开始后第 30 天 N < f2×对照 N）——同步/
    先糖后放臂药物第 0 天开始，与 v4 的日历 0–30 天窗口完全相同；
    先放后糖臂药物在放疗结束后才开始，若仍用日历 0–30 天窗口，
    药物毒性会被系统性漏测（窗口内根本没有药），因此必须锚定。
    在配对的 triple_only 臂中计算的药物毒性不受放疗污染。
  放疗毒性：在配对的 rt_only 臂中计算：N 在 90 天内谷值 < 0.35×N0
   （急性正常细胞耗竭，阈值假设）或 BED3 > 100 Gy3（晚期）。
  联合毒性（用于可耐受闭环）：在联合臂内计算 =（锚定窗口的药物
    式毒性）或（90 天内 N 谷值 < 0.35×N0）或（BED3 > 100 Gy3）。
  可耐受闭环 = 闭环且非联合毒性。药物毒性率与放疗毒性率分开报告，
  另报联合毒性率。

[V21-4] 采样与口径：
  画像随机抽样与 v4 相同：K ~ loguniform(0.05, 1.0)，n ~ U(2, 8)，
  u_L ~ U(0.10, 0.60)，u_N ~ U(0.05, 0.60)，alt ~ U(0, 0.80)，
  c_L ~ U(0.5, 1.5)，mu ~ loguniform(1e-5, 1e-2)。每画像每臂 n=150，
  同一画像的同一批参数用于全部臂（配对比较）。
  剂量网格：固定有利参数（u_L=0.30, u_N=0.20, n=4, c_L=1.0,
  mu=1e-3, r_scale=1.0, H0=0.08），K × alt × 6 分割方案 × 3 时序
  × 2 给药，单点切片（每格 n=1，机制分析用，不可引用为疗效）。
  时间跨度 180 天，dt=0.2 天，快照日与 v4 相同。

诚实性声明（必读）：
- 放疗杀伤系数、增敏系数 sens、N 的放疗敏感性、BED3 毒性阈值、
  N 谷值 0.35 阈值全部是假设或文献量级类比，无针对本假说分子的
  实测数据；结论是“在这些假设下时序有没有差异”，不是“放疗联
  合糖药在人体有效”。
- N 房室非常粗糙（单一增殖池），放疗对真实正常组织的毒性（骨髓、
  肠道、晚期纤维化等）远比本模型的 N 谷值复杂；画像内的相对比较
  比绝对毒性率更可信（沿用 v4 的警告）。
- 不编造实验数据；阴性结果与不适用画像必须如实报告。


[B08-1] 本分支唯一新增：剂量×分割×时序全因子扫描（其余逐字沿用 v21）。
  剂量：30 / 50 / 70 Gy（总剂量）。分割：常规分割 d=2 Gy（15/25/35 次，
  周一至周五）vs 大分割 d=10 Gy（30 Gy: 6 Gy×5 沿用 v21 hypo30——注：
  30 Gy 大分割沿用 v21 的 6 Gy×5 而非 10 Gy×3，因 10 Gy×3 的 BED10
  只有 40 且临床上 30 Gy 大分割常用 6 Gy×5；50/70 Gy 大分割用
  10 Gy×5 / 10 Gy×7，保持单次剂量恒定以便剂量递增可比）vs
  常规分割 d=2 Gy 恒定。三种时序与 v21 相同（sync / sugar_first /
  rt_first），sens=0.5、phi=0.4、BED3>100 晚期毒性线、N 谷值 0.35
  线全部沿用 v21，不改任何参数——剂量效应是本分支唯一变量。
  关键先验（写在跑之前）：BED3 = D*(1+d/3)，故 conv70 BED3=116.7、
  hypo50 BED3=216.7、hypo70 BED3=303.3，全部 >100——在 v21 的
  BED3>100 规则下这三档的可耐受闭环先验为 0（规则驱动，非涌现
  效应）。本分支用 BED3 阈值敏感性（100/120/150/200/300）剥离
  这一规则成分，见 [B08-2]。
[B08-2] BED3 阈值敏感性：同一批模拟结果下，把晚期毒性线从 100
  放宽到 120/150/200/300 Gy3 重算可耐受闭环（不重跑 ODE；BED3
  是臂常量，药物式毒性与急性 N 谷值是逐患者标志，可直接重算）。
  若某高剂量档只在放宽阈值后才出现可耐受闭环，说明其“毒性反噬”
  是阈值假设的产物而非模型内生杀伤；若放宽后仍低，说明闭环/逃
  逸本身已垮。
[B08-3] K 分层：每臂按 K<0.15 / 0.15<=K<0.30 / K>=0.30 三档报告
  可耐受闭环，用以定位 A 画像变差的剂量点是否由低 K 毒性角落驱动。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数（与 v1/v2/v3/v4 一致） ----------------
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

SCHED_NAMES = {2: "continuous", 3: "5on2off"}

# ---------------- 放疗参数 [V21-1] ----------------
# alpha/beta: H 与 L 为 10 Gy（肿瘤典型值，文献量级）；N 为 10 Gy
# （早期反应正常增殖组织量级）。L 绝对敏感性低于 H（假设）。
RT_ALPHA = {"H": 0.30, "L": 0.18, "N": 0.20}
RT_BETA = {"H": 0.03, "L": 0.018, "N": 0.02}
SENS_MAIN = 0.5          # 主分析增敏系数（假设）
PHI_MAIN = 0.4           # 照射野内正常增殖池占比（假设，见 [V21-1c]）
BED3_TOX = 100.0         # 晚期正常组织 BED3 毒性参考线（Gy3，假设）
N_NADIR_FRAC = 0.35      # 90 天内 N 谷值低于该倍 N0 判放疗急性毒性（假设）

# 分割方案：(名称, 单次剂量 Gy, 次数, 模式)；模式 conv=周一至周五，hypo=隔日
RT_SCHEMES = {
    # v21 沿用档（复现校验用）：conv30/conv50/hypo30 与 v21 完全相同；
    # hypo24/hypo40/conv60 保留在字典中但本分支主扫描不用（只作 BED 对照）。
    "conv30": ("2Gyx15", 2.0, 15, "conv"),
    "conv50": ("2Gyx25", 2.0, 25, "conv"),
    "conv60": ("2Gyx30", 2.0, 30, "conv"),
    "conv70": ("2Gyx35", 2.0, 35, "conv"),   # [B08-1] 新增：70 Gy 常规
    "hypo30": ("6Gyx5", 6.0, 5, "hypo"),     # [B08-1] 沿用 v21
    "hypo24": ("8Gyx3", 8.0, 3, "hypo"),
    "hypo40": ("8Gyx5", 8.0, 5, "hypo"),
    "hypo50": ("10Gyx5", 10.0, 5, "hypo"),   # [B08-1] 新增：50 Gy 大分割
    "hypo70": ("10Gyx7", 10.0, 7, "hypo"),   # [B08-1] 新增：70 Gy 大分割
}
B08_SCHEMES = ["conv30", "conv50", "conv70", "hypo30", "hypo50", "hypo70"]
B08_DOSES = {30: ["conv30", "hypo30"], 50: ["conv50", "hypo50"], 70: ["conv70", "hypo70"]}


def rt_fraction_days(scheme_key, rt_start):
    """返回该方案在 rt_start 起的分割日列表（天）。"""
    _, dose, nfrac, mode = RT_SCHEMES[scheme_key]
    days = []
    d = float(rt_start)
    while len(days) < nfrac:
        if mode == "conv":
            if int(np.floor(d)) % 7 < 5:
                days.append(d)
            d += 1.0
        else:  # hypo: 隔日
            days.append(d)
            d += 2.0
    return days


def rt_bed(scheme_key):
    """BED10（肿瘤）与 BED3（正常组织晚期）。"""
    _, dose, nfrac, _ = RT_SCHEMES[scheme_key]
    bed10 = nfrac * dose * (1.0 + dose / 10.0)
    bed3 = nfrac * dose * (1.0 + dose / 3.0)
    return bed10, bed3


# ---------------- 患者画像（与 v4 相同） ----------------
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


def hill(C, K, n):
    Cn = np.power(np.maximum(C, 0.0), n)
    Kn = np.power(K, n)
    return Cn / (Kn + Cn)


def simulate_v21_batch(P, bp):
    """向量化 Euler 积分（180 天），v4 三药 + V21 放疗模块。
    P: K, n, u_L, u_N, alt, c_L, mu, eff_auto, eff_fao, sched（数组）。
    bp: H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2, drug_start（天，
        None=不用药）, rt_scheme（None=无放疗）, rt_start（天）, sens。
    返回快照、N 谷值（30 天 / 90 天）与 BED。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)
    drug_start = bp.get("drug_start", 0.0)
    has_drug = drug_start is not None
    rt_scheme = bp.get("rt_scheme", None)
    rt_start = bp.get("rt_start", 0.0)
    sens = bp.get("sens", SENS_MAIN)
    phi = bp.get("phi", PHI_MAIN)  # [V21-1c] 照射野内 N 池占比

    # 放疗分割步索引（同一批共享同一方案与起始日）
    frac_steps = set()
    bed10 = bed3 = 0.0
    if rt_scheme is not None:
        _, dose, nfrac, _ = RT_SCHEMES[rt_scheme]
        bed10, bed3 = rt_bed(rt_scheme)
        for fd in rt_fraction_days(rt_scheme, rt_start):
            step = int(round(fd / DT))
            if 0 <= step <= NSTEP:
                frac_steps.add(step)

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    Nin = np.full(m, phi * N0)      # [V21-1c] 照射野内正常池
    Nout = np.full(m, (1.0 - phi) * N0)  # [V21-1c] 野外正常池
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m)
    S_cur = np.full(m, S0 if has_drug else 0.0)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    N_trough30 = N.copy()
    N_nadir90 = N.copy()
    # [V21-3] 药物锚定毒性窗口：药物开始日后 30 天内的 N 谷值与窗口末 N
    has_drug = drug_start is not None
    dw_start = int(round(drug_start / DT)) if has_drug else None
    dw_end = dw_start + int(round(30.0 / DT)) if has_drug else None
    N_trough_dw = np.full(m, np.inf)
    N_dw_end = np.full(m, np.nan)
    Nc_dw_end = np.full(m, np.nan)
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        # --- 给药开关：药物开始日之后才按周模式给药 ---
        if has_drug and t >= drug_start:
            if sched[0] == 2:
                on = np.ones(m, dtype=bool)
            else:  # 5on2off，按药物开始日计周
                on = ((np.floor(t - drug_start).astype(int) % 7) < 5)
                on = np.full(m, bool(on)) if np.ndim(on) == 0 else on
            on = np.broadcast_to(on, (m,)) if np.ndim(on) == 0 else on
        else:
            on = np.zeros(m, dtype=bool)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)

        # --- 放疗分割：当日先照射（瞬时杀伤），再按当日状态生长 ---
        if step in frac_steps:
            _, dose, _, _ = RT_SCHEMES[rt_scheme]
            aH = RT_ALPHA["H"] * (1.0 + sens * IH)
            aL = RT_ALPHA["L"] * (1.0 + sens * IL)
            aN = RT_ALPHA["N"] * (1.0 + sens * IN)
            sfH = np.exp(-aH * dose - RT_BETA["H"] * dose * dose)
            sfL = np.exp(-aL * dose - RT_BETA["L"] * dose * dose)
            sfN = np.exp(-aN * dose - RT_BETA["N"] * dose * dose)
            H = H * sfH
            L = L * sfL
            Nin = Nin * sfN  # [V21-1c] 放疗只杀照射野内正常池

        alt_eff = alt * (1.0 - 0.7 * E2f)
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f, 0.0)
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H
        # [V21-1c] 两亚池共享 logistic 因子 (1 - N_total/K_N)；无放疗时
        # 总量动力学与 v4 单池完全相同。
        Ntot = Nin + Nout
        dNin = rN * tox_factor * (1 - IN) * Nin * (1 - Ntot / K_N) - D_N * Nin
        dNout = rN * tox_factor * (1 - IN) * Nout * (1 - Ntot / K_N) - D_N * Nout
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        Nin = np.maximum(Nin + DT * dNin, 0.0)
        Nout = np.maximum(Nout + DT * dNout, 0.0)
        N = Nin + Nout
        dHc = rH * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = rL * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
        dNc = rN * Nc * (1 - Nc / K_N) - D_N * Nc
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        if t <= 30.0:
            N_trough30 = np.minimum(N_trough30, N)
        if t <= 90.0:
            N_nadir90 = np.minimum(N_nadir90, N)
        if has_drug and dw_start <= step <= dw_end:
            N_trough_dw = np.minimum(N_trough_dw, N)
        if has_drug and step == dw_end:
            N_dw_end = N.copy()
            Nc_dw_end = Nc.copy()
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "N_trough30": N_trough30, "N_nadir90": N_nadir90,
            "N_trough_dw": N_trough_dw, "N_dw_end": N_dw_end,
            "Nc_dw_end": Nc_dw_end,
            "BED10": bed10, "BED3": bed3}


def metrics_v21(res, bp, day):
    """day: 90 或 180。返回闭环/逃逸/药物式毒性/联合毒性/放疗毒性分量。"""
    idx = SNAP_DAYS.index(day)
    H = res["H"][idx]; L = res["L"][idx]; Hc = res["Hc"][idx]
    H_supp = (H < 0.15) & (H < 0.3 * np.maximum(Hc, 1e-9))
    L_take = (L >= 0.15) & (L > H)
    closure = H_supp & (~L_take)
    idx30 = SNAP_DAYS.index(30)
    N30 = res["N"][idx30]; Nc30 = res["Nc"][idx30]
    f1 = bp.get("tox_f1", 0.50); f2 = bp.get("tox_f2", 0.70)
    N0 = bp.get("N0", 0.60)
    # [V21-3] 药物式毒性用药物锚定窗口（同步/先糖臂与 v4 日历窗口相同；
    # 先放后糖臂窗口后移；无药臂为 False）
    if bp.get("drug_start", None) is None:
        drug_style_toxic = np.zeros(len(H), dtype=bool)
    else:
        drug_style_toxic = ((res["N_trough_dw"] < f1 * N0)
                            | (res["N_dw_end"] < f2 * np.maximum(res["Nc_dw_end"], 1e-9)))
    rt_acute = res["N_nadir90"] < N_NADIR_FRAC * N0
    rt_late = np.full(len(H), bool(res["BED3"] > BED3_TOX))
    rt_toxic = rt_acute | rt_late
    combined_toxic = drug_style_toxic | rt_toxic
    return {"closure": closure, "H_supp": H_supp, "L_take": L_take,
            "drug_style_toxic": drug_style_toxic,
            "rt_acute": rt_acute, "rt_late": rt_late,
            "rt_toxic": rt_toxic, "combined_toxic": combined_toxic,
            "tolerable_closure": closure & (~combined_toxic),
            "H": H, "L": L, "Hc": Hc}


def summarise_v21(name, res, bp, P=None):
    # [B08-2] BED3 阈值敏感性 + [B08-3] K 分层（P 可选；网格臂不传 P 则跳过 K 分层）
    out = {"scan": name, "n": int(len(res["H"][0])),
           "BED10": float(res["BED10"]), "BED3": float(res["BED3"])}
    for day in (90, 180):
        mm = metrics_v21(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"drug_style_toxic_{day}d"] = float(mm["drug_style_toxic"].mean())
        out[f"rt_toxic_{day}d"] = float(mm["rt_toxic"].mean())
        out[f"rt_acute_{day}d"] = float(mm["rt_acute"].mean())
        out[f"rt_late_{day}d"] = float(mm["rt_late"].mean())
        out[f"combined_toxic_{day}d"] = float(mm["combined_toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    # [B08-2] 同一批结果、不同 BED3 晚期毒性线下的可耐受闭环（不重跑）
    for _thr in (120.0, 150.0, 200.0, 300.0):
        for _day in (90, 180):
            _mm = metrics_v21(res, bp, _day)
            _late_alt = np.full(len(_mm["closure"]), bool(res["BED3"] > _thr))
            _tol_alt = _mm["closure"] & (~_mm["drug_style_toxic"]) & (~_mm["rt_acute"]) & (~_late_alt)
            out[f"tolerable_closure_{_day}d_BED3thr{_thr:g}"] = float(_tol_alt.mean())
    # [B08-3] K 分层可耐受闭环（90 天）
    if P is not None:
        _mm90 = metrics_v21(res, bp, 90)
        _mm180 = metrics_v21(res, bp, 180)
        for _lo, _hi, _lab in ((0.0, 0.15, "Klt015"), (0.15, 0.30, "K015_030"), (0.30, 1.01, "Kge030")):
            _m = (P["K"] >= _lo) & (P["K"] < _hi)
            out[f"n_{_lab}"] = int(_m.sum())
            if _m.sum() > 0:
                out[f"tol90_{_lab}"] = float(_mm90["tolerable_closure"][_m].mean())
                out[f"closure90_{_lab}"] = float(_mm90["closure"][_m].mean())
                out[f"escape90_{_lab}"] = float(_mm90["L_take"][_m].mean())
                out[f"combined_toxic90_{_lab}"] = float(_mm90["combined_toxic"][_m].mean())
                out[f"tol180_{_lab}"] = float(_mm180["tolerable_closure"][_m].mean())
                out[f"closure180_{_lab}"] = float(_mm180["closure"][_m].mean())
    idx30 = SNAP_DAYS.index(30)
    out["shrink30_H_lt_015"] = float((res["H"][idx30] < 0.15).mean())
    out["deep90_H_lt_005"] = float((res["H"][SNAP_DAYS.index(90)] < 0.05).mean())
    out["N_trough30_mean"] = float(res["N_trough30"].mean())
    out["N_trough_drugwindow_mean"] = float(res["N_trough_dw"].mean())
    out["N_nadir90_mean"] = float(res["N_nadir90"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    return out


def build_profile_random(profile_key, n=150, seed=20261203):
    """画像随机抽样（与 v4 相同采样框；种子固定，配对设计共用同一批参数）。"""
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


def arm_bp(profile_key, sequence, rt_scheme, sched, sens=SENS_MAIN, phi=PHI_MAIN):
    """时序 × 分割方案 → bp。sequence: triple_only / rt_only / sync /
    sugar_first / rt_first。返回 bp；rt_only 时 drug_start=None。"""
    prof = PROFILES[profile_key]
    bp = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
          "k_elim": K_ELIM_STD * prof["k_elim_factor"],
          "S0": prof["S0"], "r_scale": prof["r_scale"],
          "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
          "sens": sens, "rt_scheme": rt_scheme, "phi": phi}
    if sequence == "triple_only":
        bp["drug_start"] = 0.0
        bp["rt_scheme"] = None
    elif sequence == "rt_only":
        bp["drug_start"] = None
        bp["rt_start"] = 0.0
    elif sequence == "sync":
        bp["drug_start"] = 0.0
        bp["rt_start"] = 0.0
    elif sequence == "sugar_first":
        bp["drug_start"] = 0.0
        bp["rt_start"] = 14.0
    elif sequence == "rt_first":
        last_day = rt_fraction_days(rt_scheme, 0.0)[-1]
        bp["drug_start"] = last_day + 1.0
        bp["rt_start"] = 0.0
    else:
        raise ValueError(sequence)
    return bp


def run_arm(profile_key, base_P, sequence, rt_scheme, sched=2, sens=SENS_MAIN,
            eff_auto=0.6, eff_fao=0.6, phi=PHI_MAIN):
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), eff_auto)
    P["eff_fao"] = np.full(len(base_P["K"]), eff_fao)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    bp = arm_bp(profile_key, sequence, rt_scheme, sched, sens=sens, phi=phi)
    res = simulate_v21_batch(P, bp)
    return summarise_v21(f"{profile_key}_{sequence}_{rt_scheme}_s{sched}_sens{sens}",
                         res, bp, P=P), res, P, bp


def main():
    """b08 主扫描：3 剂量 x 2 分割 x 3 时序 x 2 给药 x 6 画像，n=150/臂，配对种子与 v21 相同。
    对照：triple_only（2 给药）+ rt_only（6 个 b08 方案）。另做 BED3 阈值敏感性与 K 分层
    （在 summarise 内逐臂计算，不另耗模拟）。"""
    results = {"version": "b08", "parent": "v21",
               "model": "v4 triple + v21 RT LQ module (sens=0.5, phi=0.4, BED3>100 late tox); "
                        "only new variable is dose x fractionation x sequence"}
    total = 0
    profiles = ["A", "B", "C", "D", "E", "F"]
    base = {pk: build_profile_random(pk, n=150) for pk in profiles}
    results["M1_main"] = {}
    for pk in profiles:
        results["M1_main"][pk] = {}
        for sched in (2, 3):
            s, _, _, _ = run_arm(pk, base[pk], "triple_only", None, sched=sched)
            results["M1_main"][pk][f"triple_only_s{sched}"] = s
            total += s["n"]
        for scheme in B08_SCHEMES:
            s, _, _, _ = run_arm(pk, base[pk], "rt_only", scheme, sched=2)
            results["M1_main"][pk][f"rt_only_{scheme}"] = s
            total += s["n"]
        for seq in ("sync", "sugar_first", "rt_first"):
            for scheme in B08_SCHEMES:
                for sched in (2, 3):
                    s, _, _, _ = run_arm(pk, base[pk], seq, scheme, sched=sched)
                    results["M1_main"][pk][f"{seq}_{scheme}_s{sched}"] = s
                    total += s["n"]
        print(f"[{pk}] done, cumulative sims={total}", flush=True)

    # ---------- M2 派生分析：剂量-分割-时序汇总（不新增模拟） ----------
    results["M2_dose_response"] = {}
    for pk in profiles:
        row = {}
        for seq in ("sync", "sugar_first", "rt_first"):
            for scheme in B08_SCHEMES:
                for sched in (2, 3):
                    s = results["M1_main"][pk][f"{seq}_{scheme}_s{sched}"]
                    row[f"{seq}_{scheme}_s{sched}"] = {
                        "tol90": s["tolerable_closure_90d"], "tol180": s["tolerable_closure_180d"],
                        "closure90": s["closure_90d"], "closure180": s["closure_180d"],
                        "escape90": s["escape_90d"], "escape180": s["escape_180d"],
                        "combined_toxic90": s["combined_toxic_90d"],
                        "drug_toxic90": s["drug_style_toxic_90d"],
                        "rt_toxic90": s["rt_toxic_90d"], "rt_acute90": s["rt_acute_90d"],
                        "rt_late90": s["rt_late_90d"], "BED3": s["BED3"], "BED10": s["BED10"],
                        "tol90_BED3thr150": s["tolerable_closure_90d_BED3thr150"],
                        "tol90_BED3thr200": s["tolerable_closure_90d_BED3thr200"],
                        "tol90_BED3thr300": s["tolerable_closure_90d_BED3thr300"],
                        "tol180_BED3thr150": s["tolerable_closure_180d_BED3thr150"],
                        "N_nadir90_mean": s["N_nadir90_mean"],
                    }
        results["M2_dose_response"][pk] = row

    # ---------- M3 180 天保留率：tol180/tol90（tol90>0 时） ----------
    results["M3_retention_180d"] = {}
    for pk in profiles:
        results["M3_retention_180d"][pk] = {}
        for seq in ("sync", "sugar_first", "rt_first"):
            for scheme in B08_SCHEMES:
                s = results["M1_main"][pk][f"{seq}_{scheme}_s3"]
                t90, t180 = s["tolerable_closure_90d"], s["tolerable_closure_180d"]
                results["M3_retention_180d"][pk][f"{seq}_{scheme}"] = {
                    "tol90": t90, "tol180": t180,
                    "retention": (t180 / t90) if t90 > 0 else None,
                    "drop_pp": t90 - t180}

    results["RT_schemes_BED"] = {
        k: {"label": v[0], "dose_per_fraction_Gy": v[1], "fractions": v[2],
            "total_Gy": v[1] * v[2], "BED10_Gy": float(rt_bed(k)[0]),
            "BED3_Gy": float(rt_bed(k)[1]),
            "BED3_gt_100": bool(rt_bed(k)[1] > BED3_TOX)}
        for k, v in RT_SCHEMES.items() if k in B08_SCHEMES}
    results["total_simulations_b08"] = int(total)
    results["design"] = {
        "profiles": profiles, "n_per_arm": 150, "paired_seeds": "same as v21 (seed 20261203 + profile offset)",
        "doses_Gy": [30, 50, 70],
        "fractionation": {"conventional": "2 Gy/fx (15/25/35 fx, Mon-Fri)",
                          "hypofractionated": "30 Gy: 6 Gyx5 (v21 hypo30); 50 Gy: 10 Gyx5; 70 Gy: 10 Gyx7 (q2d)"},
        "sequences": ["sync", "sugar_first", "rt_first"],
        "schedules": [2, 3], "schedule_names": SCHED_NAMES,
        "sens_main": SENS_MAIN, "phi_main": PHI_MAIN,
        "rt_alpha": RT_ALPHA, "rt_beta": RT_BETA,
        "BED3_tox_threshold_Gy3": BED3_TOX,
        "BED3_threshold_sensitivity": [120, 150, 200, 300],
        "K_strata": ["K<0.15", "0.15<=K<0.30", "K>=0.30"],
        "arms_per_profile": "triple_only x2 + rt_only x6 + 3 seq x 6 schemes x 2 sched = 44",
        "controls": "triple_only (v4 triple, same seeds) and rt_only (RT alone, same seeds)",
        "sampling": "K~logU(0.05,1.0), n~U(2,8), u_L~U(0.10,0.60), "
                    "u_N~U(0.05,0.60), alt~U(0,0.80), c_L~U(0.5,1.5), "
                    "mu~logU(1e-5,1e-2); paired across arms",
        "note_BED3_prior": "conv70 BED3=116.7, hypo50 BED3=216.7, hypo70 BED3=303.3 all exceed "
                           "the v21 BED3>100 late-toxicity line, so their tolerable closure is 0 "
                           "by rule before any simulation; threshold sensitivity in M2 separates "
                           "rule-driven from emergent toxicity.",
        "note_conv70_timing": "conv70 rt_first drug starts day 47 (last fraction day 46 + 1), "
                              "leaving only 43 days of drug before the 90-day endpoint; "
                              "sync/sugar_first arms are not affected this way.",
    }
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b08 =", total)
    return results


if __name__ == "__main__":
    main()
