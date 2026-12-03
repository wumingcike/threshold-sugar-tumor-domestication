"""
分支 b10：顶层联合 —— v09 递送 + v16 基因型分层 + v19 pH 前药 + v23 滴定
================================================================================
定位：本文件是“假说 + 计算建模”研究的分支模拟，不是疗效证实，不是临床指南。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：把四个已验证的部件一次性叠起来，看顶层联合是继续加分、
还是撞上天花板边际递减——以及四个毒性来源会不会叠加失控。

基础模型：v19 的核心/边缘空间 ODE（v4 三药 + V19-2 空间结构：
核心生长慢 0.6 倍、核心<->边缘迁移 0.02/d、每隔室容量 0.5、初始 50:50），
逐字复用 v19 的 simulate_v19_batch 的 ODE 形式；本文件只在它之上加
“联合系数”与“滴定给药”两层。患者画像 A-F 逐字沿用 v4；
终点定义（90/180 天闭环、可耐受闭环、逃逸、毒性）与 v4/v09/v13/v16/
v19/v23 完全一致。采样框与 v4/v16 相同。

四个部件的叠加规则 [B10-1]（全部写死在代码里，不留隐含假设）：
  (a) v09 递送（转运体选择性机制，与前药是不同机制，故相乘）：
      档位 R4 (E_T_del=2, E_N_del=0.5) 与 R25 (E_T_del=5, E_N_del=0.2)，
      逐字取 v09 的 D2/D4 档。R4 是唯一有文献量级支撑的档
      （FDG 肿瘤/肝 SUV 比 2-5 倍）；R25 的 E_N=0.2 无先例。
  (b) v19 前药（b04 最优化学：酶切连接子，h=5）：
      act(pH) = cap/(1+10^{h*(pH-pH50)})，pH50=6.9、leak=0.03、cap=0.90、
      A=5（剂量归一化，对齐 v09 前药档 E_T 上限 5），pH_T=6.5，
      pH_core=6.2、pH_rim=6.8（v19 的 ±0.3）；act_N_eff =
      act(7.4)+leak*(1-act(7.4))。h=5 与 leak/cap/pH50 全部是假设，
      未见针对本假说分子的公开数据；b04 已标明三种化学的天然 h 均≈1，
      h>=2 各档均为“假设能做出协同开关”的反事实，h=5 尤其如此。
  (c) 联合暴露（乘积 + 仅对肿瘤侧封顶）：
      E_T_core = min(E_T_del * A * act_core, 10)
      E_T_rim  = min(E_T_del * A * act_rim,  10)
      E_N      = E_N_del * A * act_N_eff          （主分析不设下限）
      肿瘤侧封顶 10 沿用 b01 的硬上限（纳米递送肿瘤蓄积约 2-3 倍，
      E_T=10 已是非常乐观）；正常侧主分析不设下限，但算出的 E_N
      （R4 档 0.083、R25 档 0.033）已低于 v09 单机制的最低值 0.1
      （v09 原文：E_N=0.1 对葡萄糖类似物没有先例）——这是本联合
      最乐观的一处，报告中必须明说，并以 SENS-ENfloor 臂（E_N 下限
      0.1，按 b01 规则）复核它对结论的影响。
      酶切 h=5 的激活分数：act_core=0.8997、act_rim=0.6840、
      act_N_eff=0.0330（见 mechanism 表）。
  (d) v16 基因型分层：KRAS 与 IDH 两档，参数分布逐字沿用 v13/v16
      （K/alt/u_L/g_up/r_mult；r_mult 只作用于肿瘤 rH/rL）。
      定性方向有文献（KRAS 糖酵解↑：Ying Cell 2012；IDH 产 2-HG：
      Dang Nature 2009），数值映射未见公开数据、按假设处理。
      无基因型臂（消融对照 ABL-noGeno）用 v4 通用采样
      （K logU 0.05-1.0、alt U 0-0.8、u_L U 0.1-0.6、g_up=1、r_mult=1）。
  (e) v23 滴定（N 反馈，b05 的 rule_N 原样）：每周评估一次，剂量水平
      LEVELS=[0, 0.5, 0.75, 1.0, 1.25, 1.5]，起始 1.0，激进步长 2 级；
      q = 本周 N 最小值 / 毒性线 (f1*N0)；q<1.10 暂停；q<M 下调；
      q>M+0.45 上调；M 按画像取 v23 推荐值（A/E 1.15，B/C/D/F 1.40）；
      暂停后按周末当前 N 值 q_now>=1.25 从 0.5 恢复，刚恢复者当周
      豁免再调整（v23 §1.4 的两处修正）。滴定乘子同时缩放前药血浆
      浓度目标与第二/三药暴露目标（三药同比例滴定，v23 假设）。
      测量假设为每周精确测 N、无噪声、无延迟（v23 的乐观假设；
      b05 已证噪声几乎不伤人、延迟/月测才伤人，见局限性）。
      消融对照 ABL-noTitr 用固定 5给2停（v09/v16 的最优固定给药）。

扫描设计（B10-2）：每臂 6 画像 x 2 基因型（KRAS/IDH，消融 noGeno
与对照 COMP-v09 为通用采样、仍按 6 画像 x 1 组计）x n=200，
同画像-基因型内各臂共用同一批 base_P（同批随机数配对），臂间差异
不受抽样噪声污染。n=200 时 50% 附近标准误约 3.5 个百分点；
下文只有超过约 5 个百分点的差异才当作结论（v16 同款口径）。

  臂（9 臂）：
    FULL-R4        全联合，递送 R4（现实档）
    FULL-R25       全联合，递送 R25（前药档）
    ABL-noDel-R4   去递送（E_T_del=E_N_del=1），其余全留，R4 基底
    ABL-noDel-R25  去递送，R25 基底
    ABL-noPro-R4   去前药（前药系数全为 1），其余全留，R4 基底
    ABL-noPro-R25  去前药，R25 基底
    ABL-noGeno-R4  去基因型分层（通用采样），其余全留，R4 基底
    ABL-noTitr-R4  去滴定（改固定 5给2停），其余全留，R4 基底
    COMP-v16-R25   最好单支对照：递送 R25 + 基因型，固定 5给2停，
                   无前药、无滴定（v16 最优方案在本模型里的复现）
    COMP-v09-R4    单支对照：递送 R4 + 通用采样，固定 5给2停，
                   无前药、无滴定（v09 最优现实档在本模型里的复现）
    VAL-G0         验证臂：无递送、无前药、通用采样，固定持续与
                   5给2停（复现 v19 G0 基线用，不计入主比较）
    SENS-ENfloor-R25  现实性复核：FULL-R25 但 E_N 下限 0.1（b01 规则）
  主比较计 11 臂 x 12 层 x 200 = 24,000 次（其中 ABL-noGeno-R4 与
  COMP-v09-R4 为通用采样、每臂 6 层 x 200 = 1,200 次；SENS 臂已含
  在 11 臂内）；VAL-G0 2 臂 x 6 画像 x 200 = 2,400 次；合计 26,400 次。

诚实性声明：
- 联合的全部收益建立在四套无公开数据的假设映射上（递送系数、
  基因型→K/alt 映射、酶切 h=5/leak=0.03、滴定阈值 M）；其中 h=5
  与 E_N=0.033 两处比任何单版本的最乐观档还要乐观。
- 模型未计 v15 的两道关（递送载体自身毒性 c、肿瘤核心灌注折扣 d）——
  v15 中度压力（c=0.1, d=0.5）下 R=4 的 4/6 画像过 50% 会掉到 0/6；
  本联合的数字是“未计这两道关”的上限，不是现实预期。
- 模型未计免疫、血糖波动、真实药代变异；N 房室粗糙，画像内相对
  比较比绝对值更可信（沿用 v4/v09/v13/v16/v19/v23 警告）。
- 不挑参数角落：主结论用全画像-基因型抽样，不用网格单点切片；
  两档 R 与消融对照同时报告，不只报最好的一档。

作者：分支研究员 b10；日期：2026-12-03
"""

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.expanduser(
    "~/workspace/tumor-threshold-sim/versions/v19"))
import simulate as v19  # noqa: E402  (复用 v19 的空间 ODE 常数与激活函数)

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数（与 v4/v19 一致） ----------------
R_H = 0.9
R_L = 0.45
R_N = 0.40
D_H = 0.05
D_L = 0.05
D_N = 0.05
KCAP = 1.0
K_C = 1.0
K_ELIM_STD = np.log(2) / 0.5
TAU2 = 0.5 / np.log(2)
BETA_A = 0.15
BETA_F = 0.10
S0_STD = 1.0
CORE_GROWTH = 0.6   # v3/v19：核心生长倍率
MIGRATION = 0.02    # v3/v19：核心<->边缘迁移 /d
CAP = 0.5           # 每隔室容量

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

LEVELS = np.array([0.0, 0.5, 0.75, 1.0, 1.25, 1.5])
START_IDX = 3  # 1.0
# v23 推荐的按画像裕度目标：M140 配 B/C/D/F，M115 配 A/E
MARGIN_BY_PROFILE = {"A": 1.15, "B": 1.40, "C": 1.40,
                     "D": 1.40, "E": 1.15, "F": 1.40}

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

# 基因型参数逐字沿用 v13/v16（数值按假设处理）
GENOTYPES = {
    "KRAS": dict(label="KRAS_高糖酵解_谷氨酰胺依赖",
                 K_lo=0.05, K_hi=0.30, K_med=0.122,
                 alt_lo=0.40, alt_hi=0.80, alt_med=0.60,
                 uL_lo=0.30, uL_hi=0.70, uL_med=0.50,
                 g_up_lo=1.30, g_up_hi=1.70, g_up_med=1.50, r_mult=1.40),
    "IDH": dict(label="IDH_2-HG重编程_低糖酵解_OXPHOS依赖",
                K_lo=0.20, K_hi=0.90, K_med=0.424,
                alt_lo=0.00, alt_hi=0.25, alt_med=0.125,
                uL_lo=0.05, uL_hi=0.35, uL_med=0.20,
                g_up_lo=0.60, g_up_hi=0.90, g_up_med=0.75, r_mult=0.70),
}
GENO_OFF = {"KRAS": 101, "IDH": 202, "GENERIC": 303}
PROF_OFF = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}

# 递送档位 [B10-1a]：v09 的 D2/D4 档
DELIVERY = {
    "none": dict(E_T=1.0, E_N=1.0, R=1.0, mech="无递送"),
    "R4":   dict(E_T=2.0, E_N=0.5, R=4.0,
                 mech="v09 (a) 转运体选择性上限，唯一有文献量级支撑的档"),
    "R25":  dict(E_T=5.0, E_N=0.2, R=25.0, mech="v09 (b) 前药上限，无先例"),
}
# 前药 [B10-1b]：b04 最优化学酶切连接子，h=5
PRODRUG = dict(chem="enzyme_酶切连接子", h=5, pH50=6.9, leak=0.03,
               cap=0.90, A=5.0, pH_T=6.5)
E_T_CAP = 10.0  # b01 硬上限：肿瘤侧联合暴露封顶 10


def act_ph(pH, h, pH50):
    return 1.0 / (1.0 + np.power(10.0, h * (np.asarray(pH, dtype=float) - pH50)))


def combined_coefficients(delivery_key, use_prodrug=True, en_floor=None):
    """联合暴露系数 [B10-1c]：递送乘子 × 前药激活，肿瘤侧封顶 10。"""
    d = DELIVERY[delivery_key]
    if use_prodrug:
        p = PRODRUG
        a_core = p["cap"] * float(act_ph(p["pH_T"] - 0.3, p["h"], p["pH50"]))
        a_rim = p["cap"] * float(act_ph(p["pH_T"] + 0.3, p["h"], p["pH50"]))
        a_N_raw = p["cap"] * float(act_ph(7.4, p["h"], p["pH50"]))
        a_N_eff = min(1.0, a_N_raw + p["leak"] * (1.0 - a_N_raw))
        E_Tc = min(d["E_T"] * p["A"] * a_core, E_T_CAP)
        E_Tr = min(d["E_T"] * p["A"] * a_rim, E_T_CAP)
        E_N = d["E_N"] * p["A"] * a_N_eff
    else:
        a_core = a_rim = a_N_eff = 1.0
        E_Tc = E_Tr = d["E_T"]
        E_N = d["E_N"]
    if en_floor is not None:
        E_N = max(E_N, en_floor)
    R_eff = (0.5 * (E_Tc + E_Tr)) / E_N if E_N > 0 else float("inf")
    return {"E_T_core": E_Tc, "E_T_rim": E_Tr, "E_N": E_N, "R_eff": R_eff,
            "act_core": a_core, "act_rim": a_rim, "act_N_eff": a_N_eff,
            "E_T_del": d["E_T"], "E_N_del": d["E_N"]}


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


def simulate_b10_batch(P, bp, coeffs, titration=None):
    """向量化 Euler 积分（180 天）：v19 空间 ODE + v16 基因型 + 联合系数
    + v23/b05 N 反馈滴定。
    P: K, n, u_L, u_N, alt, c_L, mu, g_up, r_mult, eff_auto, eff_fao, sched。
    titration: None（固定给药）或 dict(kind='tox', margin=M, step=2,
    pause_q=1.10, resume_q=1.25)。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    g_up = P["g_up"]
    r_mult = P["r_mult"]
    eff_a0 = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f0 = P["eff_fao"] * bp.get("eff_scale", 1.0)
    sched = P["sched"].astype(int)
    E_Tc = coeffs["E_T_core"]; E_Tr = coeffs["E_T_rim"]; E_N = coeffs["E_N"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs * r_mult; rL = R_L * rs * r_mult; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    Hc = np.full(m, 0.5 * H0); Hr = np.full(m, 0.5 * H0)
    Lc = np.full(m, 0.5 * L0); Lr = np.full(m, 0.5 * L0)
    N = np.full(m, N0)
    CHc = np.zeros(m); CHr = np.zeros(m)
    CLc = np.zeros(m); CLr = np.zeros(m); CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m)
    S_cur = np.full(m, S0)
    Hcc = np.full(m, 0.5 * H0); Hrc = np.full(m, 0.5 * H0)
    Lcc = np.full(m, 0.5 * L0); Lrc = np.full(m, 0.5 * L0)
    Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_Hcore = np.zeros((nsnap, m)); snap_Hrim = np.zeros((nsnap, m))
    snap_H[0] = Hc + Hr; snap_L[0] = Lc + Lr; snap_N[0] = N
    snap_Hc[0] = Hcc + Hrc; snap_Lc[0] = Lcc + Lrc; snap_Nc[0] = Nc
    snap_Hcore[0] = Hc; snap_Hrim[0] = Hr
    N_trough = N.copy()
    ptr = 1

    # --- 滴定状态（b05 的 N 反馈原样，每周评估） ---
    is_titr = titration is not None
    dose_idx = np.full(m, START_IDX, dtype=int)
    dose_mult = np.ones(m)
    Nmin_period = N.copy()
    ever_paused = np.zeros(m, dtype=bool)
    dose_sum = np.zeros(m)
    T_line = bp.get("tox_f1", 0.50) * N0
    eval_every = int(round(7.0 / DT))  # 每周

    for step in range(1, NSTEP + 1):
        t = step * DT
        if is_titr and step % eval_every == 0:
            q = Nmin_period / max(T_line, 1e-9)
            q_now = N / max(T_line, 1e-9)
            M = titration["margin"]
            step_n = titration["step"]
            paused_now = dose_idx == 0
            resume = paused_now & (q_now >= titration["resume_q"])
            dose_idx = np.where(resume, 1, dose_idx)
            still_paused = paused_now & (~resume)
            active = (~still_paused) & (~resume)
            do_pause = active & (q < titration["pause_q"])
            do_down = active & (~do_pause) & (q < M)
            do_up = active & (~do_pause) & (~do_down) & (q > M + 0.45)
            dose_idx = np.where(do_pause, 0, dose_idx)
            dose_idx = np.where(do_down,
                                np.maximum(dose_idx - step_n, 0), dose_idx)
            dose_idx = np.where(do_up,
                                np.minimum(dose_idx + step_n, len(LEVELS) - 1),
                                dose_idx)
            dose_mult = LEVELS[dose_idx]
            ever_paused |= (dose_idx == 0)
            Nmin_period = N.copy()
        if is_titr:
            dose_sum += dose_mult
        # --- 本步给药 ---
        if is_titr:
            on = dose_mult > 0
            S_cur = np.where(on, dose_mult * S0, S_cur * np.exp(-k_elim * DT))
            eff_a = np.where(on, eff_a0 * dose_mult, 0.0)
            eff_f = np.where(on, eff_f0 * dose_mult, 0.0)
            E2a = E2a + (DT / TAU2) * (eff_a - E2a)
            E2f = E2f + (DT / TAU2) * (eff_f - E2f)
        else:
            on = sched_on(t, sched)
            S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
            E2a = E2a + (DT / TAU2) * (np.where(on, eff_a0, 0.0) - E2a)
            E2f = E2f + (DT / TAU2) * (np.where(on, eff_f0, 0.0) - E2f)
        # [B10-1c] 联合暴露：肿瘤侧 g_up*E_T_core/rim，正常侧 E_N
        CHc += DT * (g_up * E_Tc * S_cur - K_C * CHc)
        CHr += DT * (g_up * E_Tr * S_cur - K_C * CHr)
        CLc += DT * (uL * g_up * E_Tc * S_cur - K_C * CLc)
        CLr += DT * (uL * g_up * E_Tr * S_cur - K_C * CLr)
        CN += DT * (uN * E_N * S_cur - K_C * CN)
        IHc = hill(CHc, K, n); IHr = hill(CHr, K, n)
        ILc = hill(CLc, K, n); ILr = hill(CLr, K, n)
        IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f, 0.0)
        rHc = rH * CORE_GROWTH; rLc = rL * CORE_GROWTH
        dHc = (rHc * (1 - IHc) * Hc * (1 - (Hc + cL * Lc) / CAP)
               - (D_H + 0.03 * E2f + 0.30 * E2a * IHc) * Hc - mu * Hc
               + MIGRATION * (Hr - Hc))
        dHr = (rH * (1 - IHr) * Hr * (1 - (Hr + cL * Lr) / CAP)
               - (D_H + 0.03 * E2f + 0.30 * E2a * IHr) * Hr - mu * Hr
               + MIGRATION * (Hc - Hr))
        dLc = (rLc * (alt_eff + (1 - alt_eff) * (1 - ILc)) * Lc * (1 - (Lc + Hc) / CAP)
               - (D_L + 0.10 * E2f + 0.30 * E2a * ILc) * Lc + mu * Hc
               + MIGRATION * (Lr - Lc))
        dLr = (rL * (alt_eff + (1 - alt_eff) * (1 - ILr)) * Lr * (1 - (Lr + Hr) / CAP)
               - (D_L + 0.10 * E2f + 0.30 * E2a * ILr) * Lr + mu * Hr
               + MIGRATION * (Lc - Lr))
        dN = rN * tox_factor * (1 - IN) * N * (1 - N) - D_N * N
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Hr = np.maximum(Hr + DT * dHr, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Lr = np.maximum(Lr + DT * dLr, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        dHcc = (rH * CORE_GROWTH * Hcc * (1 - (Hcc + cL * Lcc) / CAP)
                - D_H * Hcc - mu * Hcc + MIGRATION * (Hrc - Hcc))
        dHrc = (rH * Hrc * (1 - (Hrc + cL * Lrc) / CAP)
                - D_H * Hrc - mu * Hrc + MIGRATION * (Hcc - Hrc))
        dLcc = (rL * CORE_GROWTH * Lcc * (1 - (Lcc + Hcc) / CAP)
                - D_L * Lcc + mu * Hcc + MIGRATION * (Lrc - Lcc))
        dLrc = (rL * Lrc * (1 - (Lrc + Hrc) / CAP)
                - D_L * Lrc + mu * Hrc + MIGRATION * (Lcc - Lrc))
        dNc = rN * Nc * (1 - Nc) - D_N * Nc
        Hcc = np.maximum(Hcc + DT * dHcc, 0.0)
        Hrc = np.maximum(Hrc + DT * dHrc, 0.0)
        Lcc = np.maximum(Lcc + DT * dLcc, 0.0)
        Lrc = np.maximum(Lrc + DT * dLrc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        Nmin_period = np.minimum(Nmin_period, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = Hc + Hr; snap_L[ptr] = Lc + Lr; snap_N[ptr] = N
            snap_Hc[ptr] = Hcc + Hrc; snap_Lc[ptr] = Lcc + Lrc
            snap_Nc[ptr] = Nc
            snap_Hcore[ptr] = Hc; snap_Hrim[ptr] = Hr
            ptr += 1

    out = {"H": snap_H, "L": snap_L, "N": snap_N,
           "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
           "Hcore": snap_Hcore, "Hrim": snap_Hrim,
           "N_trough": N_trough}
    if is_titr:
        out["mean_dose_mult"] = dose_sum / NSTEP
        out["ever_paused"] = ever_paused
    return out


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
    Hcore = res["Hcore"][idx]; Hrim = res["Hrim"][idx]
    rim_escape = (Hrim >= 0.15) & (Hcore < 0.15)
    return {"closure": closure, "H_supp": H_supp, "L_take": L_take,
            "toxic": toxic, "tolerable_closure": closure & (~toxic),
            "H": H, "L": L, "Hc": Hc,
            "Hcore": Hcore, "Hrim": Hrim, "rim_escape": rim_escape}


def summarise(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
        out[f"rim_escape_{day}d"] = float(mm["rim_escape"].mean())
    t90 = out["tolerable_closure_90d"]; t180 = out["tolerable_closure_180d"]
    out["tol_retention_180_over_90"] = float(t180 / t90) if t90 > 0 else None
    out["tol_drop_pp_90_to_180"] = float((t90 - t180) * 100)
    if "mean_dose_mult" in res:
        out["mean_dose_mult"] = float(res["mean_dose_mult"].mean())
        out["ever_paused_frac"] = float(res["ever_paused"].mean())
    return out


def build_random(profile_key, genotype_key, n, seed=20261216):
    """基因型抽样逐字沿用 v16；GENERIC 用 v4 通用采样框。"""
    r = np.random.default_rng(seed + GENO_OFF[genotype_key] + PROF_OFF[profile_key])
    if genotype_key == "GENERIC":
        K = np.exp(r.uniform(np.log(0.05), np.log(1.0), n))
        nn = r.uniform(2.0, 8.0, n)
        uL = r.uniform(0.10, 0.60, n)
        uN = r.uniform(0.05, 0.60, n)
        alt = r.uniform(0.0, 0.80, n)
        g_up = np.ones(n)
        r_mult = np.ones(n)
    else:
        g = GENOTYPES[genotype_key]
        K = np.exp(r.uniform(np.log(g["K_lo"]), np.log(g["K_hi"]), n))
        nn = r.uniform(2.0, 8.0, n)
        uL = r.uniform(g["uL_lo"], g["uL_hi"], n)
        uN = r.uniform(0.05, 0.60, n)
        alt = r.uniform(g["alt_lo"], g["alt_hi"], n)
        g_up = r.uniform(g["g_up_lo"], g["g_up_hi"], n)
        r_mult = np.full(n, g["r_mult"])
    cL = r.uniform(0.5, 1.5, n)
    mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
    return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
            "c_L": cL, "mu": mu, "g_up": g_up, "r_mult": r_mult}


def profile_bp(profile_key):
    prof = PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}


def run_arm(base_P, bp, coeffs, titration=None, sched=3):
    P = dict(base_P)
    m = len(base_P["K"])
    P["eff_auto"] = np.full(m, 0.6)
    P["eff_fao"] = np.full(m, 0.6)
    P["sched"] = np.full(m, sched, dtype=int)
    res = simulate_b10_batch(P, bp, coeffs, titration=titration)
    return summarise("", res, bp)


def titration_for(profile_key):
    return dict(kind="tox", step=2, pause_q=1.10, resume_q=1.25,
                margin=MARGIN_BY_PROFILE[profile_key])


# 臂定义：(delivery, use_prodrug, genotype_mode, dosing, en_floor)
# dosing: 'titr' = N 反馈滴定；'5on2off' = 固定 5给2停；'cont' = 固定持续
ARMS = {
    "FULL-R4":         dict(delivery="R4",  prodrug=True,  geno="typed",   dosing="titr"),
    "FULL-R25":        dict(delivery="R25", prodrug=True,  geno="typed",   dosing="titr"),
    "ABL-noDel-R4":    dict(delivery="none", prodrug=True, geno="typed",   dosing="titr"),
    "ABL-noDel-R25":   dict(delivery="none", prodrug=True, geno="typed",   dosing="titr"),
    "ABL-noPro-R4":    dict(delivery="R4",  prodrug=False, geno="typed",   dosing="titr"),
    "ABL-noPro-R25":   dict(delivery="R25", prodrug=False, geno="typed",   dosing="titr"),
    "ABL-noGeno-R4":   dict(delivery="R4",  prodrug=True,  geno="generic", dosing="titr"),
    "ABL-noTitr-R4":   dict(delivery="R4",  prodrug=True,  geno="typed",   dosing="5on2off"),
    "COMP-v16-R25":    dict(delivery="R25", prodrug=False, geno="typed",   dosing="5on2off"),
    "COMP-v09-R4":     dict(delivery="R4",  prodrug=False, geno="generic", dosing="5on2off"),
    "SENS-ENfloor-R25": dict(delivery="R25", prodrug=True, geno="typed",  dosing="titr",
                             en_floor=0.10),
}
ARM_ORDER = list(ARMS.keys())


def main():
    results = {
        "branch": "b10",
        "idea": "顶层联合：v09 递送(R4/R25) + v16 基因型分层(KRAS/IDH) "
                "+ v19 前药(酶切 h=5) + v23 滴定(N 反馈)",
        "delivery": {k: {"E_T": v["E_T"], "E_N": v["E_N"], "R": v["R"],
                         "mech": v["mech"]} for k, v in DELIVERY.items()},
        "prodrug": dict(PRODRUG),
        "genotypes": {k: {kk: v[kk] for kk in
                          ("K_lo", "K_hi", "K_med", "alt_lo", "alt_hi",
                           "alt_med", "uL_lo", "uL_hi", "uL_med",
                           "g_up_lo", "g_up_hi", "g_up_med", "r_mult")}
                      for k, v in GENOTYPES.items()},
        "titration": {"rule": "N feedback (v23/b05 rule_N, aggressive step 2, "
                              "weekly, clean measurement)",
                      "levels": LEVELS.tolist(), "start": 1.0,
                      "margin_by_profile": MARGIN_BY_PROFILE,
                      "pause_q": 1.10, "resume_q": 1.25},
        "combination_rule": "E_T_core=min(E_T_del*A*act_core,10); "
                            "E_T_rim=min(E_T_del*A*act_rim,10); "
                            "E_N=E_N_del*A*act_N_eff (main arms, no floor); "
                            "SENS arm floors E_N at 0.10 (b01 rule)",
    }
    total = 0

    # ---------- 机制解析表：各档联合暴露系数 ----------
    results["mechanism"] = {}
    for dk in ["none", "R4", "R25"]:
        for up in (True, False):
            c = combined_coefficients(dk, use_prodrug=up)
            key = f"delivery_{dk}_prodrug_{up}"
            results["mechanism"][key] = {k: (round(v, 4) if isinstance(v, float) else v)
                                         for k, v in c.items()}
            print(f"[mech {key}] E_Tcore={c['E_T_core']:.3f} "
                  f"E_Trim={c['E_T_rim']:.3f} E_N={c['E_N']:.4f} "
                  f"R_eff={c['R_eff']:.1f} act_core={c['act_core']:.3f} "
                  f"act_rim={c['act_rim']:.3f} act_N={c['act_N_eff']:.4f}",
                  flush=True)
    c_floor = combined_coefficients("R25", use_prodrug=True, en_floor=0.10)
    results["mechanism"]["delivery_R25_prodrug_True_ENfloor0.10"] = {
        k: (round(v, 4) if isinstance(v, float) else v)
        for k, v in c_floor.items()}

    # ---------- 验证臂 VAL-G0：复现 v19 G0 基线 ----------
    # v19 G0（无前药三药，同空间结构，5给2停可耐受闭环，n=150）：
    # A 27.3%、B 36.7%、C 10.0%、D 18.0%、E 12.0%、F 18.7%；
    # 持续给药：A 18.0%、B 30.0%、C 8.0%、D 18.0%、E 10.7%、F 20.7%。
    v19_g0 = {
        "A": {2: 0.180, 3: 0.273}, "B": {2: 0.300, 3: 0.367},
        "C": {2: 0.080, 3: 0.100}, "D": {2: 0.180, 3: 0.180},
        "E": {2: 0.107, 3: 0.120}, "F": {2: 0.207, 3: 0.187},
    }
    results["validation_G0"] = {"v19_reported_tol90": v19_g0, "reproduced": {}}
    coeffs_g0 = combined_coefficients("none", use_prodrug=False)
    maxdiff = 0.0
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_random(pk, "GENERIC", n=200)
        bp = profile_bp(pk)
        for sched in (2, 3):
            s = run_arm(base_P, bp, coeffs_g0, titration=None, sched=sched)
            results["validation_G0"]["reproduced"][f"{pk}_sched{sched}"] = s
            total += s["n"]
            d = abs(s["tolerable_closure_90d"] - v19_g0[pk][sched])
            maxdiff = max(maxdiff, d)
            print(f"[VAL-G0 {pk} sched{sched}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"(v19 {v19_g0[pk][sched]:.3f}, diff {d:.3f})", flush=True)
    results["validation_G0"]["max_abs_diff_tol90"] = maxdiff
    results["validation_G0"]["passed_10pp"] = bool(maxdiff <= 0.10)
    print(f"[validation vs v19 G0] max abs diff tol90 = {maxdiff:.3f}", flush=True)

    # ---------- 主臂：10 臂 x 6 画像 x 2 基因型 x 200 ----------
    results["arms"] = {}
    for arm_key in ARM_ORDER:
        spec = ARMS[arm_key]
        coeffs = combined_coefficients(spec["delivery"],
                                       use_prodrug=spec["prodrug"],
                                       en_floor=spec.get("en_floor"))
        results["arms"][arm_key] = {"spec": {k: v for k, v in spec.items()},
                                    "coeffs": coeffs, "profiles": {}}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            results["arms"][arm_key]["profiles"][pk] = {}
            genos = ["KRAS", "IDH"] if spec["geno"] == "typed" else ["GENERIC"]
            for gk in genos:
                base_P = build_random(pk, gk, n=200)
                bp = profile_bp(pk)
                titr = titration_for(pk) if spec["dosing"] == "titr" else None
                sched = 3 if spec["dosing"] == "5on2off" else 2
                s = run_arm(base_P, bp, coeffs, titration=titr, sched=sched)
                results["arms"][arm_key]["profiles"][pk][gk] = s
                total += s["n"]
            # 画像小结：两基因型均值（等权，仅作臂间比较的汇总口径）
            t90 = float(np.mean([results["arms"][arm_key]["profiles"][pk][gk]
                                 ["tolerable_closure_90d"] for gk in genos]))
            t180 = float(np.mean([results["arms"][arm_key]["profiles"][pk][gk]
                                  ["tolerable_closure_180d"] for gk in genos]))
            print(f"[{arm_key} {pk}] tol90_mean={t90:.3f} tol180_mean={t180:.3f} "
                  + " ".join(
                      f"{gk}:tol90={results['arms'][arm_key]['profiles'][pk][gk]['tolerable_closure_90d']:.2f}"
                      f"/tol180={results['arms'][arm_key]['profiles'][pk][gk]['tolerable_closure_180d']:.2f}"
                      f"/tox={results['arms'][arm_key]['profiles'][pk][gk]['N_toxic_frac']:.2f}"
                      for gk in genos), flush=True)

    # ---------- 派生：画像均值表、消融对照、与最好单支的比较 ----------
    def arm_profile_mean(arm_key, field):
        out = {}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            cells = results["arms"][arm_key]["profiles"][pk]
            out[pk] = float(np.mean([cells[gk][field] for gk in cells]))
        return out

    results["profile_means"] = {}
    for arm_key in ARM_ORDER:
        results["profile_means"][arm_key] = {
            f: arm_profile_mean(arm_key, f)
            for f in ("tolerable_closure_90d", "tolerable_closure_180d",
                      "closure_90d", "closure_180d", "escape_90d",
                      "escape_180d", "N_toxic_frac")}
        m90 = results["profile_means"][arm_key]["tolerable_closure_90d"]
        m180 = results["profile_means"][arm_key]["tolerable_closure_180d"]
        results["profile_means"][arm_key]["mean_tol90_all_profiles"] = float(np.mean(list(m90.values())))
        results["profile_means"][arm_key]["mean_tol180_all_profiles"] = float(np.mean(list(m180.values())))

    # 消融对照：以 FULL-R4 / FULL-R25 为基底，每次去掉一个部件
    # （去基因型：比较的是“分层后两基因型均值” vs “通用采样均值”；
    #  其余消融：同画像-基因型配对均值之差）
    results["ablation"] = {}
    for base_arm, abls in [
            ("FULL-R4", [("ABL-noDel-R4", "remove_delivery"),
                         ("ABL-noPro-R4", "remove_prodrug"),
                         ("ABL-noGeno-R4", "remove_genotype_stratification"),
                         ("ABL-noTitr-R4", "remove_titration")]),
            ("FULL-R25", [("ABL-noDel-R25", "remove_delivery"),
                          ("ABL-noPro-R25", "remove_prodrug")])]:
        results["ablation"][base_arm] = {}
        base90 = results["profile_means"][base_arm]["tolerable_closure_90d"]
        base180 = results["profile_means"][base_arm]["tolerable_closure_180d"]
        for abl_arm, abl_name in abls:
            a90 = results["profile_means"][abl_arm]["tolerable_closure_90d"]
            a180 = results["profile_means"][abl_arm]["tolerable_closure_180d"]
            results["ablation"][base_arm][abl_name] = {
                "ablation_arm": abl_arm,
                "delta_tol90_pp_by_profile": {
                    pk: (a90[pk] - base90[pk]) * 100 for pk in base90},
                "delta_tol180_pp_by_profile": {
                    pk: (a180[pk] - base180[pk]) * 100 for pk in base180},
                "mean_delta_tol90_pp": float(
                    np.mean([(a90[pk] - base90[pk]) * 100 for pk in base90])),
                "mean_delta_tol180_pp": float(
                    np.mean([(a180[pk] - base180[pk]) * 100 for pk in base180])),
                "ablation_mean_tol90": float(np.mean(list(a90.values()))),
                "ablation_mean_tol180": float(np.mean(list(a180.values()))),
            }
        results["ablation"][base_arm]["full_mean_tol90"] = float(
            np.mean(list(base90.values())))
        results["ablation"][base_arm]["full_mean_tol180"] = float(
            np.mean(list(base180.values())))

    # 与最好单支的比较：FULL vs COMP-v16-R25（v16 最优方案的本模型复现）
    # 与 COMP-v09-R4（v09 最优现实档的本模型复现）；另附文献原报告数字
    # 供对照：v16 原报告 B 画像 IDH + R25 + 5给2停 90 天与 180 天均为
    # 100.0%；v09 原报告 R=4 + 5给2停 A 50.5%、B 54.0%、C 45.0%、
    # D 57.0%、E 42.0%、F 59.0%。
    results["vs_best_single"] = {}
    for full_arm in ["FULL-R4", "FULL-R25"]:
        for comp_arm in ["COMP-v16-R25", "COMP-v09-R4"]:
            f90 = results["profile_means"][full_arm]["tolerable_closure_90d"]
            f180 = results["profile_means"][full_arm]["tolerable_closure_180d"]
            c90 = results["profile_means"][comp_arm]["tolerable_closure_90d"]
            c180 = results["profile_means"][comp_arm]["tolerable_closure_180d"]
            results["vs_best_single"][f"{full_arm}_vs_{comp_arm}"] = {
                "delta_tol90_pp_by_profile": {
                    pk: (f90[pk] - c90[pk]) * 100 for pk in f90},
                "delta_tol180_pp_by_profile": {
                    pk: (f180[pk] - c180[pk]) * 100 for pk in f180},
                "mean_delta_tol90_pp": float(
                    np.mean([(f90[pk] - c90[pk]) * 100 for pk in f90])),
                "mean_delta_tol180_pp": float(
                    np.mean([(f180[pk] - c180[pk]) * 100 for pk in f180])),
            }

    results["total_simulations_b10"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b10 =", total)
    return results


if __name__ == "__main__":
    main()
