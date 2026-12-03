"""
分支 b10 下一轮深化：双部件“前药 + 递送”的 R 档、鲁棒性、消融再确认与往上叠
================================================================================
定位：本文件是“假说 + 计算建模”研究的分支模拟，不是疗效证实，不是临床指南。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：b10 证明顶层联合的收益几乎全由“前药 + 递送”双部件扛起，
本轮把双部件单独拎出来做扎实——扫 R 档（R=2/4/6/10）找边际递减点、
加噪声/延迟/灌注变差/载体毒性看鲁棒性（把 v15 的两道关 c、d 计进来）、
消融再确认两件各值多少、再往上叠滴定（b14）与基因型分层（v16/IDH）看
是增益还是递减。

基础模型：逐字复用 b10 的 simulate.py（v19 核心/边缘空间 ODE + v16 基因型
+ v09 递送 × v19/b04 酶切前药 h=5 + v23/b05 N 反馈滴定；患者画像 A-F、
终点定义、采样框、种子 20261216 与 b10 完全一致，同画像-基因型内各臂
共用同一批 base_P）。本轮只在它之上加四处扩展（全部写死在代码里）：

  [N1] R 档扩展：v09 原档 D1 纯富集 R=2 (E_T=2, E_N=1.0)、D2 选择性 R=4
       (2, 0.5)、D3 前药弱 R=10 (5, 0.5) 逐字沿用 v09；R=6 (E_T=3, E_N=0.5)
       为 D2–D3 间插值（假设，无文献档位）。注意：前药放大后肿瘤侧封顶 10
       （b01 硬上限），R=6 与 R=10 在双部件模型里 E_T_core/E_T_rim/E_N
       逐数相同（见机制表），只在载体毒性系数上不同——这是封顶的直接
       推论，报告中明说，不把它藏起来。
  [N2] v15 的两道关计进来（逐字沿用 v15 的建模形式，参数来源同 v15）：
       (a) 载体毒性 c：tox_factor = max(1 - BETA_A*E2a - BETA_F*E2f
           - beta_car_eff*E_car, 0)，E_car 与 E2a/E2f 同样的一阶动力学
           （tau2；给药日趋向剂量乘子、停药日指数衰减）；
           beta_car_eff = c * log2(R_del)/2（R_del>1 时；无递送时为 0）。
           R_del 取递送档的名义 R（2/4/6/10），不是联合后的 R_eff——
           载体是递送载体，其用量随递送富集要求上升，不随前药放大而上升
           （建模选择，见局限性）。c=0.1 轻度、c=0.3 重度（v15 原量级）。
       (b) 核心灌注折扣 d：E_T_core *= d（边缘不打折，v15 原规则）；
           d=0.8 轻度、d=0.5 中度、d=0.2 重度（v15 原取值）。
           d 作用于联合后的核心暴露（含前药放大），与 v15 的
           E_T_core = E_T*d 同构；d=1.0、c=0 时精确复现 b10（验证臂）。
  [N3] 滴定测量不完美（b05/b14 的扰动原样，只改“测得的”信号，不改真实
       ODE 状态与毒性判据）：
       (a) 噪声：每周评估用的 N 观测值乘 lognormal 噪声 exp(N(0, sigma))，
           sigma=0.15（轻度）与 0.30（重度）；同一噪声同时作用于本周 N 最小
           值与周末当前 N 值；噪声流由固定种子驱动，确定性可复现。
       (b) 延迟一周：决策用上一周的观测值（首周用治疗前基线 N0）。
       噪声与延迟可叠加。
  [N4] 其余沿用 b10：联合暴露乘积合成（递送 × 前药，肿瘤侧封顶 10，
       正常侧主分析不设下限）；滴定为 v23/b05 rule_N 原样（每周、N 反馈、
       激进步长 2 级、剂量水平 [0, 0.5, 0.75, 1.0, 1.25, 1.5]）；基因型
       KRAS/IDH 参数分布逐字沿用 v13/v16；通用采样沿用 v4。

扫描设计（N5）：每臂 6 画像 x 2 基因型（KRAS/IDH；通用采样臂为 6 画像 x 1 组）
x n=200；同画像-基因型内各臂共用同一批 base_P（b10 同种子），臂间差异
不受抽样噪声污染。n=200 时 50% 附近标准误约 3.5 个百分点；下文只有超过
约 5 个百分点的差异才当作结论（v16/b10 同款口径）。

  臂（31 臂，合计 72,000 次）：
    R 档固定基底（双部件 + 固定 5给2停 + 分型）：F-R2 / F-R4 / F-R6 / F-R10
    R 档滴定基底（双部件 + N 反馈滴定 + 分型，即 b10 FULL）：T-R2 / T-R4 /
        T-R6 / T-R10（T-R4 为 b10 FULL-R4 的复现验证臂）
    消融（滴定基底）：T-R4-noPro / T-R4-noDel / T-R10-noPro / T-R10-noDel
    消融（固定基底，R4）：F-R4-noPro / F-R4-noDel
    基因型叠加基底：F-R4-generic / T-R4-generic（通用采样，6 画像 x 200）
    鲁棒性（T-R4 基底）：T-R4-noise015 / T-R4-noise030 / T-R4-delay /
        T-R4-noise-delay；另 T-R10-delay
    v15 两道关（T-R4 基底）：T-R4-c01 / T-R4-d05 / T-R4-mild(c0.1,d0.8) /
        T-R4-mod(c0.1,d0.5) / T-R4-severe(c0.3,d0.2)
    两道关中度压力（滴定基底，R2/R6/R10）：T-R2-mod / T-R6-mod / T-R10-mod
    两道关中度压力（固定基底，R4）：F-R4-mod
    现实性复核：T-R4-ENfloor（E_N 下限 0.1，b01 规则）

诚实性声明：
- 本轮的全部数字仍建立在 b10 的四套无公开数据的假设映射上（递送系数、
  基因型→K/alt 映射、酶切 h=5/leak=0.03、滴定阈值 M），其中 h=5 与
  E_N=0.033–0.082 两处比任何单版本的最乐观档还要乐观；本轮新增的 c、d、
  噪声 sigma、延迟周数同样是假设（v15/b05 原量级，未见针对本假说分子的
  实测数据）。
- 载体毒性用递送档名义 R_del 而不用联合 R_eff、灌注折扣作用于联合后的
  核心暴露、噪声只作用于滴定观测信号——三处都是建模选择，不是实测的
  相互作用；真实值可能大于或小于本轮的设定。
- 模型未计免疫、血糖波动、真实药代变异；N 房室粗糙，画像内相对比较比
  绝对值更可信（沿用 v4/v09/v13/v16/v19/v23/b10 警告）。
- 不挑参数角落：主结论用全画像-基因型抽样，不用网格单点切片；R 档、
  鲁棒性、两道关同时报告最好与最坏，不只报最好的一档。

作者：分支研究员 b10-next；日期：2026-12-03
"""

import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.expanduser(
    "~/workspace/tumor-threshold-sim/versions/v19"))
import simulate as v19  # noqa: E402  (与 b10 同款引用；ODE 常数见下文逐字复用)

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)
B10_DIR = os.path.expanduser("~/workspace/tumor-threshold-sim/branches/b10")

# ---------------- 基础参数（与 b10/v4/v19 一致） ----------------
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
CORE_GROWTH = 0.6
MIGRATION = 0.02
CAP = 0.5

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

LEVELS = np.array([0.0, 0.5, 0.75, 1.0, 1.25, 1.5])
START_IDX = 3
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

# 递送档位 [N1]：R2/R4/R10 逐字沿用 v09 的 D1/D2/D3；R6 为 D2–D3 间插值（假设）
DELIVERY = {
    "none": dict(E_T=1.0, E_N=1.0, R=1.0, mech="无递送"),
    "R2":   dict(E_T=2.0, E_N=1.0, R=2.0,
                 mech="v09 D1 纯富集（只富集肿瘤，不降正常摄取）"),
    "R4":   dict(E_T=2.0, E_N=0.5, R=4.0,
                 mech="v09 D2 转运体选择性上限，唯一有文献量级支撑的档"),
    "R6":   dict(E_T=3.0, E_N=0.5, R=6.0,
                 mech="D2–D3 间插值（假设，无文献档位）"),
    "R10":  dict(E_T=5.0, E_N=0.5, R=10.0, mech="v09 D3 前药弱档"),
}
R_DEL = {"none": 1.0, "R2": 2.0, "R4": 4.0, "R6": 6.0, "R10": 10.0}
PRODRUG = dict(chem="enzyme_酶切连接子", h=5, pH50=6.9, leak=0.03,
               cap=0.90, A=5.0, pH_T=6.5)
E_T_CAP = 10.0


def act_ph(pH, h, pH50):
    return 1.0 / (1.0 + np.power(10.0, h * (np.asarray(pH, dtype=float) - pH50)))


def combined_coefficients(delivery_key, use_prodrug=True, en_floor=None, d=1.0):
    """联合暴露系数 [B10-1c] + [N2b] 核心灌注折扣 d（只折核心）。"""
    dd = DELIVERY[delivery_key]
    if use_prodrug:
        p = PRODRUG
        a_core = p["cap"] * float(act_ph(p["pH_T"] - 0.3, p["h"], p["pH50"]))
        a_rim = p["cap"] * float(act_ph(p["pH_T"] + 0.3, p["h"], p["pH50"]))
        a_N_raw = p["cap"] * float(act_ph(7.4, p["h"], p["pH50"]))
        a_N_eff = min(1.0, a_N_raw + p["leak"] * (1.0 - a_N_raw))
        E_Tc = min(dd["E_T"] * p["A"] * a_core, E_T_CAP) * d
        E_Tr = min(dd["E_T"] * p["A"] * a_rim, E_T_CAP)
        E_N = dd["E_N"] * p["A"] * a_N_eff
    else:
        a_core = a_rim = a_N_eff = 1.0
        E_Tc = dd["E_T"] * d
        E_Tr = dd["E_T"]
        E_N = dd["E_N"]
    if en_floor is not None:
        E_N = max(E_N, en_floor)
    R_eff = (0.5 * (E_Tc + E_Tr)) / E_N if E_N > 0 else float("inf")
    return {"E_T_core": E_Tc, "E_T_rim": E_Tr, "E_N": E_N, "R_eff": R_eff,
            "act_core": a_core, "act_rim": a_rim, "act_N_eff": a_N_eff,
            "E_T_del": dd["E_T"], "E_N_del": dd["E_N"], "d": d}


def beta_carrier(c, R_del):
    """[N2a] v15 原式：beta_car_eff = c * log2(R)/2（R>1 时），无递送时为 0。"""
    if R_del <= 1 or c == 0.0:
        return 0.0
    return c * math.log2(R_del) / 2.0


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

def simulate_next_batch(P, bp, coeffs, titration=None, carrier_beta=0.0,
                        noise_sigma=0.0, delay_weeks=0, noise_seed=0):
    """向量化 Euler 积分（180 天）：b10 模型 + [N2a] 载体毒性 + [N3] 噪声/延迟。
    carrier_beta：v15 载体毒性系数（标量/臂）；noise_sigma：滴定观测噪声
    sigma（0=无噪声）；delay_weeks：0=当周决策，1=用上一周观测值决策；
    noise_seed：噪声流种子（确定性复现）。其余与 b10 的 simulate_b10_batch
    逐字一致（d 已在 coeffs 的 E_T_core 里，c=0/d=1/无噪声/无延迟时与 b10
    数学等价，见验证臂）。"""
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
    E_car = np.zeros(m)  # [N2a] 载体暴露，与 E2a/E2f 同样的一阶动力学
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
    # [N3] 噪声/延迟用的观测缓存：首周用治疗前基线 N0（已知）
    rng = (np.random.default_rng(noise_seed)
           if (is_titr and noise_sigma > 0.0) else None)
    Nmin_prev_obs = np.full(m, N0)
    Nend_prev_obs = np.full(m, N0)

    for step in range(1, NSTEP + 1):
        t = step * DT
        if is_titr and step % eval_every == 0:
            # [N3] 本周观测值（噪声只作用于“测得的”信号）
            if rng is not None:
                eps = rng.normal(0.0, noise_sigma, m)
                obs_min = Nmin_period * np.exp(eps)
                obs_now = N * np.exp(eps)
            else:
                obs_min = Nmin_period
                obs_now = N
            if delay_weeks >= 1:
                q = Nmin_prev_obs / max(T_line, 1e-9)
                q_now = Nend_prev_obs / max(T_line, 1e-9)
            else:
                q = obs_min / max(T_line, 1e-9)
                q_now = obs_now / max(T_line, 1e-9)
            Nmin_prev_obs = obs_min
            Nend_prev_obs = obs_now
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
            E_car = E_car + (DT / TAU2) * (dose_mult - E_car)
        else:
            on = sched_on(t, sched)
            S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
            E2a = E2a + (DT / TAU2) * (np.where(on, eff_a0, 0.0) - E2a)
            E2f = E2f + (DT / TAU2) * (np.where(on, eff_f0, 0.0) - E2f)
            E_car = E_car + (DT / TAU2) * (np.where(on, 1.0, 0.0) - E_car)
        CHc += DT * (g_up * E_Tc * S_cur - K_C * CHc)
        CHr += DT * (g_up * E_Tr * S_cur - K_C * CHr)
        CLc += DT * (uL * g_up * E_Tc * S_cur - K_C * CLc)
        CLr += DT * (uL * g_up * E_Tr * S_cur - K_C * CLr)
        CN += DT * (uN * E_N * S_cur - K_C * CN)
        IHc = hill(CHc, K, n); IHr = hill(CHr, K, n)
        ILc = hill(CLc, K, n); ILr = hill(CLr, K, n)
        IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)
        # [N2a] 载体毒性与第二/三药毒性线性叠加（v15 原式）
        tox_factor = np.maximum(
            1.0 - BETA_A * E2a - BETA_F * E2f - carrier_beta * E_car, 0.0)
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
    """基因型抽样逐字沿用 v16/b10；GENERIC 用 v4 通用采样框。"""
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


def run_arm(base_P, bp, coeffs, titration=None, sched=3, carrier_beta=0.0,
            noise_sigma=0.0, delay_weeks=0, noise_seed=0):
    P = dict(base_P)
    m = len(base_P["K"])
    P["eff_auto"] = np.full(m, 0.6)
    P["eff_fao"] = np.full(m, 0.6)
    P["sched"] = np.full(m, sched, dtype=int)
    res = simulate_next_batch(P, bp, coeffs, titration=titration,
                              carrier_beta=carrier_beta,
                              noise_sigma=noise_sigma,
                              delay_weeks=delay_weeks,
                              noise_seed=noise_seed)
    return summarise("", res, bp)


def titration_for(profile_key):
    return dict(kind="tox", step=2, pause_q=1.10, resume_q=1.25,
                margin=MARGIN_BY_PROFILE[profile_key])

# 臂定义：(delivery, use_prodrug, genotype_mode, dosing, c, d, noise, delay, en_floor)
# dosing: 'titr' = N 反馈滴定；'5on2off' = 固定 5给2停
# c/d：v15 两道关（c 载体毒性，d 核心灌注折扣）；noise：滴定观测噪声 sigma；
# delay：滴定决策延迟周数；en_floor：E_N 下限（b01 规则）
ARMS = {
    # --- R 档固定基底（双部件 + 固定 5给2停 + 分型） ---
    "F-R2":   dict(delivery="R2",  prodrug=True,  geno="typed", dosing="5on2off"),
    "F-R4":   dict(delivery="R4",  prodrug=True,  geno="typed", dosing="5on2off"),
    "F-R6":   dict(delivery="R6",  prodrug=True,  geno="typed", dosing="5on2off"),
    "F-R10":  dict(delivery="R10", prodrug=True,  geno="typed", dosing="5on2off"),
    # --- R 档滴定基底（双部件 + N 反馈滴定 + 分型 = b10 FULL） ---
    "T-R2":   dict(delivery="R2",  prodrug=True,  geno="typed", dosing="titr"),
    "T-R4":   dict(delivery="R4",  prodrug=True,  geno="typed", dosing="titr"),
    "T-R6":   dict(delivery="R6",  prodrug=True,  geno="typed", dosing="titr"),
    "T-R10":  dict(delivery="R10", prodrug=True,  geno="typed", dosing="titr"),
    # --- 消融（滴定基底） ---
    "T-R4-noPro":  dict(delivery="R4",  prodrug=False, geno="typed", dosing="titr"),
    "T-R4-noDel":  dict(delivery="none", prodrug=True, geno="typed", dosing="titr"),
    "T-R10-noPro": dict(delivery="R10", prodrug=False, geno="typed", dosing="titr"),
    "T-R10-noDel": dict(delivery="none", prodrug=True, geno="typed", dosing="titr"),
    # --- 消融（固定基底，R4） ---
    "F-R4-noPro":  dict(delivery="R4",  prodrug=False, geno="typed", dosing="5on2off"),
    "F-R4-noDel":  dict(delivery="none", prodrug=True, geno="typed", dosing="5on2off"),
    # --- 基因型叠加基底（通用采样） ---
    "F-R4-generic": dict(delivery="R4", prodrug=True, geno="generic", dosing="5on2off"),
    "T-R4-generic": dict(delivery="R4", prodrug=True, geno="generic", dosing="titr"),
    # --- 鲁棒性：噪声 / 延迟（T-R4 基底；另 T-R10 延迟） ---
    "T-R4-noise015":     dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                              noise=0.15),
    "T-R4-noise030":     dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                              noise=0.30),
    "T-R4-delay":        dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                              delay=1),
    "T-R4-noise-delay":  dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                              noise=0.15, delay=1),
    "T-R10-delay":       dict(delivery="R10", prodrug=True, geno="typed", dosing="titr",
                              delay=1),
    # --- v15 两道关（T-R4 基底） ---
    "T-R4-c01":     dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                         c=0.1, d=1.0),
    "T-R4-d05":     dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                         c=0.0, d=0.5),
    "T-R4-mild":    dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                         c=0.1, d=0.8),
    "T-R4-mod":     dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                         c=0.1, d=0.5),
    "T-R4-severe":  dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                         c=0.3, d=0.2),
    # --- 两道关中度压力（滴定基底，R2/R6/R10；固定基底 R4） ---
    "T-R2-mod":  dict(delivery="R2",  prodrug=True, geno="typed", dosing="titr",
                      c=0.1, d=0.5),
    "T-R6-mod":  dict(delivery="R6",  prodrug=True, geno="typed", dosing="titr",
                      c=0.1, d=0.5),
    "T-R10-mod": dict(delivery="R10", prodrug=True, geno="typed", dosing="titr",
                      c=0.1, d=0.5),
    "F-R4-mod":  dict(delivery="R4", prodrug=True, geno="typed", dosing="5on2off",
                      c=0.1, d=0.5),
    # --- 现实性复核：E_N 下限 0.1（b01 规则，T-R4 基底） ---
    "T-R4-ENfloor": dict(delivery="R4", prodrug=True, geno="typed", dosing="titr",
                         en_floor=0.10),
}
ARM_ORDER = list(ARMS.keys())


def main():
    results = {
        "branch": "b10_next",
        "idea": "双部件深化：前药 + 递送的 R 档（R=2/4/6/10）、鲁棒性（噪声/延迟/"
                "灌注变差/载体毒性，v15 两道关）、消融再确认、往上叠滴定（b14）"
                "与基因型分层（v16/IDH）",
        "delivery": {k: {"E_T": v["E_T"], "E_N": v["E_N"], "R": v["R"],
                         "mech": v["mech"]} for k, v in DELIVERY.items()},
        "prodrug": dict(PRODRUG),
        "genotypes": {k: {kk: v[kk] for kk in
                          ("K_lo", "K_hi", "K_med", "alt_lo", "alt_hi",
                           "alt_med", "uL_lo", "uL_hi", "uL_med",
                           "g_up_lo", "g_up_hi", "g_up_med", "r_mult")}
                      for k, v in GENOTYPES.items()},
        "titration": {"rule": "N feedback (v23/b05 rule_N, aggressive step 2, "
                              "weekly, clean measurement unless noise/delay arm)",
                      "levels": LEVELS.tolist(), "start": 1.0,
                      "margin_by_profile": MARGIN_BY_PROFILE,
                      "pause_q": 1.10, "resume_q": 1.25},
        "v15_gates": {"carrier_model": "beta_car_eff = c * log2(R_del)/2 "
                                       "(R_del>1), else 0; tox_factor "
                                       "subtracts beta_car_eff*E_car "
                                       "(v15 V15-1 verbatim)",
                      "perfusion_model": "E_T_core *= d (rim unchanged); "
                                         "d in {0.2, 0.5, 0.8, 1.0} "
                                         "(v15 V15-2 verbatim)",
                      "c_levels": {"mild": 0.1, "severe": 0.3},
                      "note": "beta uses nominal delivery R_del, not "
                              "combined R_eff; d applies to combined core "
                              "exposure (delivery x prodrug, capped at 10)"},
        "robustness": {"noise_model": "weekly N observation x exp(N(0,sigma)); "
                                      "sigma 0.15 mild / 0.30 severe; "
                                      "deterministic seed per arm",
                       "delay_model": "titration decision uses previous "
                                      "week's observation (week 1 uses "
                                      "pre-treatment baseline N0)"},
        "combination_rule": "E_T_core=min(E_T_del*A*act_core,10)*d; "
                            "E_T_rim=min(E_T_del*A*act_rim,10); "
                            "E_N=E_N_del*A*act_N_eff (main arms, no floor); "
                            "SENS arm floors E_N at 0.10 (b01 rule)",
    }
    total = 0

    # ---------- 机制解析表：各档联合暴露系数 ----------
    results["mechanism"] = {}
    for dk in ["none", "R2", "R4", "R6", "R10"]:
        for up in (True, False):
            for dval in (1.0, 0.5):
                c = combined_coefficients(dk, use_prodrug=up, d=dval)
                key = f"delivery_{dk}_prodrug_{up}_d{dval}"
                results["mechanism"][key] = {k: (round(v, 4) if isinstance(v, float) else v)
                                             for k, v in c.items()}
                print(f"[mech {key}] E_Tcore={c['E_T_core']:.3f} "
                      f"E_Trim={c['E_T_rim']:.3f} E_N={c['E_N']:.4f} "
                      f"R_eff={c['R_eff']:.1f}", flush=True)
    for dk in ["R2", "R4", "R6", "R10"]:
        for cval in (0.1, 0.3):
            print(f"[mech carrier] {dk} c={cval}: beta_car_eff="
                  f"{beta_carrier(cval, R_DEL[dk]):.4f}", flush=True)
    results["mechanism"]["beta_carrier"] = {
        dk: {str(cval): round(beta_carrier(cval, R_DEL[dk]), 4)
             for cval in (0.1, 0.3)} for dk in ["R2", "R4", "R6", "R10"]}

    # ---------- 验证臂：T-R4 必须逐数复现 b10 FULL-R4 ----------
    # （同种子 20261216、同 n=200、同批 base_P；c=0、d=1、无噪声、无延迟
    #  时本代码与 b10 数学等价）
    b10 = json.load(open(os.path.join(B10_DIR, "results.json"), encoding="utf-8"))
    b10_full_r4 = b10["arms"]["FULL-R4"]["profiles"]
    results["validation_vs_b10"] = {"arm": "T-R4 vs b10 FULL-R4",
                                    "per_cell_max_abs_diff": None,
                                    "passed_exact": None}

    # ---------- 主臂 ----------
    results["arms"] = {}
    maxdiff_val = 0.0
    for arm_idx, arm_key in enumerate(ARM_ORDER):
        spec = ARMS[arm_key]
        coeffs = combined_coefficients(spec["delivery"],
                                       use_prodrug=spec["prodrug"],
                                       en_floor=spec.get("en_floor"),
                                       d=spec.get("d", 1.0))
        cbeta = beta_carrier(spec.get("c", 0.0), R_DEL[spec["delivery"]])
        results["arms"][arm_key] = {"spec": {k: v for k, v in spec.items()},
                                    "coeffs": coeffs,
                                    "carrier_beta": cbeta, "profiles": {}}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            results["arms"][arm_key]["profiles"][pk] = {}
            genos = ["KRAS", "IDH"] if spec["geno"] == "typed" else ["GENERIC"]
            for gk in genos:
                base_P = build_random(pk, gk, n=200)
                bp = profile_bp(pk)
                titr = titration_for(pk) if spec["dosing"] == "titr" else None
                sched = 3 if spec["dosing"] == "5on2off" else 2
                s = run_arm(base_P, bp, coeffs, titration=titr, sched=sched,
                            carrier_beta=cbeta,
                            noise_sigma=spec.get("noise", 0.0),
                            delay_weeks=spec.get("delay", 0),
                            noise_seed=777000 + arm_idx)
                results["arms"][arm_key]["profiles"][pk][gk] = s
                total += s["n"]
                if arm_key == "T-R4":
                    for fld in ("tolerable_closure_90d", "tolerable_closure_180d",
                                "closure_90d", "escape_90d", "N_toxic_frac"):
                        d0 = abs(s[fld] - b10_full_r4[pk][gk][fld])
                        maxdiff_val = max(maxdiff_val, d0)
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

    results["validation_vs_b10"]["per_cell_max_abs_diff"] = float(maxdiff_val)
    results["validation_vs_b10"]["passed_exact"] = bool(maxdiff_val == 0.0)
    print(f"[validation T-R4 vs b10 FULL-R4] max abs diff = {maxdiff_val:.6f}",
          flush=True)

    # ---------- 派生：画像均值表 ----------
    def arm_profile_mean(arm_key, field):
        out = {}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            cells = results["arms"][arm_key]["profiles"][pk]
            out[pk] = float(np.mean([cells[gk][field] for gk in cells]))
        return out

    def arm_genotype_mean(arm_key, field, geno):
        return {pk: float(results["arms"][arm_key]["profiles"][pk][geno][field])
                for pk in ["A", "B", "C", "D", "E", "F"]}

    FIELDS = ("tolerable_closure_90d", "tolerable_closure_180d",
              "closure_90d", "closure_180d", "escape_90d", "escape_180d",
              "N_toxic_frac", "H_suppressed_90d", "H_suppressed_180d")
    results["profile_means"] = {}
    for arm_key in ARM_ORDER:
        results["profile_means"][arm_key] = {
            f: arm_profile_mean(arm_key, f) for f in FIELDS}
        m90 = results["profile_means"][arm_key]["tolerable_closure_90d"]
        m180 = results["profile_means"][arm_key]["tolerable_closure_180d"]
        results["profile_means"][arm_key]["mean_tol90_all_profiles"] = float(np.mean(list(m90.values())))
        results["profile_means"][arm_key]["mean_tol180_all_profiles"] = float(np.mean(list(m180.values())))
        results["profile_means"][arm_key]["mean_tox"] = float(
            np.mean(list(results["profile_means"][arm_key]["N_toxic_frac"].values())))
        results["profile_means"][arm_key]["mean_closure90"] = float(
            np.mean(list(results["profile_means"][arm_key]["closure_90d"].values())))
        results["profile_means"][arm_key]["mean_escape90"] = float(
            np.mean(list(results["profile_means"][arm_key]["escape_90d"].values())))
        # 分基因型均值（分型臂）
        if ARMS[arm_key]["geno"] == "typed":
            for geno in ("KRAS", "IDH"):
                gm90 = arm_genotype_mean(arm_key, "tolerable_closure_90d", geno)
                gm180 = arm_genotype_mean(arm_key, "tolerable_closure_180d", geno)
                results["profile_means"][arm_key][f"mean_tol90_{geno}"] = float(np.mean(list(gm90.values())))
                results["profile_means"][arm_key][f"mean_tol180_{geno}"] = float(np.mean(list(gm180.values())))
                results["profile_means"][arm_key][f"tol90_by_profile_{geno}"] = gm90
                results["profile_means"][arm_key][f"tol180_by_profile_{geno}"] = gm180

    def mean_delta(a_arm, b_arm, field="tolerable_closure_90d"):
        a = results["profile_means"][a_arm][field]
        b = results["profile_means"][b_arm][field]
        return {"by_profile_pp": {pk: (a[pk] - b[pk]) * 100 for pk in a},
                "mean_pp": float(np.mean([(a[pk] - b[pk]) * 100 for pk in a]))}

    # ---------- 派生 1：R 曲线（固定基底与滴定基底） ----------
    results["r_curve"] = {}
    for base, arms in [("fixed", ["F-R2", "F-R4", "F-R6", "F-R10"]),
                       ("titrated", ["T-R2", "T-R4", "T-R6", "T-R10"])]:
        results["r_curve"][base] = {}
        for arm_key in arms:
            pm = results["profile_means"][arm_key]
            results["r_curve"][base][arm_key] = {
                "mean_tol90": pm["mean_tol90_all_profiles"],
                "mean_tol180": pm["mean_tol180_all_profiles"],
                "mean_tox": pm["mean_tox"],
                "mean_closure90": pm["mean_closure90"],
                "mean_escape90": pm["mean_escape90"],
                "tol90_by_profile": pm["tolerable_closure_90d"],
                "tol180_by_profile": pm["tolerable_closure_180d"],
                "mean_tol90_KRAS": pm.get("mean_tol90_KRAS"),
                "mean_tol90_IDH": pm.get("mean_tol90_IDH"),
            }
        steps = [("R2->R4", arms[0], arms[1]), ("R4->R6", arms[1], arms[2]),
                 ("R6->R10", arms[2], arms[3]), ("R4->R10", arms[1], arms[3]),
                 ("R2->R10", arms[0], arms[3])]
        results["r_curve"][base]["marginal_steps_pp_tol90"] = {
            name: float((results["profile_means"][b]["mean_tol90_all_profiles"]
                         - results["profile_means"][a]["mean_tol90_all_profiles"]) * 100)
            for name, a, b in steps}

    # ---------- 派生 2：消融再确认（与 b10 的 -37.1pp/-8.2pp 对照） ----------
    results["ablation"] = {}
    for base_arm, abls in [
            ("T-R4", [("T-R4-noDel", "remove_delivery"),
                      ("T-R4-noPro", "remove_prodrug")]),
            ("T-R10", [("T-R10-noDel", "remove_delivery"),
                       ("T-R10-noPro", "remove_prodrug")]),
            ("F-R4", [("F-R4-noDel", "remove_delivery"),
                      ("F-R4-noPro", "remove_prodrug")])]:
        results["ablation"][base_arm] = {
            "full_mean_tol90": results["profile_means"][base_arm]["mean_tol90_all_profiles"],
            "full_mean_tol180": results["profile_means"][base_arm]["mean_tol180_all_profiles"]}
        for abl_arm, abl_name in abls:
            results["ablation"][base_arm][abl_name] = {
                "ablation_arm": abl_arm,
                "delta_tol90": mean_delta(abl_arm, base_arm, "tolerable_closure_90d"),
                "delta_tol180": mean_delta(abl_arm, base_arm, "tolerable_closure_180d"),
                "ablation_mean_tol90": results["profile_means"][abl_arm]["mean_tol90_all_profiles"],
                "ablation_mean_tol180": results["profile_means"][abl_arm]["mean_tol180_all_profiles"],
                "ablation_mean_tox": results["profile_means"][abl_arm]["mean_tox"],
            }

    # ---------- 派生 3：往上叠（滴定 b14 / 基因型分层 v16） ----------
    results["stacking"] = {
        # 滴定叠在双部件之上（固定基底 -> 滴定基底；b14 的类比：滴定叠在递送之上）
        "titration_on_dual_R4": mean_delta("T-R4", "F-R4", "tolerable_closure_90d"),
        "titration_on_dual_R4_180d": mean_delta("T-R4", "F-R4", "tolerable_closure_180d"),
        "titration_on_dual_R10": mean_delta("T-R10", "F-R10", "tolerable_closure_90d"),
        "titration_on_dual_R10_180d": mean_delta("T-R10", "F-R10", "tolerable_closure_180d"),
        "titration_on_dual_R2": mean_delta("T-R2", "F-R2", "tolerable_closure_90d"),
        "titration_on_dual_R6": mean_delta("T-R6", "F-R6", "tolerable_closure_90d"),
        # b14 类比：滴定叠在“仅递送”（无前药）之上，本空间模型内的复现
        "titration_on_delivery_only_R4": mean_delta("T-R4-noPro", "F-R4-noPro", "tolerable_closure_90d"),
        "titration_on_delivery_only_R4_180d": mean_delta("T-R4-noPro", "F-R4-noPro", "tolerable_closure_180d"),
        # 基因型分层叠在双部件之上（分型均值 - 通用采样均值）
        "genotype_on_dual_fixed_R4": mean_delta("F-R4", "F-R4-generic", "tolerable_closure_90d"),
        "genotype_on_dual_fixed_R4_180d": mean_delta("F-R4", "F-R4-generic", "tolerable_closure_180d"),
        "genotype_on_dual_titrated_R4": mean_delta("T-R4", "T-R4-generic", "tolerable_closure_90d"),
        "genotype_on_dual_titrated_R4_180d": mean_delta("T-R4", "T-R4-generic", "tolerable_closure_180d"),
    }

    # ---------- 派生 4：鲁棒性（相对干净基线 T-R4 / T-R10 的掉幅） ----------
    results["robustness"] = {}
    for arm_key, base_arm in [("T-R4-noise015", "T-R4"),
                              ("T-R4-noise030", "T-R4"),
                              ("T-R4-delay", "T-R4"),
                              ("T-R4-noise-delay", "T-R4"),
                              ("T-R10-delay", "T-R10")]:
        results["robustness"][arm_key] = {
            "base_arm": base_arm,
            "delta_tol90": mean_delta(arm_key, base_arm, "tolerable_closure_90d"),
            "delta_tol180": mean_delta(arm_key, base_arm, "tolerable_closure_180d"),
            "mean_tol90": results["profile_means"][arm_key]["mean_tol90_all_profiles"],
            "mean_tol180": results["profile_means"][arm_key]["mean_tol180_all_profiles"],
            "mean_tox": results["profile_means"][arm_key]["mean_tox"],
            "base_mean_tox": results["profile_means"][base_arm]["mean_tox"],
        }

    # ---------- 派生 5：v15 两道关（相对干净基线 T-R4 的掉幅；最好格子单列） ----------
    results["gates"] = {}
    for arm_key, base_arm in [("T-R4-c01", "T-R4"),
                              ("T-R4-d05", "T-R4"),
                              ("T-R4-mild", "T-R4"),
                              ("T-R4-mod", "T-R4"),
                              ("T-R4-severe", "T-R4"),
                              ("T-R2-mod", "T-R2"),
                              ("T-R6-mod", "T-R6"),
                              ("T-R10-mod", "T-R10"),
                              ("F-R4-mod", "F-R4")]:
        base = results["arms"][base_arm]["profiles"]
        arm = results["arms"][arm_key]["profiles"]
        # 最好格子：基线里可耐受闭环 90 天最高的格子（画像 x 基因型）
        best = None
        for pk in ["A", "B", "C", "D", "E", "F"]:
            for gk in ["KRAS", "IDH"]:
                v = base[pk][gk]["tolerable_closure_90d"]
                if best is None or v > best[2]:
                    best = (pk, gk, v)
        bpk, bgk, bval = best
        best_after = arm[bpk][bgk]["tolerable_closure_90d"]
        results["gates"][arm_key] = {
            "base_arm": base_arm,
            "delta_tol90": mean_delta(arm_key, base_arm, "tolerable_closure_90d"),
            "delta_tol180": mean_delta(arm_key, base_arm, "tolerable_closure_180d"),
            "mean_tol90": results["profile_means"][arm_key]["mean_tol90_all_profiles"],
            "mean_tol180": results["profile_means"][arm_key]["mean_tol180_all_profiles"],
            "mean_tox": results["profile_means"][arm_key]["mean_tox"],
            "base_mean_tox": results["profile_means"][base_arm]["mean_tox"],
            "best_cell": {"profile": bpk, "genotype": bgk,
                          "base_tol90": bval, "after_tol90": best_after,
                          "drop_pp": (best_after - bval) * 100},
            "worst_cell_drop_pp": min(
                (arm[pk][gk]["tolerable_closure_90d"]
                 - base[pk][gk]["tolerable_closure_90d"]) * 100
                for pk in ["A", "B", "C", "D", "E", "F"] for gk in ["KRAS", "IDH"]),
        }

    # ---------- 派生 6：E_N 下限复核 ----------
    results["en_floor"] = {
        "arm": "T-R4-ENfloor",
        "delta_tol90": mean_delta("T-R4-ENfloor", "T-R4", "tolerable_closure_90d"),
        "delta_tol180": mean_delta("T-R4-ENfloor", "T-R4", "tolerable_closure_180d"),
        "mean_tol90": results["profile_means"]["T-R4-ENfloor"]["mean_tol90_all_profiles"],
        "mean_tox": results["profile_means"]["T-R4-ENfloor"]["mean_tox"],
    }

    results["total_simulations_b10_next"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b10_next =", total)
    return results


if __name__ == "__main__":
    main()
