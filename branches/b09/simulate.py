"""
分支 b09：v21 先放后糖 + v23 剂量滴定联合
============================================================================
定位：本文件是“假说 + 计算建模”研究的分支验证，不是疗效证实，
不是临床指南，不是医疗建议。

想法一句话：在 v21 最优方案（先放后糖，常规分割 50 Gy，三药维持）
的基础上，把维持期的固定给药换成 v23 的滴定给药，看联合是否比
单放疗维持更好、还是边际递减；看滴定能否修好 v21 的 180 天收益
打折；以及 A 画像在联合下是否还是更差。

从哪个版本分出：v21（先放后糖 + 常规 50 Gy）× v23（个体化剂量滴定）。
两个父版本的关键结论（本分支的待检验前提）：
  v21：先放后糖常规 50 Gy + 三药维持，B 画像可耐受闭环 32.7%→54.0%，
    E 画像第一次出现可用方案（33.3%），D 画像 37.3%；只限 B、E、D 画像，
    A 画像加放疗反而更差；90 天收益到 180 天大打折扣（B 54.0%→34.0%）。
  v23：滴定是首个在全部六画像上同时打败三种固定给药的方法；N 反馈
    （毒性反馈）六画像平均 29.9%（最好），B/C/D/F 用激进 M140，
    A/E 用 M115；A 画像 H 反馈激进 50.2%；收益建立在每周精确测 N、
    无噪声、无延迟的乐观假设上。
  b05：N 反馈延迟 1 周掉 8.7pp（B 画像）；叠加现实条件后 A 画像反输
    固定给药；滴定只配在“每周测量、一周内反馈”的前提下继续。

模型基础：逐字沿用 v21（versions/v21/simulate.py）的全部代码路径——
  v4 三药 ODE（R_H=0.9/d, R_L=0.45/d, R_N=0.40/d；Hill 阈值抑制 +
  logistic 竞争 + H→L 突变；自噬 0.30*E2a*I；FAO alt×(1−0.7·E2f)，
  L 额外死亡 0.10·E2f、H 额外死亡 0.03·E2f；eff_auto=eff_fao=0.6）、
  LQ 放疗模块（H alpha=0.30/beta=0.03，L alpha=0.18/beta=0.018，
  N alpha=0.20/beta=0.02；sens=0.5；phi=0.4 照射野内 N 池占比；
  BED3>100 Gy³ 判晚期毒性；N 谷值<0.35×N0 判放疗急性毒性）、
  先放后糖时序（放疗第 0 天起，常规 2 Gy×25，末次分割次日即第 33 天
  开始药物维持）、毒性分离（药物毒性窗口锚定在药物开始日后 30 天，
  联合毒性 = 药物式毒性 或 放疗急性 或 BED3 晚期）、画像 A–F 定义、
  采样框（K~logU(0.05,1.0)，n~U(2,8)，u_L~U(0.10,0.60)，
  u_N~U(0.05,0.60)，alt~U(0,0.80)，c_L~U(0.5,1.5)，mu~logU(1e-5,1e-2)）
  与终点定义（90/180 天闭环：H<0.15 且 <0.3×对照、L 未接管；
  可耐受闭环 = 闭环且非联合毒性）。固定对照臂的代码路径与 v21 逐字
  相同（同一函数内 titration=None），因此 S0 校验应与 v21 报告逐数
  一致（n=150 子集）。

滴定模块 [B09-1]：逐字沿用 v23（versions/v23/simulate.py）的滴定规则，
  唯一改动是评估时钟锚定在药物开始日（第 33 天），而不是日历第 0 天
  （放疗期 0–32 天无药可调）：
  剂量水平 LEVELS=[0（暂停）, 0.5, 0.75, 1.0, 1.25, 1.5]，起始 1.0，
  三药同乘（v23 的“方案剂量滴定”假设）；每周评估一次（药物开始后
  每 7 天末），每周内剂量恒定；评估用本周 N 最小值 Nmin_w（q=Nmin_w/T，
  T=f1·N0 为画像毒性线）与周末 H 值；假设每周能准确测到 N 且无测量
  噪声、无报告延迟（乐观假设；延迟臂单独检验）。
  (a) N 反馈（毒性反馈）：q<1.10 下周暂停；q<M 下调；q>M+0.45 上调；
      其余维持；激进步长 2 级；M=1.15 或 1.40 两档。暂停后恢复按周末
      当前 N 值 q_now≥1.25 时从 0.5 恢复（不用本周谷值判定，v23 已修正
      的 bug），刚恢复者当周豁免再调整（v23 已修正的 bug）。
  (b) H 反馈：H>0.15 上调；H<0.05 下调；0.05–0.15 维持；安全覆盖
      q<1.10 暂停、q<1.25 下调（不管 H 多高）；激进步长 2 级。
      H 阈值 0.05/0.15 取自 v4 闭环定义，不是独立生物标志物阈值。
  (c) 延迟臂（沿用 b05 定义）：决策用上一周的测量（全部信号，含安全
      暂停线与 q_now、H）；药物开始后第一周尚无历史测量时剂量维持在
      起始值不动。

实验设计：
  S0 校验：S1 的固定对照臂取前 150 名患者，与 v21 报告逐数对照
    （B 先放后糖 5给2停 54.0%、E 33.3%、D 同步 37.3% 等）。
  S1 主比较：6 画像 × 6 臂 × 200 次 = 7,200 次。
    对照：C_cont（先放后糖 + 固定持续）、C_5on2（先放后糖 + 固定
      5给2停，v21 最佳臂）。
    滴定：T_N140（N 反馈激进 M140）、T_N115（N 反馈激进 M115）、
      T_H（H 反馈激进）。
    稳健性：T_N140_delay（N 反馈激进 M140 + 延迟 1 周）。
    同一画像的同一批患者跑全部臂（配对比较；种子与 v21 相同，
    seed=20261203 + 画像偏移，前 150 名与 v21 的批次逐人相同）。
  S2 滴定单用参照：6 画像 × 3 滴定臂（N140/N115/H，无放疗，药物
    第 0 天起）× 200 次 = 3,600 次。用于分解“联合 − 滴定单用”
    与“联合 − 放疗单用维持”的各自贡献；毒性口径与 S1 完全相同
    （药物窗口锚定在药物开始日；无放疗时 BED3=0、放疗毒性项为零，
    与 v23 的日历 30 天口径一致）。
  S3 配对翻转：S1 存储的逐人结果，不新增模拟。比较 T_N140 与
    C_5on2 的逐人可耐受闭环翻转（滴定独赢 / 固定独赢 / 双赢 / 双输），
    90 天与 180 天各报。
  统计口径：每臂 n=200，比例标准误约 3.5pp；小于 ~7pp 的臂间差值
    与零无异，本报告只把超过此线的差值当作实在信号。
  模拟总数：S1 7,200 + S2 3,600 = 10,800 次（不含 S0/S3 的复用）。

诚实性声明（必读）：
- 放疗杀伤系数、sens、phi、BED3 阈值、N 谷值 0.35 阈值、滴定规则的
  全部阈值/步长/上限均为假设或文献量级类比，无针对本假说分子的实测
  数据；结论是“在这些假设下联合有没有差异”，不是临床证据。
- 滴定收益的乐观假设（每周精确测 N、无噪声、无延迟）沿用 v23；
  延迟臂只检验了 1 周延迟，未检验噪声与月测（b05 已证噪声影响小、
  月测与延迟同向伤人，本分支不再重复）。
- 不编造实验数据；阴性结果与不适用画像必须如实报告；不为好看挑
  参数角落：M 档与规则按 v23 的画像推荐原样取用，不另扫 M 网格。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数（与 v4 / v21 / v23 一致） ----------------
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

# ---------------- 放疗参数 [v21 V21-1] ----------------
RT_ALPHA = {"H": 0.30, "L": 0.18, "N": 0.20}
RT_BETA = {"H": 0.03, "L": 0.018, "N": 0.02}
SENS_MAIN = 0.5
PHI_MAIN = 0.4
BED3_TOX = 100.0
N_NADIR_FRAC = 0.35

RT_SCHEMES = {
    "conv30": ("2Gyx15", 2.0, 15, "conv"),
    "conv50": ("2Gyx25", 2.0, 25, "conv"),
    "conv60": ("2Gyx30", 2.0, 30, "conv"),
    "hypo30": ("6Gyx5", 6.0, 5, "hypo"),
    "hypo24": ("8Gyx3", 8.0, 3, "hypo"),
    "hypo40": ("8Gyx5", 8.0, 5, "hypo"),
}


def rt_fraction_days(scheme_key, rt_start):
    _, dose, nfrac, mode = RT_SCHEMES[scheme_key]
    days = []
    d = float(rt_start)
    while len(days) < nfrac:
        if mode == "conv":
            if int(np.floor(d)) % 7 < 5:
                days.append(d)
            d += 1.0
        else:
            days.append(d)
            d += 2.0
    return days


def rt_bed(scheme_key):
    _, dose, nfrac, _ = RT_SCHEMES[scheme_key]
    bed10 = nfrac * dose * (1.0 + dose / 10.0)
    bed3 = nfrac * dose * (1.0 + dose / 3.0)
    return bed10, bed3


# ---------------- 患者画像（与 v4 / v21 / v23 相同） ----------------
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

# ---------------- 滴定参数 [v23 V23-1] ----------------
LEVELS = np.array([0.0, 0.5, 0.75, 1.0, 1.25, 1.5])
START_IDX = 3  # 1.0


def hill(C, K, n):
    Cn = np.power(np.maximum(C, 0.0), n)
    Kn = np.power(K, n)
    return Cn / (Kn + Cn)


def simulate_b09_batch(P, bp, titration=None):
    """向量化 Euler 积分（180 天）：v21 三药 + LQ 放疗 + v23 滴定。

    titration: None（固定给药，v21 原样）或 dict:
      {"kind": "tox"|"H", "step": 2, "margin": M（仅 tox）,
       "pause_q": 1.10, "resume_q": 1.25, "down_q_H": 1.25,
       "delay": False}。滴定评估时钟锚定在药物开始日：每周评估一次
    （药物开始后每 7 天末），放疗期（药物开始前）无评估、无调量。
    延迟臂：决策用上一周的测量；第一周无历史测量时剂量不动。
    返回快照 + N 谷值（药物锚定窗口 / 90 天）+ BED + 滴定过程指标。"""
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
    phi = bp.get("phi", PHI_MAIN)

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
    Nin = np.full(m, phi * N0)
    Nout = np.full(m, (1.0 - phi) * N0)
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
    dw_start = int(round(drug_start / DT)) if has_drug else None
    dw_end = dw_start + int(round(30.0 / DT)) if has_drug else None
    N_trough_dw = np.full(m, np.inf)
    N_dw_end = np.full(m, np.nan)
    Nc_dw_end = np.full(m, np.nan)
    ptr = 1

    # --- 滴定状态 [B09-1] ---
    is_titr = titration is not None
    dose_idx = np.full(m, START_IDX, dtype=int)
    dose_mult = np.ones(m)
    T_line = bp.get("tox_f1", 0.50) * N0
    Nmin_week = N.copy()
    ever_paused = np.zeros(m, dtype=bool)
    dose_sum = np.zeros(m)
    dose_steps = 0
    # 延迟臂：上一周的测量快照（Nmin、周末 N、周末 H）；None 表示尚无历史
    prev_snapshot = None
    # 滴定评估步：药物开始后每 7 天（35 步）一次
    eval_steps = set()
    if is_titr and has_drug:
        s = dw_start + 35
        while s <= NSTEP:
            eval_steps.add(s)
            s += 35

    for step in range(1, NSTEP + 1):
        t = step * DT
        # 滴定周谷值从药物开始日起累计（放疗期的 N 不计入维持期谷值）
        if is_titr and has_drug and step == dw_start:
            Nmin_week = N.copy()
        # --- 滴定评估（在该步积分之前，用上周数据调下一周剂量）---
        if is_titr and step in eval_steps:
            if titration.get("delay", False):
                if prev_snapshot is None:
                    # 第一周无历史测量：剂量不动（b05 定义）
                    prev_snapshot = (Nmin_week.copy(), N.copy(), H.copy())
                    Nmin_week = N.copy()
                else:
                    q = prev_snapshot[0] / max(T_line, 1e-9)
                    q_now = prev_snapshot[1] / max(T_line, 1e-9)
                    H_sig = prev_snapshot[2]
                    prev_snapshot = (Nmin_week.copy(), N.copy(), H.copy())
                    dose_idx = _titr_adjust(dose_idx, titration, q, q_now, H_sig)
                    dose_mult = LEVELS[dose_idx]
                    ever_paused |= (dose_idx == 0)
                    Nmin_week = N.copy()
            else:
                q = Nmin_week / max(T_line, 1e-9)
                q_now = N / max(T_line, 1e-9)
                dose_idx = _titr_adjust(dose_idx, titration, q, q_now, H)
                dose_mult = LEVELS[dose_idx]
                ever_paused |= (dose_idx == 0)
                Nmin_week = N.copy()
        if is_titr and has_drug and t >= drug_start:
            dose_sum += dose_mult
            dose_steps += 1
        # --- 本步给药 ---
        if is_titr and has_drug and t >= drug_start:
            on = dose_mult > 0
            S_target = np.where(on, dose_mult * S0, 0.0)
            S_cur = np.where(on, S_target, S_cur * np.exp(-k_elim * DT))
            E2a = E2a + (DT / TAU2) * (np.where(on, eff_a * dose_mult, 0.0) - E2a)
            E2f = E2f + (DT / TAU2) * (np.where(on, eff_f * dose_mult, 0.0) - E2f)
        elif has_drug and t >= drug_start:
            # v21 原样：固定持续（2）或 5给2停（3），周模式按药物开始日计
            if sched[0] == 2:
                on = np.ones(m, dtype=bool)
            else:
                on = np.full(m, (int(np.floor(t - drug_start)) % 7) < 5, dtype=bool)
            S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
            E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
            E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        else:
            E2a = E2a + (DT / TAU2) * (0.0 - E2a)
            E2f = E2f + (DT / TAU2) * (0.0 - E2f)
            S_cur = S_cur * np.exp(-k_elim * DT)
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
            Nin = Nin * sfN

        alt_eff = alt * (1.0 - 0.7 * E2f)
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f, 0.0)
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H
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
        if is_titr and has_drug and t >= drug_start:
            Nmin_week = np.minimum(Nmin_week, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            ptr += 1

    out = {"H": snap_H, "L": snap_L, "N": snap_N,
           "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
           "N_trough30": N_trough30, "N_nadir90": N_nadir90,
           "N_trough_dw": N_trough_dw, "N_dw_end": N_dw_end,
           "Nc_dw_end": Nc_dw_end,
           "BED10": bed10, "BED3": bed3}
    if is_titr:
        out["mean_dose_mult"] = dose_sum / max(dose_steps, 1)
        out["ever_paused"] = ever_paused
    return out


def _titr_adjust(dose_idx, titration, q, q_now, H_sig):
    """一次滴定调整（v23 原样，含两处修正：恢复用当前 N 判定；
    刚恢复者当周豁免再调整）。返回新 dose_idx。"""
    step_n = titration["step"]
    paused_now = dose_idx == 0
    resume = paused_now & (q_now >= titration["resume_q"])
    dose_idx = np.where(resume, 1, dose_idx)
    still_paused = paused_now & (~resume)
    active = (~still_paused) & (~resume)
    if titration["kind"] == "tox":
        M = titration["margin"]
        do_pause = active & (q < titration["pause_q"])
        do_down = active & (~do_pause) & (q < M)
        do_up = active & (~do_pause) & (~do_down) & (q > M + 0.45)
        dose_idx = np.where(do_pause, 0, dose_idx)
        dose_idx = np.where(do_down,
                            np.maximum(dose_idx - step_n, 0), dose_idx)
        dose_idx = np.where(do_up,
                            np.minimum(dose_idx + step_n, len(LEVELS) - 1),
                            dose_idx)
    else:  # H-feedback
        do_pause = active & (q < titration["pause_q"])
        do_down_safe = active & (~do_pause) & (q < titration["down_q_H"])
        do_up = active & (~do_pause) & (~do_down_safe) & (H_sig > 0.15)
        do_down = active & (~do_pause) & (~do_down_safe) & (H_sig < 0.05)
        dose_idx = np.where(do_pause, 0, dose_idx)
        dose_idx = np.where(do_down_safe | do_down,
                            np.maximum(dose_idx - step_n, 0), dose_idx)
        dose_idx = np.where(do_up,
                            np.minimum(dose_idx + step_n, len(LEVELS) - 1),
                            dose_idx)
    return dose_idx


def metrics_b09(res, bp, day):
    """终点与毒性：与 v21 的 metrics_v21 逐字相同（药物毒性窗口锚定在
    药物开始日；联合毒性 = 药物式毒性 或 放疗急性 或 BED3 晚期）。"""
    idx = SNAP_DAYS.index(day)
    H = res["H"][idx]; L = res["L"][idx]; Hc = res["Hc"][idx]
    H_supp = (H < 0.15) & (H < 0.3 * np.maximum(Hc, 1e-9))
    L_take = (L >= 0.15) & (L > H)
    closure = H_supp & (~L_take)
    f1 = bp.get("tox_f1", 0.50); f2 = bp.get("tox_f2", 0.70)
    N0 = bp.get("N0", 0.60)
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


def summarise(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0])),
           "BED10": float(res["BED10"]), "BED3": float(res["BED3"])}
    for day in (90, 180):
        mm = metrics_b09(res, bp, day)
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
    # 180 天保留率：可耐受闭环 180 天 / 90 天（90 天为 0 时记 null）
    t90 = out["tolerable_closure_90d"]
    out["retention_180_over_90"] = (float(out["tolerable_closure_180d"] / t90)
                                    if t90 > 0 else None)
    idx30 = SNAP_DAYS.index(30)
    out["N_trough30_mean"] = float(res["N_trough30"].mean())
    out["N_trough_drugwindow_mean"] = float(res["N_trough_dw"].mean())
    out["N_nadir90_mean"] = float(res["N_nadir90"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    if "mean_dose_mult" in res:
        out["mean_dose_mult"] = float(res["mean_dose_mult"].mean())
        out["ever_paused_frac"] = float(res["ever_paused"].mean())
    return out


def build_profile_random(profile_key, n=200, seed=20261203, n_base=150):
    """画像随机抽样（与 v21 相同种子与偏移）。
    先按 v21 的原样抽 n_base=150（流位置与 v21 逐人相同），再续抽
    n-n_base=50 名拼接：前 150 名与 v21 批次逐人相同，后 50 名为
    同一随机流的延续。注意：不能直接把每档抽样改成 n=200——第一档
    多抽的 50 个数会把随机流位置向后推，使后续各档全部错位。"""
    _off = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}[profile_key]
    r = np.random.default_rng(seed + _off)

    def _draw_block(n_draw):
        """按 v21 的原顺序抽一整批参数（K、n、u_L、u_N、alt、c_L、mu）。"""
        K = np.exp(r.uniform(np.log(0.05), np.log(1.0), n_draw))
        nn = r.uniform(2.0, 8.0, n_draw)
        uL = r.uniform(0.10, 0.60, n_draw)
        uN = r.uniform(0.05, 0.60, n_draw)
        alt = r.uniform(0.0, 0.80, n_draw)
        cL = r.uniform(0.5, 1.5, n_draw)
        mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n_draw))
        return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
                "c_L": cL, "mu": mu}

    base = _draw_block(n_base)   # 与 v21 的 150 人批次逐人相同
    extra = _draw_block(n - n_base)  # 同一随机流的延续
    return {k: np.concatenate([base[k], extra[k]]) for k in base}


def arm_bp(profile_key, rt_scheme="conv50", sched=2):
    """先放后糖 bp：放疗第 0 天起，药物在末次分割次日（常规 50 Gy 为
    第 33 天）开始；rt_scheme=None 时为无放疗（药物第 0 天起）。"""
    prof = PROFILES[profile_key]
    bp = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
          "k_elim": K_ELIM_STD * prof["k_elim_factor"],
          "S0": prof["S0"], "r_scale": prof["r_scale"],
          "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
          "sens": SENS_MAIN, "rt_scheme": rt_scheme, "phi": PHI_MAIN}
    if rt_scheme is None:
        bp["drug_start"] = 0.0
        bp["rt_start"] = None
    else:
        last_day = rt_fraction_days(rt_scheme, 0.0)[-1]
        bp["drug_start"] = last_day + 1.0
        bp["rt_start"] = 0.0
    return bp


# ---------------- 臂定义 ----------------
# (arm_key, titration-dict 或 None, sched（仅固定臂）, rt_scheme)
ARMS_S1 = [
    ("C_cont", None, 2, "conv50"),
    ("C_5on2", None, 3, "conv50"),
    ("T_N140", dict(kind="tox", step=2, margin=1.40,
                    pause_q=1.10, resume_q=1.25), 2, "conv50"),
    ("T_N115", dict(kind="tox", step=2, margin=1.15,
                    pause_q=1.10, resume_q=1.25), 2, "conv50"),
    ("T_H", dict(kind="H", step=2, pause_q=1.10, resume_q=1.25,
                 down_q_H=1.25), 2, "conv50"),
    ("T_N140_delay", dict(kind="tox", step=2, margin=1.40,
                          pause_q=1.10, resume_q=1.25, delay=True), 2, "conv50"),
]
ARMS_S2 = [
    ("R_N140", dict(kind="tox", step=2, margin=1.40,
                    pause_q=1.10, resume_q=1.25), 2, None),
    ("R_N115", dict(kind="tox", step=2, margin=1.15,
                    pause_q=1.10, resume_q=1.25), 2, None),
    ("R_H", dict(kind="H", step=2, pause_q=1.10, resume_q=1.25,
                 down_q_H=1.25), 2, None),
]


def run_arm(profile_key, arm_key, titration, sched, rt_scheme, base_P):
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    bp = arm_bp(profile_key, rt_scheme=rt_scheme, sched=sched)
    res = simulate_b09_batch(P, bp, titration=titration)
    return summarise(f"{profile_key}_{arm_key}", res, bp), res, P, bp


def paired_flips(res_a, bp_a, res_b, bp_b, day):
    """逐人比较两臂的可耐受闭环：a 独赢 / b 独赢 / 双赢 / 双输。"""
    ta = metrics_b09(res_a, bp_a, day)["tolerable_closure"]
    tb = metrics_b09(res_b, bp_b, day)["tolerable_closure"]
    return {"a_only_win": float((ta & (~tb)).mean()),
            "b_only_win": float((tb & (~ta)).mean()),
            "both": float((ta & tb).mean()),
            "neither": float(((~ta) & (~tb)).mean()),
            "net_a_minus_b_pp": float(100.0 * (ta.mean() - tb.mean()))}


def main():
    results = {"branch": "b09",
               "model": "v21 RT-first conv50 + v23 titration (anchored at drug start)",
               "n_per_arm": 200}
    total = 0
    profiles = ["A", "B", "C", "D", "E", "F"]
    base = {pk: build_profile_random(pk, n=200) for pk in profiles}
    stored = {}

    # ---------- S1 主比较：6 臂 × 6 画像 × 200 ----------
    results["S1_main"] = {}
    for pk in profiles:
        results["S1_main"][pk] = {}
        for arm_key, titr, sched, scheme in ARMS_S1:
            s, res, P, bp = run_arm(pk, arm_key, titr, sched, scheme, base[pk])
            results["S1_main"][pk][arm_key] = s
            stored[(pk, arm_key)] = (res, P, bp)
            total += s["n"]
            print(f"[S1 {pk} {arm_key}] clo90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"tol180={s['tolerable_closure_180d']:.3f} "
                  f"esc90={s['escape_90d']:.3f} esc180={s['escape_180d']:.3f} "
                  f"tox={s['combined_toxic_90d']:.3f} "
                  f"mean_dose={s.get('mean_dose_mult', float('nan')):.2f}",
                  flush=True)

    # ---------- S0 校验：S1 固定对照臂的前 150 名 vs v21 报告 ----------
    v21_ref = {  # v21 报告 §3.1，先放后糖常规 50 Gy，可耐受闭环 90 天
        ("A", "C_cont"): 0.000, ("A", "C_5on2"): 0.213,
        ("B", "C_cont"): 0.480, ("B", "C_5on2"): 0.540,
        ("C", "C_cont"): 0.087, ("C", "C_5on2"): 0.093,
        ("D", "C_cont"): 0.353, ("D", "C_5on2"): 0.367,
        ("E", "C_cont"): 0.300, ("E", "C_5on2"): 0.333,
        ("F", "C_cont"): 0.207, ("F", "C_5on2"): 0.207,
    }
    results["S0_validation_vs_v21"] = {}
    max_dev = 0.0
    for (pk, arm_key), ref in sorted(v21_ref.items()):
        res, P, bp = stored[(pk, arm_key)]
        mm = metrics_b09(res, bp, 90)
        got = float(mm["tolerable_closure"][:150].mean())
        dev = abs(got - ref)
        max_dev = max(max_dev, dev)
        results["S0_validation_vs_v21"][f"{pk}_{arm_key}"] = {
            "v21_report_tol90": ref, "b09_first150_tol90": got,
            "abs_dev_pp": float(100.0 * dev)}
        print(f"[S0 {pk} {arm_key}] v21={ref:.3f} b09_first150={got:.3f} "
              f"dev={100 * dev:.1f}pp", flush=True)
    results["S0_validation_vs_v21"]["max_abs_dev_pp"] = float(100.0 * max_dev)
    # v21 报告值只保留 3 位小数（舍入误差 ±0.05pp），故通过线取 0.1pp
    results["S0_validation_vs_v21"]["pass"] = bool(100.0 * max_dev <= 0.1)

    # ---------- S2 滴定单用参照：3 臂 × 6 画像 × 200 ----------
    results["S2_titration_alone"] = {}
    for pk in profiles:
        results["S2_titration_alone"][pk] = {}
        for arm_key, titr, sched, scheme in ARMS_S2:
            s, res, P, bp = run_arm(pk, arm_key, titr, sched, scheme, base[pk])
            results["S2_titration_alone"][pk][arm_key] = s
            stored[(pk, arm_key)] = (res, P, bp)
            total += s["n"]
            print(f"[S2 {pk} {arm_key}] clo90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"tol180={s['tolerable_closure_180d']:.3f} "
                  f"esc90={s['escape_90d']:.3f} tox={s['combined_toxic_90d']:.3f} "
                  f"mean_dose={s.get('mean_dose_mult', float('nan')):.2f}",
                  flush=True)

    # ---------- S3 配对翻转（复用 S1 存储结果，不新增模拟） ----------
    results["S3_paired_flips"] = {}
    for pk in profiles:
        results["S3_paired_flips"][pk] = {}
        # 最佳滴定臂（按画像取 v23 推荐：B/C/D/F 用 N140，A/E 用 N115；
        # 同时报 N140 与 H 的翻转以便核对）vs 最好固定 C_5on2
        for titr_key in ("T_N140", "T_N115", "T_H"):
            for day in (90, 180):
                res_a, _, bp_a = stored[(pk, titr_key)]
                res_b, _, bp_b = stored[(pk, "C_5on2")]
                results["S3_paired_flips"][pk][f"{titr_key}_vs_C_5on2_{day}d"] = \
                    paired_flips(res_a, bp_a, res_b, bp_b, day)
        # 延迟代价：T_N140_delay vs T_N140（同为 N140，只差延迟）
        for day in (90, 180):
            res_a, _, bp_a = stored[(pk, "T_N140_delay")]
            res_b, _, bp_b = stored[(pk, "T_N140")]
            results["S3_paired_flips"][pk][f"T_N140_delay_vs_T_N140_{day}d"] = \
                paired_flips(res_a, bp_a, res_b, bp_b, day)

    # ---------- 联合 vs 各单用对照的差值表 ----------
    results["delta_table"] = {}
    for pk in profiles:
        s1 = results["S1_main"][pk]
        s2 = results["S2_titration_alone"][pk]
        best_titr = "T_N140" if pk in ("B", "C", "D", "F") else "T_N115"
        best_titr_alone = "R_N140" if pk in ("B", "C", "D", "F") else "R_N115"
        row = {}
        for day in (90, 180):
            k = f"tolerable_closure_{day}d"
            row[f"combined_best_titr_{day}d"] = s1[best_titr][k]
            row[f"rt_fixed_best_{day}d"] = s1["C_5on2"][k]
            row[f"titr_alone_best_{day}d"] = s2[best_titr_alone][k]
            row[f"delta_vs_rt_fixed_pp_{day}d"] = float(
                100.0 * (s1[best_titr][k] - s1["C_5on2"][k]))
            row[f"delta_vs_titr_alone_pp_{day}d"] = float(
                100.0 * (s1[best_titr][k] - s2[best_titr_alone][k]))
            row[f"delta_N140_vs_rt_fixed_pp_{day}d"] = float(
                100.0 * (s1["T_N140"][k] - s1["C_5on2"][k]))
            row[f"delay_cost_N140_pp_{day}d"] = float(
                100.0 * (s1["T_N140_delay"][k] - s1["T_N140"][k]))
        results["delta_table"][pk] = row

    results["total_simulations_b09"] = int(total)
    results["design"] = {
        "profiles": profiles, "n_per_arm": 200,
        "S1_arms": [a[0] for a in ARMS_S1],
        "S2_arms": [a[0] for a in ARMS_S2],
        "rt_scheme": "conv50 (2 Gy x 25, 50 Gy)",
        "sequence": "rt_first (drug starts day 33)",
        "sens": SENS_MAIN, "phi": PHI_MAIN,
        "titration_levels": LEVELS.tolist(),
        "titration_start_dose": 1.0,
        "titration_eval": "weekly from drug start (every 7 days)",
        "sampling_seed": 20261203,
        "noise_line_pp": 7.0,
        "validation": "S0: first 150 patients of S1 fixed arms vs v21 report",
    }
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b09 =", total)
    return results


if __name__ == "__main__":
    main()
