"""
阈值糖代谢驯化疗法 — 第二十四版本 v24：局部给药（瘤内注射/介入 + 阈值糖药）
================================================================================
定位：本文件是“假说 + 计算建模”研究的第二十四版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

背景：
- v09 是第一批唯一无条件阳性：降低正常细胞摄取 u_N 解开 K–毒性耦合，
  R=4 + 5给2停让 4/6 画像可耐受闭环超 50%。但 v15 现实检验指出：载体毒性
  与核心灌注限制下，R=4 结论站不住（中度组合压力下过 50% 的画像数从 4/6
  掉到 0/6）。
- 局部给药是绕开全身 u_N 问题的另一条路：瘤内注射/介入栓塞把药物直接
  送到肿瘤，全身暴露极低，正常组织浓度接近零——相当于 E_N→0，而不需要
  任何转运体选择性或前药化学。

本版本想法（一句话）：不靠递送化学改全身分布，改给药途径——把糖药直接
打进瘤内（局部浓度高、全身浓度接近零），看它能否在不依赖任何递送化学的
前提下达到 v09 的 R=4 档效果，以及适用人群（单发局部病灶 vs 多发转移）
的边界在哪里。

新增机制（V24-1，局部给药模块；其余全部逐字沿用 v09/v4）：
  肿瘤分三个亚群（共享 logistic 承载力，按总 H_tot/L_tot 计）：
    (a) 注射区：占可及病灶的 f_inj，糖药有效浓度 = E_T_local * depot(t)
    (b) 远端区：占可及病灶的 (1-f_inj)，只够得着全身浓度 = E_N_sys
    (c) 转移灶：占总负荷的 (1-f_local)，只够得着全身浓度 = E_N_sys
  病灶分布两种场景：
    SOLITARY（单发局部病灶）：f_local = 1.0，全部负荷都可及；
    METASTATIC（多发转移）：f_local = 0.3，只有 30% 负荷可及，
      其余 70% 为转移灶（C 画像的主场景；其余画像作“隐匿转移”敏感性）。
  局部储库 depot(t)：每次操作后 depot=1，随后按半衰期 3 天指数衰减，
    depot(t) = exp(-k_dep * (t - t_last_proc))，k_dep = ln2/3 /天。
    操作间隔 interval = 7 天（每周 1 次）或 14 天（每 2 周 1 次）。
  正常组织：有效浓度 = u_N * E_N_sys（全身暴露极低）。
  第二、第三药（自噬抑制 + FAO 抑制）：假设仍全身给药、持续暴露
    eff_auto = eff_fao = 0.6（与 v09 主分析值相同），以便单独分离
    “糖药改局部”这一变量；这是假设，见局限性。
  毒性、闭环、逃逸、可耐受闭环定义逐字沿用 v4/v09（总 H_tot/L_tot 计）。

参数扫描（任务要求：局部浓度 2/5/10，全身浓度 0.05/0.1/0.2，
注射区占比 0.5/0.7/0.9，操作频率每周/每 2 周，K 0.05/0.15/0.30）：
- G1 确定性网格：E_T_local × E_N_sys × f_inj × interval × K × alt，
  3×3×3×2×3×3 = 486 格 × 2 种病灶场景 = 972 次。
- G2 画像随机抽样：5 个局部臂 × 6 画像 × 2 种病灶场景 × 100 次 = 6,000 次。
  局部臂：L1_best(10, 0.05, 0.9, 7d)、L2_mid(5, 0.1, 0.7, 7d)、
    L3_weak(2, 0.2, 0.5, 7d)、L4_biweekly(5, 0.1, 0.7, 14d)、
    L5_strong_biweekly(10, 0.1, 0.7, 14d)。
- G3 对照臂：全身三药 D0(E_T=1,E_N=1) 与 v09 R=4 档 D2(E_T=2,E_N=0.5)，
  各 6 画像 × 2 种给药（持续/5给2停）× 100 次 = 2,400 次。
- 合计 9,372 次模拟。

参数来源与诚实标注：
- E_T_local = 2/5/10：瘤内注射后局部组织药物浓度可达全身给药的数倍至
  数十倍是介入/瘤内给药的一般量级认识，但针对本假说分子的实测数据
  未见公开数据，按假设处理；E_T_local=10 为乐观上限。
- E_N_sys = 0.05/0.1/0.2：瘤内给药全身泄漏低是定性共识，具体泄漏比例
  未见针对本假说分子的公开数据，按假设处理。
- f_inj = 0.5/0.7/0.9：瘤内注射分布不均（注射点高、远端低）是定性共识，
  具体覆盖比例未见公开数据，按假设处理；0.9 为乐观上限。
- depot 半衰期 3 天：未见针对本假说分子的公开数据，按假设处理；
  敏感性见报告（半衰期 1.5 天 vs 6 天的重算）。
- f_local = 0.3（多发转移场景可及比例）：假设值，用于划边界，
  不是实测数据。
- 操作相关风险（出血、感染、气胸等）与患者负担未进入 ODE 毒性判据，
  只在报告中以操作次数 + 每次操作脱落率的算术敏感性单独讨论。

作者：肿瘤代谢建模研究员；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数（与 v1-v4/v09 一致） ----------------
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

# 局部储库衰减：半衰期 3 天（假设，无公开数据）
K_DEP = np.log(2) / 3.0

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

# 局部臂：(E_T_local, E_N_sys, f_inj, interval_days)
LOCAL_ARMS = {
    "L1_best":            dict(E_T_local=10.0, E_N_sys=0.05, f_inj=0.9, interval=7,
                              desc="最强局部：高浓度+高覆盖+每周"),
    "L2_mid":             dict(E_T_local=5.0,  E_N_sys=0.10, f_inj=0.7, interval=7,
                              desc="中档局部：每周"),
    "L3_weak":            dict(E_T_local=2.0,  E_N_sys=0.20, f_inj=0.5, interval=7,
                              desc="弱局部：低浓度+低覆盖+全身泄漏高"),
    "L4_biweekly":        dict(E_T_local=5.0,  E_N_sys=0.10, f_inj=0.7, interval=14,
                              desc="中档局部：每 2 周 1 次"),
    "L5_strong_biweekly": dict(E_T_local=10.0, E_N_sys=0.10, f_inj=0.7, interval=14,
                              desc="强浓度但每 2 周 1 次"),
}
LESION_SCENARIOS = {"solitary": 1.0, "metastatic": 0.3}  # f_local

# 对照臂（v09 递送档）
CONTROL_ARMS = {
    "D0_systemic_triple": dict(E_T=1.0, E_N=1.0, R=1.0, mech="全身三药对照"),
    "D2_v09_R4":          dict(E_T=2.0, E_N=0.5, R=4.0, mech="v09 R=4 选择性档"),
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


def simulate_local_batch(P, bp, arm, f_local, k_dep=K_DEP):
    """局部给药批量模拟。P: K,n,u_L,u_N,alt,c_L,mu,eff_auto,eff_fao（数组）。
    肿瘤分注射区/远端区/转移灶三亚群；正常组织只见全身浓度。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    H0 = bp["H0"]; L0 = bp["L0"]; N0 = bp["N0"]
    f_inj = arm["f_inj"]
    E_T_local = arm["E_T_local"]; E_N_sys = arm["E_N_sys"]
    interval = float(arm["interval"])

    w_inj = f_local * f_inj
    w_dist = f_local * (1.0 - f_inj)
    w_met = 1.0 - f_local
    Hinj = np.full(m, H0 * w_inj); Hdist = np.full(m, H0 * w_dist); Hmet = np.full(m, H0 * w_met)
    Linj = np.full(m, L0 * w_inj); Ldist = np.full(m, L0 * w_dist); Lmet = np.full(m, L0 * w_met)
    N = np.full(m, N0)
    CH_inj = np.zeros(m); CH_sys = np.zeros(m); CN = np.zeros(m)
    CL_inj = np.zeros(m); CL_sys = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_Hmet = np.zeros((nsnap, m)); snap_Lmet = np.zeros((nsnap, m))
    snap_Hdist = np.zeros((nsnap, m)); snap_Ldist = np.zeros((nsnap, m))
    snap_H[0] = Hinj + Hdist + Hmet; snap_L[0] = Linj + Ldist + Lmet; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    snap_Hmet[0] = Hmet; snap_Lmet[0] = Lmet
    snap_Hdist[0] = Hdist; snap_Ldist[0] = Ldist
    N_trough = N.copy()
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        # 局部储库：距上次操作的衰减
        t_last = np.floor(t / interval) * interval
        depot = np.exp(-k_dep * (t - t_last))
        S_inj = E_T_local * depot          # 注射区糖药有效浓度
        S_sys = E_N_sys                    # 远端区 / 转移灶 / 正常组织见到的全身浓度
        # 第二、三药：全身持续暴露（假设）
        E2a = E2a + (DT / TAU2) * (eff_a - E2a)
        E2f = E2f + (DT / TAU2) * (eff_f - E2f)
        CH_inj += DT * (S_inj - K_C * CH_inj)
        CH_sys += DT * (S_sys - K_C * CH_sys)
        CL_inj += DT * (uL * S_inj - K_C * CL_inj)
        CL_sys += DT * (uL * S_sys - K_C * CL_sys)
        CN += DT * (uN * S_sys - K_C * CN)
        IH_inj = hill(CH_inj, K, n); IH_sys = hill(CH_sys, K, n)
        IL_inj = hill(CL_inj, K, n); IL_sys = hill(CL_sys, K, n)
        IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)
        dH_extra = 0.03 * E2f; dL_extra = 0.10 * E2f
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f, 0.0)
        H_tot = Hinj + Hdist + Hmet
        L_tot = Linj + Ldist + Lmet
        cap_H = 1.0 - (H_tot + cL * L_tot) / KCAP
        cap_L = 1.0 - (L_tot + H_tot) / KCAP
        # 注射区
        dHinj = rH * (1 - IH_inj) * Hinj * cap_H - (D_H + dH_extra + 0.30 * E2a * IH_inj) * Hinj - mu * Hinj
        dLinj = rL * (alt_eff + (1 - alt_eff) * (1 - IL_inj)) * Linj * cap_L - (D_L + dL_extra + 0.30 * E2a * IL_inj) * Linj + mu * Hinj
        # 远端区与转移灶（同一全身浓度，动力学同形）
        dHdist = rH * (1 - IH_sys) * Hdist * cap_H - (D_H + dH_extra + 0.30 * E2a * IH_sys) * Hdist - mu * Hdist
        dLdist = rL * (alt_eff + (1 - alt_eff) * (1 - IL_sys)) * Ldist * cap_L - (D_L + dL_extra + 0.30 * E2a * IL_sys) * Ldist + mu * Hdist
        dHmet = rH * (1 - IH_sys) * Hmet * cap_H - (D_H + dH_extra + 0.30 * E2a * IH_sys) * Hmet - mu * Hmet
        dLmet = rL * (alt_eff + (1 - alt_eff) * (1 - IL_sys)) * Lmet * cap_L - (D_L + dL_extra + 0.30 * E2a * IL_sys) * Lmet + mu * Hmet
        dN = rN * tox_factor * (1 - IN) * N * (1 - N / K_N) - D_N * N
        Hinj = np.maximum(Hinj + DT * dHinj, 0.0)
        Hdist = np.maximum(Hdist + DT * dHdist, 0.0)
        Hmet = np.maximum(Hmet + DT * dHmet, 0.0)
        Linj = np.maximum(Linj + DT * dLinj, 0.0)
        Ldist = np.maximum(Ldist + DT * dLdist, 0.0)
        Lmet = np.maximum(Lmet + DT * dLmet, 0.0)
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
            snap_H[ptr] = Hinj + Hdist + Hmet
            snap_L[ptr] = Linj + Ldist + Lmet
            snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            snap_Hmet[ptr] = Hmet; snap_Lmet[ptr] = Lmet
            snap_Hdist[ptr] = Hdist; snap_Ldist[ptr] = Ldist
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "Hmet": snap_Hmet, "Lmet": snap_Lmet,
            "Hdist": snap_Hdist, "Ldist": snap_Ldist,
            "N_trough": N_trough}


def simulate_v09_batch(P, bp):
    """v09 对照臂：全身三药 + 递送（E_T/E_N），逐字复用 v09 代码逻辑。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]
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
    out = {"closure": closure, "H_supp": H_supp, "L_take": L_take,
           "toxic": toxic, "tolerable_closure": closure & (~toxic),
           "H": H, "L": L, "Hc": Hc}
    if "Hmet" in res:
        Hmet = res["Hmet"][idx]; Lmet = res["Lmet"][idx]
        Hdist = res["Hdist"][idx]; Ldist = res["Ldist"][idx]
        tot = np.maximum(H + L, 1e-12)
        out["met_residual_share"] = (Hmet + Lmet) / tot
        out["dist_residual_share"] = (Hdist + Ldist) / tot
        out["met_is_dominant_residual"] = ((Hmet + Lmet) > 0.5 * tot) & (H >= 0.05)
    return out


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
        if "met_residual_share" in mm:
            out[f"met_residual_share_mean_{day}d"] = float(mm["met_residual_share"].mean())
            out[f"dist_residual_share_mean_{day}d"] = float(mm["dist_residual_share"].mean())
            out[f"met_dominant_residual_frac_{day}d"] = float(mm["met_is_dominant_residual"].mean())
    return out


def build_profile_random(profile_key, n=100, seed=20261203):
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
            "c_L": cL, "mu": mu,
            "eff_auto": np.full(n, 0.6), "eff_fao": np.full(n, 0.6)}


def profile_bp(profile_key):
    prof = PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}


def main():
    results = {"version": "v24",
               "local_arms": LOCAL_ARMS,
               "lesion_scenarios": {"solitary": "f_local=1.0 单发局部病灶",
                                    "metastatic": "f_local=0.3 多发转移（仅30%负荷可及）"},
               "assumptions": {
                   "depot_half_life_days": 3.0,
                   "k_dep_per_day": float(K_DEP),
                   "second_third_drugs": "全身持续暴露 eff=0.6（假设，以便分离糖药局部变量）",
                   "E_T_local_source": "未见针对本假说分子的公开数据，按假设处理",
                   "E_N_sys_source": "未见针对本假说分子的公开数据，按假设处理",
                   "f_inj_source": "未见公开数据，按假设处理",
                   "f_local_metastatic_source": "假设值 0.3，用于划边界",
               }}
    total = 0

    # ---------- G1 确定性网格 ----------
    rows = []
    for et in [2.0, 5.0, 10.0]:
        for en in [0.05, 0.10, 0.20]:
            for fi in [0.5, 0.7, 0.9]:
                for iv in [7, 14]:
                    for K in [0.05, 0.15, 0.30]:
                        for a in [0.0, 0.20, 0.40]:
                            rows.append((et, en, fi, iv, K, a))
    arr = np.array(rows, dtype=float)
    n_grid = len(arr)
    Pgrid = {"K": arr[:, 4], "n": np.full(n_grid, 4.0),
             "u_L": np.full(n_grid, 0.30), "u_N": np.full(n_grid, 0.20),
             "alt": arr[:, 5], "c_L": np.full(n_grid, 1.0),
             "mu": np.full(n_grid, 1e-3),
             "eff_auto": np.full(n_grid, 0.6),
             "eff_fao": np.full(n_grid, 0.6)}
    bp_grid = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
               "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70}
    grid_out = {"n_per_scenario": n_grid}
    grid_cells = {}  # scen -> list of per-cell dicts (for K stratification without re-running)
    for scen, f_local in LESION_SCENARIOS.items():
        # 按 arm 分批跑（depot 依赖 interval，需按 interval 分组；直接逐 arm 跑）
        per_arm = {}
        cells = []
        for et in [2.0, 5.0, 10.0]:
            for en in [0.05, 0.10, 0.20]:
                for fi in [0.5, 0.7, 0.9]:
                    for iv in [7, 14]:
                        m = (arr[:, 0] == et) & (arr[:, 1] == en) & (arr[:, 2] == fi) & (arr[:, 3] == iv)
                        sub = {k: v[m] for k, v in Pgrid.items()}
                        arm = dict(E_T_local=et, E_N_sys=en, f_inj=fi, interval=iv)
                        res = simulate_local_batch(sub, bp_grid, arm, f_local)
                        s = summarise(f"grid_{scen}_ET{et}_EN{en}_f{fi}_iv{iv}", res, bp_grid)
                        per_arm[f"E_T{et:g}_E_N{en:g}_f{fi:g}_iv{iv}d"] = s
                        total += int(m.sum())
                        mm90 = metrics(res, bp_grid, 90)
                        for j in np.where(m)[0]:
                            cells.append({"K": float(arr[j, 4]), "alt": float(arr[j, 5]),
                                        "E_T": et, "E_N": en, "f_inj": fi, "interval": iv,
                                        "closure_90d": bool(mm90["closure"][list(np.where(m)[0]).index(j)]),
                                        "tolerable_90d": bool(mm90["tolerable_closure"][list(np.where(m)[0]).index(j)]),
                                        "escape_90d": bool(mm90["L_take"][list(np.where(m)[0]).index(j)]),
                                        "toxic": bool(mm90["toxic"][list(np.where(m)[0]).index(j)])})
        grid_out[scen] = per_arm
        grid_cells[scen] = cells
    results["G1_grid"] = grid_out
    print(f"[G1 grid] per-scenario n={n_grid}, total so far={total}")

    # G1b：按 K 分层——直接从逐格数据汇总，不重复跑模拟
    results["G1_by_K"] = {}
    for scen, cells in grid_cells.items():
        results["G1_by_K"][scen] = {}
        for K in [0.05, 0.15, 0.30]:
            ck = [c for c in cells if c["K"] == K]
            results["G1_by_K"][scen][f"K{K}"] = {
                "n_cells": len(ck),
                "closure_90d": float(np.mean([c["closure_90d"] for c in ck])),
                "tolerable_closure_90d": float(np.mean([c["tolerable_90d"] for c in ck])),
                "escape_90d": float(np.mean([c["escape_90d"] for c in ck])),
                "N_toxic_frac": float(np.mean([c["toxic"] for c in ck]))}
            print(f"[G1b {scen} K={K}] tol90={np.mean([c['tolerable_90d'] for c in ck]):.3f} "
                  f"closure90={np.mean([c['closure_90d'] for c in ck]):.3f} "
                  f"toxic={np.mean([c['toxic'] for c in ck]):.3f}")

    # ---------- G2 画像随机抽样：局部臂 ----------
    results["G2_profiles_local"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=100)
        bp = profile_bp(pk)
        results["G2_profiles_local"][pk] = {}
        for arm_key, arm in LOCAL_ARMS.items():
            results["G2_profiles_local"][pk][arm_key] = {}
            for scen, f_local in LESION_SCENARIOS.items():
                res = simulate_local_batch(base_P, bp, arm, f_local)
                s = summarise(f"{pk}_{arm_key}_{scen}", res, bp)
                results["G2_profiles_local"][pk][arm_key][scen] = s
                total += s["n"]
                print(f"[{pk} {arm_key} {scen}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
                      f"toxic={s['N_toxic_frac']:.3f} met_share90={s.get('met_residual_share_mean_90d', -1):.3f} "
                      f"dist_share90={s.get('dist_residual_share_mean_90d', -1):.3f}")

    # ---------- G3 对照臂：全身三药 + v09 R=4 ----------
    results["G3_controls"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=100)
        bp = profile_bp(pk)
        results["G3_controls"][pk] = {}
        for ck, cd in CONTROL_ARMS.items():
            results["G3_controls"][pk][ck] = {}
            for sched in (2, 3):
                P = dict(base_P)
                P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
                P["E_T"] = np.full(len(base_P["K"]), cd["E_T"])
                P["E_N"] = np.full(len(base_P["K"]), cd["E_N"])
                res = simulate_v09_batch(P, bp)
                s = summarise(f"{pk}_{ck}_sched{sched}", res, bp)
                results["G3_controls"][pk][ck][f"sched{sched}"] = s
                total += s["n"]
                print(f"[control {pk} {ck} sched{sched}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
                      f"toxic={s['N_toxic_frac']:.3f}")

    # ---------- 敏感性：储库半衰期（L2_mid，A 与 C 画像，单发病灶） ----------
    results["sensitivity_depot_halflife"] = {}
    for pk in ["A", "C"]:
        base_P = build_profile_random(pk, n=100)
        bp = profile_bp(pk)
        arm = LOCAL_ARMS["L2_mid"]
        for hl, kd in [("1.5d", np.log(2) / 1.5), ("3d_base", K_DEP), ("6d", np.log(2) / 6.0)]:
            res = simulate_local_batch(base_P, bp, arm, 1.0, k_dep=kd)
            s = summarise(f"{pk}_L2_halflife{hl}", res, bp)
            results["sensitivity_depot_halflife"][f"{pk}_{hl}"] = s
            total += s["n"]
            print(f"[depot {pk} hl={hl}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"closure90={s['closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- 最佳可耐受闭环汇总 ----------
    best = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for scen in ["solitary", "metastatic"]:
            bb = None
            for arm_key in LOCAL_ARMS:
                tol = results["G2_profiles_local"][pk][arm_key][scen]["tolerable_closure_90d"]
                if bb is None or tol > bb["tolerable_closure_90d"]:
                    bb = {"arm": arm_key, "tolerable_closure_90d": tol,
                          "closure_90d": results["G2_profiles_local"][pk][arm_key][scen]["closure_90d"],
                          "escape_90d": results["G2_profiles_local"][pk][arm_key][scen]["escape_90d"],
                          "N_toxic_frac": results["G2_profiles_local"][pk][arm_key][scen]["N_toxic_frac"]}
            best[f"{pk}_{scen}"] = bb
    results["best_tolerable_closure_local"] = best

    results["total_simulations_v24"] = int(total)
    results["v09_R4_reference_5on2off_n200"] = {
        "note": "v09 报告值（n=200/臂，5给2停，R=4 档 D2）：A 50.5%, B 54.0%, C 45.0%, "
                "D 57.0%, E 42.0%, F 59.0%。本轮 G3 为同模型 n=100 重跑，用于同分母对照。",
        "A": 50.5, "B": 54.0, "C": 45.0, "D": 57.0, "E": 42.0, "F": 59.0}
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v24 =", total)
    return results


if __name__ == "__main__":
    main()
