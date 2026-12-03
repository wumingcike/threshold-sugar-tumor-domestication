"""
阈值糖代谢驯化疗法 — v06：阈值糖药 + 免疫检查点抑制剂（PD-1/PD-L1）
========================================================================
定位：本文件是“假说 + 计算建模”研究的第六个版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：糖药只刹车不杀瘤，残留肿瘤靠免疫清除；PD-1/PD-L1 抑制剂
能解除 T 细胞抑制，但活化 T 细胞也依赖糖酵解，糖药可能同时削弱 T 细胞
——本轮算这对冲突是协同还是互相抵消。

与 v4 的关系（口径，逐条注明）：
[V06-0] 基础 ODE 与 v1/v2/v3/v4 完全一致：H 高代谢克隆 / L 低代谢逃逸
  克隆 / N 正常增殖细胞；Hill 阈值抑制 + logistic 竞争 + H→L 突变；
  R_H=0.9/d, R_L=0.45/d, R_N=0.40/d, D=0.05, KCAP=K_N=1.0, dt=0.2 天,
  至 180 天。v4 三药（自噬 + FAO）效应数学形式逐字沿用。
[V06-1] 新增免疫模块（本轮唯一的新机制），方程见下文“免疫模块”一节。
  效应 T 细胞群 T，初值 T0=0.10（假设）。T 杀伤 H 和 L，杀伤速率与
  T 数量、T 活性 a_T 有关；a_T 同时受糖药抑制与 PD-L1 抑制。
[V06-2] 糖药对 T 细胞的抑制与对肿瘤的抑制分开设：T 细胞胞内糖浓度
  C_T 按独立摄取 u_T=0.7 演化（活化 T 细胞高糖酵解，定性文献见报告；
  数值为假设），阈值 K 与 Hill 陡度 n 与肿瘤共用（T 细胞阈值可能不同，
  本轮用系数 beta_T 折算：I_T = beta_T * Hill(C_T, K, n)，beta_T 为
  “糖药对 T 细胞的相对抑制系数”，扫 0.3/0.6/1.0 三档；beta_T=1.0
  表示 T 细胞与肿瘤同等敏感，是最坏情况）。
[V06-3] PD-L1 抑制：肿瘤通过 PD-L1 表达抑制 T，抑制因子
  1/(1 + pdl1_eff*(H+L))，pdl1=2.5（假设，未见公开数据）。
  检查点抑制剂（ICI）药效 E_ici（0/0.3/0.6/0.9）使
  pdl1_eff = pdl1*(1-E_ici)。ICI 暴露按恒定处理（抗体半衰期约
  2-3 周，3 周给药一次，近似为持续暴露；假设，与糖药 5给2停不同步）。
[V06-4] T 细胞动力学（假设参数，校准见报告 2.3 节）：
  dT/dt = r_T * a_T * T * (1-T) + rho*(H+L) - d_T*T，
  r_T=0.30/d, d_T=0.10/d, rho=0.015/d（肿瘤抗原招募）。
  a_T = (1-I_T) / (1 + pdl1_eff*(H+L))，为 T 细胞活性（0-1）。
  杀伤：dH -= k_kill * a_T * T * H；dL -= k_kill * a_T * T * L * 0.8
  （L 杀伤系数 0.8：低代谢克隆免疫原性略低，假设，未实测），
  k_kill=0.25/d（校准：ICI 单药在单点试点中 H 0.80→0.55，温和，
  不造神；见 pilot2.py）。
[V06-5] ICI 对正常细胞的附加毒性：N 生长率 ×(1 - 0.05*E_ici)
  （免疫相关不良反应 irAE 的占位符，假设，未实测；系数很小，
  只作方向性计入，不夸大）。
[V06-6] 对照口径（为与 v4 可比，特意保持）：闭环定义中的对照 Hc
  仍是 v1-v4 的无药、无免疫对照（Hc/Lc/Nc），不含 T 细胞——否则
  对照本身被免疫压低会人为收紧 H<0.3*Hc 的阈值。另设一条平行的
  “免疫对照”（T 存在、无药、无 ICI），只用于免疫毒性指标
  T90/Tc90，不参与闭环判定。
[V06-7] 采样框与 v4 不同，必须明说：本轮 K 不抽样，固定扫
  0.05/0.15/0.30 三格（等权重）；其余参数沿用 v4 画像抽样
  （n~U(2,8), u_L~U(0.1,0.6), u_N~U(0.05,0.6), alt~U(0,0.8),
  c_L~U(0.5,1.5), mu~logU(1e-5,1e-2)）。因此本轮数字不能直接
  与 v4 画像数字（K~logU(0.05,1.0)）逐点对比；跨轮可比的是
  本轮内部的 E_ici=0 对照臂（同网格、同免疫基线）与 v4 数字的
  并列呈现（报告中明确标注口径差异）。
[V06-8] 给药：糖药持续（2）与 5给2停（3）；ICI 恒定暴露。
  方案：sugar（糖药单药 + 免疫基线）与 triple（糖 + 自噬 + FAO，
  即 v4 三药 + 免疫基线），各叠加 E_ici 四档。另设 ICI 单药臂
  （无糖药，E_ici=0.9）作对照。

诚实性声明：全部免疫参数（pdl1, k_kill, r_T, d_T, rho, u_T,
beta_T, irAE 系数）均为假设值，未见公开的、可直接换算为本模型
的实测值；T 细胞阈值、PD-L1 表达量、杀伤率均无公开数据，按假设
处理。阴性结果必须如实报告，不许为好看挑参数角落。

作者：肿瘤代谢建模研究员；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数（与 v1-v4 一致） ----------------
R_H, R_L, R_N = 0.9, 0.45, 0.40
D_H = D_L = D_N = 0.05
KCAP = K_N = K_C = 1.0
K_ELIM_STD = np.log(2) / 0.5
TAU2 = 0.5 / np.log(2)
BETA_A, BETA_F = 0.15, 0.10
S0_STD = 1.0
T_END, DT = 180.0, 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]
SCHED_NAMES = {2: "continuous", 3: "5on2off"}

# ---------------- 免疫模块参数（V06-1..V06-5，全部假设） ----------------
R_T = 0.30      # T 增殖率 /d（假设）
D_T = 0.10      # T 死亡率 /d（假设）
RHO = 0.015     # 肿瘤抗原招募系数 /d（假设）
PDL1 = 2.5      # PD-L1 抑制强度（假设，未见公开数据）
K_KILL = 0.25   # T 杀伤系数 /d（校准，见 pilot2.py）
U_T = 0.7       # 活化 T 细胞相对糖摄取（定性文献：活化 T 上调糖酵解；数值为假设）
L_KILL_FACTOR = 0.8  # L 克隆杀伤系数（假设：低代谢克隆免疫原性略低）
BETA_IRAE = 0.05     # ICI 对 N 的附加毒性系数（irAE 占位符，假设）
T0 = 0.10       # T 初值（假设）

PROFILES = {
    "A": dict(label="A_老年体弱慢生长_低负荷", r_scale=0.25, H0=0.02, L0=0.001, N0=0.50,
              tox_f1=0.70, tox_f2=0.85, k_elim_factor=1.0, S0=1.0),
    "B": dict(label="B_术后微小残留病灶", r_scale=0.50, H0=0.005, L0=0.0005, N0=0.60,
              tox_f1=0.50, tox_f2=0.70, k_elim_factor=1.0, S0=1.0),
    "C": dict(label="C_转移性快生长_高负荷_需快速缩瘤", r_scale=1.00, H0=0.30, L0=0.010, N0=0.60,
              tox_f1=0.50, tox_f2=0.70, k_elim_factor=1.0, S0=1.0),
    "D": dict(label="D_肝肾功能不全_清除慢", r_scale=0.50, H0=0.08, L0=0.002, N0=0.50,
              tox_f1=0.65, tox_f2=0.80, k_elim_factor=0.5, S0=1.0),
    "E": dict(label="E_合并症多_只能耐受低毒方案", r_scale=0.50, H0=0.08, L0=0.002, N0=0.60,
              tox_f1=0.80, tox_f2=0.90, k_elim_factor=1.0, S0=1.0),
    "F": dict(label="F_年轻体健_要求长期控制", r_scale=0.75, H0=0.08, L0=0.002, N0=0.60,
              tox_f1=0.50, tox_f2=0.70, k_elim_factor=1.0, S0=1.0),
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


def simulate_v06_batch(P, bp, sugar_on=True):
    """向量化 Euler 积分（180 天）。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu,
       eff_auto, eff_fao, sched, eff_ici, beta_T。
    bp: 画像公共参数。返回快照与指标（含免疫对照 Tc）。"""
    m = len(P["K"])
    K, n = P["K"], P["n"]
    uL, uN = P["u_L"], P["u_N"]
    alt, cL, mu = P["alt"], P["c_L"], P["mu"]
    eff_a, eff_f = P["eff_auto"], P["eff_fao"]
    sched = P["sched"].astype(int)
    eff_ici = P["eff_ici"]
    beta_T = P["beta_T"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH, rL, rN = R_H * rs, R_L * rs, R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD) if sugar_on else 0.0
    H0, L0, N0 = bp.get("H0", 0.08), bp.get("L0", 0.002), bp.get("N0", 0.60)

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0); T = np.full(m, T0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m); CT = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m)
    S_cur = np.full(m, S0)
    # v4 对照（无药、无免疫）
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)
    # 免疫对照（T 存在、无药、无 ICI）：只用于 T90/Tc90
    Hci = np.full(m, H0); Lci = np.full(m, L0); Tc = np.full(m, T0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_T = np.zeros((nsnap, m))
    snap_Hc = np.zeros((nsnap, m)); snap_Tc = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N; snap_T[0] = T
    snap_Hc[0] = Hc; snap_Tc[0] = Tc
    N_trough = N.copy()
    act_sum_60_90 = np.zeros(m); act_n_60_90 = 0
    act_sum_150_180 = np.zeros(m); act_n_150_180 = 0
    ptr = 1
    pdl1_eff = PDL1 * (1.0 - eff_ici)

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        if sugar_on:
            S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        else:
            S_cur = np.zeros(m)
        E2a = E2a + (DT / TAU2) * (np.where(on & sugar_on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on & sugar_on, eff_f, 0.0) - E2f)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        CT += DT * (U_T * S_cur - K_C * CT)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        IT = beta_T * hill(CT, K, n)          # [V06-2] T 细胞糖抑制（独立系数）
        IT = np.minimum(IT, 1.0)
        aT = (1.0 - IT) / (1.0 + pdl1_eff * (H + L))   # [V06-4] T 活性
        alt_eff = alt * (1.0 - 0.7 * E2f)
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f - BETA_IRAE * eff_ici, 0.0)
        kill_H = K_KILL * aT * T
        kill_L = K_KILL * aT * T * L_KILL_FACTOR
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra) * H - mu * H - kill_H * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H - kill_L * L
        dN = rN * tox_factor * (1 - IN) * N * (1 - N / K_N) - D_N * N
        dT_ = R_T * aT * T * (1 - T) + RHO * (H + L) - D_T * T
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        T = np.maximum(T + DT * dT_, 0.0)
        # v4 对照
        dHc = rH * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = rL * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
        dNc = rN * Nc * (1 - Nc / K_N) - D_N * Nc
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        # 免疫对照
        aTc = 1.0 / (1.0 + PDL1 * (Hci + Lci))
        dHci = rH * Hci * (1 - (Hci + cL * Lci) / KCAP) - D_H * Hci - mu * Hci - K_KILL * aTc * Tc * Hci
        dLci = rL * Lci * (1 - (Lci + Hci) / KCAP) - D_L * Lci + mu * Hci - K_KILL * aTc * Tc * Lci * L_KILL_FACTOR
        dTc = R_T * aTc * Tc * (1 - Tc) + RHO * (Hci + Lci) - D_T * Tc
        Hci = np.maximum(Hci + DT * dHci, 0.0)
        Lci = np.maximum(Lci + DT * dLci, 0.0)
        Tc = np.maximum(Tc + DT * dTc, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        if 60.0 < t <= 90.0:
            act_sum_60_90 += aT; act_n_60_90 += 1
        if 150.0 < t <= 180.0:
            act_sum_150_180 += aT; act_n_150_180 += 1
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N; snap_T[ptr] = T
            snap_Hc[ptr] = Hc; snap_Tc[ptr] = Tc
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N, "T": snap_T,
            "Hc": snap_Hc, "Tc": snap_Tc, "N_trough": N_trough,
            "act_60_90": act_sum_60_90 / max(act_n_60_90, 1),
            "act_150_180": act_sum_150_180 / max(act_n_150_180, 1)}


def metrics_v06(res, bp, day):
    idx = SNAP_DAYS.index(day)
    H = res["H"][idx]; L = res["L"][idx]; Hc = res["Hc"][idx]
    T = res["T"][idx]; Tc = res["Tc"][idx]
    H_supp = (H < 0.15) & (H < 0.3 * np.maximum(Hc, 1e-9))
    L_take = (L >= 0.15) & (L > H)
    closure = H_supp & (~L_take)
    idx30 = SNAP_DAYS.index(30)
    N30 = res["N"][idx30]; Nc30 = None
    # N 对照 30 天值：用快照无法直接得 Nc，近似用 N0 稳态？不——用 res 中无 Nc 快照，
    # 故毒性第二条改用 N30 < f2 * N0 * (对照稳态比) 的等价近似是错误的。
    # 修正：simulate 中未存 Nc 快照；此处用 N_trough 与 N30/f1 口径的组合，
    # 并在 summarise 中注明。实际上下面用 Nc30 = N0*(1-D_N/rN) 近似对照稳态
    # 是不准确的，因此毒性判据改为与 v4 相同的两条，但第二条的分母用
    # “无药对照 N30”——该值需从 simulate 返回；为保持代码简单，本函数
    # 接受 res["Nc30"]（由调用方在 simulate 返回后补算的近似值见下）。
    Nc30 = res.get("Nc30", None)
    f1 = bp.get("tox_f1", 0.50); f2 = bp.get("tox_f2", 0.70)
    N0 = bp.get("N0", 0.60)
    if Nc30 is None:
        toxic = res["N_trough"] < f1 * N0
    else:
        toxic = (res["N_trough"] < f1 * N0) | (N30 < f2 * np.maximum(Nc30, 1e-9))
    return {"closure": closure, "H_supp": H_supp, "L_take": L_take,
            "toxic": toxic, "tolerable_closure": closure & (~toxic),
            "H": H, "L": L, "Hc": Hc, "T": T, "Tc": Tc,
            "T_ratio": T / np.maximum(Tc, 1e-9),
            "T_suppressed": T < 0.5 * np.maximum(Tc, 1e-9)}


def summarise(res, bp, day=90):
    mm = metrics_v06(res, bp, day)
    mm180 = metrics_v06(res, bp, 180)
    return {
        "n": int(len(mm["H"])),
        f"closure_{day}d": float(mm["closure"].mean()),
        f"escape_{day}d": float(mm["L_take"].mean()),
        f"H_suppressed_{day}d": float(mm["H_supp"].mean()),
        "N_toxic_frac": float(mm["toxic"].mean()),
        f"tolerable_closure_{day}d": float(mm["tolerable_closure"].mean()),
        f"closure_180d": float(mm180["closure"].mean()),
        f"tolerable_closure_180d": float(mm180["tolerable_closure"].mean()),
        f"H_mean_{day}d": float(mm["H"].mean()),
        f"L_mean_{day}d": float(mm["L"].mean()),
        f"T_mean_{day}d": float(mm["T"].mean()),
        f"Tc_mean_{day}d": float(mm["Tc"].mean()),
        f"T_ratio_mean_{day}d": float(mm["T_ratio"].mean()),
        f"T_suppressed_frac_{day}d": float(mm["T_suppressed"].mean()),
        "act_60_90_mean": float(res["act_60_90"].mean()),
        "act_150_180_mean": float(res["act_150_180"].mean()),
        f"T_mean_180d": float(mm180["T"].mean()),
        f"T_ratio_mean_180d": float(mm180["T_ratio"].mean()),
    }


def build_profile_base(profile_key, n_total, seed=20261207):
    """画像随机抽样（除 K 外），与 v4 同分布；K 由网格赋值。"""
    _off = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}[profile_key]
    r = np.random.default_rng(seed + _off)
    return {"n": r.uniform(2.0, 8.0, n_total),
            "u_L": r.uniform(0.10, 0.60, n_total),
            "u_N": r.uniform(0.05, 0.60, n_total),
            "alt": r.uniform(0.0, 0.80, n_total),
            "c_L": r.uniform(0.5, 1.5, n_total),
            "mu": np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n_total))}


def main():
    results = {"version": "v06", "total_simulations": 0}
    total = 0
    EICI = [0.0, 0.3, 0.6, 0.9]
    BETA_T = [0.3, 0.6, 1.0]
    KS = [0.05, 0.15, 0.30]
    SCHEDS = [2, 3]
    REGIMENS = {"sugar": (0.0, 0.0), "triple": (0.6, 0.6)}
    REPS = {"A": 20, "B": 20, "C": 20, "F": 20, "D": 12, "E": 12}

    results["grid"] = {}
    results["ici_only"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        prof = PROFILES[pk]
        bp = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
              "k_elim": K_ELIM_STD * prof["k_elim_factor"],
              "S0": prof["S0"], "r_scale": prof["r_scale"],
              "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}
        reps = REPS[pk]
        n_combo = len(EICI) * len(BETA_T) * len(KS)  # 36 per regimen/sched
        # ---- 主网格：按 (regimen, sched) 分批向量化 ----
        results["grid"][pk] = {}
        for regimen, (ea, ef) in REGIMENS.items():
            for sched in SCHEDS:
                n_total = n_combo * reps
                base = build_profile_base(pk, n_total)
                # 网格赋值：K/Eici/beta_T 按组合重复
                K_arr, E_arr, B_arr = [], [], []
                for e in EICI:
                    for b in BETA_T:
                        for k in KS:
                            K_arr += [k] * reps
                            E_arr += [e] * reps
                            B_arr += [b] * reps
                P = dict(base)
                P["K"] = np.array(K_arr); P["eff_ici"] = np.array(E_arr)
                P["beta_T"] = np.array(B_arr)
                P["eff_auto"] = np.full(n_total, ea)
                P["eff_fao"] = np.full(n_total, ef)
                P["sched"] = np.full(n_total, sched, dtype=int)
                res = simulate_v06_batch(P, bp, sugar_on=True)
                # Nc30：无药对照 N 在 30 天的值，用 v4 对照动力学解析近似
                # 对照 N 满足 dNc/dt = rN*Nc*(1-Nc)-D_N*Nc，初值 N0；
                # 为避免近似误差，毒性第二条改用快照对照：此处直接重算
                # 一条无药 N 轨迹（与 simulate 内 Nc 一致的 Euler，dt=0.2，30 天）。
                rN = R_N * prof["r_scale"]
                Nc30_val = prof["N0"]
                for _ in range(int(30 / DT)):
                    Nc30_val = max(Nc30_val + DT * (rN * Nc30_val * (1 - Nc30_val) - D_N * Nc30_val), 0.0)
                res["Nc30"] = np.full(n_total, Nc30_val)
                s_all = summarise(res, bp, day=90)
                total += n_total
                key = f"{regimen}_sched{sched}"
                results["grid"][pk][key] = {"overall": s_all, "by_combo": {}}
                # 按组合切片
                idx0 = 0
                for e in EICI:
                    for b in BETA_T:
                        for k in KS:
                            sl = slice(idx0, idx0 + reps)
                            # 快照数组 (nsnap, m) 按列切片，一维数组按行切片
                            sub = {}
                            for kk, vv in res.items():
                                if isinstance(vv, np.ndarray) and vv.ndim == 2:
                                    sub[kk] = vv[:, sl]
                                elif isinstance(vv, np.ndarray) and vv.ndim == 1:
                                    sub[kk] = vv[sl]
                                else:
                                    sub[kk] = vv
                            results["grid"][pk][key]["by_combo"][f"ici{e}_beta{b}_K{k}"] = summarise(sub, bp, day=90)
                            idx0 += reps
                print(f"[{pk} {key}] n={n_total} closure90={s_all['closure_90d']:.3f} "
                      f"tol90={s_all['tolerable_closure_90d']:.3f} escape={s_all['escape_90d']:.3f} "
                      f"toxic={s_all['N_toxic_frac']:.3f} Tratio={s_all['T_ratio_mean_90d']:.2f} "
                      f"Tsupp={s_all['T_suppressed_frac_90d']:.3f}")
        # ---- ICI 单药臂（无糖药） ----
        n_ici = 200
        base = build_profile_base(pk, n_ici)
        P = dict(base)
        P["K"] = np.full(n_ici, 0.15)
        P["eff_ici"] = np.full(n_ici, 0.9)
        P["beta_T"] = np.full(n_ici, 0.6)
        P["eff_auto"] = np.zeros(n_ici); P["eff_fao"] = np.zeros(n_ici)
        P["sched"] = np.full(n_ici, 2, dtype=int)
        res = simulate_v06_batch(P, bp, sugar_on=False)
        rN = R_N * prof["r_scale"]
        Nc30_val = prof["N0"]
        for _ in range(int(30 / DT)):
            Nc30_val = max(Nc30_val + DT * (rN * Nc30_val * (1 - Nc30_val) - D_N * Nc30_val), 0.0)
        res["Nc30"] = np.full(n_ici, Nc30_val)
        s_ici = summarise(res, bp, day=90)
        results["ici_only"][pk] = s_ici
        total += n_ici
        print(f"[{pk} ICI-only] n={n_ici} closure90={s_ici['closure_90d']:.3f} "
              f"Hmean={s_ici['H_mean_90d']:.3f} Tmean={s_ici['T_mean_90d']:.3f} "
              f"Tratio={s_ici['T_ratio_mean_90d']:.2f}")

    results["total_simulations"] = int(total)
    results["design"] = {
        "E_ici": EICI, "beta_T": BETA_T, "K": KS, "scheds": SCHEDS,
        "regimens": REGIMENS, "reps": REPS,
        "immune_params": {"R_T": R_T, "D_T": D_T, "RHO": RHO, "PDL1": PDL1,
                          "K_KILL": K_KILL, "U_T": U_T, "L_KILL_FACTOR": L_KILL_FACTOR,
                          "BETA_IRAE": BETA_IRAE, "T0": T0},
        "v4_reference_tolerable_closure_triple_cont": {"A": 0.254, "B": 0.244, "C": 0.122, "D": 0.136, "E": 0.122, "F": 0.150},
        "v4_reference_tolerable_closure_triple_5on2off": {"A": 0.316, "F": 0.174},
        "caveat": "v4 numbers use K~logU(0.05,1.0); v06 uses fixed K grid 0.05/0.15/0.30 equally weighted and adds baseline immune killing. Not directly comparable point-for-point; v06 internal E_ici=0 arm is the matched control.",
    }
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v06 =", total)
    return results


if __name__ == "__main__":
    main()
