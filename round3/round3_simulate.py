"""
阈值糖代谢驯化疗法 — 第三轮研究：换算法、换药物、换理论
================================================================
在 v1（simulate.py，3406 次）与 v2（simulate_dual.py，2190 次）基础上的
第三轮。全部真跑代码，不是口头结论。

诚实性声明（必读）：
- 理论模型验证，不是临床证据，更不是疗效证实。
- 所有参数均为假设值或文献量级估计；新引入的机制参数（FAO/OXPHOS/
  自噬抑制的效应系数、空间灌注因子、PK/PD 的 Km 与血脑屏障系数）
  均为假设，未实测；文献值注明来源，查不到的写“未见公开数据”。
- 不编造实验数据；结论只能回答“在该模型假设下，某方向是否比
  v1/v2 有实质改善”，不能外推为人体疗效。

与 v1/v2 的继承关系：
- 基础参数与终点定义与 v1 完全一致（R_H=0.9/d，R_L=0.45/d，
  R_N=0.40/d，D=0.05/d，KCAP=1.0，H0=0.08，L0=0.002，N0=0.60，
  胞内清除 k_c=1.0/d，血浆半衰期 0.5 天；终点：90 天 H<0.15 且
  <0.3x对照、L<0.15 为闭环；L>=0.15 且 L>H 为接管；N 毒性为
  30 天内谷值<0.5xN0 或 N(30d)<0.7x对照）。
- v2 的双药框架（alt_eff = alt*(1-eff2)，第二药暴露一阶趋近，
  beta_N=0.15）作为本轮“谷氨酰胺酶抑制”对照机制原样复用。

本轮新增（改动编号 R3-*）：
[R3-S1] 空间异质性：肿瘤分边缘（富糖，S=S_plasma）与核心
        （灌注受限，S=g*S_plasma，g=0.1~0.4；核心生长慢 0.6 倍；
        边缘<->核心迁移 m=0.02/d）。
[R3-S2] 随机模型：tau-leaping 离散种群（H、L 为整数细胞数），
        小残留病灶的漂变与随机突变；与 ODE 均值预测对照。
[R3-S3] PK/PD：血糖稳态 G=5 mM，修饰糖与天然葡萄糖竞争 GLUT
        （竞争性 Michaelis-Menten），肾清除，血脑屏障分配系数。
        回答：血浆浓度要在安全范围内达到阈值，需要多少剂量。
[R3-D1] 第二药机制四种：0=谷氨酰胺酶抑制（v2 对照），1=FAO 抑制，
        2=OXPHOS 抑制，3=自噬抑制。各机制的效应数学形式不同，
        见 simulate_mech_batch 注释。
[R3-D2] 阈值糖变体：Hill 陡度 n=1~16 与阈值 K=0.05~0.5 细扫，
        找分子设计窗口。
[R3-T1] 适应性给药（Gatenby 式）：每 3 天按肿瘤负荷调剂量。
[R3-T2] 演化导向：第一阶段低剂量糖药把肿瘤导向低糖表型，
        第二阶段换第二药收尾；与同步双药对照。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

BASE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.path.join(BASE, "")
FIGDIR = os.path.join(BASE, "round3_figures")
os.makedirs(FIGDIR, exist_ok=True)

rng = np.random.default_rng(20261205)

# ---------------- 与 v1/v2 一致的基础参数 ----------------
R_H = 0.9; R_L = 0.45; R_N = 0.40
D_H = 0.05; D_L = 0.05; D_N = 0.05
KCAP = 1.0; K_N = 1.0; K_C = 1.0
K_ELIM = np.log(2) / 0.5
S0 = 1.0
H0, L0, N0 = 0.08, 0.002, 0.60
BETA_N = 0.15
TAU2 = 0.5 / np.log(2)

T_END = 120.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]


def hill(C, K, n):
    Cn = np.power(np.maximum(C, 0.0), n)
    Kn = np.power(K, n)
    return Cn / (Kn + Cn)


def endpoints_from_snaps(H90, L90, Hc90, N_trough, N30, Nc30, N0v=N0):
    """共享终点定义（与 v1 一致）。输入为 day-90 快照数组。"""
    H_supp = (H90 < 0.15) & (H90 < 0.3 * np.maximum(Hc90, 1e-9))
    L_take = (L90 >= 0.15) & (L90 > H90)
    closure = H_supp & (~L_take)
    toxic = (N_trough < 0.5 * N0v) | (N30 < 0.7 * np.maximum(Nc30, 1e-9))
    return {"H_supp": H_supp, "L_take": L_take, "closure": closure,
            "toxic": toxic, "H90": H90, "L90": L90}


def summarise(name, res, P):
    """res 须含 H/L/N/Hc/Nc 快照（SNAP_DAYS 维）与 N_trough。"""
    out = {"scan": name, "n": int(len(P["K"])) if "K" in P else int(len(res["H"][0]))}
    for lab, idx in [("30d", 3), ("60d", 4), ("90d", 5)]:
        ep = endpoints_from_snaps(res["H"][idx], res["L"][idx], res["Hc"][idx],
                                  res["N_trough"], res["N"][3], res["Nc"][3])
        out[f"closure_{lab}"] = float(ep["closure"].mean())
        out[f"escape_{lab}"] = float(ep["L_take"].mean())
        out[f"H_suppressed_{lab}"] = float(ep["H_supp"].mean())
        out[f"H_mean_{lab}"] = float(res["H"][idx].mean())
        out[f"L_mean_{lab}"] = float(res["L"][idx].mean())
    ep90 = endpoints_from_snaps(res["H"][5], res["L"][5], res["Hc"][5],
                                res["N_trough"], res["N"][3], res["Nc"][3])
    out["N_toxic_frac"] = float(ep90["toxic"].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    return out


# =====================================================================
# [R3-S1] 空间异质性：边缘 vs 核心
# =====================================================================
def simulate_spatial_batch(P):
    """P 键：K, n, u_L, u_N, alt, c_L, mu, T_dose, g_core（核心灌注因子）,
    mig（迁移率/d）, r_core_scale（核心生长缩放）。
    边缘 Kcap_e=0.6，核心 Kcap_c=0.4（合计 1.0，与 v1 可比）。
    返回总 H/L/N 快照 + 核心 H 快照（用于庇护所分析）。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    Tdose = P["T_dose"]; g = P["g_core"]; mig = P["mig"]
    rcs = P["r_core_scale"]

    # 初始：肿瘤 60% 在边缘、40% 在核心（按体积比）
    He = np.full(m, H0 * 0.6); Hc_ = np.full(m, H0 * 0.4)
    Le = np.full(m, L0 * 0.6); Lc_ = np.full(m, L0 * 0.4)
    N = np.full(m, N0)
    CHe = np.zeros(m); CHc = np.zeros(m); CLe = np.zeros(m); CLc = np.zeros(m); CN = np.zeros(m)
    # 对照（无药）
    He0 = He.copy(); Hc0 = Hc_.copy(); Le0 = Le.copy(); Lc0 = Lc_.copy(); N0c = N.copy()

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_Hcore = np.zeros((nsnap, m)); snap_Hedge = np.zeros((nsnap, m))
    snap_Lcore = np.zeros((nsnap, m))
    snap_H[0] = He + Hc_; snap_L[0] = Le + Lc_; snap_N[0] = N
    snap_Hc[0] = He0 + Hc0; snap_Lc[0] = Le0 + Lc0; snap_Nc[0] = N0c
    snap_Hcore[0] = Hc_; snap_Hedge[0] = He; snap_Lcore[0] = Lc_
    N_trough = N.copy()
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        S = np.where(t < Tdose, S0, S0 * np.exp(-K_ELIM * np.maximum(t - Tdose, 0.0)))
        Sc = g * S  # 核心血浆浓度
        CHe += DT * (1.0 * S - K_C * CHe)
        CHc += DT * (1.0 * Sc - K_C * CHc)
        CLe += DT * (uL * S - K_C * CLe)
        CLc += DT * (uL * Sc - K_C * CLc)
        CN += DT * (uN * S - K_C * CN)
        IHe = hill(CHe, K, n); IHc = hill(CHc, K, n)
        ILe = hill(CLe, K, n); ILc = hill(CLc, K, n); IN = hill(CN, K, n)
        # 边缘
        dHe = R_H * (1 - IHe) * He * (1 - (He + cL * Le) / 0.6) - D_H * He - mu * He
        dLe = R_L * (alt + (1 - alt) * (1 - ILe)) * Le * (1 - (Le + He) / 0.6) - D_L * Le + mu * He
        # 核心（生长慢）
        dHc = R_H * rcs * (1 - IHc) * Hc_ * (1 - (Hc_ + cL * Lc_) / 0.4) - D_H * Hc_ - mu * Hc_
        dLc = R_L * rcs * (alt + (1 - alt) * (1 - ILc)) * Lc_ * (1 - (Lc_ + Hc_) / 0.4) - D_L * Lc_ + mu * Hc_
        # 迁移（按浓度梯度净流向低密度侧，用简单交换项）
        mHe = mig * (Hc_ - He); mHc = -mHe
        mLe = mig * (Lc_ - Le); mLc = -mLe
        He = np.maximum(He + DT * (dHe + mHe), 0.0)
        Hc_ = np.maximum(Hc_ + DT * (dHc + mHc), 0.0)
        Le = np.maximum(Le + DT * (dLe + mLe), 0.0)
        Lc_ = np.maximum(Lc_ + DT * (dLc + mLc), 0.0)
        dN = R_N * (1 - IN) * N * (1 - N / K_N) - D_N * N
        N = np.maximum(N + DT * dN, 0.0)
        # 对照
        dHe0 = R_H * He0 * (1 - (He0 + cL * Le0) / 0.6) - D_H * He0 - mu * He0
        dLe0 = R_L * Le0 * (1 - (Le0 + He0) / 0.6) - D_L * Le0 + mu * He0
        dHc0 = R_H * rcs * Hc0 * (1 - (Hc0 + cL * Lc0) / 0.4) - D_H * Hc0 - mu * Hc0
        dLc0 = R_L * rcs * Lc0 * (1 - (Lc0 + Hc0) / 0.4) - D_L * Lc0 + mu * Hc0
        mHe0 = mig * (Hc0 - He0); mLe0 = mig * (Lc0 - Le0)
        He0 = np.maximum(He0 + DT * (dHe0 + mHe0), 0.0)
        Hc0 = np.maximum(Hc0 + DT * (dHc0 - mHe0), 0.0)
        Le0 = np.maximum(Le0 + DT * (dLe0 + mLe0), 0.0)
        Lc0 = np.maximum(Lc0 + DT * (dLc0 - mLe0), 0.0)
        dN0 = R_N * N0c * (1 - N0c / K_N) - D_N * N0c
        N0c = np.maximum(N0c + DT * dN0, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = He + Hc_; snap_L[ptr] = Le + Lc_; snap_N[ptr] = N
            snap_Hc[ptr] = He0 + Hc0; snap_Lc[ptr] = Le0 + Lc0; snap_Nc[ptr] = N0c
            snap_Hcore[ptr] = Hc_; snap_Hedge[ptr] = He; snap_Lcore[ptr] = Lc_
            ptr += 1
    return {"H": snap_H, "L": snap_L, "N": snap_N, "Hc": snap_Hc,
            "L_c": snap_Lc, "Nc": snap_Nc, "N_trough": N_trough,
            "Hcore": snap_Hcore, "Hedge": snap_Hedge, "Lcore": snap_Lcore}


# =====================================================================
# [R3-S2] 随机模型：tau-leaping 离散种群
# =====================================================================
def simulate_stochastic(P, n_rep=100, dt=0.5, T=120.0, seed=20261205):
    """小残留病灶的随机漂变。P 为单参数 dict（标量）。
    尺度：1.0 归一化单位 = 1000 个细胞；初值 H=80 细胞，L=2 细胞。
    每步 tau-leap：出生/死亡/突变均为 Poisson 抽样（按 replicate 向量化）。
    返回：各 replicate 在 day 30/60/90 的 H、L（细胞数/1000）与事件计数。"""
    local_rng = np.random.default_rng(seed)
    K = P["K"]; n = P["n"]; uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; mu = P["mu"]; Tdose = P["T_dose"]
    rH = R_H; rL = R_L
    nstep = int(T / dt)
    H = np.full(n_rep, 80.0)   # 细胞数
    L = np.full(n_rep, 2.0)
    CH = np.zeros(n_rep); CL = np.zeros(n_rep)
    Kcells = 1000.0
    snap_days = [30, 60, 90]
    snap_idx = [int(d / dt) for d in snap_days]
    snaps_H = {d: None for d in snap_days}
    snaps_L = {d: None for d in snap_days}
    ext_H = np.zeros(n_rep, dtype=bool)   # H 灭绝指示
    for step in range(1, nstep + 1):
        t = step * dt
        S = S0 if t < Tdose else S0 * np.exp(-K_ELIM * max(t - Tdose, 0.0))
        CH += dt * (1.0 * S - K_C * CH)
        CL += dt * (uL * S - K_C * CL)
        IH = hill(CH, K, n); IL = hill(CL, K, n)
        crowd = (H + L) / Kcells
        crowd = np.minimum(crowd, 0.999)
        bH_rate = rH * (1 - IH) * (1 - crowd)
        bL_rate = rL * (alt + (1 - alt) * (1 - IL)) * (1 - crowd)
        # Poisson tau-leap（均值限幅防爆）
        bH = local_rng.poisson(np.clip(bH_rate * H * dt, 0, 1e6))
        dH = local_rng.poisson(np.clip((D_H + mu) * H * dt, 0, 1e6))
        mut = local_rng.poisson(np.clip(mu * H * dt, 0, 1e6))
        mut = np.minimum(mut, np.maximum(H + bH - dH, 0))
        bL = local_rng.poisson(np.clip(bL_rate * L * dt, 0, 1e6))
        dL = local_rng.poisson(np.clip(D_L * L * dt, 0, 1e6))
        H = np.maximum(H + bH - dH, 0.0)
        L = np.maximum(L + bL - dL + mut, 0.0)
        if step in snap_idx:
            d = snap_days[snap_idx.index(step)]
            snaps_H[d] = H / Kcells
            snaps_L[d] = L / Kcells
    ext_H = (snaps_H[90] <= 0.001)
    return {"H90": snaps_H[90], "L90": snaps_L[90],
            "H30": snaps_H[30], "L30": snaps_L[30],
            "H60": snaps_H[60], "L60": snaps_L[60],
            "extinct_H_frac": float(ext_H.mean()),
            "n_rep": n_rep}


def stochastic_closure_frac(res, Hc90):
    """随机 replicate 的闭环/逃逸率（对照 Hc90 为 ODE 对照值，标量）。"""
    H90 = res["H90"]; L90 = res["L90"]
    H_supp = (H90 < 0.15) & (H90 < 0.3 * max(Hc90, 1e-9))
    L_take = (L90 >= 0.15) & (L90 > H90)
    closure = H_supp & (~L_take)
    return {"closure_90d": float(closure.mean()),
            "escape_90d": float(L_take.mean()),
            "H_supp_90d": float(H_supp.mean()),
            "H_mean_90d": float(H90.mean()),
            "L_mean_90d": float(L90.mean()),
            "H_extinct_frac": float(res["extinct_H_frac"])}

# =====================================================================
# [R3-S3] PK/PD：血糖稳态 + GLUT 竞争 + 肾清除 + 血脑屏障
# =====================================================================
def pkpd_required_S(K_norm, Km_S=5.0, Km_G=5.0, G=5.0, p_bbb=1.0,
                    C_ref_mM=2.0, Vmax_cal=1.0):
    """稳态解析计算：胞内浓度达到阈值所需的血浆修饰糖浓度。
    模型：GLUT 竞争性转运，flux = Vmax * S / (Km_S*(1+G/Km_G) + S)；
    胞内稳态 C_ss = flux / k_c。标定：Vmax 选为当 S=5 mM、G=5 mM 时，
    C_ss（归一化）= 1.0，即与 v1 的 S0=1 -> C_ss=1 对应；C_ref_mM=2.0 mM
    是归一化单位对应的胞内浓度量级（假设，见报告讨论）。
    K_norm 为归一化阈值；阈值对应的胞内浓度（mM）= K_norm * C_ref_mM。
    返回：血浆所需 S（mM，肿瘤侧）、脑侧所需 S（mM）、是否超过
    安全上限（S>5 mM 视为血糖负荷翻倍，不安全；S>10 mM 视为高风险）。
    若阈值高于无竞争时的最大可达浓度，返回 inf。"""
    K_mM = K_norm * C_ref_mM
    # flux 需达到 K_mM * k_c；k_c=1/d，故 flux_target = K_mM（mM/d 单位）
    # flux = Vmax * S/(Km_eff + S)，其中 Km_eff = Km_S*(1+G/Km_G)
    Km_eff = Km_S * (1.0 + G / Km_G)
    # 标定 Vmax：S=5, G=5 时 C_ss_norm=1 -> flux=1*C_ref_mM=2 mM/d
    # flux_cal = Vmax*5/(Km_eff+5) = 2 -> Vmax = 2*(Km_eff+5)/5
    Vmax = Vmax_cal * C_ref_mM * (Km_eff + 5.0) / 5.0
    flux_target = K_mM * K_C
    if flux_target >= Vmax:
        return {"S_req_mM": float("inf"), "S_req_brain_mM": float("inf"),
                "Vmax_mM_per_d": float(Vmax), "Km_eff_mM": float(Km_eff),
                "reachable": False}
    S_req = Km_eff * flux_target / (Vmax - flux_target)
    S_req_brain = S_req / max(p_bbb, 1e-6)
    return {"S_req_mM": float(S_req), "S_req_brain_mM": float(S_req_brain),
            "Vmax_mM_per_d": float(Vmax), "Km_eff_mM": float(Km_eff),
            "reachable": True}


def pkpd_dynamic_check(K_norm, S_plasma_mM, Km_S=5.0, Km_G=5.0, G=5.0,
                       T_dose=120.0, T=30.0, dt=0.2):
    """动态验证：给定恒定血浆浓度，胞内浓度能否在给药期内达到阈值。
    与 v1 的胞内动力学一致，但摄取项改为竞争性 Michaelis-Menten 通量
    （归一化到 v1 尺度：flux_norm = S/(Km_eff_norm + S)，其中
    Km_eff_norm 由 Km_S、G 换算，标定使 S=5 mM 时 flux_norm=1）。"""
    Km_eff = Km_S * (1.0 + G / Km_G)
    # 标定：S=5 mM 时 flux_norm = 1
    Vmax_norm = (Km_eff + 5.0) / 5.0
    nstep = int(T / dt)
    C = 0.0
    t_to_K = None
    for step in range(nstep + 1):
        t = step * dt
        S = S_plasma_mM if t < T_dose else S_plasma_mM * np.exp(-K_ELIM * max(t - T_dose, 0.0))
        flux = Vmax_norm * S / (Km_eff + S) if S > 0 else 0.0
        if t_to_K is None and C >= K_norm:
            t_to_K = t
        if step == nstep:
            break
        C += dt * (flux - K_C * C)
    return {"C_final": float(C), "reached_K": bool(C >= K_norm),
            "t_to_K_days": (None if t_to_K is None else float(t_to_K))}


# =====================================================================
# [R3-D1] 第二药机制四种 + [R3-D2] 阈值糖变体
# =====================================================================
# 机制编码：0=谷氨酰胺酶抑制 GLS（v2 对照），1=FAO 抑制，2=OXPHOS 抑制，
#           3=自噬抑制。
# 各机制的效应（eff 为第二药效 0~0.9，暴露 E2 一阶趋近，tau2 同 v2）：
#  0 GLS:      alt_eff = alt*(1-E2)；其余不变。
#  1 FAO:      alt_eff = alt*(1-0.7*E2)；且 L 在糖压下额外死亡
#              dL += 0.10*E2，H 额外死亡 dH += 0.03*E2（FAO 是备用
#              供能，抑制后低糖环境下的细胞更易死亡；系数为假设）。
#  2 OXPHOS:   rH *= (1-0.4*E2)，rL *= (1-0.4*E2)（能量上限）；
#              糖酵解代偿：uH *= (1+0.5*E2)，uL *= (1+0.5*E2)
#              （被迫更依赖糖酵解 -> 吃进更多阈值糖，与糖药协同；
#              净效应正负不定，正是本轮要检验的）。
#  3 自噬抑制：被抑制的细胞额外死亡 dH += 0.30*E2*I_H，
#              dL += 0.30*E2*I_L（把“只刹车不杀”变成“刹住就杀”，
#              只杀已被糖药抑制的细胞；系数为假设）。
MECH_NAMES = {0: "GLS", 1: "FAO", 2: "OXPHOS", 3: "Autophagy"}


def sched_on(t, code):
    """给药方式编码：0=7天，1=14天，2=持续，3=5给2停，4=7给7停。"""
    t = np.asarray(t, dtype=float)
    code = np.asarray(code)
    on = np.zeros(np.broadcast(t, code).shape, dtype=bool)
    on = np.where(code == 2, True, on)
    on = np.where(code == 0, t < 7.0, on)
    on = np.where(code == 1, t < 14.0, on)
    day = np.floor(t)
    on = np.where(code == 3, (day % 7) < 5, on)
    on = np.where(code == 4, (day % 14) < 7, on)
    return on


def simulate_mech_batch(P):
    """P 键：K, n, u_L, u_N, alt, c_L, mu, eff2, sched, mech, beta_N,
    r_scale。返回与 v1 相同的快照结构。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL0 = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff2 = P["eff2"]; sched = P["sched"].astype(int)
    mech = P["mech"].astype(int)
    beta_N = P.get("beta_N", np.full(m, BETA_N))
    r_scale = P.get("r_scale", np.ones(m))
    rH0 = R_H * r_scale; rL0 = R_L * r_scale; rN = R_N * r_scale

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2 = np.zeros(m)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)
    S_cur = np.full(m, S0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    N_trough = N.copy()
    ptr = 1
    # 第二药暴露目标：与糖药同给药方式（同步给药）；间歇时 E2 也随开关升降
    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        S_tgt = np.where(on, S0, 0.0)
        # 血浆糖：给药日 S=S0，停药日指数衰减（用 S_cur 追踪）
        S_cur = np.where(on, S0, S_cur * np.exp(-K_ELIM * DT))
        E2_tgt = np.where(on, eff2, 0.0)
        E2 = E2 + (DT / TAU2) * (E2_tgt - E2)
        # 机制相关的有效参数（逐例）
        is_gls = (mech == 0); is_fao = (mech == 1)
        is_ox = (mech == 2); is_aut = (mech == 3)
        alt_eff = np.where(is_gls, alt * (1 - E2),
                  np.where(is_fao, alt * (1 - 0.7 * E2), alt))
        uH_eff = np.where(is_ox, 1.0 * (1 + 0.5 * E2), 1.0)
        uL_eff = np.where(is_ox, uL0 * (1 + 0.5 * E2), uL0)
        rH = np.where(is_ox, rH0 * (1 - 0.4 * E2), rH0)
        rL = np.where(is_ox, rL0 * (1 - 0.4 * E2), rL0)
        dH_extra = np.where(is_fao, 0.03 * E2, 0.0)
        dL_extra = np.where(is_fao, 0.10 * E2, 0.0)
        CH += DT * (uH_eff * S_cur - K_C * CH)
        CL += DT * (uL_eff * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        dH_aut = np.where(is_aut, 0.30 * E2 * IH, 0.0)
        dL_aut = np.where(is_aut, 0.30 * E2 * IL, 0.0)
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra + dH_aut) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra + dL_aut) * L + mu * H
        dN = rN * (1 - beta_N * E2) * (1 - IN) * N * (1 - N / K_N) - D_N * N
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        dHc = rH0 * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = rL0 * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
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
    return {"H": snap_H, "L": snap_L, "N": snap_N, "Hc": snap_Hc,
            "L_c": snap_Lc, "Nc": snap_Nc, "N_trough": N_trough}

# =====================================================================
# [R3-T1] 适应性给药（Gatenby 式）与 [R3-T2] 演化导向
# =====================================================================
def simulate_adaptive_batch(P, control_every_days=3.0):
    """适应性给药：每 control_every_days 天评估肿瘤负荷 B=H+L：
    B>0.40 -> 满剂量 S0=1.0；0.15<B<=0.40 -> 半剂量 0.5；B<=0.15 -> 停药。
    第二药（GLS 机制，eff2 给定）与糖药同步调剂量（E2 目标亦按档位缩放）。
    与固定持续给药对照：同一批参数下另算固定组（在 main 中用
    simulate_mech_batch 的 sched=2 对照）。
    返回快照 + 累计药物暴露（sum S0_level*dt）与调档次数。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff2 = P["eff2"]
    beta_N = P.get("beta_N", np.full(m, BETA_N))

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2 = np.zeros(m)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)
    level = np.ones(m)  # 当前剂量档位 1.0/0.5/0.0
    S_cur = np.full(m, S0)
    exposure = np.zeros(m)
    n_switch = np.zeros(m)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    N_trough = N.copy()
    ptr = 1
    ctrl_steps = int(control_every_days / DT)

    for step in range(1, NSTEP + 1):
        t = step * DT
        if step % ctrl_steps == 0:
            B = H + L
            new_level = np.where(B > 0.40, 1.0, np.where(B > 0.15, 0.5, 0.0))
            n_switch += (new_level != level)
            level = new_level
        # 血浆糖：按档位给药；停药档位时指数衰减
        S_tgt = level * S0
        S_cur = np.where(level > 0, S_tgt, S_cur * np.exp(-K_ELIM * DT))
        exposure += level * DT
        E2_tgt = level * eff2
        E2 = E2 + (DT / TAU2) * (E2_tgt - E2)
        alt_eff = alt * (1 - E2)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        dH = R_H * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - D_H * H - mu * H
        dL = R_L * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - D_L * L + mu * H
        dN = R_N * (1 - beta_N * E2) * (1 - IN) * N * (1 - N / K_N) - D_N * N
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        dHc = R_H * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = R_L * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
        dNc = R_N * Nc * (1 - Nc / K_N) - D_N * Nc
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            ptr += 1
    return {"H": snap_H, "L": snap_L, "N": snap_N, "Hc": snap_Hc,
            "L_c": snap_Lc, "Nc": snap_Nc, "N_trough": N_trough,
            "exposure": exposure, "n_switch": n_switch}


def simulate_steering_batch(P):
    """演化导向两阶段：
    阶段 1（0~30 天）：低剂量糖药 S0=0.3，无第二药（把肿瘤导向低糖表型，
    即主动富集 L）；
    阶段 2（30~120 天）：满剂量糖药 S0=1.0 + 第二药（机制由 mech 给定，
    eff2 给定），收尾打 L。
    与同步双药（从第 0 天起满剂量 + 第二药）对照：对照在 main 中用
    simulate_mech_batch（sched=2）同一批参数计算。
    返回快照。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL0 = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff2 = P["eff2"]; mech = P["mech"].astype(int)
    beta_N = P.get("beta_N", np.full(m, BETA_N))
    phase1_end = 30.0
    phase1_S = 0.3

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2 = np.zeros(m)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)
    S_cur = np.full(m, phase1_S)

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
        phase2 = t >= phase1_end
        S_tgt = np.where(phase2, S0, phase1_S)
        # 阶段切换时血浆浓度平滑过渡：阶段 1 恒定低剂量；阶段 2 恒定满剂量
        S_cur = S_tgt
        E2_tgt = np.where(phase2, eff2, 0.0)
        E2 = E2 + (DT / TAU2) * (E2_tgt - E2)
        is_gls = (mech == 0); is_fao = (mech == 1)
        is_ox = (mech == 2); is_aut = (mech == 3)
        alt_eff = np.where(is_gls, alt * (1 - E2),
                  np.where(is_fao, alt * (1 - 0.7 * E2), alt))
        uH_eff = np.where(is_ox, 1.0 * (1 + 0.5 * E2), 1.0)
        uL_eff = np.where(is_ox, uL0 * (1 + 0.5 * E2), uL0)
        rH = np.where(is_ox, R_H * (1 - 0.4 * E2), R_H)
        rL = np.where(is_ox, R_L * (1 - 0.4 * E2), R_L)
        dH_extra = np.where(is_fao, 0.03 * E2, 0.0)
        dL_extra = np.where(is_fao, 0.10 * E2, 0.0)
        CH += DT * (uH_eff * S_cur - K_C * CH)
        CL += DT * (uL_eff * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        dH_aut = np.where(is_aut, 0.30 * E2 * IH, 0.0)
        dL_aut = np.where(is_aut, 0.30 * E2 * IL, 0.0)
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra + dH_aut) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra + dL_aut) * L + mu * H
        dN = R_N * (1 - beta_N * E2) * (1 - IN) * N * (1 - N / K_N) - D_N * N
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        dHc = R_H * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = R_L * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
        dNc = R_N * Nc * (1 - Nc / K_N) - D_N * Nc
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            ptr += 1
    return {"H": snap_H, "L": snap_L, "N": snap_N, "Hc": snap_Hc,
            "L_c": snap_Lc, "Nc": snap_Nc, "N_trough": N_trough}

# =====================================================================
# 扫描与主流程
# =====================================================================
def build_spatial_P():
    gs = np.array([0.1, 0.2, 0.4])
    Ks = np.array([0.1, 0.3, 1.0])
    ns = np.array([2.0, 4.0])
    alts = np.array([0.1, 0.3, 0.6])
    doses = np.array([7.0, 120.0])
    uLs = np.array([0.2, 0.4])
    rows = []
    for g in gs:
        for K in Ks:
            for n in ns:
                for a in alts:
                    for d in doses:
                        for uL in uLs:
                            rows.append((g, K, n, a, d, uL))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 1], "n": arr[:, 2], "u_L": arr[:, 5],
         "u_N": np.full(len(arr), 0.20), "alt": arr[:, 3],
         "c_L": np.full(len(arr), 1.0), "mu": np.full(len(arr), 1e-3),
         "T_dose": arr[:, 4], "g_core": arr[:, 0],
         "mig": np.full(len(arr), 0.02), "r_core_scale": np.full(len(arr), 0.6)}
    return P


def build_mech_grid():
    mechs = np.array([0, 1, 2, 3])
    effs = np.array([0.0, 0.3, 0.6, 0.9])
    Ks = np.array([0.1, 0.3, 1.0])
    alts = np.array([0.1, 0.3, 0.6])
    rows = []
    for me in mechs:
        for e in effs:
            for K in Ks:
                for a in alts:
                    rows.append((me, e, K, a))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 2], "n": np.full(len(arr), 4.0),
         "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
         "alt": arr[:, 3], "c_L": np.full(len(arr), 1.0),
         "mu": np.full(len(arr), 1e-3), "eff2": arr[:, 1],
         "sched": np.full(len(arr), 2), "mech": arr[:, 0].astype(int)}
    return P


def build_mech_random(n_per_mech=400, seed=777):
    r = np.random.default_rng(seed)
    n = n_per_mech * 4
    mech = np.repeat(np.array([0, 1, 2, 3]), n_per_mech)
    P = {"K": np.exp(r.uniform(np.log(0.05), np.log(4.0), n)),
         "n": r.uniform(1.0, 8.0, n),
         "u_L": r.uniform(0.10, 0.60, n),
         "u_N": r.uniform(0.05, 0.60, n),
         "alt": r.uniform(0.0, 0.80, n),
         "c_L": r.uniform(0.5, 1.5, n),
         "mu": np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n)),
         "eff2": r.uniform(0.0, 0.9, n),
         "sched": r.choice(np.array([2, 3]), size=n),
         "mech": mech}
    return P


def build_variant_P():
    ns = np.array([1.0, 2.0, 4.0, 8.0, 16.0])
    Ks = np.array([0.05, 0.10, 0.20, 0.30, 0.50])
    effs = np.array([0.0, 0.6])
    alts = np.array([0.1, 0.3, 0.5])
    rows = []
    for nn in ns:
        for K in Ks:
            for e in effs:
                for a in alts:
                    rows.append((nn, K, e, a))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 1], "n": arr[:, 0],
         "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
         "alt": arr[:, 3], "c_L": np.full(len(arr), 1.0),
         "mu": np.full(len(arr), 1e-3), "eff2": arr[:, 2],
         "sched": np.full(len(arr), 2), "mech": np.zeros(len(arr), dtype=int)}
    return P


def build_adaptive_random(n=800, seed=888):
    r = np.random.default_rng(seed)
    P = {"K": np.exp(r.uniform(np.log(0.05), np.log(4.0), n)),
         "n": r.uniform(1.0, 8.0, n),
         "u_L": r.uniform(0.10, 0.60, n),
         "u_N": r.uniform(0.05, 0.60, n),
         "alt": r.uniform(0.0, 0.80, n),
         "c_L": r.uniform(0.5, 1.5, n),
         "mu": np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n)),
         "eff2": r.uniform(0.0, 0.9, n)}
    return P


def build_steering_P():
    mechs = np.array([0, 1, 2, 3])
    Ks = np.array([0.1, 0.3, 1.0])
    alts = np.array([0.1, 0.3, 0.6])
    ns = np.array([2.0, 4.0])
    effs = np.array([0.6, 0.9])
    rows = []
    for me in mechs:
        for K in Ks:
            for a in alts:
                for nn in ns:
                    for e in effs:
                        rows.append((me, K, a, nn, e))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 1], "n": arr[:, 3],
         "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
         "alt": arr[:, 2], "c_L": np.full(len(arr), 1.0),
         "mu": np.full(len(arr), 1e-3), "eff2": arr[:, 4],
         "mech": arr[:, 0].astype(int)}
    return P


def main():
    results = {}
    total = 0

    # ---------- S1 空间异质性 + 匹配的 v1 ODE 对照 ----------
    Psp = build_spatial_P()
    res_sp = simulate_spatial_batch(Psp)
    s_sp = summarise("S1_spatial", res_sp, Psp)
    total += s_sp["n"]
    print(f"[S1] n={s_sp['n']} closure90={s_sp['closure_90d']:.3f} "
          f"escape90={s_sp['escape_90d']:.3f} N_toxic={s_sp['N_toxic_frac']:.3f}")
    # 庇护所分析：总体 H 被抑制但核心 H 仍 >0.15 的比例
    ep90 = endpoints_from_snaps(res_sp["H"][5], res_sp["L"][5], res_sp["Hc"][5],
                                res_sp["N_trough"], res_sp["N"][3], res_sp["Nc"][3])
    sanctuary = ep90["H_supp"] & (res_sp["Hcore"][5] > 0.15)
    sanctuary_of_supp = float(sanctuary.sum() / max(int(ep90["H_supp"].sum()), 1))
    core_dominant = float((res_sp["Hcore"][5] > res_sp["Hedge"][5]).mean())
    s_sp["sanctuary_frac_of_suppressed"] = sanctuary_of_supp
    s_sp["sanctuary_frac_of_all"] = float(sanctuary.mean())
    s_sp["core_dominant_frac_90d"] = core_dominant
    s_sp["Hcore_mean_90d"] = float(res_sp["Hcore"][5].mean())
    s_sp["Hedge_mean_90d"] = float(res_sp["Hedge"][5].mean())
    # 按 g_core 分层
    s_sp["by_gcore"] = {}
    for gv in [0.1, 0.2, 0.4]:
        msk = Psp["g_core"] == gv
        ep = endpoints_from_snaps(res_sp["H"][5][msk], res_sp["L"][5][msk],
                                  res_sp["Hc"][5][msk], res_sp["N_trough"][msk],
                                  res_sp["N"][3][msk], res_sp["Nc"][3][msk])
        s_sp["by_gcore"][str(gv)] = {
            "n": int(msk.sum()), "closure_90d": float(ep["closure"].mean()),
            "escape_90d": float(ep["L_take"].mean()),
            "sanctuary_of_supp": float(
                ((ep["H_supp"]) & (res_sp["Hcore"][5][msk] > 0.15)).sum()
                / max(int(ep["H_supp"].sum()), 1)),
            "Hcore_mean_90d": float(res_sp["Hcore"][5][msk].mean())}
    # 匹配的 v1 ODE 对照（相同参数、无空间结构）
    try:
        import sys as _sys
        _sys.path.insert(0, os.path.dirname(BASE))
        from simulate import simulate_batch as v1_batch
        P1 = {"K": Psp["K"], "n": Psp["n"], "u_L": Psp["u_L"], "u_N": Psp["u_N"],
              "alt": Psp["alt"], "c_L": Psp["c_L"], "mu": Psp["mu"],
              "T_dose": Psp["T_dose"]}
        res1 = v1_batch(P1)
        s1 = summarise("S1_matched_ODE_v1", res1, P1)
        total += s1["n"]
        print(f"[S1-ODE对照] n={s1['n']} closure90={s1['closure_90d']:.3f} "
              f"escape90={s1['escape_90d']:.3f}")
        s_sp["matched_ODE_closure_90d"] = s1["closure_90d"]
        s_sp["matched_ODE_escape_90d"] = s1["escape_90d"]
        results["S1_matched_ODE"] = s1
        np.savez(os.path.join(OUTDIR, "round3_spatial.npz"),
                 g=Psp["g_core"], K=Psp["K"], closure_sp=ep90["closure"],
                 Hcore90=res_sp["Hcore"][5], Hedge90=res_sp["Hedge"][5],
                 H90_sp=res_sp["H"][5], L90_sp=res_sp["L"][5],
                 H90_ode=res1["H"][5], L90_ode=res1["L"][5])
    except Exception as e:
        print("[S1] v1 对照导入失败:", e)
        s_sp["matched_ODE_closure_90d"] = None
    results["S1_spatial"] = s_sp

    # ---------- S2 随机模型 ----------
    stoch_sets = [
        {"K": 0.1, "n": 4.0, "u_L": 0.30, "u_N": 0.20, "alt": 0.1, "mu": 1e-3, "T_dose": 120.0},
        {"K": 0.1, "n": 4.0, "u_L": 0.30, "u_N": 0.20, "alt": 0.3, "mu": 1e-3, "T_dose": 120.0},
        {"K": 0.3, "n": 4.0, "u_L": 0.30, "u_N": 0.20, "alt": 0.1, "mu": 1e-3, "T_dose": 120.0},
        {"K": 0.3, "n": 4.0, "u_L": 0.30, "u_N": 0.20, "alt": 0.3, "mu": 1e-3, "T_dose": 120.0},
        {"K": 0.1, "n": 4.0, "u_L": 0.30, "u_N": 0.20, "alt": 0.1, "mu": 1e-3, "T_dose": 7.0},
        {"K": 0.5, "n": 4.0, "u_L": 0.30, "u_N": 0.20, "alt": 0.1, "mu": 1e-3, "T_dose": 120.0},
        {"K": 0.1, "n": 4.0, "u_L": 0.30, "u_N": 0.20, "alt": 0.6, "mu": 1e-3, "T_dose": 120.0},
        {"K": 0.2, "n": 4.0, "u_L": 0.30, "u_N": 0.20, "alt": 0.2, "mu": 1e-3, "T_dose": 120.0},
    ]
    # ODE 对照 Hc90（批量 8 例）
    P_ode8 = {"K": np.array([s["K"] for s in stoch_sets]),
              "n": np.array([s["n"] for s in stoch_sets]),
              "u_L": np.array([s["u_L"] for s in stoch_sets]),
              "u_N": np.array([s["u_N"] for s in stoch_sets]),
              "alt": np.array([s["alt"] for s in stoch_sets]),
              "c_L": np.ones(8), "mu": np.array([s["mu"] for s in stoch_sets]),
              "T_dose": np.array([s["T_dose"] for s in stoch_sets])}
    try:
        import sys as _sys
        _sys.path.insert(0, os.path.dirname(BASE))
        from simulate import simulate_batch as v1_batch
        res8 = v1_batch(P_ode8)
        Hc90_8 = res8["Hc"][5]
        _ode_supp = (res8["H"][5] < 0.15) & (res8["H"][5] < 0.3 * np.maximum(Hc90_8, 1e-9))
        ode_esc_8 = (res8["L"][5] >= 0.15) & (res8["L"][5] > res8["H"][5])
        ode_close_8 = _ode_supp & (~ode_esc_8)
    except Exception as e:
        print("[S2] ODE 对照失败:", e)
        Hc90_8 = np.full(8, 0.9); ode_close_8 = np.zeros(8, dtype=bool)
        ode_esc_8 = np.zeros(8, dtype=bool)
    s2_rows = []
    for i, ps in enumerate(stoch_sets):
        res_s = simulate_stochastic(ps, n_rep=100, seed=20261205 + i)
        fr = stochastic_closure_frac(res_s, float(Hc90_8[i]))
        fr.update({"K": ps["K"], "alt": ps["alt"], "T_dose": ps["T_dose"],
                   "ODE_closure_90d": bool(ode_close_8[i]),
                   "ODE_escape_90d": bool(ode_esc_8[i])})
        s2_rows.append(fr)
        total += 100
        print(f"[S2 set{i}] K={ps['K']} alt={ps['alt']} dose={ps['T_dose']:.0f} "
              f"stoch_closure={fr['closure_90d']:.2f} ODE_closure={fr['ODE_closure_90d']} "
              f"stoch_escape={fr['escape_90d']:.2f} H_extinct={fr['H_extinct_frac']:.2f}")
    results["S2_stochastic_sets"] = s2_rows

    # ---------- S3 PK/PD ----------
    s3_rows = []
    for Kn in [0.05, 0.1, 0.2, 0.3, 0.5, 1.0]:
        for Km_S in [2.0, 5.0, 10.0]:
            for pbb in [0.05, 0.1, 0.3, 1.0]:
                r = pkpd_required_S(Kn, Km_S=Km_S, p_bbb=pbb)
                r.update({"K_norm": Kn, "Km_S": Km_S, "p_bbb": pbb})
                s3_rows.append(r)
                total += 1
    # 动态验证：取 24 个代表性（K, S_req）组合
    dyn_rows = []
    checked = 0
    for row in s3_rows:
        if row["reachable"] and row["S_req_mM"] < 20 and checked < 24 and row["Km_S"] == 5.0:
            d = pkpd_dynamic_check(row["K_norm"], row["S_req_mM"], Km_S=row["Km_S"])
            d.update({"K_norm": row["K_norm"], "S_req_mM": row["S_req_mM"],
                      "p_bbb": row["p_bbb"]})
            dyn_rows.append(d)
            checked += 1
            total += 1
    results["S3_PKPD"] = {"grid": s3_rows, "dynamic_checks": dyn_rows}
    # 汇总：Km_S=5 时各 K 下肿瘤侧所需血浆浓度（p_bbb=1）与脑侧（p_bbb=0.1）
    s3_sum = {}
    for Kn in [0.05, 0.1, 0.2, 0.3, 0.5, 1.0]:
        tum = [r for r in s3_rows if r["K_norm"] == Kn and r["Km_S"] == 5.0 and r["p_bbb"] == 1.0][0]
        bra = [r for r in s3_rows if r["K_norm"] == Kn and r["Km_S"] == 5.0 and r["p_bbb"] == 0.1][0]
        s3_sum[str(Kn)] = {"S_req_tumor_mM": tum["S_req_mM"],
                           "S_req_brain_mM_pbb0.1": bra["S_req_brain_mM"],
                           "reachable": tum["reachable"]}
    results["S3_summary_Km5"] = s3_sum
    print("[S3] PK/PD 网格完成，K=0.1 时肿瘤侧 S_req =",
          s3_sum["0.1"]["S_req_tumor_mM"], "mM；脑侧(p=0.1) =",
          s3_sum["0.1"]["S_req_brain_mM_pbb0.1"], "mM")

    # ---------- D1 第二药机制 ----------
    Pg = build_mech_grid()
    res_g = simulate_mech_batch(Pg)
    s_g = summarise("D1_mech_grid", res_g, Pg)
    total += s_g["n"]
    print(f"[D1-grid] n={s_g['n']} closure90={s_g['closure_90d']:.3f} "
          f"escape90={s_g['escape_90d']:.3f} N_toxic={s_g['N_toxic_frac']:.3f}")
    ep_g = endpoints_from_snaps(res_g["H"][5], res_g["L"][5], res_g["Hc"][5],
                                res_g["N_trough"], res_g["N"][3], res_g["Nc"][3])
    s_g["by_mech"] = {}
    for me in [0, 1, 2, 3]:
        msk = Pg["mech"] == me
        s_g["by_mech"][MECH_NAMES[me]] = {
            "n": int(msk.sum()), "closure_90d": float(ep_g["closure"][msk].mean()),
            "escape_90d": float(ep_g["L_take"][msk].mean()),
            "toxic": float(ep_g["toxic"][msk].mean())}
    s_g["by_mech_eff2"] = {}
    for me in [0, 1, 2, 3]:
        for e in [0.0, 0.3, 0.6, 0.9]:
            msk = (Pg["mech"] == me) & (Pg["eff2"] == e)
            s_g["by_mech_eff2"][f"{MECH_NAMES[me]}_eff{e}"] = {
                "n": int(msk.sum()), "closure_90d": float(ep_g["closure"][msk].mean()),
                "escape_90d": float(ep_g["L_take"][msk].mean()),
                "toxic": float(ep_g["toxic"][msk].mean())}
    results["D1_mech_grid"] = s_g

    Pr = build_mech_random(400)
    res_r = simulate_mech_batch(Pr)
    s_r = summarise("D1_mech_random_1600", res_r, Pr)
    total += s_r["n"]
    print(f"[D1-random] n={s_r['n']} closure90={s_r['closure_90d']:.3f} "
          f"escape90={s_r['escape_90d']:.3f} N_toxic={s_r['N_toxic_frac']:.3f}")
    ep_r = endpoints_from_snaps(res_r["H"][5], res_r["L"][5], res_r["Hc"][5],
                                res_r["N_trough"], res_r["N"][3], res_r["Nc"][3])
    s_r["by_mech"] = {}
    for me in [0, 1, 2, 3]:
        msk = Pr["mech"] == me
        s_r["by_mech"][MECH_NAMES[me]] = {
            "n": int(msk.sum()), "closure_90d": float(ep_r["closure"][msk].mean()),
            "escape_90d": float(ep_r["L_take"][msk].mean()),
            "toxic": float(ep_r["toxic"][msk].mean()),
            "H_mean_90d": float(res_r["H"][5][msk].mean()),
            "L_mean_90d": float(res_r["L"][5][msk].mean())}
    # 各机制内：eff2 高 vs 低
    s_r["by_mech_eff2_split"] = {}
    for me in [0, 1, 2, 3]:
        for lab, msk_e in [("eff2<0.3", Pr["eff2"] < 0.3),
                           ("eff2>=0.6", Pr["eff2"] >= 0.6)]:
            msk = (Pr["mech"] == me) & msk_e
            s_r["by_mech_eff2_split"][f"{MECH_NAMES[me]}_{lab}"] = {
                "n": int(msk.sum()), "closure_90d": float(ep_r["closure"][msk].mean()),
                "escape_90d": float(ep_r["L_take"][msk].mean()),
                "toxic": float(ep_r["toxic"][msk].mean())}
    # 敏感性（随机抽样，eff2、K、alt 对闭环）
    idx90 = 5
    sens = {}
    for pname in ["K", "n", "u_L", "u_N", "alt", "eff2"]:
        rc, _ = spearmanr(Pr[pname], ep_r["closure"].astype(float))
        re_, _ = spearmanr(Pr[pname], ep_r["L_take"].astype(float))
        sens[pname] = {"spearman_closure_90d": float(rc),
                       "spearman_escape_90d": float(re_)}
    s_r["sensitivity"] = sens
    results["D1_mech_random"] = s_r
    np.savez(os.path.join(OUTDIR, "round3_mech.npz"),
             mech=Pr["mech"], eff2=Pr["eff2"], K=Pr["K"], alt=Pr["alt"],
             closure=ep_r["closure"], escape=ep_r["L_take"], toxic=ep_r["toxic"],
             H90=res_r["H"][5], L90=res_r["L"][5])

    # ---------- D2 阈值糖变体 ----------
    Pv = build_variant_P()
    res_v = simulate_mech_batch(Pv)
    s_v = summarise("D2_variant_n_K", res_v, Pv)
    total += s_v["n"]
    print(f"[D2] n={s_v['n']} closure90={s_v['closure_90d']:.3f}")
    ep_v = endpoints_from_snaps(res_v["H"][5], res_v["L"][5], res_v["Hc"][5],
                                res_v["N_trough"], res_v["N"][3], res_v["Nc"][3])
    s_v["by_n"] = {}
    for nv in [1.0, 2.0, 4.0, 8.0, 16.0]:
        msk = Pv["n"] == nv
        s_v["by_n"][str(nv)] = {"closure_90d": float(ep_v["closure"][msk].mean()),
                                "escape_90d": float(ep_v["L_take"][msk].mean()),
                                "toxic": float(ep_v["toxic"][msk].mean())}
    s_v["by_n_K"] = {}
    for nv in [1.0, 2.0, 4.0, 8.0, 16.0]:
        for Kv in [0.05, 0.10, 0.20, 0.30, 0.50]:
            msk = (Pv["n"] == nv) & (Pv["K"] == Kv)
            s_v["by_n_K"][f"n{nv}_K{Kv}"] = {
                "closure_90d": float(ep_v["closure"][msk].mean()),
                "escape_90d": float(ep_v["L_take"][msk].mean())}
    # 最优窗口：闭环最高的 (n,K,eff2) 组合
    best_idx = np.argsort(ep_v["closure"].astype(float))[::-1][:5]
    s_v["top_cells"] = [{"n": float(Pv["n"][i]), "K": float(Pv["K"][i]),
                         "eff2": float(Pv["eff2"][i]), "alt": float(Pv["alt"][i]),
                         "closure": bool(ep_v["closure"][i])} for i in best_idx]
    results["D2_variant"] = s_v

    # ---------- T1 适应性给药 vs 固定持续 ----------
    Pa = build_adaptive_random(800)
    res_a = simulate_adaptive_batch(Pa)
    s_a = summarise("T1_adaptive", res_a, Pa)
    total += s_a["n"]
    # 固定持续对照（同一批参数，GLS 机制，sched=2）
    Pf = dict(Pa)
    Pf["eff2"] = Pa["eff2"]; Pf["sched"] = np.full(800, 2)
    Pf["mech"] = np.zeros(800, dtype=int)
    res_f = simulate_mech_batch(Pf)
    s_f = summarise("T1_fixed_continuous_control", res_f, Pf)
    total += s_f["n"]
    ep_a = endpoints_from_snaps(res_a["H"][5], res_a["L"][5], res_a["Hc"][5],
                                res_a["N_trough"], res_a["N"][3], res_a["Nc"][3])
    ep_f = endpoints_from_snaps(res_f["H"][5], res_f["L"][5], res_f["Hc"][5],
                                res_f["N_trough"], res_f["N"][3], res_f["Nc"][3])
    s_a["exposure_mean"] = float(res_a["exposure"].mean())
    s_a["exposure_vs_fixed"] = float(res_a["exposure"].mean() / 120.0)
    s_a["n_switch_mean"] = float(res_a["n_switch"].mean())
    s_a["fixed_control"] = {"closure_90d": float(ep_f["closure"].mean()),
                            "escape_90d": float(ep_f["L_take"].mean()),
                            "toxic": float(ep_f["toxic"].mean()),
                            "exposure": 120.0}
    s_a["adaptive_minus_fixed_closure"] = float(ep_a["closure"].mean() - ep_f["closure"].mean())
    s_a["adaptive_minus_fixed_escape"] = float(ep_a["L_take"].mean() - ep_f["L_take"].mean())
    s_a["adaptive_minus_fixed_toxic"] = float(ep_a["toxic"].mean() - ep_f["toxic"].mean())
    print(f"[T1] adaptive closure90={ep_a['closure'].mean():.3f} "
          f"fixed={ep_f['closure'].mean():.3f} "
          f"exposure_ratio={s_a['exposure_vs_fixed']:.2f} "
          f"escape_adapt={ep_a['L_take'].mean():.3f} vs fixed={ep_f['L_take'].mean():.3f}")
    results["T1_adaptive"] = s_a
    np.savez(os.path.join(OUTDIR, "round3_adaptive.npz"),
             K=Pa["K"], alt=Pa["alt"], eff2=Pa["eff2"],
             closure_adapt=ep_a["closure"], closure_fixed=ep_f["closure"],
             escape_adapt=ep_a["L_take"], escape_fixed=ep_f["L_take"],
             exposure=res_a["exposure"])

    # ---------- T2 演化导向 vs 同步双药 ----------
    Pt = build_steering_P()
    res_t = simulate_steering_batch(Pt)
    s_t = summarise("T2_steering", res_t, Pt)
    total += s_t["n"]
    # 同步双药对照（同一批参数）
    Pc2 = {"K": Pt["K"], "n": Pt["n"], "u_L": Pt["u_L"], "u_N": Pt["u_N"],
           "alt": Pt["alt"], "c_L": Pt["c_L"], "mu": Pt["mu"],
           "eff2": Pt["eff2"], "sched": np.full(len(Pt["K"]), 2),
           "mech": Pt["mech"]}
    res_c2 = simulate_mech_batch(Pc2)
    s_c2 = summarise("T2_simultaneous_control", res_c2, Pc2)
    total += s_c2["n"]
    ep_t = endpoints_from_snaps(res_t["H"][5], res_t["L"][5], res_t["Hc"][5],
                                res_t["N_trough"], res_t["N"][3], res_t["Nc"][3])
    ep_c2 = endpoints_from_snaps(res_c2["H"][5], res_c2["L"][5], res_c2["Hc"][5],
                                 res_c2["N_trough"], res_c2["N"][3], res_c2["Nc"][3])
    s_t["simultaneous_control"] = {"closure_90d": float(ep_c2["closure"].mean()),
                                   "escape_90d": float(ep_c2["L_take"].mean()),
                                   "toxic": float(ep_c2["toxic"].mean())}
    s_t["steering_minus_simul_closure"] = float(ep_t["closure"].mean() - ep_c2["closure"].mean())
    s_t["steering_minus_simul_escape"] = float(ep_t["L_take"].mean() - ep_c2["L_take"].mean())
    s_t["by_mech"] = {}
    for me in [0, 1, 2, 3]:
        msk = Pt["mech"] == me
        s_t["by_mech"][MECH_NAMES[me]] = {
            "steering_closure": float(ep_t["closure"][msk].mean()),
            "simul_closure": float(ep_c2["closure"][msk].mean()),
            "steering_escape": float(ep_t["L_take"][msk].mean()),
            "simul_escape": float(ep_c2["L_take"][msk].mean())}
    print(f"[T2] steering closure90={ep_t['closure'].mean():.3f} "
          f"simultaneous={ep_c2['closure'].mean():.3f}")
    results["T2_steering"] = s_t

    results["total_simulations_round3"] = int(total)
    results["v1_total"] = 3406
    results["v2_total_new"] = 2190
    results["cumulative_total"] = int(total + 3406 + 2190)
    with open(os.path.join(OUTDIR, "round3_results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE round3_results.json; round3 total =", total,
          "; cumulative =", total + 3406 + 2190)
    return results


if __name__ == "__main__":
    main()
