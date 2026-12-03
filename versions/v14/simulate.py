"""
阈值糖代谢驯化疗法 — v14：癌症干细胞（CSC）代谢，干细胞亚群是否是漏网之鱼
================================================================================
定位：本文件是“假说 + 计算建模”研究的第 14 个版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法（一句话）：现有 H/L/N 三群模型漏了癌症干细胞 S——慢周期、低糖摄取、
依赖 OXPHOS、自我更新的一小群细胞；糖药按阈值刹车，对 S 天然无效，
S 可能是比 L 更彻底的漏网之鱼；检验加 S 后闭环掉多少、停药反弹是否更
严重，以及 OXPHOS 抑制（v3 已证作第二药最差且反噬）作“干细胞药”是否
反而有了存在的理由。

与 v4 的关系（口径一致性）：
[V14-0] 基础 ODE 与 v1/v2/v3/v4 完全一致：R_H=0.9/d，R_L=0.45/d，
        R_N=0.40/d；D=0.05；KCAP=K_N=1.0；Hill 阈值抑制 + logistic
        竞争 + H->L 突变 mu；三药（糖 + 自噬 0.6 + FAO 0.6）效应数学
        形式逐字沿用 v4（三药网格与画像抽样框亦同：K~logU(0.05,1.0)，
        n~U(2,8)，u_L~U(0.1,0.6)，u_N~U(0.05,0.6)，alt~U(0,0.8)，
        c_L~U(0.5,1.5)，mu~logU(1e-5,1e-2)；画像定义逐字沿用 v4）。
        无 S 对照臂（f_S=0, eff_ox=0）应复现 v4 画像数字（抽样 n 不同，
        允许抽样波动），作为本版本的内部效度核查。
[V14-1] 新增干细胞群 S（第四群）：
        - 初值：S0 = f_S * (H0 + L0)，f_S 扫 1%/3%/5%（默认 3%）。
          H0/L0 不变（S 是附加的小群；总量误差 <=5%，已注明）。
        - 增殖慢：R_S = 0.15/d（H 的 1/6；慢周期/静止态，假设）。
        - 糖摄取低：u_S = 0.05（H 的 1/20；假设）。Hill 抑制 I_S 对 S
          几乎无效——这是“S 在阈值之下”的数学表达。
        - 死亡低：D_S = 0.02/d（静止态耐受，假设）。
        - 分化 S->H：速率 delta_SH 扫 0.01/0.03/0.05 /d（默认 0.03）。
        - 去分化 H->S：速率 mu_HS = 0.001/d（与 H->L 突变 mu 同量级，
          假设；文献定性支持 CSC 可由非干细胞去分化产生，但无公开
          定量速率——未见公开数据，按假设处理）。
        - logistic 竞争：H、L、S 共享 KCAP=1.0，竞争项中 S 系数为 1。
        - 自噬/FAO 对 S：沿用 H 的形式（自噬 +0.30*E2a*I_S，FAO
          +0.03*E2f；因 I_S 极小，自噬对 S 近乎无效——模型内生结果，
          不是额外假设）。
[V14-2] OXPHOS 抑制作为第四药（“干细胞药”候选），暴露 E_ox 一阶趋近，
        tau2 同 v2/v3/v4，目标暴露 eff_ox 扫 0/0.3/0.6/0.9：
        - 对 S 的杀伤（本版本要检验的核心假设，给的是慷慨值，以便阴性
          结论可信）：dS += 0.50 * E_ox（/d）。即 eff_ox=0.9 时 S 附加
          死亡率 0.45/d，远高于 S 的增殖率 0.15/d——若这样都打不掉 S，
          结论就是强的。系数为假设，未见公开数据。
        - 能量上限（沿用 v3 OXPHOS 机制）：rH、rL、rS *= (1 - 0.4*E_ox)。
        - 糖酵解代偿反噬（沿用 v3 OXPHOS 机制）：uH、uL、uS *= (1 + 0.5*E_ox)，
          细胞被迫更依赖糖酵解，吃进更多阈值糖；v3 已证其净效应为负
          （H 压得更狠 -> 竞争释放 -> L 更快接管）。
        - 正常细胞毒性（假设）：N 生长率因子再减 0.20*E_ox（OXPHOS 是
          正常增殖细胞的基础供能，系数取三药中最高；假设，未实测）。
          总毒性因子 = max(1 - 0.15*E2a - 0.10*E2f - 0.20*E_ox, 0)。
[V14-3] 终点扩展（v4 终点全部保留，新增 S 相关）：
        - 闭环（90 天）：H<0.15 且 H<0.3*对照 Hc，且 L 未接管（L<0.15
          或 L<=H），且 S 未接管（S<0.15 或 S<=H）。S_take =
          (S>=0.15)&(S>H)，与 L_take 同形。
        - S 残留：S90 均值、S90>=0.05 的比例（可检测到的残留干细胞池）。
        - S 驱动失败：H 与 L 均已压住但 S 接管的比例（闭环失败中 S 是
          唯一原因的份额）。
        - 停药反弹：治疗 90 天后全部停药至 180 天（stop_day=90），
          反弹 = 90 天闭环者中 180 天总瘤负荷 T=H+L+S >= 0.15 的比例；
          同时报告 180 天 S 是否占主导（S>H 且 S>L 的比例）。
[V14-4] 给药方式：持续（2）与 5给2停（3），与 v4 主分析相同。
        OXPHOS 药与三药同步给药（同给药方式开关）。
[V14-5] 随机种子：与 v4 相同（20261206 + 画像偏移），同画像各臂用
        同一份 base_P 抽样，保证臂间可比（配对比较）。

诚实性声明（必读）：
- 模拟是理论验证，不是临床证据，更不是疗效证实。
- S 群全部新参数（R_S、u_S、D_S、delta_SH、mu_HS、OXPHOS 对 S 的
  杀伤系数 0.50、beta_ox=0.20）均为假设值，未见公开数据；文献仅定性
  支持“CSC 慢周期、低糖酵解、依赖 OXPHOS、自我更新”（见报告第 2 节），
  不支持任何一个定量系数的取值。
- OXPHOS 杀伤系数取的是慷慨值（0.50/d），目的是让“OXPHOS 有效”的
  结论更难被参数选择质疑、让“OXPHOS 无效”的结论更可信；若真实系数
  更小，OXPHOS 的表现只会比本报告更差。
- 患者画像参数逐字沿用 v4；画像结论是“这类患者在模型里表现如何”，
  不是对个体患者的预测。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

SEED = 20261206
rng = np.random.default_rng(SEED)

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

# ---------------- 干细胞群 S 新参数（[V14-1]/[V14-2]，全部为假设） ----------------
R_S = 0.15      # S 增殖率 /d：慢周期，H 的 1/6（假设）
U_S = 0.05      # S 糖摄取系数：H 的 1/20（假设）
D_S = 0.02      # S 基础死亡率 /d：静止态耐受，低于 H/L（假设）
MU_HS = 0.001   # H->S 去分化率 /d：与 H->L 突变同量级（假设）
K_OX_KILL = 0.50  # OXPHOS 抑制对 S 的附加死亡系数 /d（慷慨假设，见文件头）
BETA_OX = 0.20    # OXPHOS 抑制对 N 的附加毒性系数（假设，三药中最高）

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

SCHED_NAMES = {2: "continuous", 3: "5on2off"}

# ---------------- 患者画像（逐字沿用 v4） ----------------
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


def sched_on(t, code):
    t = np.asarray(t, dtype=float)
    code = np.asarray(code)
    on = np.zeros(np.broadcast(t, code).shape, dtype=bool)
    on = np.where(code == 2, True, on)
    day = np.floor(t)
    on = np.where(code == 3, (day % 7) < 5, on)
    return on


def simulate_v14_batch(P, bp):
    """向量化 Euler 积分（180 天），H/L/N/S 四群 + 对照组。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu,
       eff_auto, eff_fao, eff_ox, sched, f_S, delta_SH。
    bp: 公共参数：H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2,
        stop_day（None=不停药；90=90天后全部停药，测反弹），
        enable_S（False=真正的无 S 对照：S 恒为 0 且无 H->S 去分化，
        H/L 方程逐字回到 v4 形式；True=S 群启用），
        ox_kill_on（False=OXPHOS 的 S 杀伤系数置 0，但能量上限、
        糖酵解代偿与 N 毒性保留——用于分解“闭环增益有多少来自
        杀 S、有多少来自 OXPHOS 对 H/L 的通用效应”）。
    返回快照与 N 谷值。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL0 = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]; eff_ox = P["eff_ox"]
    sched = P["sched"].astype(int)
    f_S = P["f_S"]; delta_SH = P["delta_SH"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH0 = R_H * rs; rL0 = R_L * rs; rN = R_N * rs; rS0 = R_S * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)
    stop_day = bp.get("stop_day", None)
    enable_S = bp.get("enable_S", True)
    # 无 S 对照：S 初值为 0，去分化与分化速率同时置 0，H/L 方程回到 v4
    mu_hs_eff = MU_HS if enable_S else 0.0
    delta_eff = delta_SH if enable_S else np.zeros(m)

    S_init = f_S * (H0 + L0) if enable_S else np.zeros(m)
    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    S = S_init.copy()
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m); CS = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m); Eox = np.zeros(m)
    S_cur = np.full(m, S0)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)
    Sc = S_init.copy()

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_S = np.zeros((nsnap, m))
    snap_Hc = np.zeros((nsnap, m)); snap_Lc = np.zeros((nsnap, m))
    snap_Nc = np.zeros((nsnap, m)); snap_Sc = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N; snap_S[0] = S
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc; snap_Sc[0] = Sc
    N_trough = N.copy()
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        if stop_day is not None:
            on = on & (t <= stop_day)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        Eox = Eox + (DT / TAU2) * (np.where(on, eff_ox, 0.0) - Eox)
        # [V14-2] OXPHOS 糖酵解代偿（沿用 v3）：摄取上升
        uH_eff = 1.0 * (1.0 + 0.5 * Eox)
        uL_eff = uL0 * (1.0 + 0.5 * Eox)
        uS_eff = U_S * (1.0 + 0.5 * Eox)
        # [V14-2] OXPHOS 能量上限（沿用 v3）
        rH = rH0 * (1.0 - 0.4 * Eox)
        rL = rL0 * (1.0 - 0.4 * Eox)
        rS = rS0 * (1.0 - 0.4 * Eox)
        CH += DT * (uH_eff * S_cur - K_C * CH)
        CL += DT * (uL_eff * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        CS += DT * (uS_eff * S_cur - K_C * CS)
        IH = hill(CH, K, n); IL = hill(CL, K, n)
        IN = hill(CN, K, n); IS = hill(CS, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)                       # v4 FAO
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH                 # v4
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL                 # v4
        dS_extra = (0.03 * E2f + 0.30 * E2a * IS
                    + (K_OX_KILL if bp.get("ox_kill_on", True) else 0.0) * Eox)  # [V14-2]
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f
                                - BETA_OX * Eox, 0.0)
        tot = H + cL * L + S
        dH = (rH * (1 - IH) * H * (1 - tot / KCAP) - (D_H + dH_extra) * H
              - mu * H - mu_hs_eff * H + delta_eff * S)
        dL = (rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L
              * (1 - (L + H + S) / KCAP) - (D_L + dL_extra) * L + mu * H)
        dS = (rS * (1 - IS) * S * (1 - (S + H + L) / KCAP)
              - (D_S + dS_extra) * S - delta_eff * S + mu_hs_eff * H)
        dN = rN * tox_factor * (1 - IN) * N * (1 - N / K_N) - D_N * N
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        S = np.maximum(S + DT * dS, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        # 对照组（无药）：H/L/N/S 同形，含 S 分化与 H->S 去分化
        totc = Hc + cL * Lc + Sc
        dHc = (rH0 * Hc * (1 - totc / KCAP) - D_H * Hc - mu * Hc
               - mu_hs_eff * Hc + delta_eff * Sc)
        dLc = (rL0 * Lc * (1 - (Lc + Hc + Sc) / KCAP) - D_L * Lc + mu * Hc)
        dSc = (rS0 * Sc * (1 - (Sc + Hc + Lc) / KCAP) - D_S * Sc
               - delta_eff * Sc + mu_hs_eff * Hc)
        dNc = rN * Nc * (1 - Nc / K_N) - D_N * Nc
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Sc = np.maximum(Sc + DT * dSc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N; snap_S[ptr] = S
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            snap_Sc[ptr] = Sc
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N, "S": snap_S,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc, "Sc": snap_Sc,
            "N_trough": N_trough}


def metrics_v14(res, bp, day):
    """day: 90 或 180。返回闭环/逃逸/毒性/可耐受闭环 + S 相关指标。"""
    idx = SNAP_DAYS.index(day)
    H = res["H"][idx]; L = res["L"][idx]; S = res["S"][idx]
    Hc = res["Hc"][idx]
    H_supp = (H < 0.15) & (H < 0.3 * np.maximum(Hc, 1e-9))
    L_take = (L >= 0.15) & (L > H)
    S_take = (S >= 0.15) & (S > H)
    closure = H_supp & (~L_take) & (~S_take)
    # S 驱动失败：H、L 均已压住，只有 S 接管
    S_driven_fail = H_supp & (~L_take) & S_take
    idx30 = SNAP_DAYS.index(30)
    N30 = res["N"][idx30]; Nc30 = res["Nc"][idx30]
    f1 = bp.get("tox_f1", 0.50); f2 = bp.get("tox_f2", 0.70)
    N0 = bp.get("N0", 0.60)
    toxic = (res["N_trough"] < f1 * N0) | (N30 < f2 * np.maximum(Nc30, 1e-9))
    return {"closure": closure, "H_supp": H_supp, "L_take": L_take,
            "S_take": S_take, "S_driven_fail": S_driven_fail,
            "toxic": toxic, "tolerable_closure": closure & (~toxic),
            "H": H, "L": L, "S": S, "Hc": Hc}


def summarise_v14(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v14(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_L_{day}d"] = float(mm["L_take"].mean())
        out[f"escape_S_{day}d"] = float(mm["S_take"].mean())
        out[f"S_driven_fail_{day}d"] = float(mm["S_driven_fail"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
        out[f"S_mean_{day}d"] = float(mm["S"].mean())
        out[f"S_ge_005_frac_{day}d"] = float((mm["S"] >= 0.05).mean())
        out[f"total_tumor_mean_{day}d"] = float(
            (mm["H"] + mm["L"] + mm["S"]).mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    return out


def rebound_metrics(res_stop, bp):
    """停药反弹臂（stop_day=90）：90 天闭环者中 180 天总瘤 >=0.15 的比例，
    以及 180 天 S 占主导的比例。"""
    mm90 = metrics_v14(res_stop, bp, 90)
    idx180 = SNAP_DAYS.index(180)
    T180 = (res_stop["H"][idx180] + res_stop["L"][idx180]
            + res_stop["S"][idx180])
    closed = mm90["closure"]
    n_closed = int(closed.sum())
    if n_closed == 0:
        rebound = None
    else:
        rebound = float((T180[closed] >= 0.15).mean())
    S180 = res_stop["S"][idx180]; H180 = res_stop["H"][idx180]
    L180 = res_stop["L"][idx180]
    S_dominant_180 = float(((S180 > H180) & (S180 > L180)).mean())
    return {"n_closed_90d": n_closed,
            "rebound_180d_among_closed": rebound,
            "rebound_180d_overall": float((T180 >= 0.15).mean()),
            "S_dominant_180d_frac": S_dominant_180,
            "S_mean_180d": float(S180.mean()),
            "total_tumor_mean_180d": float(T180.mean()),
            "closure_90d": float(closed.mean())}


# ---------------- 扫描构建 ----------------

def build_profile_random(profile_key, n=200, seed=SEED):
    """与 v4 [R4-6] 相同采样框与种子偏移，同画像各臂共用同一份抽样。"""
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


def profile_bp(profile_key, stop_day=None, enable_S=True, ox_kill_on=True):
    prof = PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
            "stop_day": stop_day, "enable_S": enable_S,
            "ox_kill_on": ox_kill_on}


def run_arm(base_P, bp, f_S, delta_SH, eff_ox, sched, eff_auto=0.6,
            eff_fao=0.6, enable_S=True, ox_kill_on=True):
    """三药固定 0.6/0.6；扫 f_S、delta_SH、eff_ox、给药方式。"""
    bp = dict(bp)
    bp["enable_S"] = enable_S
    bp["ox_kill_on"] = ox_kill_on
    P = dict(base_P)
    m = len(base_P["K"])
    P["eff_auto"] = np.full(m, eff_auto)
    P["eff_fao"] = np.full(m, eff_fao)
    P["eff_ox"] = np.full(m, eff_ox)
    P["sched"] = np.full(m, sched, dtype=int)
    P["f_S"] = np.full(m, f_S)
    P["delta_SH"] = np.full(m, delta_SH)
    res = simulate_v14_batch(P, bp)
    return summarise_v14("arm", res, bp), res


def main():
    results = {"version": "v14", "model": "H/L/N/S four-compartment ODE, "
              "triple therapy (sugar+autophagy+FAO, 0.6/0.6) + optional "
              "OXPHOS inhibitor as stem-cell drug"}
    total = 0

    # ---------- V14-G 网格：f_S x delta_SH x eff_ox x K x sched x alt ----------
    print("=== V14-G grid ===")
    grid_rows = []
    fSs = [0.01, 0.03, 0.05]
    deltas = [0.01, 0.03, 0.05]
    effs_ox = [0.0, 0.3, 0.6, 0.9]
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.20, 0.40]
    scheds = [2, 3]
    for f_S in fSs:
        for d in deltas:
            for eo in effs_ox:
                for K in Ks:
                    for a in alts:
                        for s in scheds:
                            grid_rows.append((f_S, d, eo, K, a, s))
    arr = np.array(grid_rows, dtype=float)
    Pg = {"K": arr[:, 3], "n": np.full(len(arr), 4.0),
          "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
          "alt": arr[:, 4], "c_L": np.full(len(arr), 1.0),
          "mu": np.full(len(arr), 1e-3),
          "eff_auto": np.full(len(arr), 0.6),
          "eff_fao": np.full(len(arr), 0.6),
          "eff_ox": arr[:, 2], "sched": arr[:, 5].astype(int),
          "f_S": arr[:, 0], "delta_SH": arr[:, 1]}
    bp_grid = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
               "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70,
               "stop_day": None}
    resg = simulate_v14_batch(Pg, bp_grid)
    mm90 = metrics_v14(resg, bp_grid, 90)
    grid_out = {}
    for f_S in fSs:
        for eo in effs_ox:
            msk = (Pg["f_S"] == f_S) & (Pg["eff_ox"] == eo)
            grid_out[f"fS{f_S}_ox{eo}"] = {
                "n": int(msk.sum()),
                "closure_90d": float(mm90["closure"][msk].mean()),
                "tolerable_closure_90d": float(mm90["tolerable_closure"][msk].mean()),
                "escape_L_90d": float(mm90["L_take"][msk].mean()),
                "escape_S_90d": float(mm90["S_take"][msk].mean()),
                "S_driven_fail_90d": float(mm90["S_driven_fail"][msk].mean()),
                "N_toxic_frac": float(mm90["toxic"][msk].mean()),
                "S_mean_90d": float(mm90["S"][msk].mean()),
            }
    # 无 S 对照网格（同格点，真正的无 S：enable_S=False，S 恒为 0）
    Pg0 = dict(Pg); Pg0["f_S"] = np.zeros(len(arr)); Pg0["eff_ox"] = np.zeros(len(arr))
    bp_grid0 = dict(bp_grid); bp_grid0["enable_S"] = False
    resg0 = simulate_v14_batch(Pg0, bp_grid0)
    mm90_0 = metrics_v14(resg0, bp_grid0, 90)
    grid_out["noS_control"] = {
        "n": int(len(arr)),
        "closure_90d": float(mm90_0["closure"].mean()),
        "tolerable_closure_90d": float(mm90_0["tolerable_closure"].mean()),
        "escape_L_90d": float(mm90_0["L_take"].mean()),
        "escape_S_90d": float(mm90_0["S_take"].mean()),
        "N_toxic_frac": float(mm90_0["toxic"].mean()),
    }
    # 按 K 分层（f_S=3%, delta=0.03）
    grid_out["by_K_fS003"] = {}
    for K in Ks:
        for eo in effs_ox:
            msk = (Pg["K"] == K) & (Pg["f_S"] == 0.03) & (Pg["eff_ox"] == eo)
            grid_out["by_K_fS003"][f"K{K}_ox{eo}"] = {
                "n": int(msk.sum()),
                "closure_90d": float(mm90["closure"][msk].mean()),
                "tolerable_closure_90d": float(mm90["tolerable_closure"][msk].mean()),
                "escape_S_90d": float(mm90["S_take"][msk].mean()),
                "N_toxic_frac": float(mm90["toxic"][msk].mean()),
            }
    results["V14_G_grid"] = grid_out
    total += len(arr) + len(arr)
    print(f"[grid] n={2*len(arr)} noS closure90={grid_out['noS_control']['closure_90d']:.3f} "
          f"tol={grid_out['noS_control']['tolerable_closure_90d']:.3f}")
    for k, v in grid_out.items():
        if k.startswith("fS"):
            print(f"[grid {k}] closure90={v['closure_90d']:.3f} tol={v['tolerable_closure_90d']:.3f} "
                  f"escS={v['escape_S_90d']:.3f} Sfail={v['S_driven_fail_90d']:.3f} toxic={v['N_toxic_frac']:.3f}")

    # ---------- V14-P 画像随机抽样（持续给药主分析，n=200/臂） ----------
    print("=== V14-P profiles, continuous ===")
    results["V14_P_profiles_continuous"] = {}
    arms = [
        # (名, f_S, delta_SH, eff_ox, enable_S, ox_kill_on)
        ("noS_triple", 0.0, 0.03, 0.0, False, True),
        ("S03_ox0", 0.03, 0.03, 0.0, True, True),
        ("S03_ox06", 0.03, 0.03, 0.6, True, True),
        ("S03_ox06_nokill", 0.03, 0.03, 0.6, True, False),
        ("S03_ox09", 0.03, 0.03, 0.9, True, True),
        ("S03_ox09_nokill", 0.03, 0.03, 0.9, True, False),
        ("S01_ox06", 0.01, 0.03, 0.6, True, True),
        ("S05_ox06", 0.05, 0.03, 0.6, True, True),
        ("S05_ox0", 0.05, 0.03, 0.0, True, True),
    ]
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=200)
        bp = profile_bp(pk)
        results["V14_P_profiles_continuous"][pk] = {}
        for name, f_S, d, eo, enS, okill in arms:
            s, _ = run_arm(base_P, bp, f_S, d, eo, sched=2,
                           enable_S=enS, ox_kill_on=okill)
            s["scan"] = f"{pk}_{name}_cont"
            results["V14_P_profiles_continuous"][pk][name] = s
            total += s["n"]
            print(f"[{pk} {name} cont] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} escL={s['escape_L_90d']:.3f} "
                  f"escS={s['escape_S_90d']:.3f} Sfail={s['S_driven_fail_90d']:.3f} "
                  f"toxic={s['N_toxic_frac']:.3f} Smean90={s['S_mean_90d']:.4f}")

    # ---------- V14-P2 5给2停（A、B、C、E 画像，关键臂） ----------
    print("=== V14-P2 profiles, 5on2off ===")
    results["V14_P2_profiles_5on2off"] = {}
    arms2 = [("noS_triple", 0.0, 0.03, 0.0, False, True),
             ("S03_ox0", 0.03, 0.03, 0.0, True, True),
             ("S03_ox06", 0.03, 0.03, 0.6, True, True),
             ("S03_ox06_nokill", 0.03, 0.03, 0.6, True, False),
             ("S03_ox09", 0.03, 0.03, 0.9, True, True)]
    for pk in ["A", "B", "C", "E"]:
        base_P = build_profile_random(pk, n=200)
        bp = profile_bp(pk)
        results["V14_P2_profiles_5on2off"][pk] = {}
        for name, f_S, d, eo, enS, okill in arms2:
            s, _ = run_arm(base_P, bp, f_S, d, eo, sched=3,
                           enable_S=enS, ox_kill_on=okill)
            s["scan"] = f"{pk}_{name}_5on2off"
            results["V14_P2_profiles_5on2off"][pk][name] = s
            total += s["n"]
            print(f"[{pk} {name} 5on2off] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} escS={s['escape_S_90d']:.3f} "
                  f"toxic={s['N_toxic_frac']:.3f}")

    # ---------- V14-R 停药反弹（90 天停药 -> 180 天，持续给药，n=200/臂） ----------
    print("=== V14-R rebound (stop at day 90) ===")
    results["V14_R_rebound"] = {}
    armsR = [("noS_triple", 0.0, 0.03, 0.0, False, True),
             ("S03_ox0", 0.03, 0.03, 0.0, True, True),
             ("S03_ox06", 0.03, 0.03, 0.6, True, True),
             ("S03_ox06_nokill", 0.03, 0.03, 0.6, True, False),
             ("S03_ox09", 0.03, 0.03, 0.9, True, True)]
    for pk in ["A", "B", "C", "E"]:
        base_P = build_profile_random(pk, n=200)
        bp = profile_bp(pk, stop_day=90.0)
        results["V14_R_rebound"][pk] = {}
        for name, f_S, d, eo, enS, okill in armsR:
            bp_arm = dict(bp)
            bp_arm["enable_S"] = enS
            bp_arm["ox_kill_on"] = okill
            P = dict(base_P)
            m = len(base_P["K"])
            P["eff_auto"] = np.full(m, 0.6)
            P["eff_fao"] = np.full(m, 0.6)
            P["eff_ox"] = np.full(m, eo)
            P["sched"] = np.full(m, 2, dtype=int)
            P["f_S"] = np.full(m, f_S)
            P["delta_SH"] = np.full(m, d)
            res = simulate_v14_batch(P, bp_arm)
            rb = rebound_metrics(res, bp_arm)
            rb["scan"] = f"{pk}_{name}_stop90"
            rb["n"] = m
            results["V14_R_rebound"][pk][name] = rb
            total += m
            print(f"[rebound {pk} {name}] closed90={rb['n_closed_90d']}/{m} "
                  f"rebound={rb['rebound_180d_among_closed']} "
                  f"S_dominant180={rb['S_dominant_180d_frac']:.3f} "
                  f"Smean180={rb['S_mean_180d']:.4f}")

    # ---------- V14-D delta_SH 敏感性（A、C 画像，f_S=3%, ox=0.6） ----------
    print("=== V14-D delta_SH sensitivity ===")
    results["V14_D_delta_sensitivity"] = {}
    for pk in ["A", "C"]:
        base_P = build_profile_random(pk, n=200)
        bp = profile_bp(pk)
        results["V14_D_delta_sensitivity"][pk] = {}
        for d in [0.01, 0.03, 0.05]:
            s, _ = run_arm(base_P, bp, 0.03, d, 0.6, sched=2)
            s["scan"] = f"{pk}_delta{d}"
            results["V14_D_delta_sensitivity"][pk][f"delta_{d}"] = s
            total += s["n"]
            print(f"[delta {pk} {d}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} escS={s['escape_S_90d']:.3f}")

    results["total_simulations_v14"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v14 =", total)
    return results


if __name__ == "__main__":
    main()
