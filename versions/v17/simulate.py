"""
阈值糖代谢驯化疗法 — v17：脂质代谢——脂肪酸合酶（FASN）抑制 + 阈值糖药
================================================================================
定位：本文件是“假说 + 计算建模”研究的第 17 个版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：肿瘤增殖需要大量新膜脂质、高度依赖从头合成（FASN），正常细胞
多从饮食摄取脂质；FASN 抑制堵“合成”，与糖药的阈值刹车联用，看是协同
（刹车变杀伤 / 脂质受阻反馈加深糖抑制）还是重复（糖药刹车后脂质需求下降，
FASN 无事可做），并与 v4 的 FAO 抑制（堵“氧化”）直接对照。

继承（与 v4 逐字一致，复现核查见 main 末尾打印）：
- 基础 ODE：H/L/N 三群 + Hill 阈值抑制 + logistic 竞争 + H->L 突变；
  R_H=0.9/d, R_L=0.45/d, R_N=0.40/d, D=0.05, KCAP=K_N=1.0, dt=0.2, 至 180 天。
- 六类患者画像 A-F（r_scale/H0/L0/N0/毒性阈值/清除）逐字沿用 round4。
- 画像随机抽样：K ~ loguniform(0.05, 1.0), n ~ U(2, 8)，种子与画像偏移量
  与 round4 相同（seed 20261206 + A11/B23/C37/D41/E53/F67），使同一画像
  的同一批随机抽样与 v4 三药臂逐例对应，可直接对照。新增 lip_up 在
  全部 v4 参数抽完之后再抽，不改变 K/n/u_L/u_N/alt/c_L/mu 的抽样序列。
- 终点：90 天闭环 H<0.15 且 H<0.3×对照、L 未接管（L>=0.15 且 L>H 为逃逸）；
  毒性 = 30 天内 N 谷值 < f1×N0 或 N30 < f2×对照 N30；可耐受闭环 = 闭环且非毒性。
- 自噬抑制（v3/v4 形式）：附加死亡 0.30*E2a*I；FAO（v4）：alt 降为
  alt*(1-0.7*E2f)，L/H 附加死亡 0.10/0.03*E2f；N 生长率 ×(1-0.15*E2a-0.10*E2f)。

新增机制 [V17-1] 脂质合成模块（全部系数均为假设，来源见报告 §2）：
- 每克隆设膜脂质池 Q_H、Q_L（归一化，Q0 为无药稳态）：
    dQ_X/dt = SYN * synth_factor - (CON * r_X * (1 - I_X) + K_MAINT) * Q_X
  SYN=0.45/d，CON=0.5，K_MAINT=0.05/d（膜周转基线消耗，假设）。
  无药稳态 Q0_X = SYN / (CON*r_X + K_MAINT)；r_scale=1 时 Q0_H=1.0、Q0_L=2.0
  （慢生长克隆脂质更充裕——模型内生结果，不是外加假设）。
  Q 上限截断在 2*Q0_X（细胞不会无限囤脂，多余脂质外排/储存，假设）。
- 合成因子 synth_factor = (1-lip_up)*(1 - eff_fasn*E_f) + lip_up：
  lip_up 为外源（膳食/微环境）脂质摄取占比，画像抽样 lip_up ~ U(0, 0.4)，
  网格固定 0.20。lip_up 是 FASN 抑制的真实逃逸路：肿瘤也能吃现成脂质。
- 脂质充足因子 f_X = [Q_X/(Q_X+K_LIP)] / [Q0_X/(Q0_X+K_LIP)]，K_LIP=0.3
  （假设）；无药时 f_X=1。H、L 的增殖率再乘 f_X，与糖阈值刹车 (1-I_X)
  相乘——即任务要求的“第二重抑制”。注意内生张力：糖药把 (1-I_X) 压
  低时脂质消耗也下降，Q 回升、f_X 回升，FASN 的作用被糖药自己削弱
  （协同 vs 重复的判据就在这里，不预设答案）。
- [V17-2] 反馈 (b)：脂质合成受阻反馈加深糖抑制，
    I_eff_X = min(I_X * (1 + PHI * E_f), 1)，PHI=0.25（主模型，假设），
  作用于 H、L、N 三群（细胞内在反馈）。分解臂 PHI=0。
- [V17-3] 饥饿致死诊断臂（主模型不开，只作分解）：脂质池跌破临界
  Qcrit=0.3 时附加死亡 k_starve*E_f*(Qcrit-Q)/Qcrit，k_starve=0.30/d
  （假设）。用于检验想法 (a)“刹车变杀伤”是否必须靠杀伤项才成立。
- FASN 暴露 E_f：一阶趋近目标 eff_fasn，tau2 = 0.5/ln2 天（与 v2/v3/v4
  第二药相同量级假设；真实 FASN 抑制剂药代未知，denifanstat 为口服
  每日一次，见报告）。
- 正常细胞 N 的 FASN 毒性（独立系数，假设）：N 生长率因子再减
  beta_fasn*E_f，beta_fasn=0.20（主模型；介于自噬 0.15 与铁死亡 0.25
  之间——肝/脂肪组织依赖从头合成，但全身 FASN 抑制在 MASH IIb 期
  50 mg QD 下药物相关不良事件仅 1-2 级，见报告；定量值未见公开数据，
  按假设处理）。D 画像（肝功能不全）beta_fasn×1.5=0.30（假设：肝脏
  是从头合成最活跃的正常组织）。低毒敏感性臂 beta_fasn=0.10。
  N 不设脂质池，毒性只走该系数（任务要求的形式）。
- 毒性叠加：N 生长率 ×(1 - 0.15*E2a - 0.10*E2f - beta_fasn*E_f)，
  下限截断在 0（v4 线性叠加形式，假设）。

对照设计（本轮的核心）：
- 主对照：糖+FASN（dual_fasn，eff 0.6）vs 糖+FAO（dual_fao，eff 0.6，
  v4 形式逐字复用）vs 糖+自噬（dual_auto，eff 0.6）——同药效、同给药，
  差异只剩“堵合成 vs 堵氧化 vs 刹住就杀”。
- 三药对照：糖+自噬+FASN（triple_fasn）vs v4 三药（糖+自噬+FAO，
  triple_v4）；另设糖+FASN+FAO（fasn_fao，无自噬）看两条脂质路是否重复。
- FASN 单药臂（fasn_only，无糖药）：FASN 自己能打多少。
- 分解臂：triple_fasn 的 PHI=0（无反馈）、dual_fasn 的 k_starve=0.30
  （加饥饿致死），以及 beta_fasn=0.10（低毒变体）。
- 基准复现：v4 三药臂应逐数复现 round4 报告值（见 main 打印的复现核查）。

参数来源总表见 version_report.md §2；凡写“假设”的参数均未见公开定量数据。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

SEED = 20261206
rng = np.random.default_rng(SEED)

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
BETA_A = 0.15   # 自噬抑制对 N 的附加毒性系数（v2/v3/v4 沿用，假设）
BETA_F = 0.10   # FAO 抑制对 N 的附加毒性系数（v4 沿用，假设）
BETA_FASN = 0.20  # [V17-1] FASN 抑制对 N 的附加毒性系数，主模型（假设）
# [V17-1] 脂质池参数（全部假设）
SYN_LIP = 0.45   # 脂质合成流入 /d（归一化单位）
CON_LIP = 0.5    # 增殖相关的脂质消耗系数
K_MAINT = 0.05   # 膜周转基线消耗 /d
K_LIP = 0.3      # 脂质充足因子的半饱和常数
PHI_FB = 0.25    # [V17-2] 脂质受阻反馈加深糖抑制的系数（主模型）
Q_CRIT = 0.3     # [V17-3] 饥饿致死临界脂质池
K_STARVE = 0.30  # [V17-3] 饥饿致死系数 /d（仅诊断臂）
S0_STD = 1.0

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]
SCHED_NAMES = {0: "7d", 1: "14d", 2: "continuous", 3: "5on2off", 4: "7on7off"}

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
# D 画像肝脏从头合成依赖更高，beta_fasn 乘子（假设）
BETA_FASN_MULT = {"A": 1.0, "B": 1.0, "C": 1.0, "D": 1.5, "E": 1.0, "F": 1.0}


def hill(C, K, n):
    Cn = np.power(np.maximum(C, 0.0), n)
    Kn = np.power(K, n)
    return Cn / (Kn + Cn)


def sched_on(t, code):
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


def simulate_v17_batch(P, bp):
    """向量化 Euler 积分（180 天）。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu, lip_up,
       eff_auto, eff_fao, eff_fasn, sched, phi, k_starve。
    bp: 本批公共参数：H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2,
        sugar_on(bool), beta_fasn, debulk_*（未用，保留接口）。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    lip_up = P["lip_up"]
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]; eff_s = P["eff_fasn"]
    phi = P["phi"]; k_starve = P["k_starve"]
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    sugar_on = bp.get("sugar_on", True)
    beta_fasn = bp.get("beta_fasn", BETA_FASN)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    # 脂质池无药稳态（每批按 r_scale 算）与上限
    Q0H = SYN_LIP / (CON_LIP * rH + K_MAINT)
    Q0L = SYN_LIP / (CON_LIP * rL + K_MAINT)
    QcapH = 2.0 * Q0H; QcapL = 2.0 * Q0L
    fH0 = Q0H / (Q0H + K_LIP); fL0 = Q0L / (Q0L + K_LIP)

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    QH = Q0H.copy(); QL = Q0L.copy()
    E2a = np.zeros(m); E2f = np.zeros(m); Efs = np.zeros(m)
    S_cur = np.full(m, S0 if sugar_on else 0.0)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)
    QcH = Q0H.copy(); QcL = Q0L.copy()

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_QH = np.zeros((nsnap, m)); snap_QL = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    snap_QH[0] = QH; snap_QL[0] = QL
    N_trough = N.copy()
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        if sugar_on:
            S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        else:
            S_cur = np.zeros(m)
        E2a = E2a + (DT / TAU2) * (np.where(on & sugar_on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on & sugar_on, eff_f, 0.0) - E2f)
        Efs = Efs + (DT / TAU2) * (np.where(on, eff_s, 0.0) - Efs)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH_raw = hill(CH, K, n); IL_raw = hill(CL, K, n); IN_raw = hill(CN, K, n)
        # [V17-2] 反馈：脂质受阻加深糖抑制
        IH = np.minimum(IH_raw * (1.0 + phi * Efs), 1.0)
        IL = np.minimum(IL_raw * (1.0 + phi * Efs), 1.0)
        IN = np.minimum(IN_raw * (1.0 + phi * Efs), 1.0)
        # [V17-1] 脂质池：合成因子含外源摄取逃逸
        synth_factor = (1.0 - lip_up) * (1.0 - Efs) + lip_up
        dQH = SYN_LIP * synth_factor - (CON_LIP * rH * (1.0 - IH) + K_MAINT) * QH
        dQL = SYN_LIP * synth_factor - (CON_LIP * rL * (1.0 - IL) + K_MAINT) * QL
        QH = np.minimum(np.maximum(QH + DT * dQH, 0.0), QcapH)
        QL = np.minimum(np.maximum(QL + DT * dQL, 0.0), QcapL)
        fH = (QH / (QH + K_LIP)) / fH0
        fL = (QL / (QL + K_LIP)) / fL0
        # 对照组脂质池（无药：I=0, Efs=0，Q 恒为 Q0，仍积分以防数值漂移）
        dQcH = SYN_LIP - (CON_LIP * rH + K_MAINT) * QcH
        dQcL = SYN_LIP - (CON_LIP * rL + K_MAINT) * QcL
        QcH = np.minimum(np.maximum(QcH + DT * dQcH, 0.0), QcapH)
        QcL = np.minimum(np.maximum(QcL + DT * dQcL, 0.0), QcapL)

        alt_eff = alt * (1.0 - 0.7 * E2f)                       # FAO（v4）
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH                 # FAO + 自噬
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        # [V17-3] 饥饿致死（仅诊断臂 k_starve>0）
        dH_extra = dH_extra + k_starve * Efs * np.clip((Q_CRIT - QH) / Q_CRIT, 0.0, 1.0)
        dL_extra = dL_extra + k_starve * Efs * np.clip((Q_CRIT - QL) / Q_CRIT, 0.0, 1.0)
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f - beta_fasn * Efs, 0.0)
        dH = rH * (1 - IH) * fH * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * fL * L * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H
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
            snap_QH[ptr] = QH; snap_QL[ptr] = QL
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "QH": snap_QH, "QL": snap_QL, "N_trough": N_trough}


def metrics_v17(res, bp, day):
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


def summarise_v17(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v17(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    out["QH_mean_90d"] = float(res["QH"][SNAP_DAYS.index(90)].mean())
    out["QL_mean_90d"] = float(res["QL"][SNAP_DAYS.index(90)].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    return out


def build_profile_random(profile_key, n=250, seed=SEED):
    """画像随机抽样：v4 抽样序列逐字保留，lip_up 最后追加抽取。"""
    _off = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}[profile_key]
    r = np.random.default_rng(seed + _off)
    K = np.exp(r.uniform(np.log(0.05), np.log(1.0), n))
    nn = r.uniform(2.0, 8.0, n)
    uL = r.uniform(0.10, 0.60, n)
    uN = r.uniform(0.05, 0.60, n)
    alt = r.uniform(0.0, 0.80, n)
    cL = r.uniform(0.5, 1.5, n)
    mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
    lip_up = r.uniform(0.0, 0.40, n)
    return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
            "c_L": cL, "mu": mu, "lip_up": lip_up}


def base_P_from_random(base, eff_auto=0.0, eff_fao=0.0, eff_fasn=0.0,
                       sched=2, phi=PHI_FB, k_starve=0.0):
    P = dict(base)
    m = len(base["K"])
    P["eff_auto"] = np.full(m, eff_auto)
    P["eff_fao"] = np.full(m, eff_fao)
    P["eff_fasn"] = np.full(m, eff_fasn)
    P["sched"] = np.full(m, sched, dtype=int)
    P["phi"] = np.full(m, phi)
    P["k_starve"] = np.full(m, k_starve)
    return P


def profile_bp(profile_key, sugar_on=True, beta_fasn=None):
    prof = PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
            "sugar_on": sugar_on,
            "beta_fasn": BETA_FASN * BETA_FASN_MULT[profile_key]
            if beta_fasn is None else beta_fasn}


# 方案定义：(eff_auto, eff_fao, eff_fasn, sugar_on)
REGIMENS = {
    "mono": (0.0, 0.0, 0.0, True),
    "dual_fao": (0.0, 0.6, 0.0, True),
    "dual_fasn": (0.0, 0.0, 0.6, True),
    "dual_auto": (0.6, 0.0, 0.0, True),
    "triple_v4": (0.6, 0.6, 0.0, True),
    "triple_fasn": (0.6, 0.0, 0.6, True),
    "fasn_fao": (0.0, 0.6, 0.6, True),
    "fasn_only": (0.0, 0.0, 0.6, False),
}


def run_arm(base_P, profile_key, regimen, sched=2, phi=PHI_FB,
            k_starve=0.0, beta_fasn=None):
    ea, ef, es, sugar_on = REGIMENS[regimen]
    P = base_P_from_random(base_P, ea, ef, es, sched, phi, k_starve)
    bp = profile_bp(profile_key, sugar_on=sugar_on, beta_fasn=beta_fasn)
    res = simulate_v17_batch(P, bp)
    return summarise_v17(f"{profile_key}_{regimen}_s{sched}", res, bp), res, P, bp


def main():
    results = {}
    total = 0

    # ---------- V17-G 网格 ----------
    # eff_fasn × K × alt × sched，固定其他参数；lip_up=0.20
    effs = [0.0, 0.3, 0.6, 0.9]
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.10, 0.20]
    scheds = [2, 3]
    rows = []
    for e in effs:
        for K in Ks:
            for a in alts:
                for s in scheds:
                    rows.append((e, K, a, s))
    arr = np.array(rows, dtype=float)
    grid_base = {"K": arr[:, 1], "n": np.full(len(arr), 4.0),
                 "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
                 "alt": arr[:, 2], "c_L": np.full(len(arr), 1.0),
                 "mu": np.full(len(arr), 1e-3),
                 "lip_up": np.full(len(arr), 0.20)}
    bp_grid = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
               "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70,
               "sugar_on": True, "beta_fasn": BETA_FASN}
    grid_out = {}
    grid_arms = ["mono", "dual_fasn", "dual_fao", "triple_v4",
                 "triple_fasn", "fasn_fao"]
    for arm in grid_arms:
        ea, ef, es, _ = REGIMENS[arm]
        # eff_fasn 由网格列决定（dual/triple 臂用网格 eff；mono/dual_fao/triple_v4 的 eff_fasn=0）
        es_col = arr[:, 0] if es > 0 else np.zeros(len(arr))
        P = base_P_from_random(grid_base, ea, ef, 0.0, 2, PHI_FB, 0.0)
        P["eff_fasn"] = es_col
        P["sched"] = arr[:, 3].astype(int)
        res = simulate_v17_batch(P, bp_grid)
        # 按 sched 分开汇总（持续 / 5给2停）
        grid_out[arm] = {}
        for s in (2, 3):
            msk = arr[:, 3] == s
            sub = {k: v[msk] if isinstance(v, np.ndarray) and len(v) == len(arr)
                   else v for k, v in res.items()}
            # res 的快照数组第一维是 snapshot，第二维是 m；需按 m 切片
            sub = {"H": res["H"][:, msk], "L": res["L"][:, msk],
                   "N": res["N"][:, msk], "Hc": res["Hc"][:, msk],
                   "L_c": res["L_c"][:, msk], "Nc": res["Nc"][:, msk],
                   "QH": res["QH"][:, msk], "QL": res["QL"][:, msk],
                   "N_trough": res["N_trough"][msk]}
            ssum = summarise_v17(f"grid_{arm}_s{s}", sub, bp_grid)
            grid_out[arm][f"sched{s}"] = ssum
            total += ssum["n"]
        print(f"[grid {arm}] cont tol90={grid_out[arm]['sched2']['tolerable_closure_90d']:.3f} "
              f"closure90={grid_out[arm]['sched2']['closure_90d']:.3f} "
              f"toxic={grid_out[arm]['sched2']['N_toxic_frac']:.3f} | "
              f"5on2off tol90={grid_out[arm]['sched3']['tolerable_closure_90d']:.3f}")
    # 网格按 K 分层（持续给药）：dual_fasn / dual_fao / triple_fasn / triple_v4
    grid_out["by_K_cont"] = {}
    for arm in ["mono", "dual_fasn", "dual_fao", "triple_v4", "triple_fasn", "fasn_fao"]:
        ea, ef, es, _ = REGIMENS[arm]
        es_col = arr[:, 0] if es > 0 else np.zeros(len(arr))
        P = base_P_from_random(grid_base, ea, ef, 0.0, 2, PHI_FB, 0.0)
        P["eff_fasn"] = es_col
        P["sched"] = np.full(len(arr), 2, dtype=int)
        res = simulate_v17_batch(P, bp_grid)
        mm = metrics_v17(res, bp_grid, 90)
        grid_out["by_K_cont"][arm] = {}
        for K in Ks:
            msk = (arr[:, 1] == K) & (arr[:, 3] == 2)
            grid_out["by_K_cont"][arm][f"K{K}"] = {
                "n": int(msk.sum()),
                "closure_90d": float(mm["closure"][msk].mean()),
                "tolerable_closure_90d": float(mm["tolerable_closure"][msk].mean()),
                "escape_90d": float(mm["L_take"][msk].mean()),
                "N_toxic_frac": float(mm["toxic"][msk].mean()),
            }
        total += 0  # 该分层是同一批网格的重切分，不重复计入总数
    # 网格按 eff_fasn 分层（持续，dual_fasn 臂）
    grid_out["by_eff_fasn_cont"] = {}
    ea, ef, es, _ = REGIMENS["dual_fasn"]
    P = base_P_from_random(grid_base, ea, ef, 0.0, 2, PHI_FB, 0.0)
    P["eff_fasn"] = arr[:, 0]
    P["sched"] = np.full(len(arr), 2, dtype=int)
    res = simulate_v17_batch(P, bp_grid)
    mm = metrics_v17(res, bp_grid, 90)
    for e in effs:
        msk = (arr[:, 0] == e) & (arr[:, 3] == 2)
        grid_out["by_eff_fasn_cont"][f"eff{e}"] = {
            "n": int(msk.sum()),
            "closure_90d": float(mm["closure"][msk].mean()),
            "tolerable_closure_90d": float(mm["tolerable_closure"][msk].mean()),
            "escape_90d": float(mm["L_take"][msk].mean()),
            "N_toxic_frac": float(mm["toxic"][msk].mean()),
            "QH_mean_90d": float(res["QH"][SNAP_DAYS.index(90)][msk].mean()),
        }
    # 网格分解臂（持续给药，eff=0.6）：phi=0 与饥饿致死
    grid_out["decomp_cont"] = {}
    for label, phi, ks in [("dual_fasn_phi0", 0.0, 0.0),
                           ("dual_fasn_kill", PHI_FB, K_STARVE),
                           ("triple_fasn_phi0", 0.0, 0.0)]:
        arm = "dual_fasn" if "dual" in label else "triple_fasn"
        ea, ef, es, _ = REGIMENS[arm]
        P = base_P_from_random(grid_base, ea, ef, 0.0, 2, phi, ks)
        P["eff_fasn"] = np.where(arr[:, 0] == 0.6, 0.6, arr[:, 0])
        P["eff_fasn"] = np.full(len(arr), 0.6)
        P["sched"] = np.full(len(arr), 2, dtype=int)
        res = simulate_v17_batch(P, bp_grid)
        ssum = summarise_v17(f"grid_{label}", res, bp_grid)
        grid_out["decomp_cont"][label] = ssum
        total += ssum["n"]
        print(f"[grid decomp {label}] closure90={ssum['closure_90d']:.3f} "
              f"tol90={ssum['tolerable_closure_90d']:.3f} toxic={ssum['N_toxic_frac']:.3f}")
    results["V17_G_grid"] = grid_out
    np.savez(os.path.join(OUTDIR, "v17_grid.npz"),
             grid_eff=arr[:, 0], grid_K=arr[:, 1], grid_alt=arr[:, 2],
             grid_sched=arr[:, 3])

    # ---------- V17-P 画像随机抽样（持续给药主分析，n=250/臂） ----------
    results["V17_P_profiles_continuous"] = {}
    stored = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=250)
        results["V17_P_profiles_continuous"][pk] = {}
        stored[pk] = {}
        for regimen in REGIMENS:
            s, res, P, bp = run_arm(base_P, pk, regimen, sched=2)
            results["V17_P_profiles_continuous"][pk][regimen] = s
            stored[pk][regimen] = (res, P, bp)
            total += s["n"]
            print(f"[{pk} {regimen} cont] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                  f"closure180={s['closure_180d']:.3f} QH90={s['QH_mean_90d']:.2f}")

    # ---------- V17-P2 画像 5给2停（A、B、C、E × dual_fasn / triple_fasn） ----------
    results["V17_P2_profiles_5on2off"] = {}
    for pk in ["A", "B", "C", "E"]:
        base_P = build_profile_random(pk, n=250)
        results["V17_P2_profiles_5on2off"][pk] = {}
        for regimen in ["dual_fasn", "triple_fasn", "triple_v4"]:
            s, res, P, bp = run_arm(base_P, pk, regimen, sched=3)
            results["V17_P2_profiles_5on2off"][pk][regimen] = s
            total += s["n"]
            print(f"[{pk} {regimen} 5on2off] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- V17-D 分解与敏感性（持续给药，n=250/臂） ----------
    results["V17_D_decomposition"] = {}
    # (a) phi=0：triple_fasn 在 A、C 画像
    for pk in ["A", "C"]:
        base_P = build_profile_random(pk, n=250)
        s, _, _, _ = run_arm(base_P, pk, "triple_fasn", sched=2, phi=0.0)
        results["V17_D_decomposition"][f"{pk}_triple_fasn_phi0"] = s
        total += s["n"]
        print(f"[decomp {pk} triple_fasn phi0] closure90={s['closure_90d']:.3f} "
              f"tol90={s['tolerable_closure_90d']:.3f}")
    # (b) 饥饿致死：dual_fasn + k_starve 在 A、C 画像
    for pk in ["A", "C"]:
        base_P = build_profile_random(pk, n=250)
        s, _, _, _ = run_arm(base_P, pk, "dual_fasn", sched=2, k_starve=K_STARVE)
        results["V17_D_decomposition"][f"{pk}_dual_fasn_kill"] = s
        total += s["n"]
        print(f"[decomp {pk} dual_fasn kill] closure90={s['closure_90d']:.3f} "
              f"tol90={s['tolerable_closure_90d']:.3f}")
    # (c) 低毒变体 beta_fasn=0.10：triple_fasn 在 A、E 画像
    for pk in ["A", "E"]:
        base_P = build_profile_random(pk, n=250)
        s, _, _, _ = run_arm(base_P, pk, "triple_fasn", sched=2, beta_fasn=0.10)
        results["V17_D_decomposition"][f"{pk}_triple_fasn_beta010"] = s
        total += s["n"]
        print(f"[decomp {pk} triple_fasn beta0.10] closure90={s['closure_90d']:.3f} "
              f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")
    # (d) lip_up=0（无外源脂质逃逸）vs 0.4（强逃逸）：triple_fasn 在 C 画像
    for pk, lip in [("C", 0.0), ("C", 0.4)]:
        base_P = build_profile_random(pk, n=250)
        base_P = dict(base_P, lip_up=np.full(250, lip))
        s, _, _, _ = run_arm(base_P, pk, "triple_fasn", sched=2)
        results["V17_D_decomposition"][f"{pk}_triple_fasn_lipup{lip}"] = s
        total += s["n"]
        print(f"[decomp {pk} triple_fasn lip_up={lip}] closure90={s['closure_90d']:.3f} "
              f"tol90={s['tolerable_closure_90d']:.3f}")

    # ---------- 敏感性（Spearman）：F 画像 triple_fasn 臂 + A 画像 ----------
    from scipy.stats import spearmanr
    results["V17_S_sensitivity"] = {}
    for pk in ["A", "F"]:
        res, P, bp = stored[pk]["triple_fasn"]
        mm = metrics_v17(res, bp, 90)
        sens = {}
        for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu", "lip_up"]:
            x = P[pname].astype(float)
            rc, _ = spearmanr(x, mm["closure"].astype(float))
            re_, _ = spearmanr(x, mm["L_take"].astype(float))
            rt, _ = spearmanr(x, mm["toxic"].astype(float))
            sens[pname] = {"spearman_closure_90d": float(rc),
                           "spearman_escape_90d": float(re_),
                           "spearman_N_toxic": float(rt)}
        results["V17_S_sensitivity"][pk] = sens

    # ---------- 基准复现核查：v4 三药臂 vs round4 报告 ----------
    results["reproduction_check_v4_triple"] = {
        "expected_round4": {
            "A": {"closure_90d": 1.000, "tolerable_90d": 0.254},
            "B": {"closure_90d": 0.772, "tolerable_90d": 0.244},
            "C": {"closure_90d": 0.612, "tolerable_90d": 0.122},
            "D": {"closure_90d": 0.716, "tolerable_90d": 0.136},
            "E": {"closure_90d": 0.764, "tolerable_90d": 0.122},
            "F": {"closure_90d": 0.680, "tolerable_90d": 0.150},
        },
        "v17_triple_v4_reproduced": {
            pk: {"closure_90d": results["V17_P_profiles_continuous"][pk]["triple_v4"]["closure_90d"],
                 "tolerable_90d": results["V17_P_profiles_continuous"][pk]["triple_v4"]["tolerable_closure_90d"]}
            for pk in ["A", "B", "C", "D", "E", "F"]
        },
        "note": "v17 的 triple_v4 臂与 v4 三药在数学上应完全一致（FASN eff=0 时脂质池"
                "恒为 Q0、f=1、反馈因子为 1）；差异只应来自 n=250 vs 500 的抽样波动 "
                "（二项标准误约 2-3 个百分点）。",
    }
    for pk in ["A", "B", "C", "D", "E", "F"]:
        got = results["V17_P_profiles_continuous"][pk]["triple_v4"]
        exp = results["reproduction_check_v4_triple"]["expected_round4"][pk]
        print(f"[repro {pk} triple_v4] closure90={got['closure_90d']:.3f} (v4 {exp['closure_90d']:.3f}) "
              f"tol90={got['tolerable_closure_90d']:.3f} (v4 {exp['tolerable_90d']:.3f})")

    results["total_simulations_v17"] = int(total)
    results["model_changes"] = [
        "V17-1 lipid pool Q_H/Q_L: synthesis SYN=0.45/d, consumption CON*r*(1-I)+K_MAINT, "
        "cap 2*Q0; sufficiency factor f_X multiplies growth together with (1-I_X); "
        "exogenous uptake lip_up rescues synthesis",
        "V17-2 feedback: I_eff = min(I*(1+PHI*E_f),1), PHI=0.25 main, 0 in decomposition",
        "V17-3 starvation kill diagnostic only: k_starve=0.30/d below Qcrit=0.3",
        "V17-4 N FASN toxicity beta_fasn=0.20 (D x1.5); low-tox sensitivity 0.10",
        "V17-5 head-to-head: dual_fasn vs dual_fao vs dual_auto; triple_fasn vs triple_v4; "
        "fasn_fao (both lipid routes, no autophagy); fasn_only",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v17 =", total)
    return results


if __name__ == "__main__":
    main()
