"""
阈值糖代谢驯化疗法 — 第七轮研究（v07）：昼夜节律给药 + 间歇高剂量脉冲
================================================================================
定位：本文件是“假说 + 计算建模”研究的第七轮，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：肿瘤与正常组织的糖摄取存在昼夜节律差异（肿瘤节律紊乱、
正常组织节律完整），且正常细胞夜间增殖较少——只在肿瘤摄取高峰 /
正常摄取低谷时给药，或用短时高剂量脉冲冲过阈值后长假期恢复，
看时间维度能否解开 v1–v4 始终未打破的 K–毒性耦合。

与 v4 的关系（口径一致性，逐条注明）：
[V07-0] 基础 ODE 与 v1/v2/v3/v4 完全一致：H 高代谢克隆 / L 低代谢
        逃逸克隆 / N 正常增殖细胞；Hill 阈值抑制 + logistic 竞争 +
        H→L 突变；R_H=0.9/d, R_L=0.45/d, R_N=0.40/d；D=0.05；
        KCAP=K_N=1.0。终点定义与 v4 相同（90 天 H<0.15 且 <0.3×对照、
        L<0.15 为闭环；L≥0.15 且 L>H 为接管；毒性 = 30 天内 N 谷值
        <f1×N0 或 N30<f2×对照 N30；可耐受闭环 = 闭环且非毒性）。
        患者画像 A–F 的参数逐字沿用 v4（见 PROFILES）。
[V07-1] 三药基底：全部 v07 臂均为三药（糖 + 自噬抑制 + FAO 抑制，
        eff_auto=eff_fao=0.6），效应数学形式逐字沿用 v3/v4：
        FAO：alt_eff=alt*(1-0.7*E2f)，L 额外死亡 0.10*E2f，
        H 额外死亡 0.03*E2f；自噬：被抑制细胞额外死亡
        0.30*E2a*I；N 毒性线性叠加 (1-0.15*E2a-0.10*E2f)，下限截 0。
        这样本轮比较的是“给药时间表”本身，而不是换药——对照臂
        就是 v4 的三药持续给药与三药 5 给 2 停。
[V07-2] 昼夜节律（本轮新增，全部是假设，见参数表）：
        摄取率带 24 h 余弦节律：
          u_H(t) = 1.0  * (1 + A_H*cos(2π(t - φ_H))),  A_H = 0.30
          u_L(t) = uL0 * (1 + A_L*cos(2π(t - φ_H))),  A_L = 0.30
          u_N(t) = uN0 * (1 + A_N*cos(2π(t - φ_N))),  A_N = 0.50
        其中 t 以天为单位，φ_H = 0（肿瘤摄取峰锚定在 t=0 mod 1 天，
        绝对钟点任意，只相对相位有意义），φ_N = φ_H + Δφ，
        Δφ ∈ {0, 6, 12} 小时为扫描参数。
        设定依据与诚实标注：
          - 肿瘤糖酵解节律紊乱（振幅小，A_H=A_L=0.30）、正常组织
            节律完整（振幅大，A_N=0.50）：方向上有文献支持——
            哺乳动物外周组织存在昼夜节律的葡萄糖摄取 / 胰岛素
            敏感性节律，肿瘤时钟基因常失调；但“肿瘤 vs 正常摄取
            的振幅与相位差的具体数值”未见公开数据，按假设处理。
          - 正常细胞夜间增殖较少：作为背景动机，不单独建模
            r_N(t) 节律（只建模摄取节律这一个机制，保持检验
            干净）；这是本轮的局限，见报告。
        均值说明：余弦在一个周期内均值为 0，故连续给药臂的日均
        摄取与 v4 无节律模型相同——连续给药臂可直接与 v4 对照。
[V07-3] 给药方案（本轮新增；S 为血浆修饰糖，停药期按 k_elim 衰减，
        半衰期 0.5 天，与 v1–v4 相同；E2a/E2f 与糖药同开关）：
        (a) continuous：全程给药，剂量 S0=1.0。
        (b) continuous_norhythm：连续给药但振幅置 0（A_H=A_N=0），
            用于分离“节律本身”与“给药时间表”的效应。
        (c) 5on2off：每周给 5 天停 2 天（v4 最佳给药方式，A 画像
            可耐受闭环 31.6% 的对照基准）。
        (d) circadian：每天只在肿瘤摄取峰前后 3 h（共 6 h 窗口）
            给药，其余 18 h 停药。窗口中心固定在肿瘤峰 φ_H；
            Δφ=12 h 时窗口恰为正常摄取低谷（理想情形），Δφ=0 时
            窗口恰为正常摄取高峰（最坏情形），Δφ=6 h 居中。
        (e) pulse_Mx_Iyd：脉冲给药——每 I 天为一周期，前 1 天以
            M×S0 高剂量给药，后 I-1 天停药。扫描 M ∈ {1,2,3}，
            I ∈ {3,7,14} 天。脉冲 1 天的设定：胞内浓度时间常数
            1/k_c = 1 天，1 天足以让 C 冲过阈值；更短的脉冲在
            dt=0.05 天的分辨率下与 1 天脉冲无本质区别，故不另扫。
[V07-4] 时间分辨率：dt 从 v4 的 0.2 天收细到 0.05 天（1.2 h），
        否则 6 h 节律窗口只有 1 个积分步，无法分辨。T_END=90 天
        （主终点），快照日 0/7/14/30/60/90。
[V07-5] 画像随机抽样：与 v4 逐字相同（K~logU(0.05,1.0)，
        n~U(2,8)，uL~U(0.10,0.60)，uN~U(0.05,0.60)，
        alt~U(0,0.80)，cL~U(0.5,1.5)，mu~logU(1e-5,1e-2)；
        同一画像内各方案臂共用同一批 base_P（配对比较），种子
        与 v4 相同（20261206 + 画像偏移），故每画像前 100 例与
        v4 前 500 例的前 100 例是同一批参数——连续三药臂可与
        v4 直接核对。
[V07-6] 模拟规模：画像随机抽样 6 画像 × 11 方案 × 100 例 = 6600 次；
        确定性网格 216 次（节律网格 144 + 脉冲网格 72）；合计 6816 次。

诚实性声明（必读）：
- 模拟是理论验证，不是临床证据，更不是疗效证实。
- 节律振幅 / 相位差 / 脉冲时长全部是假设值，未见公开数据；
  结论是“在这一组假设下时间维度能否解耦”，不是“节律给药有效”。
- 不编造实验数据；阴性结果必须如实报告；不许为好看挑参数角落。
- 血浆半衰期 0.5 天、胞内清除 1/天这两个时间常数与 24 h 节律、
  6 h 窗口处于同一量级——模型先天就不利于节律给药（药物在
  停药期仍残留），这一点在报告中必须直说，而不是事后找补。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261206)

# ---------------- 基础参数（与 v1–v4 一致） ----------------
R_H = 0.9
R_L = 0.45
R_N = 0.40
D_H = 0.05
D_L = 0.05
D_N = 0.05
KCAP = 1.0
K_N = 1.0
K_C = 1.0
K_ELIM_STD = np.log(2) / 0.5   # 标准清除：半衰期 0.5 天
TAU2 = 0.5 / np.log(2)         # 第二药暴露时间常数（天）
BETA_A = 0.15                  # 自噬抑制对 N 的附加毒性系数（v2/v3/v4）
BETA_F = 0.10                  # FAO 抑制对 N 的附加毒性系数（v4 假设）
S0_STD = 1.0

# ---------------- 节律参数（V07-2，假设，未见公开数据） ----------------
A_H = 0.30   # 肿瘤摄取节律振幅（紊乱 → 小）
A_L = 0.30   # L 克隆同为肿瘤，振幅同 H
A_N = 0.50   # 正常组织摄取节律振幅（完整 → 大）
PHI_H = 0.0  # 肿瘤摄取峰相位（天；绝对钟点任意）

T_END = 90.0
DT = 0.05
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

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

# ---------------- 给药方案定义（V07-3） ----------------
# regimen: dict(kind, delta_h, dose_mult, interval_d, window_h, rhythm_on)
REGIMENS = {
    "continuous":            dict(kind="continuous",  delta_h=0.0, dose_mult=1.0, interval_d=None, window_h=None, rhythm_on=True),
    "continuous_norhythm":   dict(kind="continuous",  delta_h=0.0, dose_mult=1.0, interval_d=None, window_h=None, rhythm_on=False),
    "5on2off":               dict(kind="5on2off",     delta_h=0.0, dose_mult=1.0, interval_d=None, window_h=None, rhythm_on=True),
    "circadian_d0":          dict(kind="circadian",   delta_h=0.0, dose_mult=1.0, interval_d=None, window_h=6.0,  rhythm_on=True),
    "circadian_d6":          dict(kind="circadian",   delta_h=6.0, dose_mult=1.0, interval_d=None, window_h=6.0,  rhythm_on=True),
    "circadian_d12":         dict(kind="circadian",   delta_h=12.0, dose_mult=1.0, interval_d=None, window_h=6.0,  rhythm_on=True),
    "pulse_1x_7d":           dict(kind="pulse",       delta_h=0.0, dose_mult=1.0, interval_d=7.0,  window_h=None, rhythm_on=True),
    "pulse_2x_7d":           dict(kind="pulse",       delta_h=0.0, dose_mult=2.0, interval_d=7.0,  window_h=None, rhythm_on=True),
    "pulse_3x_7d":           dict(kind="pulse",       delta_h=0.0, dose_mult=3.0, interval_d=7.0,  window_h=None, rhythm_on=True),
    "pulse_2x_3d":           dict(kind="pulse",       delta_h=0.0, dose_mult=2.0, interval_d=3.0,  window_h=None, rhythm_on=True),
    "pulse_3x_14d":          dict(kind="pulse",       delta_h=0.0, dose_mult=3.0, interval_d=14.0, window_h=None, rhythm_on=True),
}


def hill(C, K, n):
    Cn = np.power(np.maximum(C, 0.0), n)
    Kn = np.power(K, n)
    return Cn / (Kn + Cn)


def dosing_on_and_mult(t, reg):
    """t: 标量天数。返回 (on: bool, dose_mult: float)。"""
    kind = reg["kind"]
    if kind == "continuous":
        return True, 1.0
    if kind == "5on2off":
        return (np.floor(t) % 7) < 5, 1.0
    if kind == "circadian":
        # 距肿瘤峰的小时距离（峰在每天 0 点）；窗口 ±window/2
        hour = (t * 24.0) % 24.0
        dist = min(hour, 24.0 - hour)
        return dist < reg["window_h"] / 2.0, 1.0
    if kind == "pulse":
        return (t % reg["interval_d"]) < 1.0, reg["dose_mult"]
    raise ValueError(kind)


def simulate_v07_batch(P, bp, reg):
    """向量化 Euler 积分（90 天，dt=0.05 天）。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu。
    bp: 公共参数：H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2。
    reg: REGIMENS 中的一条。
    返回快照与指标（含首 14 天逐小时诊断轨迹，供绘图/核查）。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL0 = P["u_L"]; uN0 = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = 0.6; eff_f = 0.6  # 三药固定药效（V07-1）
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    if reg["rhythm_on"]:
        aH, aL, aN = A_H, A_L, A_N
    else:
        aH, aL, aN = 0.0, 0.0, 0.0
    phi_N = PHI_H + reg["delta_h"] / 24.0  # 天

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

    # 诊断轨迹：只记第一例（m≥1），每步记 S / C_H / C_N / u_H / u_N
    diag_steps = int(14.0 / DT)
    diag_S = np.zeros(diag_steps + 1); diag_CH = np.zeros(diag_steps + 1)
    diag_CN = np.zeros(diag_steps + 1); diag_uH = np.zeros(diag_steps + 1)
    diag_uN = np.zeros(diag_steps + 1); diag_t = np.zeros(diag_steps + 1)
    diag_S[0] = S_cur[0]; diag_CH[0] = 0.0; diag_CN[0] = 0.0
    diag_uH[0] = 1.0 * (1 + aH * np.cos(2 * np.pi * (0.0 - PHI_H)))
    diag_uN[0] = uN0[0] * (1 + aN * np.cos(2 * np.pi * (0.0 - phi_N)))

    for step in range(1, NSTEP + 1):
        t = step * DT
        on, dmult = dosing_on_and_mult(t, reg)
        S_cur = np.where(on, dmult * S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        # 昼夜节律摄取（V07-2）
        uH_t = 1.0 * (1.0 + aH * np.cos(2 * np.pi * (t - PHI_H)))
        uL_t = uL0 * (1.0 + aL * np.cos(2 * np.pi * (t - PHI_H)))
        uN_t = uN0 * (1.0 + aN * np.cos(2 * np.pi * (t - phi_N)))
        CH += DT * (uH_t * S_cur - K_C * CH)
        CL += DT * (uL_t * S_cur - K_C * CL)
        CN += DT * (uN_t * S_cur - K_C * CN)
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
        if step <= diag_steps:
            diag_t[step] = t; diag_S[step] = S_cur[0]
            diag_CH[step] = CH[0]; diag_CN[step] = CN[0]
            diag_uH[step] = uH_t if np.ndim(uH_t) == 0 else uH_t[0]
            diag_uN[step] = uN_t[0]
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "N_trough": N_trough,
            "diag": {"t": diag_t, "S": diag_S, "CH": diag_CH,
                     "CN": diag_CN, "uH": diag_uH, "uN": diag_uN}}


def metrics_v07(res, bp, day=90):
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


def summarise_v07(name, res, bp):
    mm = metrics_v07(res, bp, 90)
    return {"scan": name, "n": int(len(res["H"][0])),
            "closure_90d": float(mm["closure"].mean()),
            "escape_90d": float(mm["L_take"].mean()),
            "H_suppressed_90d": float(mm["H_supp"].mean()),
            "N_toxic_frac": float(mm["toxic"].mean()),
            "tolerable_closure_90d": float(mm["tolerable_closure"].mean()),
            "H_mean_90d": float(mm["H"].mean()),
            "L_mean_90d": float(mm["L"].mean()),
            "N_trough_mean": float(res["N_trough"].mean())}


def build_profile_random(profile_key, n=100, seed=20261206):
    """与 v4 逐字相同的采样框与种子（V07-5）。"""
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


def selectivity_diagnostics():
    """解析诊断：给药窗口内的平均摄取比 u_H/u_N（uN0=0.2 为例），
    以及连续给药的日均比。用于解释节律窗口的理论上限。"""
    hours = np.arange(0, 24, 0.25)
    t = hours / 24.0
    uH = 1.0 * (1 + A_H * np.cos(2 * np.pi * (t - PHI_H)))
    out = {}
    for dphi in (0.0, 6.0, 12.0):
        phi_N = PHI_H + dphi / 24.0
        uN = 0.20 * (1 + A_N * np.cos(2 * np.pi * (t - phi_N)))
        ratio = uH / uN
        window = (np.minimum(hours, 24 - hours) < 3.0)  # 6 h 窗口，中心 0 点
        out[f"delta_{int(dphi)}h"] = {
            "mean_ratio_window_6h": float(ratio[window].mean()),
            "mean_ratio_24h": float(ratio.mean()),
            "max_ratio_24h": float(ratio.max()),
            "min_ratio_24h": float(ratio.min()),
            "mean_uH_window": float(uH[window].mean()),
            "mean_uN_window_rel": float((uN[window] / 0.20).mean()),
        }
    return out


def main():
    results = {"version": "v07_circadian_pulse",
               "regimens": {k: {kk: v for kk, v in reg.items()} for k, reg in REGIMENS.items()}}
    total = 0

    # ---------- 诊断：窗口选择比的理论上限 ----------
    results["selectivity_diagnostics_uN0_0.2"] = selectivity_diagnostics()
    print("selectivity:", json.dumps(results["selectivity_diagnostics_uN0_0.2"], indent=1))

    # ---------- 主实验：画像随机抽样，11 方案 × 6 画像 × 100 例 ----------
    results["profiles_random"] = {}
    diag_store = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=100)
        bp = profile_bp(pk)
        results["profiles_random"][pk] = {}
        for reg_name, reg in REGIMENS.items():
            res = simulate_v07_batch(base_P, bp, reg)
            s = summarise_v07(f"{pk}_{reg_name}", res, bp)
            results["profiles_random"][pk][reg_name] = s
            total += s["n"]
            if pk == "A" and reg_name in ("continuous", "circadian_d12", "pulse_3x_7d", "5on2off"):
                diag_store[f"A_{reg_name}"] = {k: v.tolist() for k, v in res["diag"].items()}
            print(f"[{pk} {reg_name}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")
    np.savez(os.path.join(OUTDIR, "v07_diag_trajectories.npz"),
             **{f"{k}_{kk}": np.array(vv) for k, d in diag_store.items() for kk, vv in d.items()})

    # ---------- 网格 1：节律网格（K × alt × Δφ），A/B/E/F 画像 ----------
    results["grid_circadian"] = {}
    for pk in ["A", "B", "E", "F"]:
        bp = profile_bp(pk)
        for K in (0.05, 0.15, 0.30):
            for alt in (0.0, 0.1, 0.2):
                Pg = {"K": np.full(1, K), "n": np.full(1, 4.0),
                      "u_L": np.full(1, 0.30), "u_N": np.full(1, 0.20),
                      "alt": np.full(1, alt), "c_L": np.full(1, 1.0),
                      "mu": np.full(1, 1e-3)}
                # 连续对照（每 K×alt 只跑一次，记在 K=格点下）
                res_c = simulate_v07_batch(Pg, bp, REGIMENS["continuous"])
                mm_c = metrics_v07(res_c, bp, 90)
                key_c = f"{pk}_K{K}_alt{alt}_continuous"
                results["grid_circadian"][key_c] = {
                    "n": 1, "closure_90d": bool(mm_c["closure"][0]),
                    "tolerable_closure_90d": bool(mm_c["tolerable_closure"][0]),
                    "escape_90d": bool(mm_c["L_take"][0]),
                    "toxic": bool(mm_c["toxic"][0])}
                total += 1
                for dphi in (0.0, 6.0, 12.0):
                    reg = dict(REGIMENS[f"circadian_d{int(dphi)}"])
                    res = simulate_v07_batch(Pg, bp, reg)
                    mm = metrics_v07(res, bp, 90)
                    key = f"{pk}_K{K}_alt{alt}_circadian_d{int(dphi)}"
                    results["grid_circadian"][key] = {
                        "n": 1, "closure_90d": bool(mm["closure"][0]),
                        "tolerable_closure_90d": bool(mm["tolerable_closure"][0]),
                        "escape_90d": bool(mm["L_take"][0]),
                        "toxic": bool(mm["toxic"][0])}
                    total += 1
        print(f"[grid_circadian {pk}] done")

    # ---------- 网格 2：脉冲网格，A/B/E/F 画像 ----------
    results["grid_pulse"] = {}
    for pk in ["A", "B", "E", "F"]:
        bp = profile_bp(pk)
        # (i) 剂量 × 间隔，固定 K=0.15, alt=0.1
        for mult in (1.0, 2.0, 3.0):
            for interval in (3.0, 7.0, 14.0):
                Pg = {"K": np.full(1, 0.15), "n": np.full(1, 4.0),
                      "u_L": np.full(1, 0.30), "u_N": np.full(1, 0.20),
                      "alt": np.full(1, 0.10), "c_L": np.full(1, 1.0),
                      "mu": np.full(1, 1e-3)}
                reg = dict(kind="pulse", delta_h=0.0, dose_mult=mult,
                           interval_d=interval, window_h=None, rhythm_on=True)
                res = simulate_v07_batch(Pg, bp, reg)
                mm = metrics_v07(res, bp, 90)
                results["grid_pulse"][f"{pk}_K0.15_alt0.1_pulse_{mult}x_{int(interval)}d"] = {
                    "n": 1, "closure_90d": bool(mm["closure"][0]),
                    "tolerable_closure_90d": bool(mm["tolerable_closure"][0]),
                    "escape_90d": bool(mm["L_take"][0]),
                    "toxic": bool(mm["toxic"][0])}
                total += 1
        # (ii) K × alt，固定脉冲 2x / 7 天
        for K in (0.05, 0.15, 0.30):
            for alt in (0.0, 0.1, 0.2):
                Pg = {"K": np.full(1, K), "n": np.full(1, 4.0),
                      "u_L": np.full(1, 0.30), "u_N": np.full(1, 0.20),
                      "alt": np.full(1, alt), "c_L": np.full(1, 1.0),
                      "mu": np.full(1, 1e-3)}
                reg = dict(kind="pulse", delta_h=0.0, dose_mult=2.0,
                           interval_d=7.0, window_h=None, rhythm_on=True)
                res = simulate_v07_batch(Pg, bp, reg)
                mm = metrics_v07(res, bp, 90)
                results["grid_pulse"][f"{pk}_K{K}_alt{alt}_pulse_2x_7d"] = {
                    "n": 1, "closure_90d": bool(mm["closure"][0]),
                    "tolerable_closure_90d": bool(mm["tolerable_closure"][0]),
                    "escape_90d": bool(mm["L_take"][0]),
                    "toxic": bool(mm["toxic"][0])}
                total += 1
        print(f"[grid_pulse {pk}] done")

    results["total_simulations_v07"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v07 =", total)
    return results


if __name__ == "__main__":
    main()
