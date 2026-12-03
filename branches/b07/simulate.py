"""
阈值糖代谢驯化疗法 — 分支 b07：v13 按癌种再分层（肺 / 肝 / 结直肠 / 前列腺）
========================================================================
定位：本文件是“假说 + 计算建模”研究的分支 b07，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

父版本：v13（基因型分层 KRAS/IDH/TP53）+ v16（v09 递送 × v13，R=4 档）。
基础模型逐字复用 v16：v4 三药 ODE（H/L/N，Hill 阈值 + logistic 竞争 +
H→L 突变）+ v13 基因型模块（g_up，K/alt/u_L/g_up/r_mult）+ v09 递送
（肿瘤侧 g_up·E_T，正常侧 E_N）。本分支全程只用 R=4 档（E_T=2, E_N=0.5，
转运体选择性上限，唯一有文献量级支撑的递送档）。

本分支唯一新增 [B07-1] 癌种分层 = 基因型混合比例 + 癌种级修正：
  癌种 = 该癌种人群的基因型构成（KRAS/IDH/TP53/WT 四类权重）×
         癌种级修正（生长乘子 r_cancer、K 乘子 K_mult、alt 平移 alt_shift、
         摄取乘子 gup_mult），修正只作用于肿瘤侧（r_mult 同 v13 只乘 rH/rL）。
  WT = “其他/野生型”基因型，取 v4 通用肿瘤采样框（K~logU(0.05,1.0)，
  alt~U(0,0.8)，u_L~U(0.10,0.60)，g_up=1，r_mult=1）——因为肺/肝/
  前列腺里大量患者不在 KRAS/IDH/TP53 三类之中，不设 WT 会把癌种
  构成强行塞进三类基因型，是比修正本身更大的失真。
  修正的数值（r_cancer / K_mult / alt_shift / gup_mult）全部是假设，
  只编码方向性判断（见 CANCERS 表逐项标注）；基因型构成权重是
  文献报道的突变频率量级（TCGA 等队列的常见报道值，四舍五入到
  0.05，未做精确流行病学估计）。

扫描设计（合计 63,200 次）：
  S1 主臂：4 癌种 × 6 画像 × 三药+R4 × 2 给药 × n=500 = 24,000
  S2 只混基因型（癌种修正全关）：4 癌种 × 6 画像 × 持续 × n=500 = 12,000
      —— S1−S2 = 癌种级修正的增量效应；S2 与基因型加权预测的吻合度
         是混合抽样机械本身的校验。
  S3 基因型对照（R4）：4 基因型 × 6 画像 × 2 给药 × n=500 = 24,000
      —— 用于算每个癌种的“基因型加权预测值”（Σ w_g × tol_g），与 S1
         对比回答“癌种分层是否比单纯基因型分层多提供信息”；同时复现
         v16 的 R4 数字（KRAS/IDH/TP53 三类）作复现核查。
  S4 最坏角落（配对）：4 癌种 × B/C 画像 × 持续 × {基线，最坏} × n=200
      = 3,200。最坏 = K×1.5、alt+0.15、药效×0.8、g_up×0.8、
      E_T×0.8、E_N×1.5、癌种生长×1.25（同批随机数配对）。
终点与 v13/v16 一致：90 天与 180 天闭环/逃逸/毒性/可耐受闭环；
n=500 时标准误 ≤2.2pp，只有 >5pp 的差异才当作结论。

诚实性声明：癌种构成权重与修正数值均无针对本假说分子的实测数据；
方向性判断有文献（见 CANCERS 表），数值按假设处理；不编造实验数据；
阴性结果与不适用癌种/画像如实报告。
作者：肿瘤代谢建模分支研究员（b07）；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数（与 v4/v09/v13 一致） ----------------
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

# 基因型参数逐字沿用 v13（数值按假设处理，见文件头）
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
    "TP53": dict(label="TP53_代谢灵活性高_燃料切换自如",
                 K_lo=0.10, K_hi=0.60, K_med=0.245,
                 alt_lo=0.20, alt_hi=0.85, alt_med=0.525,
                 uL_lo=0.15, uL_hi=0.55, uL_med=0.35,
                 g_up_lo=0.90, g_up_hi=1.20, g_up_med=1.05, r_mult=1.00),
}

# WT = “其他/野生型”：不在 KRAS/IDH/TP53 三类之中的患者，取 v4 通用肿瘤
# 采样框（见 v13 GENERIC）。K_med 为几何中位 sqrt(0.05×1.0)=0.224。
GENOTYPES["WT"] = dict(label="WT_其他_野生型_通用肿瘤",
                       K_lo=0.05, K_hi=1.0, K_med=0.224,
                       alt_lo=0.00, alt_hi=0.80, alt_med=0.40,
                       uL_lo=0.10, uL_hi=0.60, uL_med=0.35,
                       g_up_lo=1.00, g_up_hi=1.00, g_up_med=1.00,
                       r_mult=1.00)

GENO_OFF = {"KRAS": 101, "IDH": 202, "TP53": 303, "WT": 404}
PROF_OFF = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}
# ---------------- 癌种分层 [B07-1] ----------------
# weights: 该癌种人群的基因型构成（KRAS/IDH/TP53/WT，四舍五入到 0.05 的
# 文献报道量级，见 basis；不是精确流行病学估计）。
# r_cancer / K_mult / alt_shift / gup_mult: 癌种级修正，数值全部是假设，
# 只编码方向性判断（basis 栏逐项写清方向的文献依据与数值的假设性质）。
CANCERS = {
    "lung": dict(
        label="肺癌_非小细胞肺癌为主",
        weights={"KRAS": 0.30, "IDH": 0.02, "TP53": 0.50, "WT": 0.18},
        r_cancer=1.20, K_mult=0.90, alt_shift=0.05, gup_mult=1.10,
        basis="构成：NSCLC 腺癌 KRAS 约 25-30%、TP53 约 50%（TCGA 等队列常见"
              "报道量级），IDH 罕见；修正方向：NSCLC 倍增时间短于前列腺癌、"
              "FDG 高摄取（高糖酵解方向）——r_cancer=1.20、K_mult=0.90、"
              "gup_mult=1.10 的数值未见公开数据，按假设处理"),
    "liver": dict(
        label="肝癌_肝细胞癌为主",
        weights={"KRAS": 0.05, "IDH": 0.05, "TP53": 0.35, "WT": 0.55},
        r_cancer=1.10, K_mult=0.85, alt_shift=0.10, gup_mult=1.10,
        basis="构成：HCC 最常见突变是 TP53（约 30%），KRAS 罕见，IDH 在 HCC 中"
              "罕见（IDH 高频见于肝内胆管癌而非 HCC）；修正方向：HCC 分化差者"
              "FDG 高摄取、糖酵解强，谷氨酰胺/脂质代谢活跃——r_cancer=1.10、"
              "K_mult=0.85、alt_shift=+0.10、gup_mult=1.10 的数值未见公开数据，"
              "按假设处理"),
    "colorectal": dict(
        label="结直肠癌",
        weights={"KRAS": 0.40, "IDH": 0.02, "TP53": 0.50, "WT": 0.08},
        r_cancer=1.10, K_mult=0.95, alt_shift=0.00, gup_mult=1.05,
        basis="构成：结直肠癌 KRAS 约 40%、TP53 约 50-60%（TCGA 常见报道量级），"
              "IDH 罕见；修正方向：生长中快、糖酵解中等，修正幅度取最小——"
              "r_cancer=1.10、K_mult=0.95、gup_mult=1.05 的数值未见公开数据，"
              "按假设处理；alt_shift=0（无方向性判断，不设修正）"),
    "prostate": dict(
        label="前列腺癌",
        weights={"KRAS": 0.05, "IDH": 0.02, "TP53": 0.20, "WT": 0.73},
        r_cancer=0.65, K_mult=1.25, alt_shift=0.15, gup_mult=0.85,
        basis="构成：原发前列腺癌主要由 AR/ETS 融合驱动，KRAS/IDH 罕见，TP53 "
              "在转移性疾病中富集（约 20% 量级）；修正方向：前列腺癌倍增时间"
              "长、生长慢，FDG 摄取低（临床 FDG-PET 对前列腺癌不敏感，改用 "
              "PSMA 显像——这是方向性事实），脂质代谢相对活跃——r_cancer=0.65、"
              "K_mult=1.25、alt_shift=+0.15、gup_mult=0.85 的数值未见公开数据，"
              "按假设处理"),
}
CANCER_OFF = {"lung": 11, "liver": 23, "colorectal": 37, "prostate": 53}
GENO_KEYS = ["KRAS", "IDH", "TP53", "WT"]


# 递送档位 [V16-1]：R = E_T / E_N
DELIVERY = {
    "R1":  dict(E_T=1.0, E_N=1.0, R=1.0,  mech="无递送（v13 三药对照）"),
    "R4":  dict(E_T=2.0, E_N=0.5, R=4.0,  mech="v09 (a) 转运体选择性上限"),
    "R10": dict(E_T=5.0, E_N=0.5, R=10.0, mech="v09 (b) 前药下限"),
    "R25": dict(E_T=5.0, E_N=0.2, R=25.0, mech="v09 (b) 前药上限"),
}
DELIVERY_ORDER = ["R1", "R4", "R10", "R25"]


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


def simulate_batch(P, bp):
    """向量化 Euler 积分（180 天）：v4 三药 + v09 递送 + v13 基因型。
    P: K, n, u_L, u_N, alt, c_L, mu, g_up, eff_auto, eff_fao, sched,
       E_T, E_N。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    g_up = P["g_up"]
    eff_a = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f = P["eff_fao"] * bp.get("eff_scale", 1.0)
    sched = P["sched"].astype(int)
    E_T = P["E_T"]; E_N = P["E_N"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rm = bp.get("r_mult", 1.0)  # [V13-2b] 只作用于肿瘤 rH/rL；
    # b07: 癌种臂的 r_mult 是逐例数组（基因型×癌种），此处逐例相乘。
    rm = np.asarray(rm, dtype=float)
    rH = R_H * rs * rm; rL = R_L * rs * rm; rN = R_N * rs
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
        # [V16-1] 递送 × 基因型：肿瘤侧 g_up*E_T，正常侧 E_N
        CH += DT * (g_up * E_T * S_cur - K_C * CH)
        CL += DT * (uL * g_up * E_T * S_cur - K_C * CL)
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
    return {"closure": closure, "H_supp": H_supp, "L_take": L_take,
            "toxic": toxic, "tolerable_closure": closure & (~toxic),
            "H": H, "L": L, "Hc": Hc}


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
    # 180 天崩塌：可耐受闭环保留率与跌幅
    t90 = out["tolerable_closure_90d"]; t180 = out["tolerable_closure_180d"]
    out["tol_retention_180_over_90"] = float(t180 / t90) if t90 > 0 else None
    out["tol_drop_pp_90_to_180"] = float((t90 - t180) * 100)
    out["closure_drop_pp_90_to_180"] = float(
        (out["closure_90d"] - out["closure_180d"]) * 100)
    return out


def build_random(profile_key, genotype_key, n, seed=20261216):
    g = GENOTYPES[genotype_key]
    r = np.random.default_rng(seed + GENO_OFF[genotype_key] + PROF_OFF[profile_key])
    K = np.exp(r.uniform(np.log(g["K_lo"]), np.log(g["K_hi"]), n))
    nn = r.uniform(2.0, 8.0, n)
    uL = r.uniform(g["uL_lo"], g["uL_hi"], n)
    uN = r.uniform(0.05, 0.60, n)
    alt = r.uniform(g["alt_lo"], g["alt_hi"], n)
    cL = r.uniform(0.5, 1.5, n)
    mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
    g_up = r.uniform(g["g_up_lo"], g["g_up_hi"], n)
    return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
            "c_L": cL, "mu": mu, "g_up": g_up}


def build_cancer_random(profile_key, cancer_key, n, seed=20261207, modifiers=True):
    """按癌种抽样：先按 weights 抽每例患者的基因型，再按该基因型分布抽
    K/alt/u_L/g_up（与 v13 build_random 同分布）；然后施加癌种级修正：
    K *= K_mult（截断到 [0.02, 1.20]），alt += alt_shift（截断到 [0, 0.95]），
    g_up *= gup_mult；生长乘子 = 基因型 r_mult × 癌种 r_cancer（见
    profile_bp_cancer，只作用于肿瘤 rH/rL）。modifiers=False 时修正全关，
    用于 S2“只混基因型”对照。返回 P 与每例的基因型标签（供敏感性用）。"""
    c = CANCERS[cancer_key]
    r = np.random.default_rng(seed + CANCER_OFF[cancer_key] + PROF_OFF[profile_key])
    keys = GENO_KEYS
    w = np.array([c["weights"][k] for k in keys], dtype=float)
    w = w / w.sum()
    geno_idx = r.choice(len(keys), size=n, p=w)
    K = np.empty(n); nn = r.uniform(2.0, 8.0, n)
    uL = np.empty(n); uN = r.uniform(0.05, 0.60, n)
    alt = np.empty(n); cL = r.uniform(0.5, 1.5, n)
    mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
    g_up = np.empty(n); r_mult_g = np.empty(n)
    for i, gk in enumerate(keys):
        m = geno_idx == i
        g = GENOTYPES[gk]
        cnt = int(m.sum())
        if cnt == 0:
            continue
        K[m] = np.exp(r.uniform(np.log(g["K_lo"]), np.log(g["K_hi"]), cnt))
        uL[m] = r.uniform(g["uL_lo"], g["uL_hi"], cnt)
        alt[m] = r.uniform(g["alt_lo"], g["alt_hi"], cnt)
        g_up[m] = r.uniform(g["g_up_lo"], g["g_up_hi"], cnt)
        r_mult_g[m] = g["r_mult"]
    if modifiers:
        K = np.clip(K * c["K_mult"], 0.02, 1.20)
        alt = np.clip(alt + c["alt_shift"], 0.0, 0.95)
        g_up = g_up * c["gup_mult"]
    P = {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
         "c_L": cL, "mu": mu, "g_up": g_up}
    geno = np.array([keys[i] for i in geno_idx])
    return P, geno, r_mult_g


def profile_bp_cancer(profile_key, r_mult_total):
    """画像 bp，r_mult = 基因型 r_mult × 癌种 r_cancer（肿瘤侧专用）。"""
    prof = PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "r_mult": r_mult_total,
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}


def run_cancer_arm(P, r_mult_g, cancer_key, profile_key, sched,
                   eff_scale=1.0, et_mult=1.0, en_mult=1.0, r_extra=1.0):
    """癌种臂：r_mult 因人而异（基因型×癌种），故不能用标量 bp；把每例的
    r_mult 写进 bp 之前先把 P 按基因型分组跑——这里用向量化技巧：r_mult
    是逐例数组，simulate_batch 的 rH/rL 支持数组 rs 但 rm 是标量；因此
    本函数把 r_mult_total 折进每例的 r_scale 等价写法不可行，改为直接在
    此处调用 simulate_batch 的变体：把 rm 写成数组。simulate_batch 取
    bp["r_mult"] 时若为数组则逐例相乘（见下方对 simulate_batch 的补丁）。"""
    c = CANCERS[cancer_key]
    rm_total = r_mult_g * c["r_cancer"] * r_extra
    bp = profile_bp_cancer(profile_key, rm_total)
    if eff_scale != 1.0:
        bp = dict(bp, eff_scale=eff_scale)
    d = DELIVERY["R4"]
    Pc = dict(P)
    Pc["eff_auto"] = np.full(len(P["K"]), 0.6)
    Pc["eff_fao"] = np.full(len(P["K"]), 0.6)
    Pc["sched"] = np.full(len(P["K"]), sched, dtype=int)
    Pc["E_T"] = np.full(len(P["K"]), d["E_T"] * et_mult)
    Pc["E_N"] = np.full(len(P["K"]), d["E_N"] * en_mult)
    res = simulate_batch(Pc, bp)
    return summarise("cancer_R4", res, bp), res, Pc, bp


def profile_bp(profile_key, genotype_key):
    prof = PROFILES[profile_key]
    r_mult = GENOTYPES[genotype_key]["r_mult"]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "r_mult": r_mult,
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}


def run_arm(base_P, bp, delivery_key, sched):
    d = DELIVERY[delivery_key]
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), d["E_T"])
    P["E_N"] = np.full(len(base_P["K"]), d["E_N"])
    res = simulate_batch(P, bp)
    return summarise(f"{delivery_key}_sched{sched}", res, bp), res, P


def main():
    results = {
        "branch": "b07",
        "parent": "v13 genotype stratification + v16 delivery R=4",
        "delivery_R4": {"E_T": 2.0, "E_N": 0.5, "R": 4.0,
                        "mech": "v09 (a) transporter-selectivity ceiling"},
        "cancers": {k: {"weights": v["weights"], "r_cancer": v["r_cancer"],
                        "K_mult": v["K_mult"], "alt_shift": v["alt_shift"],
                        "gup_mult": v["gup_mult"], "basis": v["basis"]}
                    for k, v in CANCERS.items()},
        "genotypes": {k: {kk: v[kk] for kk in
                          ("K_lo", "K_hi", "K_med", "alt_lo", "alt_hi",
                           "alt_med", "uL_lo", "uL_hi", "uL_med",
                           "g_up_lo", "g_up_hi", "g_up_med", "r_mult")}
                      for k, v in GENOTYPES.items()},
    }
    total = 0

    # ---------- S1 主臂：4 癌种 × 6 画像 × 三药+R4 × 2 给药，n=500 ----------
    results["main_cancer_R4"] = {}
    stored = {}
    for ck in ["lung", "liver", "colorectal", "prostate"]:
        results["main_cancer_R4"][ck] = {}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            P, geno, r_mult_g = build_cancer_random(pk, ck, n=500)
            results["main_cancer_R4"][ck][pk] = {}
            for sched in (2, 3):
                s, res, Pc, bp = run_cancer_arm(P, r_mult_g, ck, pk, sched)
                results["main_cancer_R4"][ck][pk][SCHED_NAMES[sched]] = s
                if (ck, pk, sched) in {("lung", "B", 2), ("prostate", "B", 2),
                                       ("liver", "C", 2), ("colorectal", "B", 3)}:
                    stored[(ck, pk, sched)] = (res, Pc, bp, geno)
                total += s["n"]
                print(f"[S1 {ck} {pk} {SCHED_NAMES[sched]}] tol90={s['tolerable_closure_90d']:.3f} "
                      f"tol180={s['tolerable_closure_180d']:.3f} closure90={s['closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} escape180={s['escape_180d']:.3f} "
                      f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- S2 只混基因型（癌种修正全关）：4 癌种 × 6 画像 × 持续，n=500 ----------
    results["mix_only_R4"] = {}
    for ck in ["lung", "liver", "colorectal", "prostate"]:
        results["mix_only_R4"][ck] = {}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            P, geno, r_mult_g = build_cancer_random(pk, ck, n=500, modifiers=False)
            # 修正全关：生长乘子也要关掉，用 r_extra=1/r_cancer 抵消
            # run_cancer_arm 内的 r_cancer 相乘，只剩基因型 r_mult。
            s, res, Pc, bp = run_cancer_arm(P, r_mult_g, ck, pk, 2,
                                            r_extra=1.0 / CANCERS[ck]["r_cancer"])
            results["mix_only_R4"][ck][pk] = s
            total += s["n"]
            print(f"[S2 mix-only {ck} {pk}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"tol180={s['tolerable_closure_180d']:.3f}", flush=True)

    # ---------- S3 基因型对照（R4）：4 基因型 × 6 画像 × 2 给药，n=500 ----------
    results["genotype_R4"] = {}
    for gk in ["KRAS", "IDH", "TP53", "WT"]:
        results["genotype_R4"][gk] = {}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            base_P = build_random(pk, gk, n=500, seed=20261207)
            bp = profile_bp(pk, gk)
            results["genotype_R4"][gk][pk] = {}
            for sched in (2, 3):
                s, res, P = run_arm(base_P, bp, "R4", sched)
                results["genotype_R4"][gk][pk][SCHED_NAMES[sched]] = s
                total += s["n"]
                print(f"[S3 {gk} {pk} {SCHED_NAMES[sched]}] tol90={s['tolerable_closure_90d']:.3f} "
                      f"tol180={s['tolerable_closure_180d']:.3f} toxic={s['N_toxic_frac']:.3f}",
                      flush=True)

    # ---------- 派生：基因型加权预测 vs 癌种实测（S1）与只混基因型（S2） ----------
    results["decomposition"] = {}
    for ck in ["lung", "liver", "colorectal", "prostate"]:
        w = CANCERS[ck]["weights"]
        results["decomposition"][ck] = {}
        for pk in ["A", "B", "C", "D", "E", "F"]:
            results["decomposition"][ck][pk] = {}
            for sched in ("continuous", "5on2off"):
                pred90 = sum(w[g] * results["genotype_R4"][g][pk][sched]["tolerable_closure_90d"]
                             for g in GENO_KEYS)
                pred180 = sum(w[g] * results["genotype_R4"][g][pk][sched]["tolerable_closure_180d"]
                              for g in GENO_KEYS)
                obs90 = results["main_cancer_R4"][ck][pk][sched]["tolerable_closure_90d"]
                obs180 = results["main_cancer_R4"][ck][pk][sched]["tolerable_closure_180d"]
                mix90 = results["mix_only_R4"][ck][pk]["tolerable_closure_90d"] \
                    if sched == "continuous" else None
                mix180 = results["mix_only_R4"][ck][pk]["tolerable_closure_180d"] \
                    if sched == "continuous" else None
                results["decomposition"][ck][pk][sched] = {
                    "genotype_weighted_pred_tol90": float(pred90),
                    "genotype_weighted_pred_tol180": float(pred180),
                    "cancer_observed_tol90": float(obs90),
                    "cancer_observed_tol180": float(obs180),
                    "modifier_effect_pp_90d": float((obs90 - pred90) * 100),
                    "modifier_effect_pp_180d": float((obs180 - pred180) * 100),
                    "mix_only_tol90": mix90,
                    "mix_only_tol180": mix180,
                    "mix_only_minus_pred_pp_90d":
                        float((mix90 - pred90) * 100) if mix90 is not None else None,
                    "mix_only_minus_pred_pp_180d":
                        float((mix180 - pred180) * 100) if mix180 is not None else None,
                    "modifier_effect_vs_mixonly_pp_90d":
                        float((obs90 - mix90) * 100) if mix90 is not None else None,
                }

    # ---------- S4 最坏角落（配对）：4 癌种 × B/C 画像 × 持续，n=200 ----------
    results["perturbation"] = {}
    for ck in ["lung", "liver", "colorectal", "prostate"]:
        results["perturbation"][ck] = {}
        for pk in ["B", "C"]:
            P, geno, r_mult_g = build_cancer_random(pk, ck, n=200, seed=20269907)
            results["perturbation"][ck][pk] = {}
            # 基线
            s0, _, _, _ = run_cancer_arm(P, r_mult_g, ck, pk, 2)
            # 最坏角落：K×1.5、alt+0.15、g_up×0.8、药效×0.8、E_T×0.8、
            # E_N×1.5、癌种生长×1.25（同批随机数配对）
            Pworst = dict(P, K=P["K"] * 1.5,
                          alt=np.minimum(P["alt"] + 0.15, 0.95),
                          g_up=P["g_up"] * 0.8)
            s1, _, _, _ = run_cancer_arm(Pworst, r_mult_g, ck, pk, 2,
                                          eff_scale=0.8, et_mult=0.8,
                                          en_mult=1.5, r_extra=1.25)
            results["perturbation"][ck][pk]["baseline"] = s0
            results["perturbation"][ck][pk]["worst_corner"] = s1
            total += s0["n"] + s1["n"]
            print(f"[S4 {ck} {pk}] base tol90={s0['tolerable_closure_90d']:.3f} "
                  f"tol180={s0['tolerable_closure_180d']:.3f} -> worst "
                  f"tol90={s1['tolerable_closure_90d']:.3f} "
                  f"tol180={s1['tolerable_closure_180d']:.3f}", flush=True)

    # ---------- 敏感性（复用 S1 已存臂，不另计模拟） ----------
    results["sensitivity"] = {}
    for key, (res, P, bp, geno) in stored.items():
        ck, pk, sched = key
        sens = {}
        for day in (90, 180):
            mm = metrics(res, bp, day)
            sens[f"day{day}"] = {}
            for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu", "g_up"]:
                x = P[pname].astype(float)
                rc, _ = spearmanr(x, mm["closure"].astype(float))
                rt, _ = spearmanr(x, mm["toxic"].astype(float))

                def _clean(v):
                    return None if (v is None or (isinstance(v, float) and np.isnan(v))) else float(v)
                sens[f"day{day}"][pname] = {"spearman_closure": _clean(rc),
                                            "spearman_N_toxic": _clean(rt)}
        results["sensitivity"][f"{ck}_{pk}_{SCHED_NAMES[sched]}"] = sens

    # ---------- 绘图备份 ----------
    np.savez(os.path.join(OUTDIR, "b07_data.npz"),
             **{f"tol90_{ck}_{pk}_{sch}": np.array(
                 [results["main_cancer_R4"][ck][pk][sch]["tolerable_closure_90d"]])
                for ck in ["lung", "liver", "colorectal", "prostate"]
                for pk in ["A", "B", "C", "D", "E", "F"]
                for sch in ("continuous", "5on2off")},
             **{f"tol180_{ck}_{pk}_{sch}": np.array(
                 [results["main_cancer_R4"][ck][pk][sch]["tolerable_closure_180d"]])
                for ck in ["lung", "liver", "colorectal", "prostate"]
                for pk in ["A", "B", "C", "D", "E", "F"]
                for sch in ("continuous", "5on2off")})

    results["total_simulations_b07"] = int(total)
    results["model_changes"] = [
        "B07-1 cancer stratification = genotype mixture weights + cancer-level "
        "modifiers (r_cancer/K_mult/alt_shift/gup_mult), tumour-side only; "
        "numeric modifier values assumed (directions literature-based)",
        "WT genotype added = v4 generic tumour sampling frame",
        "All arms triple drug + delivery R4 (E_T=2, E_N=0.5); 90d and 180d endpoints",
        "S1 main 4 cancers x 6 profiles x 2 schedules n=500 (24,000)",
        "S2 mix-only (modifiers off) 4 x 6 continuous n=500 (12,000)",
        "S3 genotype R4 control 4 genotypes x 6 profiles x 2 schedules n=500 (24,000)",
        "S4 paired worst corner 4 cancers x B/C continuous n=200 x2 (3,200)",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b07 =", total)
    return results


if __name__ == "__main__":
    main()
