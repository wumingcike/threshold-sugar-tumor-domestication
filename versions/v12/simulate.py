"""
阈值糖代谢驯化疗法 — v12：铁死亡诱导（GPX4 抑制）+ 阈值糖药
================================================================
定位：本文件是“假说 + 计算建模”研究的第 12 版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：糖药刹住的细胞处于代谢应激、脂质过氧化防御可能已被削弱，
GPX4 抑制若只杀已被糖药抑制的细胞，就能像自噬抑制一样补上“只刹车不杀”
的短板；但铁死亡对正常组织（肾/脑/肝）也有毒，且肿瘤可经 FSP1 旁路代偿。

继承（与 v4 逐字一致，复现核查见 main 末尾打印）：
- 基础 ODE：H/L/N 三群 + Hill 阈值抑制 + logistic 竞争 + H->L 突变；
  R_H=0.9/d, R_L=0.45/d, R_N=0.40/d, D=0.05, KCAP=K_N=1.0, dt=0.2, 至 180 天。
- 六类患者画像 A-F（r_scale/H0/L0/N0/毒性阈值/清除）逐字沿用 round4。
- 画像随机抽样：K ~ loguniform(0.05, 1.0), n ~ U(2, 8)，种子与画像偏移量
  与 round4 相同（seed 20261206 + A11/B23/C37/D41/E53/F67），使同一画像
  的同一批随机抽样与 v4 三药臂逐例对应，可直接对照。
- 终点：90 天闭环 H<0.15 且 H<0.3×对照、L 未接管（L>=0.15 且 L>H 为逃逸）；
  毒性 = 30 天内 N 谷值 < f1×N0 或 N30 < f2×对照 N30；可耐受闭环 = 闭环且非毒性。
- 自噬抑制（v3/v4 形式）：附加死亡 0.30*E2a*I；FAO（v4）：alt 降为
  alt*(1-0.7*E2f)，L/H 附加死亡 0.10/0.03*E2f；N 生长率 ×(1-0.15*E2a-0.10*E2f)。

新增机制 [V12-1] 铁死亡模块（全部系数均为假设，来源见报告 §1.3）：
- 脂质过氧化水平 LPO_X = I_X（糖药抑制程度，0~1）：被糖药刹住越狠的细胞，
  脂质过氧化越高。这是本版本的核心假设——“代谢应激削弱过氧化防御”，
  未见针对本假说分子的公开定量数据，按假设处理。LPO 不设基线项：
  未被抑制的细胞（I~0）不被铁死亡杀伤，与自噬抑制“只杀被抑制细胞”
  的选择性形式完全平行，便于 head-to-head 对照。
- GPX4 抑制暴露 E_gpx：一阶趋近目标 eff_gpx，tau2 = 0.5/ln2 天（与 v2/v3/v4
  第二药相同量级假设；真实 GPX4 抑制剂药代未知）。
- 铁死亡杀伤（杀伤而非抑制）：dH += kF * E_gpx * I_H * (1-fsp1)，
  dL += kF * E_gpx * I_L * (1-fsp1)；kF = 0.30/d（主模型）。
  kF 取 0.30 是为了与自噬抑制的杀伤系数 0.30 逐字可比——不是实测值：
  RSL3/ML162 等 GPX4 抑制剂体外 potency 为 nM 级（文献量级，见报告），
  但 nM IC50 换算不成 ODE 死亡率 /d；0.30 是“同量级对照”假设。
  敏感性臂用 kF=0.60（翻倍）检验结论是否依赖该取值。
- FSP1 代偿：杀伤乘以 (1-fsp1)，fsp1 ∈ {0, 0.3, 0.6}（主扫描），
  另设 fsp1=0.9 极端臂。FSP1 是 GPX4 平行的脂质过氧化防御旁路
  （CoQ10 途径），文献定性成立（FSP1 抑制剂与 GPX4 抑制剂协同的
  体外/动物证据，见报告）；但“代偿掉百分之几杀伤”无公开定量换算，
  fsp1 取值按假设处理。fsp1 只作用于肿瘤 H/L 的杀伤，不作用于 N：
  肿瘤 FSP1 上调是肿瘤特异性代偿，正常组织 FSP1 水平不在本参数内，
  该不对称是保守假设（对铁死亡最不利：收益被吃掉、毒性不被吃掉），
  见报告 §4.3。
- 正常细胞 N 的铁死亡毒性（独立系数，两项，均为假设）：
  (a) 生长抑制：N 生长率 ×(1 - beta_ferro*E_gpx)，beta_ferro = 0.25/d
      （主模型；大于自噬 0.15、FAO 0.10——GPX4 全身敲除致死、肾小管
      与神经元 GPX4 依赖的文献定性依据，见报告；定量值未见公开数据，
      按假设处理）；
  (b) 直接死亡：dN 附加死亡 kF_N * E_gpx * I_N，kF_N = 0.15/d
      （主模型；取肿瘤杀伤系数的一半——正常细胞基线过氧化低于
      糖药抑制下的肿瘤细胞，按假设处理）。
  敏感性臂用低毒变体 beta_ferro=0.10、kF_N=0.05（乐观的正常组织豁免）
  检验 verdict 是否被这两个假设值单方面决定。
- 毒性叠加形式：N 生长率惩罚线性相加（v4 形式），下限截断在 0。

对照设计：
- 主对照：糖+GPX4（dual_ferro，eff 0.6）vs 糖+自噬（dual_auto，eff 0.6），
  同药效、同杀伤系数、同选择性形式——差异只剩 FSP1 代偿与 N 铁死亡毒性。
- 叠加臂：糖+自噬+GPX4（combo，fsp1=0.3 现实档）vs v4 三药（糖+自噬+FAO）。
- 基准复现：v4 三药臂应逐数复现 round4 报告值（见 main 打印的复现核查）。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261206)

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
# [V12-1] 铁死亡参数（主模型值，均为假设；来源见文件头与报告）
K_FERRO = 0.30      # 肿瘤铁死亡杀伤系数 /d（与自噬 0.30 同量级对照假设）
BETA_FERRO = 0.25   # GPX4 抑制对 N 生长的附加毒性系数（假设）
K_FERRO_N = 0.15    # N 铁死亡直接死亡系数 /d（假设，肿瘤系数的一半）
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
# v4 报告值（复现核查用）：画像 -> 三药持续给药 (闭环90, 可耐受闭环90)
V4_TRIPLE_CONT = {
    "A": (100.0, 25.4), "B": (77.2, 24.4), "C": (61.2, 12.2),
    "D": (71.6, 13.6), "E": (76.4, 12.2), "F": (68.0, 15.0),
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
    on = np.where(code == 0, t < 7.0, on)
    on = np.where(code == 1, t < 14.0, on)
    day = np.floor(t)
    on = np.where(code == 3, (day % 7) < 5, on)
    on = np.where(code == 4, (day % 14) < 7, on)
    return on


def simulate_batch(P, bp):
    """向量化 Euler 积分（180 天）。P 含 K,n,u_L,u_N,alt,c_L,mu,
    eff_auto, eff_fao, eff_ferro, fsp1, sched（均为数组）。
    bp 含 H0,L0,N0,k_elim,S0,r_scale,tox_f1,tox_f2, k_ferro,
    beta_ferro, k_ferro_N（后三者可覆盖主模型值做敏感性）。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]; eff_g = P["eff_ferro"]
    fsp1 = P["fsp1"]
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)
    kF = bp.get("k_ferro", K_FERRO)
    beta_g = bp.get("beta_ferro", BETA_FERRO)
    kFN = bp.get("k_ferro_N", K_FERRO_N)

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m); Eg = np.zeros(m)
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
        Eg = Eg + (DT / TAU2) * (np.where(on, eff_g, 0.0) - Eg)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)
        # [V12-1] 铁死亡杀伤：LPO=I；FSP1 代偿乘 (1-fsp1)；仅 H/L
        ferro_H = kF * Eg * IH * (1.0 - fsp1)
        ferro_L = kF * Eg * IL * (1.0 - fsp1)
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH + ferro_H
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL + ferro_L
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f - beta_g * Eg, 0.0)
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H
        # [V12-1] N 铁死亡：生长惩罚 beta_ferro*Eg + 直接死亡 kF_N*Eg*I_N
        dN = rN * tox_factor * (1 - IN) * N * (1 - N / K_N) - (D_N + kFN * Eg * IN) * N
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
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    return out


def build_profile_random(profile_key, n=500, seed=20261206):
    """与 round4 逐字相同的画像随机抽样（种子/偏移/采样框相同）。"""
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


# 方案定义：(eff_auto, eff_fao, eff_ferro, fsp1, bp_overrides)
REGIMENS = {
    "mono": (0.0, 0.0, 0.0, 0.0, {}),
    "dual_auto": (0.6, 0.0, 0.0, 0.0, {}),
    "dual_ferro_fsp0": (0.0, 0.0, 0.6, 0.0, {}),
    "dual_ferro_fsp03": (0.0, 0.0, 0.6, 0.3, {}),
    "dual_ferro_fsp06": (0.0, 0.0, 0.6, 0.6, {}),
    "triple_v4": (0.6, 0.6, 0.0, 0.0, {}),
    "combo_auto_ferro_fsp03": (0.6, 0.0, 0.6, 0.3, {}),
    # 敏感性臂（bp_overrides 覆盖铁死亡参数）
    "dual_ferro_fsp03_lowNtox": (0.0, 0.0, 0.6, 0.3,
                                  {"beta_ferro": 0.10, "k_ferro_N": 0.05}),
    "dual_ferro_fsp03_kF06": (0.0, 0.0, 0.6, 0.3, {"k_ferro": 0.60}),
    "dual_ferro_fsp09": (0.0, 0.0, 0.6, 0.9, {}),
    "dual_ferro_fsp03_eff09": (0.0, 0.0, 0.9, 0.3, {}),
}


def run_arm(profile_key, regimen, base_P, sched=2):
    ea, ef, eg, fsp1, over = REGIMENS[regimen]
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), ea)
    P["eff_fao"] = np.full(len(base_P["K"]), ef)
    P["eff_ferro"] = np.full(len(base_P["K"]), eg)
    P["fsp1"] = np.full(len(base_P["K"]), fsp1)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    bp = dict(profile_bp(profile_key)); bp.update(over)
    res = simulate_batch(P, bp)
    return summarise(f"{profile_key}_{regimen}_sched{sched}", res, bp), res, P


def main():
    results = {}
    total = 0

    # ---------- G1 铁死亡网格 ----------
    # eff_gpx 0/0.3/0.6/0.9 × fsp1 0/0.3/0.6 × K 0.05/0.15/0.30
    #   × alt 0/0.1/0.2 × 给药 持续/5给2停；r=1.0, n=4, uL=0.30, uN=0.20
    effs = [0.0, 0.3, 0.6, 0.9]
    fsps = [0.0, 0.3, 0.6]
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.10, 0.20]
    scheds = [2, 3]
    rows = []
    for eg in effs:
        for fp in fsps:
            for K in Ks:
                for a in alts:
                    for s in scheds:
                        rows.append((eg, fp, K, a, s))
    arr = np.array(rows, dtype=float)
    Pg = {"K": arr[:, 2], "n": np.full(len(arr), 4.0),
          "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
          "alt": arr[:, 3], "c_L": np.full(len(arr), 1.0),
          "mu": np.full(len(arr), 1e-3),
          "eff_auto": np.zeros(len(arr)), "eff_fao": np.zeros(len(arr)),
          "eff_ferro": arr[:, 0], "fsp1": arr[:, 1],
          "sched": arr[:, 4].astype(int)}
    bp_g = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
            "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70}
    resg = simulate_batch(Pg, bp_g)
    sg = summarise("ferro_grid_all", resg, bp_g)
    total += sg["n"]
    print(f"[grid all] n={sg['n']} closure90={sg['closure_90d']:.3f} "
          f"tol90={sg['tolerable_closure_90d']:.3f} escape90={sg['escape_90d']:.3f} "
          f"toxic={sg['N_toxic_frac']:.3f}")
    mm90 = metrics(resg, bp_g, 90)
    grid_out = {"overall": sg, "by_eff_fsp1_cont": {}, "by_K_cont": {},
                "by_eff_fsp1_5on2off": {}}
    for sched_code, key in ((2, "by_eff_fsp1_cont"), (3, "by_eff_fsp1_5on2off")):
        for eg in effs:
            for fp in fsps:
                m = (Pg["eff_ferro"] == eg) & (Pg["fsp1"] == fp) & (Pg["sched"] == sched_code)
                grid_out[key][f"eff{eg}_fsp{fp}"] = {
                    "n": int(m.sum()),
                    "closure_90d": float(mm90["closure"][m].mean()),
                    "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
                    "escape_90d": float(mm90["L_take"][m].mean()),
                    "N_toxic_frac": float(mm90["toxic"][m].mean()),
                }
    for K in Ks:
        m = (Pg["K"] == K) & (Pg["sched"] == 2)
        grid_out["by_K_cont"][f"K{K}"] = {
            "n": int(m.sum()),
            "closure_90d": float(mm90["closure"][m].mean()),
            "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
            "escape_90d": float(mm90["L_take"][m].mean()),
            "N_toxic_frac": float(mm90["toxic"][m].mean()),
        }
    # 网格内自噬对照：同格点（K×alt×给药），dual_auto 0.6，作 head-to-head
    Pa = dict(Pg)
    Pa["eff_auto"] = np.full(len(arr), 0.6)
    Pa["eff_ferro"] = np.zeros(len(arr))
    Pa["fsp1"] = np.zeros(len(arr))
    resa = simulate_batch(Pa, bp_g)
    mma = metrics(resa, bp_g, 90)
    grid_out["dual_auto_grid_cont"] = {
        "n": int((Pa["sched"] == 2).sum()),
        "closure_90d": float(mma["closure"][Pa["sched"] == 2].mean()),
        "tolerable_closure_90d": float(mma["tolerable_closure"][Pa["sched"] == 2].mean()),
        "escape_90d": float(mma["L_take"][Pa["sched"] == 2].mean()),
        "N_toxic_frac": float(mma["toxic"][Pa["sched"] == 2].mean()),
    }
    grid_out["dual_auto_grid_5on2off"] = {
        "n": int((Pa["sched"] == 3).sum()),
        "closure_90d": float(mma["closure"][Pa["sched"] == 3].mean()),
        "tolerable_closure_90d": float(mma["tolerable_closure"][Pa["sched"] == 3].mean()),
        "escape_90d": float(mma["L_take"][Pa["sched"] == 3].mean()),
        "N_toxic_frac": float(mma["toxic"][Pa["sched"] == 3].mean()),
    }
    total += int(len(arr))  # 自噬网格对照计入总数
    results["G1_ferro_grid"] = grid_out
    np.savez(os.path.join(OUTDIR, "v12_grid.npz"),
             grid_eff_ferro=Pg["eff_ferro"], grid_fsp1=Pg["fsp1"],
             grid_K=Pg["K"], grid_alt=Pg["alt"], grid_sched=Pg["sched"],
             grid_closure90=mm90["closure"], grid_escape90=mm90["L_take"],
             grid_toxic90=mm90["toxic"], grid_tol90=mm90["tolerable_closure"])

    # ---------- P1 画像随机抽样：持续给药 ----------
    results["P1_profiles_continuous"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        results["P1_profiles_continuous"][pk] = {}
        for regimen in ["mono", "dual_auto", "dual_ferro_fsp0",
                        "dual_ferro_fsp03", "dual_ferro_fsp06",
                        "triple_v4", "combo_auto_ferro_fsp03"]:
            s, res, P = run_arm(pk, regimen, base_P, sched=2)
            results["P1_profiles_continuous"][pk][regimen] = s
            total += s["n"]
            print(f"[{pk} {regimen} cont] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                  f"closure180={s['closure_180d']:.3f}")

    # ---------- P2 画像随机抽样：5给2停 ----------
    results["P2_profiles_5on2off"] = {}
    for pk in ["A", "B", "C", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        results["P2_profiles_5on2off"][pk] = {}
        for regimen in ["dual_auto", "dual_ferro_fsp03",
                        "combo_auto_ferro_fsp03"]:
            s, res, P = run_arm(pk, regimen, base_P, sched=3)
            results["P2_profiles_5on2off"][pk][regimen] = s
            total += s["n"]
            print(f"[{pk} {regimen} 5on2off] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- P3 敏感性：A、C 画像，持续给药 ----------
    results["P3_sensitivity"] = {}
    for pk in ["A", "C"]:
        base_P = build_profile_random(pk, n=500)
        results["P3_sensitivity"][pk] = {}
        for regimen in ["dual_ferro_fsp03_lowNtox", "dual_ferro_fsp03_kF06",
                        "dual_ferro_fsp09", "dual_ferro_fsp03_eff09"]:
            s, res, P = run_arm(pk, regimen, base_P, sched=2)
            results["P3_sensitivity"][pk][regimen] = s
            total += s["n"]
            print(f"[sens {pk} {regimen}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- 复现核查：v4 三药臂 vs round4 报告值 ----------
    results["replication_check_v4_triple_continuous"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        s = results["P1_profiles_continuous"][pk]["triple_v4"]
        exp_c, exp_t = V4_TRIPLE_CONT[pk]
        got_c = s["closure_90d"] * 100
        got_t = s["tolerable_closure_90d"] * 100
        ok = abs(got_c - exp_c) < 0.5 and abs(got_t - exp_t) < 0.5
        results["replication_check_v4_triple_continuous"][pk] = {
            "expected_closure90_pct": exp_c, "got_closure90_pct": round(got_c, 1),
            "expected_tolerable90_pct": exp_t, "got_tolerable90_pct": round(got_t, 1),
            "match_within_0.5pp": bool(ok),
        }
        print(f"[replicate v4 {pk}] expected {exp_c}/{exp_t} got "
              f"{got_c:.1f}/{got_t:.1f} match={ok}")

    results["total_simulations_v12"] = int(total)
    results["model_changes"] = [
        "V12-1 ferroptosis: LPO=I (sugar inhibition); kill kF*Eg*I*(1-fsp1) on H/L, "
        "kF=0.30/d (same scale as autophagy 0.30, comparability assumption, unmeasured)",
        "V12-1 FSP1 compensation (1-fsp1) on tumour kill only, not on N toxicity "
        "(conservative asymmetry; see report)",
        "V12-1 N ferroptosis toxicity: growth penalty beta_ferro=0.25*Eg + direct "
        "death kF_N=0.15/d*Eg*I_N (both assumptions, unmeasured)",
        "V12-1 exposure Eg first-order tau2=0.5/ln2 d, as v2/v3/v4 second drugs",
        "Inherited v4 unchanged: base ODE, profiles A-F, sampling frame/seed, endpoints",
    ]
    results["parameter_sources"] = {
        "kF=0.30/d": "假设：与自噬抑制杀伤系数 0.30 同量级对照；GPX4 抑制剂体外 nM 级 potency"
                    "（文献量级）换算不成 ODE 死亡率 /d，未见公开数据，按假设处理",
        "beta_ferro=0.25, kF_N=0.15/d": "假设：GPX4 全身敲除致死、肾小管/神经元 GPX4 依赖"
                    "为文献定性依据；定量系数未见公开数据，按假设处理",
        "fsp1 in {0,0.3,0.6} (+0.9 sens)": "假设：FSP1 旁路定性成立（文献），"
                    "代偿掉百分之几杀伤无公开定量换算，按假设处理",
        "LPO=I": "假设：糖药抑制程度与脂质过氧化正相关，未见针对本假说分子的"
                 "公开定量数据，按假设处理",
        "tau2, beta_a, beta_f, base ODE": "假设（v1-v4 沿用值）；见 paper_full.md 表 2.11",
    }
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v12 =", total)
    return results


if __name__ == "__main__":
    main()
