"""
阈值糖代谢驯化疗法 — 版本 v19：微环境酸化利用（pH 敏感前药/递送）
================================================================================
定位：本文件是“假说 + 计算建模”研究的第 19 版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：糖药以无活性前药给药，只在酸性肿瘤微环境（pH~6.5）下裂解
激活，正常组织（pH 7.4）中基本不激活，用 pH 差代替 v09 抽象的浓度比 R。

背景：
- v09 是第一批唯一阳性：降低正常细胞摄取 u_N 解开 K–毒性耦合，R=4 +
  5给2停让 4/6 画像可耐受闭环超 50%。但 v09 的三种递送机制是按“浓度比 R”
  抽象建模的，没有具体到某一种激活机制。本版本把“前药”这一档具体化。
- v4 三药基线：可耐受闭环 12-32%、最佳画像 A 31.6%（5给2停）。

新增机制（V19-1，唯一新增机制）：pH 敏感前药激活模块。
  激活函数（pH 的 logistic / Hill 型，假设）：
      act(pH) = 1 / (1 + 10^{h * (pH - pH50)})
      pH50 = 7.0（肿瘤 6.5 与正常 7.4 的中点，假设；见参数表）
      h = pH 敏感度（Hill 陡度），扫 1 / 2 / 4。
      注：h 是“每 pH 单位的 log10 激活倍数”。真实 pH 敏感连接子
      （腙键、缩醛）的水解速率约每 pH 单位变化 ~10 倍，即 h≈1；
      h=2 需要协同的多质子开关，h=4 在化学上基本不现实（见报告 §4）。
  正常组织非特异性激活（泄漏 leak，扫 0 / 0.05 / 0.1）：
      act_N_eff = act(7.4) + leak * (1 - act(7.4))，截断到 1。
      泄漏代表血液/正常组织中的非 pH 依赖裂解（酯酶、非特异水解）。
  剂量归一化（主分析，假设）：前药剂量使得完全激活时活性药物浓度为
      标准糖药血浆浓度的 A=5 倍（与 v09 前药档 E_T 上限 5 对齐）：
      E_T_core = A * act(pH_core)，E_T_rim = A * act(pH_rim)，
      E_N = A * act_N_eff。
      有效选择性比 R_eff = E_T_avg / E_N = act_T_avg / act_N_eff，
      与 A 无关；但绝对毒性取决于 A（见 V19-4 剂量敏感性）。
  空间差异（V19-2）：肿瘤分核心与边缘两隔室（沿用 v3 空间模型结构）：
      pH_core = pH_T - 0.3（更酸），pH_rim = pH_T + 0.3（接近正常）；
      核心生长慢 0.6 倍（v3），核心↔边缘迁移 0.02/d（v3），
      初始负荷核心:边缘 = 50:50，各隔室 carrying capacity 0.5。
      H 与 L 均分核心/边缘；N 为正常组织单隔室（pH 7.4）。
      另设均匀 pH 对照臂（pH_core = pH_rim = pH_T）以分离空间代价。
  其余全部逐字沿用 v4/v09：三药效应（自噬 0.30*E2a*I；FAO：
  alt*(1-0.7*E2f)，L 额外死亡 0.10*E2f、H 0.03*E2f）；正常细胞毒性
  线性叠加 beta_a=0.15、beta_f=0.10；画像定义、终点定义、采样框
  （K ~ loguniform(0.05, 1.0)，n ~ U(2, 8) 等）与 v09 相同；
  三药药效 eff_auto = eff_fao = 0.6；给药只用持续（2）与 5给2停（3）。

参数来源（查不到写“未见公开数据，按假设处理”）：
  肿瘤微环境 pH ~6.5、正常组织 7.4：文献范围——实体瘤细胞外 pH
      普遍 6.5-6.9、正常组织 7.2-7.4（综述量级；具体数值因瘤种/
      测量方法而异）。本轮扫 pH_T = 6.2 / 6.5 / 6.8 覆盖该范围。
  pH50 = 7.0、h 的取值、泄漏率、A=5、核心/边缘 pH 差 ±0.3：
      未见针对本假说分子的公开数据，按假设处理。
  pH 敏感前药先例：腙键/缩醛类 pH 敏感连接子在文献中确有先例，
      但激活倍数、泄漏率无本分子的实测数据；h=4 无先例。

扫描设计（V19-3）：
- G1 递送网格（486 次）：pH_T {6.2,6.5,6.8} × h {1,2,4} × leak
  {0,0.05,0.1} × K {0.05,0.15,0.30} × alt {0,0.2,0.4} × 给药 {持续,
  5给2停}，r=1.0，n=4，u_L=0.30，u_N=0.20，三药。用途：机制分解与
  K 分层、有效 R 与 E_N 的解析。
- G2 画像随机抽样（19,800 次）：6 画像 × 11 档前药设置 × 2 给药 × 150 次。
  11 档 = pH 6.5 × h {1,2,4} × leak {0,0.05,0.1}（9 档）+ pH {6.2,6.8}
  × h=2 × leak=0.05（2 档）。
- G0 基线对照（1,800 次）：无前药三药（E_T=E_N=1，空间结构相同），
  6 画像 × 2 给药 × 150 次，同种子、同分母。
- S1 均匀 pH 对照（1,800 次）：A、C、E 画像 × h {1,2,4} × 2 给药 × 100 次，
  pH 6.5、leak 0.05、核心/边缘 pH 相等，分离空间代价。
- S2 剂量敏感性（1,600 次）：A、E 画像 × A {2,5} × h {2,4} × 2 给药 × 100 次，
  pH 6.5、leak 0.05。
- S3 剂量滴定臂（2,400 次）：A、B、C、E 画像 × h {1,2,4} × 2 给药 × 100 次，
  pH 6.5、leak 0.05，A 按档滴定使 E_T_avg = 2（v09 R=4 档的肿瘤暴露）。
- S4 pH50 敏感性（1,200 次）：A、E 画像 × pH50 {6.8,7.0,7.2} × 2 给药 × 100 次，
  h=2、pH 6.5、leak 0.05。
- 合计 28,086 次。

终点：与 v4/v09 相同（90 天闭环：总 H<0.15 且 <0.3×对照，L 未接管；
毒性按画像阈值；可耐受闭环 = 闭环且非毒性）。新增诊断：边缘漏网率 =
P(边缘 H ≥ 0.15 且核心 H < 0.15)；核心/边缘 90 天 H 均值。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数（与 v1/v2/v3/v4/v09 一致） ----------------
R_H = 0.9
R_L = 0.45
R_N = 0.40
D_H = 0.05
D_L = 0.05
D_N = 0.05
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

# ---------------- 患者画像（逐字沿用 v4/v09） ----------------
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

# ---------------- pH 前药激活（V19-1） ----------------
PH_NORMAL = 7.4      # 正常组织 / 血液 pH（文献范围 7.2-7.4）
PH50_DEFAULT = 7.0   # 激活中点，假设
CORE_RIM_DPH = 0.3   # 核心/边缘 pH 差，假设
MIGRATION = 0.02     # 核心<->边缘迁移 /d（v3）
CORE_GROWTH = 0.6    # 核心生长倍率（v3）
A_DOSE = 5.0         # 主分析剂量归一化：完全激活 = 5×标准血浆浓度（假设，对齐 v09 前药 E_T 上限）


def act_ph(pH, h, pH50=PH50_DEFAULT):
    """pH 激活分数：pH 越低激活越高。h 为每 pH 单位的 log10 陡度。"""
    return 1.0 / (1.0 + np.power(10.0, h * (np.asarray(pH, dtype=float) - pH50)))


def prodrug_coefficients(pH_T, h, leak, A=A_DOSE, pH50=PH50_DEFAULT,
                         spatial=True):
    """返回 (E_T_core, E_T_rim, E_N, R_eff, act_T_avg, act_N_eff)。"""
    if spatial:
        pH_core = pH_T - CORE_RIM_DPH
        pH_rim = pH_T + CORE_RIM_DPH
    else:
        pH_core = pH_T
        pH_rim = pH_T
    a_core = float(act_ph(pH_core, h, pH50))
    a_rim = float(act_ph(pH_rim, h, pH50))
    a_T_avg = 0.5 * (a_core + a_rim)
    a_N = float(act_ph(PH_NORMAL, h, pH50))
    a_N_eff = min(1.0, a_N + leak * (1.0 - a_N))
    E_Tc = A * a_core
    E_Tr = A * a_rim
    E_N = A * a_N_eff
    R_eff = (0.5 * (E_Tc + E_Tr)) / E_N if E_N > 0 else float("inf")
    return {"E_T_core": E_Tc, "E_T_rim": E_Tr, "E_N": E_N, "R_eff": R_eff,
            "act_core": a_core, "act_rim": a_rim, "act_T_avg": a_T_avg,
            "act_N_raw": a_N, "act_N_eff": a_N_eff,
            "pH_core": pH_core, "pH_rim": pH_rim}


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


def simulate_v19_batch(P, bp):
    """向量化 Euler 积分（180 天），v4 三药 + V19-1 pH 前药 + V19-2 核心/边缘。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu,
       eff_auto, eff_fao, sched, E_T_core, E_T_rim, E_N。
    bp: 本批公共参数 dict。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f = P["eff_fao"] * bp.get("eff_scale", 1.0)
    sched = P["sched"].astype(int)
    E_Tc = P["E_T_core"]; E_Tr = P["E_T_rim"]; E_N = P["E_N"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    # 肿瘤分核心/边缘，各隔室容量 0.5，初始 50:50
    Hc = np.full(m, 0.5 * H0); Hr = np.full(m, 0.5 * H0)
    Lc = np.full(m, 0.5 * L0); Lr = np.full(m, 0.5 * L0)
    N = np.full(m, N0)
    CHc = np.zeros(m); CHr = np.zeros(m)
    CLc = np.zeros(m); CLr = np.zeros(m); CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m)
    S_cur = np.full(m, S0)
    Hcc = np.full(m, 0.5 * H0); Hrc = np.full(m, 0.5 * H0)
    Lcc = np.full(m, 0.5 * L0); Lrc = np.full(m, 0.5 * L0)
    Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_Hcore = np.zeros((nsnap, m)); snap_Hrim = np.zeros((nsnap, m))
    snap_Lcore = np.zeros((nsnap, m)); snap_Lrim = np.zeros((nsnap, m))
    snap_H[0] = Hc + Hr; snap_L[0] = Lc + Lr; snap_N[0] = N
    snap_Hc[0] = Hcc + Hrc; snap_Lc[0] = Lcc + Lrc; snap_Nc[0] = Nc
    snap_Hcore[0] = Hc; snap_Hrim[0] = Hr
    snap_Lcore[0] = Lc; snap_Lrim[0] = Lr
    N_trough = N.copy()
    ptr = 1
    CAP = 0.5  # 每隔室容量

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        # [V19-1] pH 前药：核心/边缘/正常组织各乘自己的激活后浓度系数
        CHc += DT * (E_Tc * S_cur - K_C * CHc)
        CHr += DT * (E_Tr * S_cur - K_C * CHr)
        CLc += DT * (uL * E_Tc * S_cur - K_C * CLc)
        CLr += DT * (uL * E_Tr * S_cur - K_C * CLr)
        CN += DT * (uN * E_N * S_cur - K_C * CN)
        IHc = hill(CHc, K, n); IHr = hill(CHr, K, n)
        ILc = hill(CLc, K, n); ILr = hill(CLr, K, n)
        IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f, 0.0)
        # 核心生长慢 0.6 倍；隔室内 H/L 竞争；核心<->边缘迁移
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
        # 对照（无药，同样空间结构）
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
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = Hc + Hr; snap_L[ptr] = Lc + Lr; snap_N[ptr] = N
            snap_Hc[ptr] = Hcc + Hrc; snap_Lc[ptr] = Lcc + Lrc
            snap_Nc[ptr] = Nc
            snap_Hcore[ptr] = Hc; snap_Hrim[ptr] = Hr
            snap_Lcore[ptr] = Lc; snap_Lrim[ptr] = Lr
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "Hcore": snap_Hcore, "Hrim": snap_Hrim,
            "Lcore": snap_Lcore, "Lrim": snap_Lrim,
            "N_trough": N_trough}


def metrics_v19(res, bp, day):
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


def summarise_v19(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v19(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
        out[f"Hcore_mean_{day}d"] = float(mm["Hcore"].mean())
        out[f"Hrim_mean_{day}d"] = float(mm["Hrim"].mean())
        out[f"rim_escape_{day}d"] = float(mm["rim_escape"].mean())
    return out


def build_profile_random(profile_key, n=150, seed=20261203):
    """画像随机抽样，采样框逐字沿用 v4/v09。"""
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


def run_arm(base_P, bp, coeffs, sched):
    P = dict(base_P)
    m = len(base_P["K"])
    P["eff_auto"] = np.full(m, 0.6)
    P["eff_fao"] = np.full(m, 0.6)
    P["sched"] = np.full(m, sched, dtype=int)
    P["E_T_core"] = np.full(m, coeffs["E_T_core"])
    P["E_T_rim"] = np.full(m, coeffs["E_T_rim"])
    P["E_N"] = np.full(m, coeffs["E_N"])
    res = simulate_v19_batch(P, bp)
    return summarise_v19("arm", res, bp), res


def main():
    results = {"version": "v19",
               "idea": "pH 敏感前药：糖药以无活性前药给药，只在酸性肿瘤微环境激活",
               "activation": {"function": "act(pH)=1/(1+10^{h*(pH-pH50)})",
                              "pH50": PH50_DEFAULT, "pH_normal": PH_NORMAL,
                              "A_dose_main": A_DOSE,
                              "core_rim_dph": CORE_RIM_DPH,
                              "note": "pH50、h、泄漏率、A、核心/边缘 pH 差均为假设，未见本分子公开数据"}}
    total = 0

    # ---------- G1 网格 ----------
    pHs = [6.2, 6.5, 6.8]; hs = [1, 2, 4]; leaks = [0.0, 0.05, 0.1]
    Ks = [0.05, 0.15, 0.30]; alts = [0.0, 0.20, 0.40]; scheds = [2, 3]
    rows = []
    for pH in pHs:
        for h in hs:
            for lk in leaks:
                c = prodrug_coefficients(pH, h, lk)
                for K in Ks:
                    for a in alts:
                        for s in scheds:
                            rows.append((c["E_T_core"], c["E_T_rim"], c["E_N"],
                                         K, a, s, pH, h, lk, c["R_eff"]))
    arr = np.array(rows, dtype=float)
    Pgrid = {"K": arr[:, 3], "n": np.full(len(arr), 4.0),
             "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
             "alt": arr[:, 4], "c_L": np.full(len(arr), 1.0),
             "mu": np.full(len(arr), 1e-3),
             "eff_auto": np.full(len(arr), 0.6),
             "eff_fao": np.full(len(arr), 0.6),
             "sched": arr[:, 5].astype(int),
             "E_T_core": arr[:, 0], "E_T_rim": arr[:, 1], "E_N": arr[:, 2]}
    bp_grid = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
               "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70}
    resg = simulate_v19_batch(Pgrid, bp_grid)
    mm90 = metrics_v19(resg, bp_grid, 90)
    total += len(arr)
    grid_out = {"n": int(len(arr)), "by_setting": {}, "by_K": {}}
    for pH in pHs:
        for h in hs:
            for lk in leaks:
                m = (arr[:, 6] == pH) & (arr[:, 7] == h) & (arr[:, 8] == lk)
                c = prodrug_coefficients(pH, h, lk)
                grid_out["by_setting"][f"pH{pH}_h{h}_leak{lk}"] = {
                    "n": int(m.sum()), "E_T_core": c["E_T_core"],
                    "E_T_rim": c["E_T_rim"], "E_N": c["E_N"],
                    "R_eff": c["R_eff"],
                    "closure_90d": float(mm90["closure"][m].mean()),
                    "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
                    "escape_90d": float(mm90["L_take"][m].mean()),
                    "N_toxic_frac": float(mm90["toxic"][m].mean()),
                    "rim_escape_90d": float(mm90["rim_escape"][m].mean()),
                    "Hcore_mean_90d": float(mm90["Hcore"][m].mean()),
                    "Hrim_mean_90d": float(mm90["Hrim"][m].mean())}
    for K in Ks:
        for h in hs:
            m = (arr[:, 3] == K) & (arr[:, 7] == h)
            grid_out["by_K"][f"K{K}_h{h}"] = {
                "n": int(m.sum()),
                "closure_90d": float(mm90["closure"][m].mean()),
                "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
                "N_toxic_frac": float(mm90["toxic"][m].mean())}
    results["G1_grid"] = grid_out
    print(f"[G1 grid] n={len(arr)}")
    for k, v in grid_out["by_setting"].items():
        print(f"  {k} R={v['R_eff']:.2f} E_N={v['E_N']:.2f}: "
              f"closure90={v['closure_90d']:.3f} tol90={v['tolerable_closure_90d']:.3f} "
              f"escape90={v['escape_90d']:.3f} toxic={v['N_toxic_frac']:.3f} "
              f"rim_esc={v['rim_escape_90d']:.3f}")

    # ---------- G2 画像随机抽样：11 档前药 × 6 画像 × 2 给药 × 150 ----------
    settings = []
    for h in hs:
        for lk in leaks:
            settings.append((6.5, h, lk))
    settings.append((6.2, 2, 0.05))
    settings.append((6.8, 2, 0.05))
    results["G2_profiles"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=150)
        bp = profile_bp(pk)
        results["G2_profiles"][pk] = {}
        for (pH, h, lk) in settings:
            coeffs = prodrug_coefficients(pH, h, lk)
            key = f"pH{pH}_h{h}_leak{lk}"
            results["G2_profiles"][pk][key] = {"coeffs": coeffs}
            for sched in (2, 3):
                s, _ = run_arm(base_P, bp, coeffs, sched)
                results["G2_profiles"][pk][key][f"sched{sched}"] = s
                total += s["n"]
                print(f"[{pk} {key} sched{sched}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                      f"rim_esc90={s['rim_escape_90d']:.3f} Hrim90={s['Hrim_mean_90d']:.3f}")

    # ---------- G0 基线对照：无前药三药（E_T=E_N=1），同空间结构 ----------
    results["G0_baseline_no_prodrug"] = {}
    base_coeffs = {"E_T_core": 1.0, "E_T_rim": 1.0, "E_N": 1.0, "R_eff": 1.0}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=150)
        bp = profile_bp(pk)
        results["G0_baseline_no_prodrug"][pk] = {}
        for sched in (2, 3):
            s, _ = run_arm(base_P, bp, base_coeffs, sched)
            results["G0_baseline_no_prodrug"][pk][f"sched{sched}"] = s
            total += s["n"]
            print(f"[G0 {pk} sched{sched}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- S1 均匀 pH 对照（无空间差异） ----------
    results["S1_uniform_pH"] = {}
    for pk in ["A", "C", "E"]:
        base_P = build_profile_random(pk, n=100)
        bp = profile_bp(pk)
        results["S1_uniform_pH"][pk] = {}
        for h in hs:
            coeffs = prodrug_coefficients(6.5, h, 0.05, spatial=False)
            key = f"uniform_h{h}"
            results["S1_uniform_pH"][pk][key] = {"coeffs": coeffs}
            for sched in (2, 3):
                s, _ = run_arm(base_P, bp, coeffs, sched)
                results["S1_uniform_pH"][pk][key][f"sched{sched}"] = s
                total += s["n"]
                print(f"[S1 {pk} {key} sched{sched}] tol90={s['tolerable_closure_90d']:.3f} "
                      f"rim_esc90={s['rim_escape_90d']:.3f} Hrim90={s['Hrim_mean_90d']:.3f}")

    # ---------- S2 剂量敏感性：A ∈ {2, 5} ----------
    results["S2_dose_A"] = {}
    for pk in ["A", "E"]:
        base_P = build_profile_random(pk, n=100)
        bp = profile_bp(pk)
        results["S2_dose_A"][pk] = {}
        for A in [2.0, 5.0]:
            for h in [2, 4]:
                coeffs = prodrug_coefficients(6.5, h, 0.05, A=A)
                key = f"A{A:g}_h{h}"
                results["S2_dose_A"][pk][key] = {"coeffs": coeffs}
                for sched in (2, 3):
                    s, _ = run_arm(base_P, bp, coeffs, sched)
                    results["S2_dose_A"][pk][key][f"sched{sched}"] = s
                    total += s["n"]
                    print(f"[S2 {pk} {key} sched{sched}] tol90={s['tolerable_closure_90d']:.3f} "
                          f"closure90={s['closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- S3 剂量滴定臂：A 按档滴定使 E_T_avg = 2 ----------
    results["S3_titrated_dose"] = {}
    for pk in ["A", "B", "C", "E"]:
        base_P = build_profile_random(pk, n=100)
        bp = profile_bp(pk)
        results["S3_titrated_dose"][pk] = {}
        for h in hs:
            c0 = prodrug_coefficients(6.5, h, 0.05, A=1.0)
            A_tit = 2.0 / c0["act_T_avg"]
            coeffs = prodrug_coefficients(6.5, h, 0.05, A=A_tit)
            key = f"titrated_h{h}"
            results["S3_titrated_dose"][pk][key] = {"coeffs": coeffs,
                                                    "A_titrated": A_tit}
            for sched in (2, 3):
                s, _ = run_arm(base_P, bp, coeffs, sched)
                results["S3_titrated_dose"][pk][key][f"sched{sched}"] = s
                total += s["n"]
                print(f"[S3 {pk} {key} A={A_tit:.2f} sched{sched}] "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"closure90={s['closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- S4 pH50 敏感性 ----------
    results["S4_pH50"] = {}
    for pk in ["A", "E"]:
        base_P = build_profile_random(pk, n=100)
        bp = profile_bp(pk)
        results["S4_pH50"][pk] = {}
        for pH50 in [6.8, 7.0, 7.2]:
            coeffs = prodrug_coefficients(6.5, 2, 0.05, pH50=pH50)
            key = f"pH50_{pH50}"
            results["S4_pH50"][pk][key] = {"coeffs": coeffs}
            for sched in (2, 3):
                s, _ = run_arm(base_P, bp, coeffs, sched)
                results["S4_pH50"][pk][key][f"sched{sched}"] = s
                total += s["n"]
                print(f"[S4 {pk} {key} sched{sched}] tol90={s['tolerable_closure_90d']:.3f} "
                      f"R={coeffs['R_eff']:.2f} E_N={coeffs['E_N']:.2f}")

    # ---------- 阈值分析：每画像可耐受闭环 >50% 所需的最小 h ----------
    results["threshold_h_for_tol50"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for sched in (2, 3):
            best = None
            for h in hs:
                # 取该 h 下最好的一档（pH 6.5，leak 最小）
                tol = results["G2_profiles"][pk][f"pH6.5_h{h}_leak0.0"][f"sched{sched}"]["tolerable_closure_90d"]
                if tol >= 0.50:
                    best = {"h": h, "setting": f"pH6.5_h{h}_leak0.0",
                            "tolerable_closure_90d": tol,
                            "R_eff": results["G2_profiles"][pk][f"pH6.5_h{h}_leak0.0"]["coeffs"]["R_eff"]}
                    break
            results["threshold_h_for_tol50"][f"{pk}_sched{sched}"] = best
            print(f"[threshold {pk} sched{sched}] "
                  f"{'h>=' + str(best['h']) + ' tol=' + format(best['tolerable_closure_90d'], '.3f') if best else 'h=4 仍未达到 50%'}")

    results["total_simulations_v19"] = int(total)
    results["v09_reference"] = {
        "note": "v09 R=4（E_T=2, E_N=0.5）+ 5给2停：4/6 画像可耐受闭环 >50% "
                "（A 50.5%, B 54.0%, D 57.0%, F 59.0%；C 45.0%, E 42.0%）；"
                "R=25 时全部画像 >50%（65.5%-89.0%，持续给药）。v4 三药基线 "
                "（无空间结构，n=500/臂）：A 25.4%, B 24.4%, C 12.2%, D 13.6%, "
                "E 12.2%, F 15.0%（持续）；A 5给2停 31.6%。本轮 G0 为同空间结构、"
                "同种子重跑的无前药三药对照（n=150/臂）。",
        "R4_tol50_5on2off": {"A": 50.5, "B": 54.0, "C": 45.0, "D": 57.0,
                             "E": 42.0, "F": 59.0},
        "R25_tol50_cont": {"A": 65.5, "B": 88.5, "C": 88.5, "D": 88.0,
                           "E": 79.0, "F": 89.0},
        "v4_tol": {"A": 25.4, "B": 24.4, "C": 12.2, "D": 13.6, "E": 12.2, "F": 15.0}}
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v19 =", total)
    return results


if __name__ == "__main__":
    main()
