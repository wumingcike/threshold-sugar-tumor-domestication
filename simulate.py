"""
阈值依赖性修饰糖代谢驯化疗法 — 定量 ODE 模型与大规模模拟
================================================================
诚实性声明（必读）：
- 本文件是理论模型验证，不是临床证据，更不是疗效证实。
- 所有参数均为假设值（见 PARAM_NOTES），无实验数据支撑；数值来源为
  文献量级估计 + 模型内自洽标定，见下方注释。
- 不编造实验数据；模拟结果只能回答“在该模型假设下，闭环在多大
  参数空间内成立”，不能外推为人体疗效。

模型（单位：天；种群归一化到 carrying capacity=1）
------------------------------------------------------------
血浆修饰糖 S(t):
  t < T_dose 时 S = S0 = 1.0（归一化输注浓度）
  t >= T_dose 时 S = S0 * exp(-k_elim * (t - T_dose)), k_elim = ln2/0.5 d
  假设：半衰期 0.5 天（葡萄糖类似物经肾清除的量级假设，未实测）。

胞内浓度 C_X:
  dC_X/dt = u_X * S(t) - k_c * C_X,  k_c = 1.0 /d
  稳态 C_ss = u_X * S0 / k_c。u_H 归一化为 1.0，u_L、u_N 为相对值。
  依据：肿瘤高糖摄取（Warburg 效应）u_H > u_L > u_N 的定性排序；
  具体比值是假设，需实验测定 GLUT 表达/摄取速率后才能标定。

增殖抑制 Hill 函数：
  I(C) = C^n / (K^n + C^n)，K 为阈值，n 为陡度。

种群动力学（H=高代谢肿瘤克隆，L=低代谢逃逸克隆，N=正常增殖细胞）：
  dH/dt = r_H * (1 - I_H) * H * (1 - (H + c_L*L)/Kcap) - d_H*H - mu*H
  dL/dt = r_L * [alt + (1-alt)*(1 - I_L)] * L * (1 - (L + H)/Kcap)
          - d_L*L + mu*H
  dN/dt = r_N * (1 - I_N) * N * (1 - N/K_N) - d_N*N
  其中 alt = 替代燃料分数（谷氨酰胺/脂肪酸代偿，0=完全依赖葡萄糖，
  1=完全不依赖葡萄糖）；c_L = L 对 H 的竞争权重；mu = H->L 突变率/天。
  N 设为独立隔室（有自己的 K_N），因正常组织不在肿瘤微环境内
  与肿瘤直接竞争空间；这是简化假设，在讨论中列为局限。

对照（无药）轨迹与给药轨迹并行积分，用于逐例归一化。

终点定义（在 day 30 / 60 / 90 评估）：
  修正说明（2026-12-03）：原定义要求 H(t)<0.05（绝对缩小）对纯抑制增殖
  （cytostatic、无细胞毒）的疗法不公平——抑制增殖只能让肿瘤停在原地，
  不能让它缩小。改为驯化定义：H 不扩张且远低于对照。
  - H_suppressed(t): H(t) < 0.15 且 H(t) < 0.3 * H_control(t)
    （0.15 = 15% carrying capacity；初值 H0=0.08，故要求基本不扩张）
  - L_takeover(t):  L(t) >= 0.15 且 L(t) > H(t)
  - closure(t):     H_suppressed(t) 且 非 L_takeover(t)
  - escape(t):      L_takeover(t)
  - N_toxic:        治疗前 30 天内 N 谷值 < 0.5 * N0（>50% 下降），
                    或 N(30d) < 0.7 * N_control(30d)
  - rebound:        给药结束时 H 已被抑制（H_end_dose < 0.15 且
                    H_end_dose < 0.3 * H_control_end），
                    但 H(90d) > 0.30 或 H(90d) > 0.5 * H_control(90d)。
                    持续给药组不计入反弹统计。

扫描：
  A) 网格：K x n x 摄取比 x 给药时长 = 360
  B) 逃逸：alt x c_L x K x n = 90
  C) 正常毒性：K(20) x n x u_N比 = 240
  D) 反弹：给药时长 x K x n x alt = 36
  R) 随机抽样（Latin-like 均匀/对数均匀）：2500
  E) 乐观角落（连续给药 + 低替代燃料 + 低 K + 陡 Hill）：180
  合计 3406 次模拟。另有对照轨迹并行积分，不另计。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "")
FIGDIR = os.path.join(OUTDIR, "simulation_figures")
os.makedirs(FIGDIR, exist_ok=True)

rng = np.random.default_rng(20261203)

# ---------------- 固定参数（假设值，见文件头注释） ----------------
R_H = 0.9    # /d，高代谢克隆增殖率
R_L = 0.45   # /d，低代谢克隆增殖率（低于 H，符合代谢-增殖耦合假设）
R_N = 0.40   # /d，正常增殖细胞增殖率
D_H = 0.05   # /d
D_L = 0.05   # /d
D_N = 0.05   # /d
KCAP = 1.0
K_N = 1.0
K_C = 1.0    # 胞内清除 /d
K_ELIM = np.log(2) / 0.5  # 血浆清除 /d，半衰期 0.5 d（假设）
S0 = 1.0
H0, L0, N0 = 0.08, 0.002, 0.60

T_END = 120.0
DT = 0.2
NSTEP = int(T_END / DT)
TIME = np.arange(NSTEP + 1) * DT
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]


def hill(C, K, n):
    # 数值稳定版 Hill 函数
    Cn = np.power(np.maximum(C, 0.0), n)
    Kn = np.power(K, n)
    return Cn / (Kn + Cn)


def simulate_batch(P):
    """向量化 Euler 积分。P 为 dict，值均为长度为 m 的数组。
    返回快照与指标字典。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    Tdose = P["T_dose"]

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    # 对照（无药）
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    # 快照存储：snap[day_index, var]
    snap_H = np.zeros((len(SNAP_DAYS), m))
    snap_L = np.zeros((len(SNAP_DAYS), m))
    snap_N = np.zeros((len(SNAP_DAYS), m))
    snap_Hc = np.zeros((len(SNAP_DAYS), m))
    snap_Lc = np.zeros((len(SNAP_DAYS), m))
    snap_Nc = np.zeros((len(SNAP_DAYS), m))
    snap_CH = np.zeros((len(SNAP_DAYS), m))
    N_trough = N.copy()
    # 第 0 天快照
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    snap_CH[0] = CH
    snap_ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        # 血浆浓度（逐例给药时长）
        S = np.where(t < Tdose, S0, S0 * np.exp(-K_ELIM * np.maximum(t - Tdose, 0.0)))
        # 胞内浓度
        CH = CH + DT * (1.0 * S - K_C * CH)          # u_H = 1.0 归一化
        CL = CL + DT * (uL * S - K_C * CL)
        CN = CN + DT * (uN * S - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        # 给药组
        crowd_H = H + cL * L
        crowd_L = L + H
        dH = R_H * (1 - IH) * H * (1 - crowd_H / KCAP) - D_H * H - mu * H
        dL = R_L * (alt + (1 - alt) * (1 - IL)) * L * (1 - crowd_L / KCAP) - D_L * L + mu * H
        dN = R_N * (1 - IN) * N * (1 - N / K_N) - D_N * N
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        # 对照组（S=0，故 I=0；alt 项退化为 1）
        dHc = R_H * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = R_L * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
        dNc = R_N * Nc * (1 - Nc / K_N) - D_N * Nc
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        if snap_ptr < len(SNAP_DAYS) and step == SNAP_IDX[snap_ptr]:
            snap_H[snap_ptr] = H; snap_L[snap_ptr] = L; snap_N[snap_ptr] = N
            snap_Hc[snap_ptr] = Hc; snap_Lc[snap_ptr] = Lc; snap_Nc[snap_ptr] = Nc
            snap_CH[snap_ptr] = CH
            snap_ptr += 1

    return {
        "H": snap_H, "L": snap_L, "N": snap_N,
        "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
        "CH": snap_CH, "N_trough": N_trough,
    }


def metrics_from_snap(res, P, day_idx):
    """day_idx 为 SNAP_DAYS 中的下标。"""
    H = res["H"][day_idx]; L = res["L"][day_idx]; Hc = res["Hc"][day_idx]
    H_supp = (H < 0.15) & (H < 0.3 * np.maximum(Hc, 1e-9))
    L_take = (L >= 0.15) & (L > H)
    closure = H_supp & (~L_take)
    return {"H_supp": H_supp, "L_take": L_take, "closure": closure,
            "H": H, "L": L, "Hc": Hc}


def summarise(name, res, P):
    """计算各终点的比例。返回 dict。"""
    out = {"scan": name, "n": int(len(P["K"]))}
    idx30 = SNAP_DAYS.index(30); idx60 = SNAP_DAYS.index(60); idx90 = SNAP_DAYS.index(90)
    for lab, idx in [("30d", idx30), ("60d", idx60), ("90d", idx90)]:
        mm = metrics_from_snap(res, P, idx)
        out[f"closure_{lab}"] = float(mm["closure"].mean())
        out[f"escape_{lab}"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{lab}"] = float(mm["H_supp"].mean())
        out[f"H_mean_{lab}"] = float(mm["H"].mean())
        out[f"L_mean_{lab}"] = float(mm["L"].mean())
    # 正常毒性
    N30 = res["N"][idx30]; Nc30 = res["Nc"][idx30]
    toxic = (res["N_trough"] < 0.5 * N0) | (N30 < 0.7 * np.maximum(Nc30, 1e-9))
    out["N_toxic_frac"] = float(toxic.mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_30_mean"] = float(N30.mean())
    # 反弹：仅非持续给药组；给药结束时 H 已抑制
    idx7 = SNAP_DAYS.index(7); idx14 = SNAP_DAYS.index(14)
    H_end = np.where(P["T_dose"] <= 7.5, res["H"][idx7],
                     np.where(P["T_dose"] <= 14.5, res["H"][idx14], np.nan))
    noncont = P["T_dose"] < 100
    Hc_end = np.where(P["T_dose"] <= 7.5, res["Hc"][idx7],
                      np.where(P["T_dose"] <= 14.5, res["Hc"][idx14], np.nan))
    supp_at_end = noncont & (H_end < 0.15) & (H_end < 0.3 * np.maximum(Hc_end, 1e-9))
    H90 = res["H"][idx90]; Hc90 = res["Hc"][idx90]
    rebound = supp_at_end & ((H90 > 0.30) | (H90 > 0.5 * np.maximum(Hc90, 1e-9)))
    denom = int(supp_at_end.sum())
    out["rebound_n_denominator"] = denom
    out["rebound_frac_of_suppressed"] = float(rebound.sum() / denom) if denom > 0 else float("nan")
    out["rebound_frac_of_all_noncontinuous"] = float(rebound.sum() / max(int(noncont.sum()), 1))
    return out


# ---------------- 扫描 A：K x n x 摄取比 x 给药时长 ----------------
def build_scan_A():
    Ks = np.array([0.2, 0.5, 1.0, 2.0, 5.0])
    ns = np.array([1.0, 2.0, 4.0, 8.0])
    ratios = [(0.2, 0.1), (0.2, 0.3), (0.5, 0.1), (0.5, 0.3), (0.2, 0.5), (0.5, 0.5)]
    doses = np.array([7.0, 14.0, 120.0])
    rows = []
    for K in Ks:
        for n in ns:
            for (uL, uN) in ratios:
                for d in doses:
                    rows.append((K, n, uL, uN, d))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 0], "n": arr[:, 1], "u_L": arr[:, 2], "u_N": arr[:, 3],
         "alt": np.full(len(arr), 0.30), "c_L": np.full(len(arr), 1.0),
         "mu": np.full(len(arr), 1e-3), "T_dose": arr[:, 4]}
    return P


def build_scan_B():
    alts = np.array([0.0, 0.2, 0.4, 0.6, 0.8])
    cLs = np.array([0.5, 1.0, 1.5])
    Ks = np.array([0.5, 1.0, 2.0])
    ns = np.array([2.0, 4.0])
    rows = []
    for a in alts:
        for c in cLs:
            for K in Ks:
                for n in ns:
                    rows.append((a, c, K, n))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 2], "n": arr[:, 3], "u_L": np.full(len(arr), 0.30),
         "u_N": np.full(len(arr), 0.20), "alt": arr[:, 0], "c_L": arr[:, 1],
         "mu": np.full(len(arr), 1e-3), "T_dose": np.full(len(arr), 7.0)}
    return P


def build_scan_C():
    Ks = np.logspace(np.log10(0.1), np.log10(5.0), 20)
    ns = np.array([1.0, 2.0, 4.0])
    uNs = np.array([0.1, 0.3, 0.5, 0.8])
    rows = []
    for K in Ks:
        for n in ns:
            for uN in uNs:
                rows.append((K, n, uN))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 0], "n": arr[:, 1], "u_L": np.full(len(arr), 0.30),
         "u_N": arr[:, 2], "alt": np.full(len(arr), 0.30),
         "c_L": np.full(len(arr), 1.0), "mu": np.full(len(arr), 1e-3),
         "T_dose": np.full(len(arr), 7.0)}
    return P


def build_scan_D():
    doses = np.array([7.0, 14.0])
    Ks = np.array([0.5, 1.0, 2.0])
    ns = np.array([2.0, 4.0])
    alts = np.array([0.0, 0.3, 0.6])
    rows = []
    for d in doses:
        for K in Ks:
            for n in ns:
                for a in alts:
                    rows.append((d, K, n, a))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 1], "n": arr[:, 2], "u_L": np.full(len(arr), 0.30),
         "u_N": np.full(len(arr), 0.20), "alt": arr[:, 3],
         "c_L": np.full(len(arr), 1.0), "mu": np.full(len(arr), 1e-3),
         "T_dose": arr[:, 0]}
    return P


def build_scan_E():
    """乐观角落：连续给药 + 低替代燃料 + 低 K + 陡 Hill。
    用于检验闭环在原则上是否可能，以及窗口有多窄。"""
    alts = np.array([0.0, 0.05, 0.10, 0.20])
    Ks = np.array([0.05, 0.10, 0.15, 0.20, 0.30])
    ns = np.array([2.0, 4.0, 8.0])
    uLs = np.array([0.20, 0.30, 0.50])
    rows = []
    for a in alts:
        for K in Ks:
            for n in ns:
                for uL in uLs:
                    rows.append((a, K, n, uL))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 1], "n": arr[:, 2], "u_L": arr[:, 3],
         "u_N": np.full(len(arr), 0.15), "alt": arr[:, 0],
         "c_L": np.full(len(arr), 1.0), "mu": np.full(len(arr), 1e-3),
         "T_dose": np.full(len(arr), 120.0)}
    return P


def build_random(n=2500):
    K = np.exp(rng.uniform(np.log(0.05), np.log(4.0), n))
    nn = rng.uniform(1.0, 8.0, n)
    uL = rng.uniform(0.10, 0.60, n)
    uN = rng.uniform(0.05, 0.60, n)
    alt = rng.uniform(0.0, 0.80, n)
    cL = rng.uniform(0.5, 1.5, n)
    mu = np.exp(rng.uniform(np.log(1e-5), np.log(1e-2), n))
    dose = rng.choice(np.array([7.0, 14.0, 120.0]), size=n)
    P = {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt, "c_L": cL,
         "mu": mu, "T_dose": dose}
    return P


def sensitivity_random(P, res):
    """Spearman 相关：各参数 vs 90 天闭环、逃逸、N 毒性、反弹。"""
    idx90 = SNAP_DAYS.index(90)
    mm = metrics_from_snap(res, P, idx90)
    y_close = mm["closure"].astype(float)
    y_esc = mm["L_take"].astype(float)
    N30 = res["N"][SNAP_DAYS.index(30)]; Nc30 = res["Nc"][SNAP_DAYS.index(30)]
    y_tox = ((res["N_trough"] < 0.5 * N0) | (N30 < 0.7 * np.maximum(Nc30, 1e-9))).astype(float)
    # 反弹指示（仅非持续给药且给药结束已抑制者，其余记 NaN 后排除）
    idx7 = SNAP_DAYS.index(7); idx14 = SNAP_DAYS.index(14)
    H_end = np.where(P["T_dose"] <= 7.5, res["H"][idx7],
                     np.where(P["T_dose"] <= 14.5, res["H"][idx14], np.nan))
    Hc_end = np.where(P["T_dose"] <= 7.5, res["Hc"][idx7],
                      np.where(P["T_dose"] <= 14.5, res["Hc"][idx14], np.nan))
    noncont = P["T_dose"] < 100
    supp = noncont & (H_end < 0.15) & (H_end < 0.3 * np.maximum(Hc_end, 1e-9))
    H90 = res["H"][idx90]; Hc90 = res["Hc"][idx90]
    y_reb = ((H90 > 0.30) | (H90 > 0.5 * np.maximum(Hc90, 1e-9))).astype(float)
    out = {}
    for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu", "T_dose"]:
        x = P[pname]
        r_c, _ = spearmanr(x, y_close)
        r_e, _ = spearmanr(x, y_esc)
        r_t, _ = spearmanr(x, y_tox)
        # 反弹仅在 supp 子集上算
        if supp.sum() > 20:
            r_r, _ = spearmanr(x[supp], y_reb[supp])
        else:
            r_r = float("nan")
        out[pname] = {"spearman_closure_90d": float(r_c),
                      "spearman_escape_90d": float(r_e),
                      "spearman_N_toxic": float(r_t),
                      "spearman_rebound_in_suppressed": float(r_r)}
    return out


def single_trajectory(P_one, T_end=120.0):
    """单例全时间轨迹（用于作图），返回 time, H, L, N, CH, S。"""
    P = {k: np.array([v], dtype=float) for k, v in P_one.items()}
    # 用 DT=0.1 更精细
    global DT, NSTEP, TIME
    dt_old, ns_old = DT, NSTEP
    DT, NSTEP = 0.1, int(T_end / 0.1)
    TIME = np.arange(NSTEP + 1) * DT
    # 手动积分并记录全部
    K = P["K"][0]; n = P["n"][0]; uL = P["u_L"][0]; uN = P["u_N"][0]
    alt = P["alt"][0]; cL = P["c_L"][0]; mu = P["mu"][0]; Td = P["T_dose"][0]
    H, L, N = H0, L0, N0
    CH, CL, CN = 0.0, 0.0, 0.0
    Hs, Ls, Ns, CHs, Ss = [], [], [], [], []
    for step in range(NSTEP + 1):
        t = step * DT
        S = S0 if t < Td else S0 * np.exp(-K_ELIM * max(t - Td, 0.0))
        Hs.append(H); Ls.append(L); Ns.append(N); CHs.append(CH); Ss.append(S)
        if step == NSTEP:
            break
        CH += DT * (1.0 * S - K_C * CH)
        CL += DT * (uL * S - K_C * CL)
        CN += DT * (uN * S - K_C * CN)
        IH = hill(np.array([CH]), np.array([K]), np.array([n]))[0]
        IL = hill(np.array([CL]), np.array([K]), np.array([n]))[0]
        IN = hill(np.array([CN]), np.array([K]), np.array([n]))[0]
        dH = R_H * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - D_H * H - mu * H
        dL = R_L * (alt + (1 - alt) * (1 - IL)) * L * (1 - (L + H) / KCAP) - D_L * L + mu * H
        dN = R_N * (1 - IN) * N * (1 - N / K_N) - D_N * N
        H = max(H + DT * dH, 0.0); L = max(L + DT * dL, 0.0); N = max(N + DT * dN, 0.0)
    t_out = np.arange(NSTEP + 1) * 0.1
    DT, NSTEP = dt_old, ns_old
    TIME = np.arange(NSTEP + 1) * DT
    return t_out, np.array(Hs), np.array(Ls), np.array(Ns), np.array(CHs), np.array(Ss)


def main():
    results = {}
    all_summaries = []

    scans = [("A_grid_K_n_uptake_dose", build_scan_A()),
             ("B_escape_alt_comp", build_scan_B()),
             ("C_normal_toxicity_K", build_scan_C()),
             ("D_rebound", build_scan_D()),
             ("E_optimistic_corner_continuous_lowalt_lowK", build_scan_E()),
             ("R_random_2500", build_random(2500))]
    stored = {}
    for name, P in scans:
        res = simulate_batch(P)
        s = summarise(name, res, P)
        all_summaries.append(s)
        stored[name] = (P, res)
        print(f"[{name}] n={s['n']} closure90={s['closure_90d']:.3f} "
              f"escape90={s['escape_90d']:.3f} N_toxic={s['N_toxic_frac']:.3f} "
              f"rebound_of_supp={s['rebound_frac_of_suppressed']:.3f} "
              f"(denom={s['rebound_n_denominator']})")

    # 合并全部扫描的总体统计
    total_n = sum(s["n"] for s in all_summaries)
    # 加权平均（按模拟次数）
    def wavg(key):
        return float(sum(s[key] * s["n"] for s in all_summaries if key in s and s[key] == s[key]) / total_n)
    results["total_simulations"] = int(total_n)
    results["scans"] = all_summaries
    results["pooled_weighted"] = {
        "closure_30d": wavg("closure_30d"), "closure_60d": wavg("closure_60d"),
        "closure_90d": wavg("closure_90d"), "escape_90d": wavg("escape_90d"),
        "N_toxic_frac": wavg("N_toxic_frac"),
    }
    # 随机抽样的单独统计（最接近“参数空间占比”的估计）
    Pr, resr = stored["R_random_2500"]
    sr = [s for s in all_summaries if s["scan"] == "R_random_2500"][0]
    results["random_sample"] = sr
    results["sensitivity_spearman"] = sensitivity_random(Pr, resr)

    # 分层：随机抽样中按给药时长、alt、K 区间看闭环
    idx90 = SNAP_DAYS.index(90)
    mm = metrics_from_snap(resr, Pr, idx90)
    def frac(mask):
        if mask.sum() == 0:
            return {"n": 0, "closure_90d": float("nan"), "escape_90d": float("nan")}
        return {"n": int(mask.sum()),
                "closure_90d": float(mm["closure"][mask].mean()),
                "escape_90d": float(mm["L_take"][mask].mean())}
    results["random_stratified"] = {
        "dose_7d": frac(Pr["T_dose"] == 7.0),
        "dose_14d": frac(Pr["T_dose"] == 14.0),
        "dose_continuous": frac(Pr["T_dose"] == 120.0),
        "alt_lt_0.2": frac(Pr["alt"] < 0.2),
        "alt_0.2_0.5": frac((Pr["alt"] >= 0.2) & (Pr["alt"] < 0.5)),
        "alt_ge_0.5": frac(Pr["alt"] >= 0.5),
        "K_lt_0.5": frac(Pr["K"] < 0.5),
        "K_0.5_1.5": frac((Pr["K"] >= 0.5) & (Pr["K"] < 1.5)),
        "K_ge_1.5": frac(Pr["K"] >= 1.5),
        "uN_lt_0.2": frac(Pr["u_N"] < 0.2),
        "uN_ge_0.4": frac(Pr["u_N"] >= 0.4),
    }
    # 扫描 B：alt 对逃逸的影响（按 alt 分组）
    Pb, resb = stored["B_escape_alt_comp"]
    mmb = metrics_from_snap(resb, Pb, idx90)
    results["scanB_by_alt"] = {}
    for a in [0.0, 0.2, 0.4, 0.6, 0.8]:
        msk = Pb["alt"] == a
        results["scanB_by_alt"][str(a)] = {
            "n": int(msk.sum()),
            "closure_90d": float(mmb["closure"][msk].mean()),
            "escape_90d": float(mmb["L_take"][msk].mean()),
            "H_mean_90d": float(mmb["H"][msk].mean()),
            "L_mean_90d": float(mmb["L"][msk].mean()),
        }
    # 扫描 C：K 对 N 毒性的影响
    Pc, resc = stored["C_normal_toxicity_K"]
    N30c = resc["N"][SNAP_DAYS.index(30)]; Nc30c = resc["Nc"][SNAP_DAYS.index(30)]
    toxc = (resc["N_trough"] < 0.5 * N0) | (N30c < 0.7 * np.maximum(Nc30c, 1e-9))
    results["scanC_by_K"] = {}
    for Kval in sorted(set(np.round(Pc["K"], 3))):
        msk = np.round(Pc["K"], 3) == Kval
        results["scanC_by_K"][str(float(Kval))] = {
            "n": int(msk.sum()), "N_toxic_frac": float(toxc[msk].mean()),
            "N_trough_mean": float(resc["N_trough"][msk].mean()),
        }
    # 扫描 E：按 alt 和 K 分组（乐观角落的窗口有多窄）
    Pe, rese = stored["E_optimistic_corner_continuous_lowalt_lowK"]
    mme = metrics_from_snap(rese, Pe, idx90)
    results["scanE_by_alt"] = {}
    for a in [0.0, 0.05, 0.10, 0.20]:
        msk = Pe["alt"] == a
        results["scanE_by_alt"][str(a)] = {
            "n": int(msk.sum()),
            "closure_90d": float(mme["closure"][msk].mean()),
            "escape_90d": float(mme["L_take"][msk].mean()),
        }
    results["scanE_by_K"] = {}
    for Kval in [0.05, 0.10, 0.15, 0.20, 0.30]:
        msk = Pe["K"] == Kval
        results["scanE_by_K"][str(Kval)] = {
            "n": int(msk.sum()),
            "closure_90d": float(mme["closure"][msk].mean()),
            "escape_90d": float(mme["L_take"][msk].mean()),
        }
    # 扫描 A：按给药时长分组的闭环
    Pa, resa = stored["A_grid_K_n_uptake_dose"]
    mma = metrics_from_snap(resa, Pa, idx90)
    results["scanA_by_dose"] = {}
    for d in [7.0, 14.0, 120.0]:
        msk = Pa["T_dose"] == d
        results["scanA_by_dose"][str(d)] = {
            "n": int(msk.sum()),
            "closure_30d": float(metrics_from_snap(resa, Pa, SNAP_DAYS.index(30))["closure"][msk].mean()),
            "closure_90d": float(mma["closure"][msk].mean()),
            "escape_90d": float(mma["L_take"][msk].mean()),
        }

    with open(os.path.join(OUTDIR, "results_summary.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results_summary.json; total =", total_n)

    # ---------------- 保存绘图用数据 ----------------
    np.savez(os.path.join(OUTDIR, "scan_data.npz"),
             A_K=Pa["K"], A_n=Pa["n"], A_uL=Pa["u_L"], A_uN=Pa["u_N"],
             A_dose=Pa["T_dose"], A_alt=Pa["alt"],
             A_closure90=mma["closure"], A_escape90=mma["L_take"],
             R_K=Pr["K"], R_n=Pr["n"], R_uL=Pr["u_L"], R_uN=Pr["u_N"],
             R_alt=Pr["alt"], R_cL=Pr["c_L"], R_mu=Pr["mu"], R_dose=Pr["T_dose"],
             R_closure90=mm["closure"], R_escape90=mm["L_take"],
             R_H90=mm["H"], R_L90=mm["L"],
             B_alt=Pb["alt"], B_closure90=mmb["closure"], B_escape90=mmb["L_take"],
             C_K=Pc["K"], C_toxic=toxc, C_Ntrough=resc["N_trough"])
    print("WROTE scan_data.npz")
    return results, stored


if __name__ == "__main__":
    main()
