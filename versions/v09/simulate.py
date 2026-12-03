"""
阈值糖代谢驯化疗法 — 第九版本 v09：降毒性专项（降低正常细胞摄取 u_N）
================================================================================
定位：本文件是“假说 + 计算建模”研究的第九版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

背景（v4 结论，见 round4/round4_report.md）：
- 三药（糖 + 自噬抑制 + FAO 抑制）分画像可耐受闭环 12-32%，最佳画像 A
  的 5 给 2 停臂 31.6%。核心瓶颈是毒性：毒性主要来自糖药本身，K 与毒性
  耦合未打破（K<=0.15 时毒性 100%，K=0.30 时 0%）；减量救不了低毒耐受
  画像（闭环与毒性 1:1 一起掉）。v4 报告明确指出：降毒性的第一优先是
  降低正常细胞摄取 u_N（u_N +0.1 就让 F 画像可耐受闭环掉 6.5 个百分点；
  A 画像毒性相关系数中 u_N 为 +0.49，仅次于 K 的 -0.58）。

本版本想法（不加药，改递送）：三种降低 u_N 的机制设想，各自建模为
u_N 的降低系数，并折算为“肿瘤浓度倍增系数”与“正常组织浓度降低系数”：

  机制 (a) 转运体选择性：利用肿瘤高表达的 GLUT1/GLUT3 与正常组织
      GLUT2/GLUT4 的差异，提高糖药对肿瘤转运体的选择性。
      假设范围：肿瘤富集 E_T = 1-2，正常组织系数 E_N = 0.5-1.0，
      选择性比 R = E_T/E_N = 1-4。
      依据：FDG-PET 肿瘤/肝 SUV 比约 2-5 倍（paper_full.md §2.11）；
      但 GLUT1 也在脑、红细胞、内皮表达，真实选择性不会高，
      故上限取 2 倍富集、正常组织最多降一半——按假设处理。
  机制 (b) 前药设计：糖药以无活性前药形式给药，只在肿瘤微环境
      （酸性、低氧、特定酶高表达）下激活。
      假设范围：E_T = 2-5，E_N = 0.2-0.5，R = 4-25。
      依据：未见针对本假说分子的公开数据，按假设处理；酸性/低氧
      激活前药在文献中确有先例，但激活倍数高度依赖微环境异质性，
      肿瘤内部并非处处酸性/低氧——E_T=5 已是乐观假设。
  机制 (c) 靶向递送：纳米载体/抗体偶联把药物富集到肿瘤，提高
      肿瘤/正常组织浓度比。
      假设范围：E_T = 2-10，E_N = 0.1-0.5，R = 4-100。
      依据：未见针对本假说分子的公开数据，按假设处理；且须注明
      现实约束——纳米粒肿瘤蓄积相对游离药通常只有约 2-3 倍
      （EPR 效应有限，文献综述量级），E_T=10 是非常乐观的假设；
      抗体偶联的肿瘤/正常比在有利情况下可达数倍到十倍量级，
      但同样未见本分子的实测数据。

递送模块（V09-1，唯一新增机制）：
  肿瘤有效浓度 = 血浆浓度 S(t) × E_T（H 与 L 均为肿瘤克隆，同乘 E_T）
  正常组织有效浓度 = 血浆浓度 S(t) × E_N
  实现方式：胞内浓度方程的摄取项乘以系数——
    dC_H/dt = E_T*S - k_c*C_H        （原为 1.0*S）
    dC_L/dt = u_L*E_T*S - k_c*C_L    （原为 u_L*S）
    dC_N/dt = u_N*E_N*S - k_c*C_N    （原为 u_N*S）
  其余全部沿用 v4：三药效应数学形式逐字沿用 v3（自噬 0.30*E2a*I；
  FAO：alt*(1-0.7*E2f)，L 额外死亡 0.10*E2f、H 0.03*E2f）；
  正常细胞毒性线性叠加 beta_a=0.15、beta_f=0.10；终点定义与 v4 相同
  （90 天闭环：H<0.15 且 H<0.3×对照，L 未接管；毒性按画像阈值；
  可耐受闭环 = 闭环且非毒性）。
  注意：E_T 与 E_N 在模型中等价于“肿瘤侧有效阈值 K/E_T”与
  “正常侧有效阈值 K/E_N”的分离——递送的全部作用就是把 K 的
  肿瘤/正常有效值拉开，这是本版本的核心机制解释。

与 v4 的口径一致性：
- 画像定义（A-F 的 r_scale/H0/L0/N0/毒性阈值/清除）逐字沿用 v4。
- 画像随机抽样采样框沿用 v4：K ~ loguniform(0.05, 1.0)，n ~ U(2, 8)，
  u_L ~ U(0.10, 0.60)，u_N ~ U(0.05, 0.60)，alt ~ U(0, 0.80)，
  c_L ~ U(0.5, 1.5)，mu ~ loguniform(1e-5, 1e-2)。
- 三药药效固定 eff_auto = eff_fao = 0.6（v4 主分析值），给药方式只用
  持续（2）与 5 给 2 停（3）。
- v4 对照臂 = 递送设置 (E_T=1, E_N=1.0) 的同一批抽样，本轮重跑以便
  同种子、同分母直接对比；v4 原报告数字见 round4_report.md §4.2。

扫描设计（V09-2）：
- 网格 G1：E_T ∈ {1,2,5,10} × E_N ∈ {1.0,0.5,0.2,0.1} × K ∈
  {0.05,0.15,0.30} × alt ∈ {0,0.2,0.4} × 给药 {持续, 5给2停}，
  r_scale=1.0，n=4，u_L=0.30，u_N=0.20，三药。共 288 次。
  用途：机制分解（纯富集 E_N=1 时扫 E_T；纯降正常摄取 E_T=1 时扫 E_N）
  与 K 分层。
- 画像随机抽样 G2：6 画像 × 7 档递送 × 2 种给药 × 200 次 = 16,800 次。
  7 档递送（E_T, E_N, R=E_T/E_N）：
    D0 基线       (1, 1.0) R=1    —— v4 三药对照
    D1 纯富集     (2, 1.0) R=2    —— 只提高肿瘤浓度，不降正常摄取
    D2 选择性     (2, 0.5) R=4    —— 机制 (a) 上限
    D3 前药弱     (5, 0.5) R=10   —— 机制 (b) 下限
    D4 前药强     (5, 0.2) R=25   —— 机制 (b) 上限
    D5 靶向中     (5, 0.1) R=50   —— 机制 (c) 中段
    D6 靶向强     (10, 0.1) R=100 —— 机制 (c) 上限（非常乐观）
  用途：分画像可耐受闭环随选择性比 R 的变化；求“可耐受闭环 >50%”
  所需的最小 R（阈值分析）；与 v4（12-32%）对照。
- 合计 17,088 次模拟。

诚实性声明（必读）：
- 三种机制的系数范围全部是假设，没有针对本假说分子的实测数据；
  文献只能给出 FDG 摄取比（2-5 倍）与纳米递送增强倍数（约 2-3 倍）
  的量级参考，不能直接换算为本模型的 E_T/E_N。
- E_T=10、E_N=0.1（R=100）是模型里的乐观上限，不是可实现的承诺；
  若只有 R≥50 才有意义，本报告将如实判为“不现实”。
- 不挑参数角落：阈值分析用全画像抽样（K、alt、u_N 全分布），
  不用网格单点切片。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261203)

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
K_ELIM_STD = np.log(2) / 0.5   # 标准清除：半衰期 0.5 天
TAU2 = 0.5 / np.log(2)         # 第二药暴露时间常数（天）
BETA_A = 0.15                  # 自噬抑制对 N 的附加毒性系数（v2/v3 假设）
BETA_F = 0.10                  # FAO 抑制对 N 的附加毒性系数（v4 假设）
S0_STD = 1.0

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

# ---------------- 递送设置（V09-2） ----------------
# (E_T 肿瘤富集, E_N 正常组织系数, 机制归属)
DELIVERY = {
    "D0_baseline":   dict(E_T=1.0,  E_N=1.0, R=1.0,   mech="无递送（v4 三药对照）"),
    "D1_enrich2":    dict(E_T=2.0,  E_N=1.0, R=2.0,   mech="纯富集（只提肿瘤浓度）"),
    "D2_selective":  dict(E_T=2.0,  E_N=0.5, R=4.0,   mech="(a) 转运体选择性上限"),
    "D3_prodrug_lo": dict(E_T=5.0,  E_N=0.5, R=10.0,  mech="(b) 前药下限"),
    "D4_prodrug_hi": dict(E_T=5.0,  E_N=0.2, R=25.0,  mech="(b) 前药上限"),
    "D5_target_med": dict(E_T=5.0,  E_N=0.1, R=50.0,  mech="(c) 靶向递送中段"),
    "D6_target_hi":  dict(E_T=10.0, E_N=0.1, R=100.0, mech="(c) 靶向递送上限（非常乐观）"),
}
DELIVERY_ORDER = list(DELIVERY.keys())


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


def simulate_v09_batch(P, bp):
    """向量化 Euler 积分（180 天），v4 三药 + V09-1 递送模块。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu,
       eff_auto, eff_fao, sched, E_T, E_N。
    bp: 本批公共参数 dict。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f = P["eff_fao"] * bp.get("eff_scale", 1.0)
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
        # [V09-1] 递送模块：肿瘤侧 ×E_T，正常侧 ×E_N
        CH += DT * (E_T * S_cur - K_C * CH)
        CL += DT * (uL * E_T * S_cur - K_C * CL)
        CN += DT * (uN * E_N * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)                       # FAO（v3）
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH                 # FAO + 自噬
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


def metrics_v09(res, bp, day):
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


def summarise_v09(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v09(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    return out


def build_profile_random(profile_key, n=200, seed=20261203):
    """画像随机抽样，采样框逐字沿用 v4 [R4-6]。"""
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


def run_arm(base_P, bp, delivery_key, sched):
    d = DELIVERY[delivery_key]
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), d["E_T"])
    P["E_N"] = np.full(len(base_P["K"]), d["E_N"])
    res = simulate_v09_batch(P, bp)
    return summarise_v09(f"{delivery_key}_sched{sched}", res, bp), res


def main():
    results = {"version": "v09", "delivery_mechanisms": {
        k: {"E_T": v["E_T"], "E_N": v["E_N"], "R": v["R"], "mech": v["mech"]}
        for k, v in DELIVERY.items()}}
    total = 0

    # ---------- G1 递送网格：E_T × E_N × K × alt × 给药 ----------
    E_Ts = [1.0, 2.0, 5.0, 10.0]
    E_Ns = [1.0, 0.5, 0.2, 0.1]
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.20, 0.40]
    scheds = [2, 3]
    rows = []
    for et in E_Ts:
        for en in E_Ns:
            for K in Ks:
                for a in alts:
                    for s in scheds:
                        rows.append((et, en, K, a, s))
    arr = np.array(rows, dtype=float)
    Pgrid = {"K": arr[:, 2], "n": np.full(len(arr), 4.0),
             "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
             "alt": arr[:, 3], "c_L": np.full(len(arr), 1.0),
             "mu": np.full(len(arr), 1e-3),
             "eff_auto": np.full(len(arr), 0.6),
             "eff_fao": np.full(len(arr), 0.6),
             "sched": arr[:, 4].astype(int),
             "E_T": arr[:, 0], "E_N": arr[:, 1]}
    bp_grid = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
               "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70}
    resg = simulate_v09_batch(Pgrid, bp_grid)
    mm90 = metrics_v09(resg, bp_grid, 90)
    mm180 = metrics_v09(resg, bp_grid, 180)
    total += len(arr)
    grid_out = {"n": int(len(arr))}
    # 按 (E_T, E_N) 分组汇总（两给药方式合并与分开）
    grid_out["by_delivery"] = {}
    for et in E_Ts:
        for en in E_Ns:
            m = (arr[:, 0] == et) & (arr[:, 1] == en)
            grid_out["by_delivery"][f"E_T{et:g}_E_N{en:g}"] = {
                "n": int(m.sum()), "R": float(et / en),
                "closure_90d": float(mm90["closure"][m].mean()),
                "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
                "escape_90d": float(mm90["L_take"][m].mean()),
                "N_toxic_frac": float(mm90["toxic"][m].mean()),
                "closure_180d": float(mm180["closure"][m].mean()),
                "tolerable_closure_180d": float(mm180["tolerable_closure"][m].mean()),
            }
    # 按 K 分层 × 递送（持续给药）
    grid_out["by_K_cont"] = {}
    for K in Ks:
        for et in E_Ts:
            for en in E_Ns:
                m = (arr[:, 2] == K) & (arr[:, 0] == et) & (arr[:, 1] == en) & (arr[:, 4] == 2)
                grid_out["by_K_cont"][f"K{K}_E_T{et:g}_E_N{en:g}"] = {
                    "n": int(m.sum()),
                    "closure_90d": float(mm90["closure"][m].mean()),
                    "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
                    "escape_90d": float(mm90["L_take"][m].mean()),
                    "N_toxic_frac": float(mm90["toxic"][m].mean()),
                }
    # 机制分解：纯富集（E_N=1 扫 E_T）vs 纯降正常摄取（E_T=1 扫 E_N），持续给药
    grid_out["decomposition_cont"] = {}
    for et in E_Ts:
        m = (arr[:, 1] == 1.0) & (arr[:, 0] == et) & (arr[:, 4] == 2)
        grid_out["decomposition_cont"][f"pure_enrich_E_T{et:g}"] = {
            "n": int(m.sum()),
            "closure_90d": float(mm90["closure"][m].mean()),
            "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
            "N_toxic_frac": float(mm90["toxic"][m].mean())}
    for en in E_Ns:
        m = (arr[:, 0] == 1.0) & (arr[:, 1] == en) & (arr[:, 4] == 2)
        grid_out["decomposition_cont"][f"pure_sparing_E_N{en:g}"] = {
            "n": int(m.sum()),
            "closure_90d": float(mm90["closure"][m].mean()),
            "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
            "N_toxic_frac": float(mm90["toxic"][m].mean())}
    results["G1_delivery_grid"] = grid_out
    print(f"[G1 grid] n={len(arr)}")
    for k, v in grid_out["by_delivery"].items():
        print(f"  {k} R={v['R']:g}: closure90={v['closure_90d']:.3f} "
              f"tol90={v['tolerable_closure_90d']:.3f} escape90={v['escape_90d']:.3f} "
              f"toxic={v['N_toxic_frac']:.3f}")

    # ---------- G2 画像随机抽样：6 画像 × 7 递送 × 2 给药 × 200 ----------
    results["G2_profiles"] = {}
    stored = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=200)
        bp = profile_bp(pk)
        results["G2_profiles"][pk] = {}
        stored[pk] = {}
        for dk in DELIVERY_ORDER:
            results["G2_profiles"][pk][dk] = {}
            stored[pk][dk] = {}
            for sched in (2, 3):
                s, res = run_arm(base_P, bp, dk, sched)
                results["G2_profiles"][pk][dk][f"sched{sched}"] = s
                stored[pk][dk][sched] = res
                total += s["n"]
                print(f"[{pk} {dk} sched{sched}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                      f"closure180={s['closure_180d']:.3f}")

    # ---------- 阈值分析：每画像可耐受闭环 >50% 所需的最小 R ----------
    results["threshold_R_for_tol50"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for sched in (2, 3):
            best = None
            for dk in DELIVERY_ORDER:
                tol = results["G2_profiles"][pk][dk][f"sched{sched}"]["tolerable_closure_90d"]
                if tol >= 0.50:
                    best = {"delivery": dk, "R": DELIVERY[dk]["R"],
                            "E_T": DELIVERY[dk]["E_T"], "E_N": DELIVERY[dk]["E_N"],
                            "tolerable_closure_90d": tol}
                    break
            results["threshold_R_for_tol50"][f"{pk}_sched{sched}"] = best
            print(f"[threshold {pk} sched{sched}] "
                  f"{'R>=' + str(best['R']) + ' (' + best['delivery'] + ') tol=' + format(best['tolerable_closure_90d'], '.3f') if best else 'R=100 仍未达到 50%'}")

    # ---------- 敏感性：A、F 画像在前药强档（D4）下的 Spearman ----------
    from scipy.stats import spearmanr
    results["sensitivity_D4"] = {}
    for pk in ["A", "F"]:
        base_P = build_profile_random(pk, n=200)
        bp = profile_bp(pk)
        d = DELIVERY["D4_prodrug_hi"]
        P = dict(base_P)
        P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
        P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
        P["sched"] = np.full(len(base_P["K"]), 2, dtype=int)
        P["E_T"] = np.full(len(base_P["K"]), d["E_T"])
        P["E_N"] = np.full(len(base_P["K"]), d["E_N"])
        res = simulate_v09_batch(P, bp)
        mm = metrics_v09(res, bp, 90)
        sens = {}
        for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu"]:
            x = P[pname].astype(float)
            rc, _ = spearmanr(x, mm["closure"].astype(float))
            rt, _ = spearmanr(x, mm["toxic"].astype(float))
            sens[pname] = {"spearman_closure_90d": float(rc),
                           "spearman_N_toxic": float(rt)}
        results["sensitivity_D4"][pk] = sens
        total += len(base_P["K"])
        print(f"[sensitivity {pk} D4] K closure r={sens['K']['spearman_closure_90d']:.2f}, "
              f"u_N toxic r={sens['u_N']['spearman_N_toxic']:.2f}")

    results["total_simulations_v09"] = int(total)
    results["v4_baseline_reference"] = {
        "note": "v4 三药分画像可耐受闭环（持续给药，n=500/臂）："
                "A 25.4%, B 24.4%, C 12.2%, D 13.6%, E 12.2%, F 15.0%；"
                "A 5给2停 31.6%。本轮 D0 基线为同模型同采样框重跑（n=200/臂），"
                "用于同分母直接对比。",
        "A": 25.4, "B": 24.4, "C": 12.2, "D": 13.6, "E": 12.2, "F": 15.0,
        "A_5on2off": 31.6}
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    # 保存绘图用数据
    np.savez(os.path.join(OUTDIR, "v09_data.npz"),
             grid_arr=arr, grid_closure90=mm90["closure"],
             grid_tol90=mm90["tolerable_closure"],
             grid_escape90=mm90["L_take"], grid_toxic90=mm90["toxic"],
             grid_closure180=mm180["closure"], grid_tol180=mm180["tolerable_closure"])
    print("WROTE results.json; TOTAL v09 =", total)
    return results


if __name__ == "__main__":
    main()
