"""
阈值糖代谢驯化疗法 — v08：四药组合（糖 + 自噬抑制 + FAO 抑制 + 谷氨酰胺酶抑制）
================================================================================
定位：本文件是“假说 + 计算建模”研究的 v08，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

背景与继承（逐条注明）：
[V08-0] 基础 ODE 与 v1/v2/v3/v4 完全一致：H 高代谢克隆 / L 低代谢逃逸克隆 /
      N 正常增殖细胞；Hill 阈值抑制 + logistic 竞争 + H→L 突变；
      R_H=0.9/d, R_L=0.45/d, R_N=0.40/d；D=0.05；KCAP=K_N=1.0。
      终点与 v4 同形：90 天 H<0.15 且 <0.3×对照、L 未接管为闭环；
      L≥0.15 且 L>H 为逃逸；毒性按画像阈值 (f1,f2) 判定；
      可耐受闭环 = 闭环 且 非毒性。
[V08-1] 三药部分逐字沿用 v4（round4_simulate.py [R4-1]）：
      - FAO：alt 降为 alt*(1-0.7*E2f)；L 额外死亡 0.10*E2f，
        H 额外死亡 0.03*E2f。
      - 自噬抑制：被抑制的细胞额外死亡 0.30*E2a*I。
      - 两个第二药各有自己的暴露 E2a/E2f，一阶趋近，tau2 = 0.5/ln2 天。
      - 正常细胞毒性系数 beta_a=0.15（自噬）、beta_f=0.10（FAO），均为假设。
[V08-2] 第四药：谷氨酰胺酶（GLS）抑制。效应数学形式沿用 v2/v3 的 GLS：
      降低 alt，无额外杀伤死亡（v2/v3 的 GLS 只有 alt 效应，无附加死亡；
      本版本不擅自给 GLS 加杀伤项）。暴露 E2g 一阶趋近目标 eff_g，
      tau2 与其余三药相同（假设，与糖药同量级；真实药代未知）。
      关键假设（A1，见报告第 2 节）：FAO 与谷氨酰胺是 alt 的两个独立
      平行分量，堵一条只去掉它自己的份额，堵两条按剩余分数相乘：
          alt_eff = alt * (1 - 0.7*E2f) * (1 - 1.0*E2g)
      其中 GLS 系数 1.0 沿用 v2/v3（alt_eff = alt*(1-E2)）。该乘法形式
      保证 eff_g=0 时四药模型逐字退化为 v4 三药（可直接对照），且不
      把同一份 alt 算两次。真实的两路分量占比与是否存在代偿上调
      （堵一路、另一路上调）未见公开数据，按假设处理；敏感性臂用
      50/50 加和分裂（alt_mode="add50"）检验结论是否依赖该形式。
[V08-3] 第四药对正常细胞的附加毒性系数 beta_g=0.15：沿用 v2 的 beta_N
      （GLS 作为第二药时的假设值 0.15）。未实测。两种叠加形式各算一遍：
      (a) 线性叠加 linear：penalty = 0.15*E2a + 0.10*E2f + 0.15*E2g；
      (b) 次线性叠加 rms（平方和开方）：penalty = sqrt((0.15*E2a)^2
          + (0.10*E2f)^2 + (0.15*E2g)^2)。
      N 生长率 × max(1-penalty, 0)。线性是 v4 的形式；rms 是本版本
      新增的对照假设，代表“多药毒性部分重叠、不完全相加”的情形。
      两种形式下三药基线（Eg=0）也各算一遍，边际提升只在同一毒性
      形式内比较。
[V08-4] 患者画像 A–F 与 v4 逐字相同（r_scale/H0/L0/N0/毒性阈值/清除），
      画像随机抽样采样框与 v4 相同（K ~ loguniform(0.05,1.0)，n ~ U(2,8)），
      且用与 v4 相同的种子与画像偏移量，使同一画像的同一批随机抽样
      与 v4 的三药臂逐例对应；本版本的三药-线性臂应复现 v4 数字
      （A 100%/25.4% 等），作为代码正确性核查。
[V08-5] 给药方式：持续（2）与 5 给 2 停（3）。时间跨度 180 天，dt=0.2 天。

诚实性声明（必读）：
- 模拟是理论验证，不是临床证据，更不是疗效证实。
- GLS 的 alt 分量占比、两路代偿、beta_g 与毒性叠加形式均为假设，
  未实测；四药联用的真实相互作用可能大于或小于本模型的两种形式。
- 不编造实验数据；阴性结果必须如实报告；不许为好看挑参数角落。

作者：肿瘤代谢建模研究员（v08）；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261208)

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
TAU2 = 0.5 / np.log(2)         # 药物暴露时间常数（天）
BETA_A = 0.15                  # 自噬抑制对 N 的附加毒性系数（假设，v2/v3/v4）
BETA_F = 0.10                  # FAO 抑制对 N 的附加毒性系数（假设，v4）
BETA_G = 0.15                  # [V08-3] GLS 抑制对 N 的附加毒性系数（假设，沿用 v2 beta_N）
S0_STD = 1.0

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

SCHED_NAMES = {2: "continuous", 3: "5on2off"}

# ---------------- 患者画像（与 v4 逐字相同） ----------------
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

# v4 三药分画像持续给药可耐受闭环（round4_report.md 表 4.2），用于逐画像对照
V4_TRIPLE_TOL90_CONT = {"A": 0.254, "B": 0.244, "C": 0.122,
                        "D": 0.136, "E": 0.122, "F": 0.150}
V4_TRIPLE_CLOSURE90_CONT = {"A": 1.000, "B": 0.772, "C": 0.612,
                            "D": 0.716, "E": 0.764, "F": 0.680}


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


def simulate_v08_batch(P, bp):
    """向量化 Euler 积分（180 天）。P: dict，值均为长度 m 的数组：
    K, n, u_L, u_N, alt, c_L, mu, eff_auto, eff_fao, eff_gls, sched。
    bp: 公共参数：H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2,
        tox_mode("linear"/"rms"), alt_mode("mult"/"add50"), eff_scale。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_scale = bp.get("eff_scale", 1.0)
    eff_a = P["eff_auto"] * eff_scale
    eff_f = P["eff_fao"] * eff_scale
    eff_g = P["eff_gls"] * eff_scale
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)
    tox_mode = bp.get("tox_mode", "linear")
    alt_mode = bp.get("alt_mode", "mult")

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m); E2g = np.zeros(m)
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
        E2g = E2g + (DT / TAU2) * (np.where(on, eff_g, 0.0) - E2g)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        # [V08-2] 第四药：GLS 降低 alt。主模型 mult：两路平行分量相乘；
        # 敏感性 add50：alt 平均分为 FAO 路与谷氨酰胺路，加和。
        if alt_mode == "add50":
            alt_eff = alt * (0.5 * (1.0 - 0.7 * E2f) + 0.5 * (1.0 - 1.0 * E2g))
        else:  # "mult"（主模型）
            alt_eff = alt * (1.0 - 0.7 * E2f) * (1.0 - 1.0 * E2g)
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH                 # FAO + 自噬（v4）
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL                 # GLS 无附加死亡（v2/v3）
        # [V08-3] 毒性叠加：线性 vs 次线性（平方和开方）
        if tox_mode == "rms":
            penalty = np.sqrt((BETA_A * E2a) ** 2 + (BETA_F * E2f) ** 2
                              + (BETA_G * E2g) ** 2)
        else:  # "linear"（v4 形式）
            penalty = BETA_A * E2a + BETA_F * E2f + BETA_G * E2g
        tox_factor = np.maximum(1.0 - penalty, 0.0)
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


def metrics_v08(res, bp, day):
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


def summarise_v08(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v08(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    return out


def build_profile_random(profile_key, n=500, seed=20261206):
    """与 v4 逐字相同的画像随机抽样（种子与偏移量相同，使三药臂可复现 v4）。
    K ~ loguniform(0.05, 1.0)；n ~ U(2, 8)；其余见 v4 [R4-6]。"""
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


def profile_bp(profile_key, tox_mode="linear", alt_mode="mult"):
    prof = PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
            "tox_mode": tox_mode, "alt_mode": alt_mode}


def run_profile_arm(profile_key, base_P, eff_a, eff_f, eff_g, sched=2,
                    tox_mode="linear", alt_mode="mult"):
    bp = profile_bp(profile_key, tox_mode=tox_mode, alt_mode=alt_mode)
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), eff_a)
    P["eff_fao"] = np.full(len(base_P["K"]), eff_f)
    P["eff_gls"] = np.full(len(base_P["K"]), eff_g)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    res = simulate_v08_batch(P, bp)
    name = (f"{profile_key}_a{eff_a}_f{eff_f}_g{eff_g}_s{sched}_"
            f"{tox_mode}_{alt_mode}")
    return summarise_v08(name, res, bp), res, P


def main():
    results = {"version": "v08",
               "regimen": "sugar + autophagy + FAO + GLS (quadruple)"}
    total = 0

    # ---------- G1 固定三药网格：扫第四药药效 × K × alt × 给药 × 毒性形式 ----------
    # 三药固定为 v4 标准剂量 eff_a=eff_f=0.6；r=1.0（快生长，最能分辨药效的切片）
    grid_rows = []
    for eg in [0.0, 0.3, 0.6, 0.9]:
        for K in [0.05, 0.15, 0.30]:
            for a in [0.0, 0.1, 0.2, 0.4]:
                for s in [2, 3]:
                    for tm in ["linear", "rms"]:
                        grid_rows.append((eg, K, a, s, tm))
    grid_out = {}
    for (eg, K, a, s, tm) in grid_rows:
        P = {"K": np.array([K]), "n": np.array([4.0]),
             "u_L": np.array([0.30]), "u_N": np.array([0.20]),
             "alt": np.array([a]), "c_L": np.array([1.0]),
             "mu": np.array([1e-3]),
             "eff_auto": np.array([0.6]), "eff_fao": np.array([0.6]),
             "eff_gls": np.array([eg]), "sched": np.array([s], dtype=int)}
        bp = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70,
              "tox_mode": tm, "alt_mode": "mult"}
        res = simulate_v08_batch(P, bp)
        sm = summarise_v08(f"grid_g{eg}_K{K}_alt{a}_s{s}_{tm}", res, bp)
        grid_out[f"g{eg}_K{K}_alt{a}_s{s}_{tm}"] = sm
        total += 1
    results["G1_fixed_triple_grid"] = grid_out
    print(f"[G1 grid] n={len(grid_rows)}")

    # G1 汇总：按 eff_g × 毒性形式 × 给药方式聚合可耐受闭环（90 天）
    g1_agg = {}
    for eg in [0.0, 0.3, 0.6, 0.9]:
        for tm in ["linear", "rms"]:
            for s in [2, 3]:
                vals = [v for k, v in grid_out.items()
                        if k.startswith(f"g{eg}_") and k.endswith(f"_s{s}_{tm}")]
                g1_agg[f"g{eg}_{tm}_s{s}"] = {
                    "n": len(vals),
                    "closure_90d": float(np.mean([v["closure_90d"] for v in vals])),
                    "tolerable_closure_90d": float(np.mean([v["tolerable_closure_90d"] for v in vals])),
                    "escape_90d": float(np.mean([v["escape_90d"] for v in vals])),
                    "N_toxic_frac": float(np.mean([v["N_toxic_frac"] for v in vals])),
                }
    # G1 按 K 分层（持续给药，线性毒性）：看四药的收益来自哪个 K 格
    g1_byK = {}
    for K in [0.05, 0.15, 0.30]:
        for eg in [0.0, 0.6, 0.9]:
            vals = [v for k, v in grid_out.items()
                    if k.startswith(f"g{eg}_K{K}_") and k.endswith("_s2_linear")]
            g1_byK[f"K{K}_g{eg}"] = {
                "n": len(vals),
                "closure_90d": float(np.mean([v["closure_90d"] for v in vals])),
                "tolerable_closure_90d": float(np.mean([v["tolerable_closure_90d"] for v in vals])),
                "escape_90d": float(np.mean([v["escape_90d"] for v in vals])),
                "N_toxic_frac": float(np.mean([v["N_toxic_frac"] for v in vals])),
            }
    results["G1_aggregated_by_effg_tox_sched"] = g1_agg
    results["G1_by_K_continuous_linear"] = g1_byK

    # ---------- G2 药效组合立方：eff_a × eff_f × eff_g（持续，线性，mult） ----------
    g2_out = {}
    for ea in [0.0, 0.6]:
        for ef in [0.0, 0.6]:
            for eg in [0.0, 0.6, 0.9]:
                for K in [0.05, 0.15, 0.30]:
                    for a in [0.2, 0.4]:
                        P = {"K": np.array([K]), "n": np.array([4.0]),
                             "u_L": np.array([0.30]), "u_N": np.array([0.20]),
                             "alt": np.array([a]), "c_L": np.array([1.0]),
                             "mu": np.array([1e-3]),
                             "eff_auto": np.array([ea]), "eff_fao": np.array([ef]),
                             "eff_gls": np.array([eg]), "sched": np.array([2], dtype=int)}
                        bp = {"H0": 0.08, "L0": 0.002, "N0": 0.60,
                              "k_elim": K_ELIM_STD, "S0": 1.0, "r_scale": 1.0,
                              "tox_f1": 0.50, "tox_f2": 0.70,
                              "tox_mode": "linear", "alt_mode": "mult"}
                        res = simulate_v08_batch(P, bp)
                        sm = summarise_v08(f"g2_a{ea}_f{ef}_g{eg}_K{K}_alt{a}", res, bp)
                        g2_out[f"a{ea}_f{ef}_g{eg}_K{K}_alt{a}"] = sm
                        total += 1
    g2_agg = {}
    for ea in [0.0, 0.6]:
        for ef in [0.0, 0.6]:
            for eg in [0.0, 0.6, 0.9]:
                vals = [v for k, v in g2_out.items()
                        if k.startswith(f"a{ea}_f{ef}_g{eg}_")]
                g2_agg[f"a{ea}_f{ef}_g{eg}"] = {
                    "n": len(vals),
                    "closure_90d": float(np.mean([v["closure_90d"] for v in vals])),
                    "tolerable_closure_90d": float(np.mean([v["tolerable_closure_90d"] for v in vals])),
                    "escape_90d": float(np.mean([v["escape_90d"] for v in vals])),
                    "N_toxic_frac": float(np.mean([v["N_toxic_frac"] for v in vals])),
                }
    results["G2_efficacy_cube"] = g2_out
    results["G2_aggregated"] = g2_agg
    print(f"[G2 cube] n={len(g2_out)}")

    # ---------- P1 画像随机抽样：持续给药 ----------
    # 每画像每臂 500 次；同一画像各臂共用同一批随机抽样（逐例配对比较）。
    # 臂：三药-线性（v4 复现）、三药-rms、四药 g0.3/0.6/0.9-线性、四药 g0.6/0.9-rms
    arms_cont = [
        ("triple_linear", 0.6, 0.6, 0.0, "linear"),
        ("triple_rms", 0.6, 0.6, 0.0, "rms"),
        ("quad_g0.3_linear", 0.6, 0.6, 0.3, "linear"),
        ("quad_g0.6_linear", 0.6, 0.6, 0.6, "linear"),
        ("quad_g0.6_rms", 0.6, 0.6, 0.6, "rms"),
        ("quad_g0.9_linear", 0.6, 0.6, 0.9, "linear"),
        ("quad_g0.9_rms", 0.6, 0.6, 0.9, "rms"),
    ]
    results["P1_profiles_continuous"] = {}
    base_draws = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        base_draws[pk] = base_P
        results["P1_profiles_continuous"][pk] = {}
        for (aname, ea, ef, eg, tm) in arms_cont:
            s, res, P = run_profile_arm(pk, base_P, ea, ef, eg, sched=2, tox_mode=tm)
            results["P1_profiles_continuous"][pk][aname] = s
            total += s["n"]
            print(f"[P1 {pk} {aname} cont] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                  f"closure180={s['closure_180d']:.3f}")

    # ---------- P2 画像随机抽样：5 给 2 停 ----------
    arms_5on2 = [
        ("triple_linear", 0.6, 0.6, 0.0, "linear"),
        ("quad_g0.6_linear", 0.6, 0.6, 0.6, "linear"),
        ("quad_g0.6_rms", 0.6, 0.6, 0.6, "rms"),
    ]
    results["P2_profiles_5on2off"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = base_draws[pk]
        results["P2_profiles_5on2off"][pk] = {}
        for (aname, ea, ef, eg, tm) in arms_5on2:
            s, res, P = run_profile_arm(pk, base_P, ea, ef, eg, sched=3, tox_mode=tm)
            results["P2_profiles_5on2off"][pk][aname] = s
            total += s["n"]
            print(f"[P2 {pk} {aname} 5on2off] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- P3 敏感性：alt 分裂形式 add50（A、C 画像，持续，线性） ----------
    # add50 下三药基线本身也变弱（FAO 只占 alt 的一半），故只做内部比较：
    # quad-add50 vs triple-add50，不与 v4 三药直接对比。
    results["P3_alt_split_add50_sensitivity"] = {}
    for pk in ["A", "C"]:
        base_P = base_draws[pk]
        results["P3_alt_split_add50_sensitivity"][pk] = {}
        for (aname, ea, ef, eg) in [("triple_add50", 0.6, 0.6, 0.0),
                                     ("quad_g0.6_add50", 0.6, 0.6, 0.6)]:
            s, res, P = run_profile_arm(pk, base_P, ea, ef, eg, sched=2,
                                        tox_mode="linear", alt_mode="add50")
            results["P3_alt_split_add50_sensitivity"][pk][aname] = s
            total += s["n"]
            print(f"[P3 {pk} {aname}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- 边际提升汇总（同一毒性形式内，四药 − 三药） ----------
    marginal = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        cont = results["P1_profiles_continuous"][pk]
        m = {
            "v4_reported_triple_tol90_cont": V4_TRIPLE_TOL90_CONT[pk],
            "v08_reproduced_triple_linear_tol90_cont": cont["triple_linear"]["tolerable_closure_90d"],
            "v08_reproduced_triple_linear_closure90_cont": cont["triple_linear"]["closure_90d"],
            "quad_g0.6_linear_tol90_cont": cont["quad_g0.6_linear"]["tolerable_closure_90d"],
            "quad_g0.6_linear_closure90_cont": cont["quad_g0.6_linear"]["closure_90d"],
            "marginal_tol_pp_linear_g0.6_vs_v4reported": 100 * (cont["quad_g0.6_linear"]["tolerable_closure_90d"] - V4_TRIPLE_TOL90_CONT[pk]),
            "marginal_tol_pp_linear_g0.6_vs_reproduced": 100 * (cont["quad_g0.6_linear"]["tolerable_closure_90d"] - cont["triple_linear"]["tolerable_closure_90d"]),
            "marginal_closure_pp_linear_g0.6_vs_reproduced": 100 * (cont["quad_g0.6_linear"]["closure_90d"] - cont["triple_linear"]["closure_90d"]),
            "quad_g0.9_linear_tol90_cont": cont["quad_g0.9_linear"]["tolerable_closure_90d"],
            "marginal_tol_pp_linear_g0.9_vs_v4reported": 100 * (cont["quad_g0.9_linear"]["tolerable_closure_90d"] - V4_TRIPLE_TOL90_CONT[pk]),
            "triple_rms_tol90_cont": cont["triple_rms"]["tolerable_closure_90d"],
            "quad_g0.6_rms_tol90_cont": cont["quad_g0.6_rms"]["tolerable_closure_90d"],
            "marginal_tol_pp_rms_g0.6": 100 * (cont["quad_g0.6_rms"]["tolerable_closure_90d"] - cont["triple_rms"]["tolerable_closure_90d"]),
            "quad_g0.9_rms_tol90_cont": cont["quad_g0.9_rms"]["tolerable_closure_90d"],
            "marginal_tol_pp_rms_g0.9": 100 * (cont["quad_g0.9_rms"]["tolerable_closure_90d"] - cont["triple_rms"]["tolerable_closure_90d"]),
            "best_quad_tol90_cont": max(cont[a]["tolerable_closure_90d"]
                                        for a in ["quad_g0.3_linear", "quad_g0.6_linear",
                                                  "quad_g0.6_rms", "quad_g0.9_linear", "quad_g0.9_rms"]),
            "best_quad_tol90_5on2off": max(results["P2_profiles_5on2off"][pk][a]["tolerable_closure_90d"]
                                           for a in ["quad_g0.6_linear", "quad_g0.6_rms"]),
            "triple_linear_toxic_cont": cont["triple_linear"]["N_toxic_frac"],
            "quad_g0.6_linear_toxic_cont": cont["quad_g0.6_linear"]["N_toxic_frac"],
            "quad_g0.6_rms_toxic_cont": cont["quad_g0.6_rms"]["N_toxic_frac"],
        }
        # 最佳四药臂名称（持续给药）
        best_arm = max(["quad_g0.3_linear", "quad_g0.6_linear", "quad_g0.6_rms",
                        "quad_g0.9_linear", "quad_g0.9_rms"],
                       key=lambda a: cont[a]["tolerable_closure_90d"])
        m["best_quad_arm_cont"] = best_arm
        marginal[pk] = m
    results["marginal_vs_v4_triple"] = marginal

    results["total_simulations_v08"] = int(total)
    results["model_changes"] = [
        "V08-2 fourth drug GLS: alt_eff = alt*(1-0.7*E2f)*(1-1.0*E2g) (mult, primary); "
        "no extra death for GLS (as in v2/v3); E2g first-order, tau2 = 0.5/ln2 d",
        "V08-3 beta_g = 0.15 (as v2 beta_N); toxicity in two forms: linear sum vs "
        "rms sqrt(sum of squares); N growth x max(1-penalty, 0)",
        "V08-4 profiles A-F identical to v4; same sampling frame and seeds as v4 "
        "so triple-linear arm reproduces v4",
        "V08-5 schedules continuous and 5on2off; horizon 180 d, dt = 0.2 d",
        "Sensitivity P3: alt_mode add50 (50/50 additive split) for profiles A and C",
    ]
    results["parameter_sources"] = {
        "BETA_G=0.15": "假设：沿用 v2 GLS 作为第二药时的 beta_N=0.15；未见公开数据，按假设处理",
        "GLS alt coefficient 1.0": "假设：沿用 v2/v3 GLS 形式 alt*(1-E2)；CB-839 IC50 文献量级见 paper_full.md 表 2.11（二手来源，仅量级参考），不能换算为本模型 eff_g；eff_g=0.9 为乐观假设，0.3-0.6 更稳妥",
        "FAO/GLS split (mult vs add50)": "假设：两路分量占比与代偿上调未见公开数据，按假设处理；主模型乘法、敏感性 50/50 加和",
        "toxicity superposition (linear/rms)": "假设：四药联用毒性叠加形式未见公开数据，两种形式各算一遍",
        "tau2, beta_a, beta_f, base ODE": "假设（v1-v4 沿用值）；见 paper_full.md 表 2.11",
    }
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v08 =", total)
    return results


if __name__ == "__main__":
    main()
