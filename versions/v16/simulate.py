"""
阈值糖代谢驯化疗法 — v16：v09 × v13 联合——递送 × 基因型分层
========================================================================
定位：本文件是“假说 + 计算建模”研究的第 16 版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：把 v09 的递送（降正常摄取 u_N）叠加到 v13 的基因型分层
（三套基因型参数）上，看递送能否稳住 IDH 最优亚组的 180 天崩塌、
能否解锁 KRAS 的毒性锁死。

基础模型：逐字复用 v4 三药 ODE（H/L/N；Hill 阈值抑制 + logistic 竞争
+ H→L 突变；R_H=0.9/d, R_L=0.45/d, R_N=0.40/d；三药 = 糖药 + 自噬抑制
eff_auto=0.6 + FAO 抑制 eff_fao=0.6；毒性与终点定义与 v4/v09/v13 完全
一致）。患者画像 A–F 逐字沿用 v4。

本版本唯一新增 = v09 递送模块 [V09-1] + v13 基因型模块 [V13-1/2]
的叠加（两者在 v09/v13 中均已验证，无新机制）：
[V16-1] 递送：dC_H/dt = g_up*E_T*S - k_c*C_H；
         dC_L/dt = u_L*g_up*E_T*S - k_c*C_L；
         dC_N/dt = u_N*E_N*S - k_c*C_N。
         即肿瘤侧有效阈值 K/(g_up*E_T)，正常侧有效阈值 K/E_N
         （E_N 只乘在 u_N 上；注意 v09 写法是 u_N*E_N*S，与此等价）。
         扫 R = E_T/E_N = 1/4/10/25，对应档位：
           R1  (E_T=1, E_N=1.0)  无递送（v13 三药对照，同模型重跑）
           R4  (E_T=2, E_N=0.5)  v09 (a) 转运体选择性上限
           R10 (E_T=5, E_N=0.5)  v09 (b) 前药下限
           R25 (E_T=5, E_N=0.2)  v09 (b) 前药上限
[V16-2] 基因型：三套参数分布逐字沿用 v13（GENOTYPES 表，见下）：
         K/alt/u_L/g_up/r_mult。r_mult 只作用于肿瘤 rH/rL，
         不作用于 rN（v13 [V13-2b] 的修正，防刀锋假象）。
         定性方向有文献（KRAS 糖酵解↑/谷氨酰胺依赖：Ying Cell 2012,
         Son Nature 2013；IDH 产 2-HG：Dang Nature 2009；TP53 代谢调控：
         Vousden & Ryan Nat Rev Cancer 2009），数值映射未见公开数据、
         按假设处理（同 v13 报告 §2.2）。

扫描设计（合计 76,800 次）：
- 主臂 G1：6 画像 × 3 基因型 × 4 档 R × 2 给药（持续/5给2停）
  × n=500 = 72,000 次。同画像-基因型内四档 R 与两种给药共用同一批
  base_P（同批随机数配对），R 间差异不受抽样噪声污染。
- 稳健性 G2（配对扰动）：A/B/C 画像 × KRAS/IDH × R=4/25 × 持续给药
  × {基线，最坏角落} × n=200 = 4,800 次。最坏角落 = K×1.5、
  alt+0.15、药效×0.8、g_up×0.8、E_T×0.8、E_N×1.5（递送本身也变差：
  肿瘤富集打八折、正常摄取反弹 50%）。
- 敏感性：复用主臂已存结果（不另计模拟），Spearman。

终点：90 天与 180 天两套。闭环 = H<0.15 且 H<0.3×对照、L 未接管
（L>=0.15 且 L>H）；毒性 = 前 30 天 N 谷值 < f1×N0 或 N30 < f2×对照
N30（f1/f2 按画像）；可耐受闭环 = 闭环且非毒性。180 天崩塌指标：
tol180/tol90 保留率与绝对跌幅（pp）。

诚实性声明：
- 递送系数 E_T/E_N 与基因型数值映射全部是假设，无针对本假说分子的
  实测数据；FDG 摄取比（2–5 倍）只给 R=4 档量级支撑。
- 模型未计递送载体自身毒性、肿瘤核心灌注受限（v3 空间庇护所）、
  免疫、血糖波动、真实药代变异；N 房室粗糙，画像内相对比较比绝对值
  更可信（沿用 v4/v09/v13 警告）。
- 不挑参数角落：主结论用全画像-基因型抽样，不用网格单点切片。

作者：肿瘤代谢建模研究员；日期：2026-12-03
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
GENO_OFF = {"KRAS": 101, "IDH": 202, "TP53": 303}
PROF_OFF = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}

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
    rm = bp.get("r_mult", 1.0)  # [V13-2b] 只作用于肿瘤 rH/rL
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
        "version": "v16",
        "delivery": {k: {"E_T": v["E_T"], "E_N": v["E_N"], "R": v["R"], "mech": v["mech"]}
                     for k, v in DELIVERY.items()},
        "genotypes": {k: {kk: v[kk] for kk in
                          ("K_lo", "K_hi", "K_med", "alt_lo", "alt_hi",
                           "alt_med", "uL_lo", "uL_hi", "uL_med",
                           "g_up_lo", "g_up_hi", "g_up_med", "r_mult")}
                      for k, v in GENOTYPES.items()},
    }
    total = 0

    # ---------- G1 主臂：6 画像 × 3 基因型 × 4 R × 2 给药 × 500 ----------
    results["main"] = {}
    stored = {}  # 只存敏感性分析需要的少数臂：(pk,gk,R,sched) -> (res,P,bp)
    keep_keys = {("B", "IDH", "R4", 2), ("B", "IDH", "R25", 2),
                 ("A", "IDH", "R4", 3), ("C", "KRAS", "R4", 2),
                 ("B", "KRAS", "R4", 2), ("B", "TP53", "R4", 2)}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        results["main"][pk] = {}
        for gk in ["KRAS", "IDH", "TP53"]:
            base_P = build_random(pk, gk, n=500)
            bp = profile_bp(pk, gk)
            results["main"][pk][gk] = {}
            for dk in DELIVERY_ORDER:
                results["main"][pk][gk][dk] = {}
                for sched in (2, 3):
                    s, res, P = run_arm(base_P, bp, dk, sched)
                    results["main"][pk][gk][dk][SCHED_NAMES[sched]] = s
                    total += s["n"]
                    if (pk, gk, dk, sched) in keep_keys:
                        stored[(pk, gk, dk, sched)] = (res, P, bp)
                    print(f"[main {pk} {gk} {dk} {SCHED_NAMES[sched]}] "
                          f"tol90={s['tolerable_closure_90d']:.3f} "
                          f"tol180={s['tolerable_closure_180d']:.3f} "
                          f"closure90={s['closure_90d']:.3f} "
                          f"escape90={s['escape_90d']:.3f} "
                          f"escape180={s['escape_180d']:.3f} "
                          f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- 派生：180 天崩塌表 + KRAS 解锁阈值 ----------
    results["collapse_180d"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for gk in ["KRAS", "IDH", "TP53"]:
            for sched in ("continuous", "5on2off"):
                row = {}
                for dk in DELIVERY_ORDER:
                    s = results["main"][pk][gk][dk][sched]
                    row[dk] = {"tol90": s["tolerable_closure_90d"],
                               "tol180": s["tolerable_closure_180d"],
                               "drop_pp": s["tol_drop_pp_90_to_180"],
                               "retention": s["tol_retention_180_over_90"],
                               "closure90": s["closure_90d"],
                               "closure180": s["closure_180d"],
                               "escape180": s["escape_180d"],
                               "L_mean_180d": s["L_mean_180d"]}
                results["collapse_180d"][f"{pk}_{gk}_{sched}"] = row
    # KRAS 解锁：每画像×给药，90 天 / 180 天可耐受 >=50% 所需最小 R
    results["kras_unlock_R"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for sched in ("continuous", "5on2off"):
            for day in (90, 180):
                best = None
                for dk in DELIVERY_ORDER:
                    tol = results["main"][pk]["KRAS"][dk][sched][f"tolerable_closure_{day}d"]
                    if tol >= 0.50:
                        best = {"delivery": dk, "R": DELIVERY[dk]["R"],
                                f"tolerable_closure_{day}d": tol}
                        break
                results["kras_unlock_R"][f"{pk}_{sched}_{day}d"] = best
    # IDH 最优亚组在各 R 下的 180 天保留（B/D/E 持续 + A 5给2停）
    results["idh_collapse_check"] = {}
    for pk, sched in [("B", "continuous"), ("D", "continuous"),
                      ("E", "continuous"), ("A", "5on2off")]:
        for dk in DELIVERY_ORDER:
            s = results["main"][pk]["IDH"][dk][sched]
            results["idh_collapse_check"][f"{pk}_IDH_{dk}_{sched}"] = {
                "tol90": s["tolerable_closure_90d"],
                "tol180": s["tolerable_closure_180d"],
                "drop_pp": s["tol_drop_pp_90_to_180"],
                "retention": s["tol_retention_180_over_90"],
                "escape90": s["escape_90d"], "escape180": s["escape_180d"],
                "L_mean_90d": s["L_mean_90d"], "L_mean_180d": s["L_mean_180d"],
                "closure90": s["closure_90d"], "closure180": s["closure_180d"]}

    # ---------- G2 配对扰动：最坏角落（含递送变差） ----------
    results["perturbation"] = {}
    for pk in ["A", "B", "C"]:
        results["perturbation"][pk] = {}
        for gk in ["KRAS", "IDH"]:
            base_P = build_random(pk, gk, n=200, seed=20269916)
            bp = profile_bp(pk, gk)
            results["perturbation"][pk][gk] = {}
            for dk in ["R4", "R25"]:
                d = DELIVERY[dk]
                results["perturbation"][pk][gk][dk] = {}
                arms = {
                    "baseline": (dict(base_P), dict(bp), d["E_T"], d["E_N"], 1.0),
                    "worst_corner": (
                        dict(base_P, K=base_P["K"] * 1.5,
                             alt=np.minimum(base_P["alt"] + 0.15, 0.95),
                             g_up=base_P["g_up"] * 0.8),
                        dict(bp, eff_scale=0.8),
                        d["E_T"] * 0.8, d["E_N"] * 1.5, 1.0),
                }
                for aname, (Pmod, bpmod, et, en, _es) in arms.items():
                    P = dict(Pmod)
                    P["eff_auto"] = np.full(len(Pmod["K"]), 0.6)
                    P["eff_fao"] = np.full(len(Pmod["K"]), 0.6)
                    P["sched"] = np.full(len(Pmod["K"]), 2, dtype=int)
                    P["E_T"] = np.full(len(Pmod["K"]), et)
                    P["E_N"] = np.full(len(Pmod["K"]), en)
                    res = simulate_batch(P, bpmod)
                    s = summarise(f"perturb_{aname}", res, bpmod)
                    results["perturbation"][pk][gk][dk][aname] = s
                    total += s["n"]
                print(f"[perturb {pk} {gk} {dk}] base tol90="
                      f"{results['perturbation'][pk][gk][dk]['baseline']['tolerable_closure_90d']:.3f} "
                      f"tol180={results['perturbation'][pk][gk][dk]['baseline']['tolerable_closure_180d']:.3f} "
                      f"worst tol90={results['perturbation'][pk][gk][dk]['worst_corner']['tolerable_closure_90d']:.3f} "
                      f"tol180={results['perturbation'][pk][gk][dk]['worst_corner']['tolerable_closure_180d']:.3f}",
                      flush=True)

    # ---------- 敏感性（复用主臂，不另计模拟） ----------
    results["sensitivity"] = {}
    for key, (res, P, bp) in stored.items():
        pk, gk, dk, sched = key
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
        results["sensitivity"][f"{pk}_{gk}_{dk}_{SCHED_NAMES[sched]}"] = sens

    # 绘图备份：主臂可耐受闭环矩阵（90/180）
    np.savez(os.path.join(OUTDIR, "v16_data.npz"),
             **{f"tol90_{pk}_{gk}_{dk}_{sch}": np.array(
                 [results["main"][pk][gk][dk][sch]["tolerable_closure_90d"]])
                for pk in ["A", "B", "C", "D", "E", "F"]
                for gk in ["KRAS", "IDH", "TP53"]
                for dk in DELIVERY_ORDER for sch in ("continuous", "5on2off")},
             **{f"tol180_{pk}_{gk}_{dk}_{sch}": np.array(
                 [results["main"][pk][gk][dk][sch]["tolerable_closure_180d"]])
                for pk in ["A", "B", "C", "D", "E", "F"]
                for gk in ["KRAS", "IDH", "TP53"]
                for dk in DELIVERY_ORDER for sch in ("continuous", "5on2off")})

    results["total_simulations_v16"] = int(total)
    results["model_changes"] = [
        "V16-1 delivery (v09): tumour g_up*E_T, normal E_N; R=1/4/10/25",
        "V16-2 genotypes (v13): K/alt/u_L/g_up/r_mult per genotype; "
        "r_mult tumour-only; numeric mapping assumed, no public data",
        "G1 main 6 profiles x 3 genotypes x 4 R x 2 schedules n=500, "
        "paired base_P within profile-genotype (72,000)",
        "G2 paired worst corner A/B/C x KRAS/IDH x R4/R25 continuous n=200 "
        "(4,800); worst corner also degrades delivery E_T x0.8, E_N x1.5",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v16 =", total)
    return results


if __name__ == "__main__":
    main()
