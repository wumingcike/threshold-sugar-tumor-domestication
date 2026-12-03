"""
肿瘤阈值糖代谢驯化研究 — 分支 b12：v13 基因型 + 生长速率双重分层
============================================================================
定位：本文件是“假说 + 计算建模”研究的分支，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：v13 里基因型与生长速率是完全绑定的（KRAS 恒快 ×1.4、
IDH 恒慢 ×0.7、TP53 恒中 ×1.0），所以 v13 分不清“IDH 好是因为
高 K / 低 alt，还是仅仅因为长得慢”——本分支把两者解耦、交叉成
3 基因型 × 3 生长速率 = 9 格，看双重分层是否比单基因型分层多提供
信息，以及生长速率与基因型哪个是更强的分层变量。

从 v13 分出：唯一新增 = [B12-1] 生长速率独立轴（见下）；其余逐字复用
v16（= v4 三药 ODE + v09 递送 R=4 + v13 基因型 K/alt/u_L/g_up 分布）。

[B12-1] 生长速率独立轴：
  基因型只决定 K / alt / u_L / g_up 四个分布（逐字沿用 v13 的数值区间）；
  生长乘子 r_mult 不再由基因型决定，改为独立的三档：
    slow ×0.70 / mid ×1.00 / fast ×1.40。
  三档数值是 v13 基因型生长乘子的原值重用为独立网格，属假设——
  没有任何文献以本模型的单位报告过分基因型或分生长速率的 r_mult。
  方向性依据只有定性文献：KRAS 驱动肿瘤生长快、IDH 突变型胶质瘤
  生长相对慢（与 v13 §2.2 相同文献方向，Ying Cell 2012；Dang
  Nature 2009 等），但“快/慢”被量化为 ×1.4/×0.7 是假设。
  r_mult 只作用于肿瘤 rH/rL，不作用于 rN（v13 [V13-2b] 修正）。
  总生长速率 = 画像 r_scale × 生长档（画像 A 0.25 … C 1.00，沿用 v4）。

[B12-2] 单基因型预测（零假设）的定义：
  对角格 = v13/v16 的默认配对：KRAS-fast、IDH-slow、TP53-mid。
  非对角格 − 对角格 = “只改生长速率”带来的偏离；超过 ±5pp 才解读。
  另设加性预测：cell − (基因型边际均值 + 生长边际均值 − 总均值)，
  偏离大 = 基因型×生长存在交互（非加性）。

结构性事先声明（不是结果，是模型结构）：
  N 房室动力学与 r_mult 无关（rN 只由画像 r_scale 决定），所以同一
  (画像, 基因型, 给药) 内三档生长的毒性率在配对抽样下应完全相同；
  生长速率只能通过闭环/逃逸改变可耐受闭环，不能通过毒性改变它。
  若实测毒性在三档间不等，则是程序错误，先查代码再报结论。

扫描设计（合计 61,200 次）：
- 主臂 S1：9 格 × 6 画像 × 三药+R4 × 2 给药（持续/5给2停）× n=500
  = 54,000 次。同 (画像, 基因型) 内三档生长与两种给药共用同一批
  base_P（同批随机数配对），生长效应不受抽样噪声污染。
- 稳健性 S2（配对最坏角落）：B/C 画像 × 9 格 × 持续给药
  × {基线，最坏} × n=200 = 7,200 次。最坏角落 = K×1.5、alt+0.15、
  药效×0.8、g_up×0.8、E_T×0.8、E_N×1.5（沿用 v16 G2；生长档固定，
  不再叠加生长扰动——生长敏感性已由主臂的 9 格析因测完）。
- 敏感性：复用主臂已存结果（不另计模拟），Spearman。
- 终点：90 天与 180 天两套（v13 的教训：只报 90 天会高估慢生长亚组）。
  n=500 时标准误 ≤2.2pp；独立两臂之差标准误约 3.1pp；下文只有
  超过约 5pp 的差异才当作结论（配对比较除外）。

复现核查：对角格（KRAS-fast、IDH-slow、TP53-mid）R4 持续给药 90 天
可耐受闭环应与 v16 报告逐数吻合（抽样误差内）。

作者：分支研究员 b12；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数（与 v4/v09/v13/v16 一致） ----------------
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

# 基因型参数逐字沿用 v13，但去掉 r_mult（生长速率独立成轴，见 [B12-1]）
GENOTYPES = {
    "KRAS": dict(label="KRAS_高糖酵解_谷氨酰胺依赖",
                 K_lo=0.05, K_hi=0.30, K_med=0.122,
                 alt_lo=0.40, alt_hi=0.80, alt_med=0.60,
                 uL_lo=0.30, uL_hi=0.70, uL_med=0.50,
                 g_up_lo=1.30, g_up_hi=1.70, g_up_med=1.50),
    "IDH": dict(label="IDH_2-HG重编程_低糖酵解_OXPHOS依赖",
                K_lo=0.20, K_hi=0.90, K_med=0.424,
                alt_lo=0.00, alt_hi=0.25, alt_med=0.125,
                uL_lo=0.05, uL_hi=0.35, uL_med=0.20,
                g_up_lo=0.60, g_up_hi=0.90, g_up_med=0.75),
    "TP53": dict(label="TP53_代谢灵活性高_燃料切换自如",
                 K_lo=0.10, K_hi=0.60, K_med=0.245,
                 alt_lo=0.20, alt_hi=0.85, alt_med=0.525,
                 uL_lo=0.15, uL_hi=0.55, uL_med=0.35,
                 g_up_lo=0.90, g_up_hi=1.20, g_up_med=1.05),
}
# v13 的默认配对（对角格）：KRAS-fast、IDH-slow、TP53-mid
GENO_DEFAULT_GROWTH = {"KRAS": "fast", "IDH": "slow", "TP53": "mid"}

# 生长速率独立轴 [B12-1]：数值重用 v13 的基因型乘子，属假设
GROWTH = {
    "slow": dict(r_mult=0.70, label="慢 ×0.70"),
    "mid":  dict(r_mult=1.00, label="中 ×1.00"),
    "fast": dict(r_mult=1.40, label="快 ×1.40"),
}
GROWTH_ORDER = ["slow", "mid", "fast"]
GENO_OFF = {"KRAS": 101, "IDH": 202, "TP53": 303}
PROF_OFF = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}

# 递送只用 R=4 档（E_T=2、E_N=0.5，唯一有文献量级支撑的递送档）
DELIVERY = {"R4": dict(E_T=2.0, E_N=0.5, R=4.0,
                       mech="v09 (a) 转运体选择性上限")}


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
    """向量化 Euler 积分（180 天）：v4 三药 + v09 递送 R4 + v13 基因型
    + [B12-1] 独立生长轴。P: K, n, u_L, u_N, alt, c_L, mu, g_up,
    eff_auto, eff_fao, sched, E_T, E_N。"""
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
    rm = bp.get("r_mult", 1.0)  # [B12-1] 独立生长档，只作用于肿瘤 rH/rL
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


def profile_bp(profile_key, growth_key):
    prof = PROFILES[profile_key]
    r_mult = GROWTH[growth_key]["r_mult"]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "r_mult": r_mult,
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}


def run_arm(base_P, bp, sched):
    d = DELIVERY["R4"]
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), d["E_T"])
    P["E_N"] = np.full(len(base_P["K"]), d["E_N"])
    res = simulate_batch(P, bp)
    return summarise(f"R4_sched{sched}", res, bp), res, P


def main():
    results = {
        "branch": "b12",
        "parent_version": "v13 (genotype stratification) x v16 (R=4 delivery)",
        "delivery": {k: {"E_T": v["E_T"], "E_N": v["E_N"], "R": v["R"], "mech": v["mech"]}
                     for k, v in DELIVERY.items()},
        "genotypes": {k: {kk: v[kk] for kk in
                          ("K_lo", "K_hi", "K_med", "alt_lo", "alt_hi",
                           "alt_med", "uL_lo", "uL_hi", "uL_med",
                           "g_up_lo", "g_up_hi", "g_up_med")}
                      for k, v in GENOTYPES.items()},
        "growth_axis": {k: {"r_mult": v["r_mult"], "label": v["label"]}
                        for k, v in GROWTH.items()},
        "geno_default_growth": GENO_DEFAULT_GROWTH,
        "design_note": ("Paired base_P within (profile, genotype) across the "
                        "3 growth levels and 2 schedules: growth effects are "
                        "paired comparisons, free of sampling noise."),
    }
    total = 0

    # ---------- S1 主臂：9 格 × 6 画像 × 2 给药 × 500 = 54,000 ----------
    results["main"] = {}
    stored = {}
    keep_keys = {("B", "IDH", "slow", 2), ("B", "IDH", "fast", 2),
                 ("C", "KRAS", "slow", 2), ("C", "KRAS", "fast", 2),
                 ("B", "TP53", "fast", 2), ("C", "IDH", "fast", 2)}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        results["main"][pk] = {}
        for gk in ["KRAS", "IDH", "TP53"]:
            base_P = build_random(pk, gk, n=500)
            results["main"][pk][gk] = {}
            for gr in GROWTH_ORDER:
                bp = profile_bp(pk, gr)
                results["main"][pk][gk][gr] = {}
                for sched in (2, 3):
                    s, res, P = run_arm(base_P, bp, sched)
                    results["main"][pk][gk][gr][SCHED_NAMES[sched]] = s
                    total += s["n"]
                    if (pk, gk, gr, sched) in keep_keys:
                        stored[(pk, gk, gr, sched)] = (res, P, bp)
                    print(f"[main {pk} {gk} {gr} {SCHED_NAMES[sched]}] "
                          f"tol90={s['tolerable_closure_90d']:.3f} "
                          f"tol180={s['tolerable_closure_180d']:.3f} "
                          f"closure90={s['closure_90d']:.3f} "
                          f"escape90={s['escape_90d']:.3f} "
                          f"escape180={s['escape_180d']:.3f} "
                          f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- 结构核查：同 (画像, 基因型, 给药) 内三档生长的毒性应相同 ----------
    results["toxicity_structure_check"] = {}
    max_tox_spread = 0.0
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for gk in ["KRAS", "IDH", "TP53"]:
            for sched in ("continuous", "5on2off"):
                tox = [results["main"][pk][gk][gr][sched]["N_toxic_frac"]
                       for gr in GROWTH_ORDER]
                spread = max(tox) - min(tox)
                max_tox_spread = max(max_tox_spread, spread)
                results["toxicity_structure_check"][f"{pk}_{gk}_{sched}"] = {
                    "toxic_by_growth": {gr: tox[i] for i, gr in enumerate(GROWTH_ORDER)},
                    "spread": float(spread)}
    results["toxicity_structure_check"]["max_spread_all"] = float(max_tox_spread)

    # ---------- 派生：对角格复现核查（vs v16 R4 报告值） ----------
    # v16 报告：R4 持续给药 90 天可耐受闭环（KRAS A 17.8/B 36.6/C 45.2/
    # D 28.6/E 21.2/F 44.2；IDH A 66.4/B 91.6/C 34.2/D 83.8/E 73.0/F 39.6；
    # TP53 A 38.0/B 69.4/C 75.6/D 62.4/E 49.4/F 73.4）
    v16_r4_cont_tol90 = {
        ("A", "KRAS"): 0.178, ("B", "KRAS"): 0.366, ("C", "KRAS"): 0.452,
        ("D", "KRAS"): 0.286, ("E", "KRAS"): 0.212, ("F", "KRAS"): 0.442,
        ("A", "IDH"): 0.664, ("B", "IDH"): 0.916, ("C", "IDH"): 0.342,
        ("D", "IDH"): 0.838, ("E", "IDH"): 0.730, ("F", "IDH"): 0.396,
        ("A", "TP53"): 0.380, ("B", "TP53"): 0.694, ("C", "TP53"): 0.756,
        ("D", "TP53"): 0.624, ("E", "TP53"): 0.494, ("F", "TP53"): 0.734,
    }
    results["replication_check_diagonal_vs_v16"] = {}
    for (pk, gk), v16val in v16_r4_cont_tol90.items():
        gr = GENO_DEFAULT_GROWTH[gk]
        mine = results["main"][pk][gk][gr]["continuous"]["tolerable_closure_90d"]
        results["replication_check_diagonal_vs_v16"][f"{pk}_{gk}_{gr}"] = {
            "b12": mine, "v16_report": v16val, "diff_pp": float((mine - v16val) * 100)}

    # ---------- 派生：偏离对角格（单基因型预测） ----------
    results["deviation_from_diagonal"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for gk in ["KRAS", "IDH", "TP53"]:
            diag = GENO_DEFAULT_GROWTH[gk]
            for sched in ("continuous", "5on2off"):
                for day in (90, 180):
                    base = results["main"][pk][gk][diag][sched][f"tolerable_closure_{day}d"]
                    for gr in GROWTH_ORDER:
                        val = results["main"][pk][gk][gr][sched][f"tolerable_closure_{day}d"]
                        results["deviation_from_diagonal"][
                            f"{pk}_{gk}_{gr}_{sched}_{day}d"] = {
                            "cell_tol": val, "diagonal_tol": base,
                            "deviation_pp": float((val - base) * 100)}

    # ---------- 派生：双向分解（极差 + 方差分量，基于 9 格均值） ----------
    results["decomposition"] = {}
    for sched in ("continuous", "5on2off"):
        for day in (90, 180):
            for pk in ["A", "B", "C", "D", "E", "F"]:
                cell = {(gk, gr): results["main"][pk][gk][gr][sched][f"tolerable_closure_{day}d"]
                        for gk in ["KRAS", "IDH", "TP53"] for gr in GROWTH_ORDER}
                grand = float(np.mean(list(cell.values())))
                geno_mean = {gk: float(np.mean([cell[(gk, gr)] for gr in GROWTH_ORDER]))
                             for gk in ["KRAS", "IDH", "TP53"]}
                grow_mean = {gr: float(np.mean([cell[(gk, gr)] for gk in ["KRAS", "IDH", "TP53"]]))
                             for gr in GROWTH_ORDER}
                # 极差：固定生长时基因型极差（3 档生长取平均）；固定基因型时生长极差（3 基因型取平均）
                geno_range_at_growth = [max(cell[(gk, gr)] for gk in ["KRAS", "IDH", "TP53"])
                                        - min(cell[(gk, gr)] for gk in ["KRAS", "IDH", "TP53"])
                                        for gr in GROWTH_ORDER]
                grow_range_at_geno = [max(cell[(gk, gr)] for gr in GROWTH_ORDER)
                                      - min(cell[(gk, gr)] for gr in GROWTH_ORDER)
                                      for gk in ["KRAS", "IDH", "TP53"]]
                # 方差分量（9 格均值的双向 ANOVA，无重复）：SS 以均值为观测
                ss_geno = 3 * sum((geno_mean[gk] - grand) ** 2 for gk in ["KRAS", "IDH", "TP53"])
                ss_grow = 3 * sum((grow_mean[gr] - grand) ** 2 for gr in GROWTH_ORDER)
                ss_tot = sum((v - grand) ** 2 for v in cell.values())
                ss_inter = ss_tot - ss_geno - ss_grow
                # 加性偏离：cell - (geno_mean + grow_mean - grand)
                add_dev = {(gk, gr): float((cell[(gk, gr)]
                                            - (geno_mean[gk] + grow_mean[gr] - grand)) * 100)
                           for gk in ["KRAS", "IDH", "TP53"] for gr in GROWTH_ORDER}
                results["decomposition"][f"{pk}_{sched}_{day}d"] = {
                    "grand_mean_tol": grand,
                    "geno_marginal": geno_mean,
                    "growth_marginal": grow_mean,
                    "geno_range_mean_pp": float(np.mean(geno_range_at_growth) * 100),
                    "growth_range_mean_pp": float(np.mean(grow_range_at_geno) * 100),
                    "geno_range_by_growth_pp": [float(x * 100) for x in geno_range_at_growth],
                    "growth_range_by_geno_pp": [float(x * 100) for x in grow_range_at_geno],
                    "eta2_genotype": float(ss_geno / ss_tot) if ss_tot > 0 else None,
                    "eta2_growth": float(ss_grow / ss_tot) if ss_tot > 0 else None,
                    "eta2_interaction": float(ss_inter / ss_tot) if ss_tot > 0 else None,
                    "additive_deviation_pp": {f"{gk}_{gr}": v for (gk, gr), v in add_dev.items()},
                }

    # ---------- S2 配对最坏角落：B/C 画像 × 9 格 × 持续 × {基线，最坏} × 200 ----------
    results["perturbation"] = {}
    for pk in ["B", "C"]:
        results["perturbation"][pk] = {}
        for gk in ["KRAS", "IDH", "TP53"]:
            base_P = build_random(pk, gk, n=200, seed=20269916)
            results["perturbation"][pk][gk] = {}
            for gr in GROWTH_ORDER:
                bp = profile_bp(pk, gr)
                results["perturbation"][pk][gk][gr] = {}
                arms = {
                    "baseline": (dict(base_P), dict(bp), 2.0, 0.5, 1.0),
                    "worst_corner": (
                        dict(base_P, K=base_P["K"] * 1.5,
                             alt=np.minimum(base_P["alt"] + 0.15, 0.95),
                             g_up=base_P["g_up"] * 0.8),
                        dict(bp, eff_scale=0.8),
                        2.0 * 0.8, 0.5 * 1.5, 1.0),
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
                    results["perturbation"][pk][gk][gr][aname] = s
                    total += s["n"]
                print(f"[perturb {pk} {gk} {gr}] base tol90="
                      f"{results['perturbation'][pk][gk][gr]['baseline']['tolerable_closure_90d']:.3f} "
                      f"tol180={results['perturbation'][pk][gk][gr]['baseline']['tolerable_closure_180d']:.3f} "
                      f"worst tol90={results['perturbation'][pk][gk][gr]['worst_corner']['tolerable_closure_90d']:.3f} "
                      f"tol180={results['perturbation'][pk][gk][gr]['worst_corner']['tolerable_closure_180d']:.3f}",
                      flush=True)

    # ---------- 敏感性（复用主臂，不另计模拟） ----------
    results["sensitivity"] = {}
    for key, (res, P, bp) in stored.items():
        pk, gk, gr, sched = key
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
        results["sensitivity"][f"{pk}_{gk}_{gr}_{SCHED_NAMES[sched]}"] = sens

    np.savez(os.path.join(OUTDIR, "b12_data.npz"),
             **{f"tol90_{pk}_{gk}_{gr}_{sch}": np.array(
                 [results["main"][pk][gk][gr][sch]["tolerable_closure_90d"]])
                for pk in ["A", "B", "C", "D", "E", "F"]
                for gk in ["KRAS", "IDH", "TP53"]
                for gr in GROWTH_ORDER for sch in ("continuous", "5on2off")},
             **{f"tol180_{pk}_{gk}_{gr}_{sch}": np.array(
                 [results["main"][pk][gk][gr][sch]["tolerable_closure_180d"]])
                for pk in ["A", "B", "C", "D", "E", "F"]
                for gk in ["KRAS", "IDH", "TP53"]
                for gr in GROWTH_ORDER for sch in ("continuous", "5on2off")})

    results["total_simulations_b12"] = int(total)
    results["model_changes"] = [
        "B12-1 growth axis decoupled from genotype: slow x0.70 / mid x1.00 / "
        "fast x1.40 crossed with KRAS/IDH/TP53 (9 cells); values reuse v13 "
        "genotype multipliers as an assumption grid, no public data",
        "Genotype K/alt/u_L/g_up distributions verbatim v13; r_mult tumour-only",
        "Delivery R=4 only (E_T=2, E_N=0.5); triple drug eff_auto=eff_fao=0.6",
        "S1 main 9 cells x 6 profiles x 2 schedules n=500, paired base_P "
        "within (profile, genotype) (54,000)",
        "S2 paired worst corner B/C x 9 cells continuous n=200 (7,200); "
        "worst corner also degrades delivery E_T x0.8, E_N x1.5; growth fixed",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b12 =", total)
    return results


if __name__ == "__main__":
    main()
