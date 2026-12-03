"""
阈值糖代谢驯化疗法 — v13：按基因型分层（KRAS vs IDH vs TP53 代谢表型）
========================================================================
定位：本文件是“假说 + 计算建模”研究的第 13 版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

基础模型：逐字复用 v4（round4_simulate.py）的三药 ODE——H 高代谢克隆 /
L 低代谢逃逸克隆 / N 正常增殖细胞；Hill 阈值抑制 + logistic 竞争 +
H→L 突变；R_H=0.9/d, R_L=0.45/d, R_N=0.40/d；三药 = 糖药 + 自噬抑制
(eff_auto=0.6) + FAO 抑制 (eff_fao=0.6)；毒性与终点定义与 v4 完全一致
（闭环 = 90 天 H<0.15 且 <0.3×对照、L<0.15；可耐受闭环 = 闭环且非毒性）。
患者画像 A–F 的定义（r_scale / H0 / L0 / N0 / 毒性阈值 / 清除）逐字
沿用 v4，见 round4_report.md 第 2 节。

本版本唯一新增（V13-1~V13-3）：
[V13-1] 基因型糖摄取乘子 g_up：胞内浓度方程的摄取项乘以 g_up——
      dC_H/dt = g_up·S − k_c·C_H；dC_L/dt = u_L·g_up·S − k_c·C_L；
      正常细胞 dC_N/dt 不变（u_N·S − k_c·C_N），因为正常细胞基因型
      与肿瘤基因型无关。g_up>1 等价于肿瘤侧有效阈值 K/g_up 更低。
[V13-2] 三套基因型参数分布（K / alt / u_L / g_up / 生长乘子），见
      GENOTYPES 表。定性方向有文献支持，数值映射无公开数据、
      按假设处理（详见 version_report.md 第 2 节，每项都标注了来源）。
[V13-3] 扫描：(a) 主臂：6 画像 × 3 基因型 × 三药 × 2 种给药
      （持续 / 5给2停），每臂 n=500；(b) K×alt 扫格：每基因型
      K 取均值×{0.5,0.75,1,1.5,2} × alt 取均值+{-0.15,0,+0.15}，
      每格 n=200；(c) 对照：同模型同采样框的“通用肿瘤”三药重跑
      （v4 采样框 K~logU(0.05,1.0)、alt~U(0,0.8)，n=500/臂）与
      单药对照（A、C 画像，n=300/臂），用于同分母对比；
      (d) 不确定性扰动：A、C 画像每基因型 K×1.5、alt+0.15、
      药效×0.8、最坏角落（四者齐出），每臂 n=200，同批随机数
      配对比较。

诚实性声明：
- 基因型→模型参数的数值映射（K 中位值、alt 区间、g_up、生长乘子）
  没有公开数据支撑，是按定性文献方向设定的假设值；改变这些数值
  会改变分层结论的幅度（但方向性结论见报告第 4 节的扰动分析）。
- 模型没有单独的氧化磷酸化（OXPHOS）房室：IDH 型的“OXPHOS 依赖”
  在模型里只能编码为低 alt + 慢生长 + 高 K，这是简化，不是等价。
- KRAS 型的“谷氨酰胺依赖高”在模型里编码为高 alt（替代燃料强）；
  三药里没有谷氨酰胺酶抑制剂，所以这条替代燃料路只被 FAO 部分
  堵住（alt×(1−0.7·E2f)），残留 alt 仍高——这是 KRAS 逃逸高的
  机制来源，也是模型的诚实局限（见报告）。
- 不编造实验数据；阴性结果与不适用基因型/画像必须如实报告。

作者：肿瘤代谢建模研究员；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261213)

# ---------------- 基础参数（与 v4 一致） ----------------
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

# ---------------- 基因型参数（V13-2） ----------------
# K_lo/K_hi: K 的 loguniform 采样区间；K_med 为几何中位；
# alt_lo/alt_hi: alt 均匀采样区间；alt_med 为中位；
# uL_lo/uL_hi: L 克隆摄取 u_L 采样区间；
# g_up_lo/g_up_hi: 糖摄取乘子采样区间；g_up_med 为中位；
# r_mult: 生长速率乘子（乘在画像 r_scale 上，[V13-2b] 只作用于肿瘤
# rH/rL，不作用于正常细胞 rN——基因型是肿瘤属性；若乘在 rN 上会
# 造出 v4 §4.6 诊断过的刀锋假象。第一版代码曾误乘在 rN 上，已修正重跑。）
# 来源标注见 version_report.md 第 2 节：定性方向有文献，数值按假设处理。
GENOTYPES = {
    "KRAS": dict(label="KRAS_高糖酵解_谷氨酰胺依赖",
                 K_lo=0.05, K_hi=0.30, K_med=0.122,
                 alt_lo=0.40, alt_hi=0.80, alt_med=0.60,
                 uL_lo=0.30, uL_hi=0.70, uL_med=0.50,
                 g_up_lo=1.30, g_up_hi=1.70, g_up_med=1.50,
                 r_mult=1.40,
                 basis="KRAS驱动糖酵解增强、GLUT1上调、谷氨酰胺依赖"
                       "（定性：文献；数值：未见公开数据，按假设处理）"),
    "IDH": dict(label="IDH_2-HG重编程_低糖酵解_OXPHOS依赖",
                K_lo=0.20, K_hi=0.90, K_med=0.424,
                alt_lo=0.00, alt_hi=0.25, alt_med=0.125,
                uL_lo=0.05, uL_hi=0.35, uL_med=0.20,
                g_up_lo=0.60, g_up_hi=0.90, g_up_med=0.75,
                r_mult=0.70,
                basis="IDH突变产2-HG、糖酵解相对低、OXPHOS依赖高、"
                      "生长偏慢（定性：文献；数值：未见公开数据，"
                      "按假设处理；OXPHOS无单独房室，见文件头）"),
    "TP53": dict(label="TP53_代谢灵活性高_燃料切换自如",
                 K_lo=0.10, K_hi=0.60, K_med=0.245,
                 alt_lo=0.20, alt_hi=0.85, alt_med=0.525,
                 uL_lo=0.15, uL_hi=0.55, uL_med=0.35,
                 g_up_lo=0.90, g_up_hi=1.20, g_up_med=1.05,
                 r_mult=1.00,
                 basis="p53失活后代谢灵活性高、糖与替代燃料切换自如"
                       "（定性：文献；数值：未见公开数据，按假设处理；"
                       "alt区间最宽，编码“可变”）"),
}
# 通用肿瘤对照（v4 采样框，逐字沿用 v4 的 R4-6）
GENERIC = dict(K_lo=0.05, K_hi=1.0, alt_lo=0.0, alt_hi=0.80,
               uL_lo=0.10, uL_hi=0.60, uN_lo=0.05, uN_hi=0.60,
               g_up_lo=1.0, g_up_hi=1.0, r_mult=1.0)

GENO_OFF = {"KRAS": 101, "IDH": 202, "TP53": 303}
PROF_OFF = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}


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
    """向量化 Euler 积分（180 天），v4 simulate_r4_batch + V13-1 g_up。
    P: K, n, u_L, u_N, alt, c_L, mu, g_up, eff_auto, eff_fao, sched。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    g_up = P["g_up"]
    eff_a = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f = P["eff_fao"] * bp.get("eff_scale", 1.0)
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    # [V13-2b] 生长乘子只作用于肿瘤（rH/rL），不作用于正常细胞 rN：
    # 基因型是肿瘤的属性，正常骨髓/肠道周转不应随肿瘤基因型变快变慢。
    # 若把 r_mult 也乘在 rN 上，IDH（×0.7）会把 N 稳态值压到毒性线之下，
    # 造成“毒性 100%”的刀锋假象——正是 v4 报告 §4.6 诊断过的那类错误。
    rm = bp.get("r_mult", 1.0)
    rH = R_H * rs * rm; rL = R_L * rs * rm; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)
    debulk_day = bp.get("debulk_day", None)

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
        # [V13-1] 肿瘤侧摄取乘 g_up；正常细胞侧不变
        CH += DT * (g_up * S_cur - K_C * CH)
        CL += DT * (uL * g_up * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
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
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    return out


def build_random(profile_key, genotype_key, n, seed=20261213):
    """基因型分层随机抽样。u_N 与画像无关（正常细胞无肿瘤基因型），
    采样框沿用 v4：u_N~U(0.05,0.60)；n~U(2,8)；c_L~U(0.5,1.5)；
    mu~logU(1e-5,1e-2)。K/alt/u_L/g_up 按基因型分布采样。"""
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


def build_generic_random(profile_key, n, seed=20261213):
    """v4 通用肿瘤采样框（同模型对照）：K~logU(0.05,1.0)，alt~U(0,0.8)，
    u_L~U(0.10,0.60)，g_up=1。"""
    r = np.random.default_rng(seed + 999 + PROF_OFF[profile_key])
    K = np.exp(r.uniform(np.log(0.05), np.log(1.0), n))
    nn = r.uniform(2.0, 8.0, n)
    uL = r.uniform(0.10, 0.60, n)
    uN = r.uniform(0.05, 0.60, n)
    alt = r.uniform(0.0, 0.80, n)
    cL = r.uniform(0.5, 1.5, n)
    mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
    return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
            "c_L": cL, "mu": mu, "g_up": np.ones(n)}


def profile_bp(profile_key, genotype_key=None):
    prof = PROFILES[profile_key]
    r_mult = GENOTYPES[genotype_key]["r_mult"] if genotype_key else 1.0
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "r_mult": r_mult,
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
            "debulk_day": None}


def run_arm(base_P, bp, eff_auto, eff_fao, sched):
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), eff_auto)
    P["eff_fao"] = np.full(len(base_P["K"]), eff_fao)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    res = simulate_batch(P, bp)
    return summarise("arm", res, bp), res, P


def main():
    results = {"genotypes": {k: {kk: v[kk] for kk in
                                 ("K_lo", "K_hi", "K_med", "alt_lo", "alt_hi",
                                  "alt_med", "uL_lo", "uL_hi", "uL_med",
                                  "g_up_lo", "g_up_hi", "g_up_med", "r_mult")}
                          for k, v in GENOTYPES.items()}}
    total = 0

    # ---------- (a) 主臂：6 画像 × 3 基因型 × 三药 × 2 给药，n=500 ----------
    results["main_triple"] = {}
    stored = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        results["main_triple"][pk] = {}
        stored[pk] = {}
        for gk in ["KRAS", "IDH", "TP53"]:
            base_P = build_random(pk, gk, n=500)
            bp = profile_bp(pk, gk)
            results["main_triple"][pk][gk] = {}
            stored[pk][gk] = {}
            for sched in (2, 3):
                s, res, P = run_arm(base_P, bp, 0.6, 0.6, sched)
                results["main_triple"][pk][gk][SCHED_NAMES[sched]] = s
                stored[pk][gk][sched] = (res, P, bp)
                total += s["n"]
                print(f"[main {pk} {gk} {SCHED_NAMES[sched]}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
                      f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- (c1) 通用肿瘤对照：6 画像 × 2 给药，三药，n=500 ----------
    results["generic_triple_control"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_generic_random(pk, n=500)
        bp = profile_bp(pk, None)
        results["generic_triple_control"][pk] = {}
        for sched in (2, 3):
            s, res, P = run_arm(base_P, bp, 0.6, 0.6, sched)
            results["generic_triple_control"][pk][SCHED_NAMES[sched]] = s
            total += s["n"]
            print(f"[generic {pk} {SCHED_NAMES[sched]}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- (c2) 单药对照：A、C 画像 × 3 基因型 × 2 给药，n=300 ----------
    results["mono_control"] = {}
    for pk in ["A", "C"]:
        results["mono_control"][pk] = {}
        for gk in ["KRAS", "IDH", "TP53"]:
            base_P = build_random(pk, gk, n=300)
            bp = profile_bp(pk, gk)
            results["mono_control"][pk][gk] = {}
            for sched in (2, 3):
                s, res, P = run_arm(base_P, bp, 0.0, 0.0, sched)
                results["mono_control"][pk][gk][SCHED_NAMES[sched]] = s
                total += s["n"]
                print(f"[mono {pk} {gk} {SCHED_NAMES[sched]}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f}", flush=True)

    # ---------- (b) K×alt 扫格：每基因型 5 K × 3 alt，每格 n=200 ----------
    # 固定画像 C（快生长、高负荷，最能分出基因型差异）持续给药；
    # 另在 A 画像上复核一格（K=均值、alt=均值）以确认画像无关性见报告。
    # 格点参数：K = K_med × {0.5,0.75,1,1.5,2}；alt = alt_med + {-0.15,0,+0.15}
    # （截断到 [0, 0.95]）；其余参数按基因型分布随机抽（u_L、n、c_L、mu、g_up）。
    results["K_alt_sweep"] = {}
    for gk in ["KRAS", "IDH", "TP53"]:
        g = GENOTYPES[gk]
        results["K_alt_sweep"][gk] = {}
        for pk in ["C", "A"]:
            bp = profile_bp(pk, gk)
            results["K_alt_sweep"][gk][pk] = {}
            for kmult in (0.5, 0.75, 1.0, 1.5, 2.0):
                for dalt in (-0.15, 0.0, 0.15):
                    Kfix = g["K_med"] * kmult
                    afix = float(np.clip(g["alt_med"] + dalt, 0.0, 0.95))
                    r = np.random.default_rng(
                        20261213 + GENO_OFF[gk] + PROF_OFF[pk]
                        + int(kmult * 100) + int((dalt + 0.15) * 100))
                    n_s = 200
                    P = {"K": np.full(n_s, Kfix),
                         "n": r.uniform(2.0, 8.0, n_s),
                         "u_L": r.uniform(g["uL_lo"], g["uL_hi"], n_s),
                         "u_N": r.uniform(0.05, 0.60, n_s),
                         "alt": np.full(n_s, afix),
                         "c_L": r.uniform(0.5, 1.5, n_s),
                         "mu": np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n_s)),
                         "g_up": r.uniform(g["g_up_lo"], g["g_up_hi"], n_s),
                         "eff_auto": np.full(n_s, 0.6),
                         "eff_fao": np.full(n_s, 0.6),
                         "sched": np.full(n_s, 2, dtype=int)}
                    res = simulate_batch(P, bp)
                    s = summarise("sweep", res, bp)
                    key = f"Kx{kmult}_dalt{dalt:+.2f}"
                    results["K_alt_sweep"][gk][pk][key] = s
                    total += s["n"]
            print(f"[sweep {gk} done] total so far={total}", flush=True)

    # ---------- (d) 不确定性扰动：A、C 画像 × 3 基因型，持续给药，n=200 ----------
    # 同批随机数配对：基线与四个扰动用同一批 base_P。
    results["perturbation"] = {}
    for pk in ["A", "C"]:
        results["perturbation"][pk] = {}
        for gk in ["KRAS", "IDH", "TP53"]:
            base_P = build_random(pk, gk, n=200, seed=20269999)
            bp = profile_bp(pk, gk)
            results["perturbation"][pk][gk] = {}
            arms = {
                "baseline": (dict(base_P), dict(bp)),
                "K_x1.5": (dict(base_P, K=base_P["K"] * 1.5), dict(bp)),
                "alt_plus0.15": (dict(base_P, alt=np.minimum(base_P["alt"] + 0.15, 0.95)), dict(bp)),
                "eff_x0.8": (dict(base_P), dict(bp, eff_scale=0.8)),
                "gup_x0.8": (dict(base_P, g_up=base_P["g_up"] * 0.8), dict(bp)),
                "worst_corner": (dict(base_P, K=base_P["K"] * 1.5,
                                      alt=np.minimum(base_P["alt"] + 0.15, 0.95),
                                      g_up=base_P["g_up"] * 0.8),
                                 dict(bp, eff_scale=0.8)),
            }
            for aname, (Pmod, bpmod) in arms.items():
                s, res, P = run_arm(Pmod, bpmod, 0.6, 0.6, 2)
                results["perturbation"][pk][gk][aname] = s
                total += s["n"]
            base_tol = results["perturbation"][pk][gk]["baseline"]["tolerable_closure_90d"]
            worst_tol = results["perturbation"][pk][gk]["worst_corner"]["tolerable_closure_90d"]
            print(f"[perturb {pk} {gk}] baseline tol90={base_tol:.3f} "
                  f"worst tol90={worst_tol:.3f}", flush=True)

    # ---------- 敏感性：A 画像三药持续给药臂，Spearman ----------
    results["sensitivity"] = {}
    for pk in ["A", "C"]:
        results["sensitivity"][pk] = {}
        for gk in ["KRAS", "IDH", "TP53"]:
            res, P, bp = stored[pk][gk][2]
            mm = metrics(res, bp, 90)
            sens = {}
            for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu", "g_up"]:
                x = P[pname].astype(float)
                rc, _ = spearmanr(x, mm["closure"].astype(float))
                re_, _ = spearmanr(x, mm["L_take"].astype(float))
                rt, _ = spearmanr(x, mm["toxic"].astype(float))
                # 闭环恒为常数（如 100%）时 Spearman 无定义，记 None 而非 NaN
                def _clean(v):
                    return None if (v is None or (isinstance(v, float) and np.isnan(v))) else float(v)
                sens[pname] = {"spearman_closure_90d": _clean(rc),
                               "spearman_escape_90d": _clean(re_),
                               "spearman_N_toxic": _clean(rt)}
            results["sensitivity"][pk][gk] = sens

    # ---------- 保存绘图数据 ----------
    np.savez(os.path.join(OUTDIR, "v13_data.npz"),
             **{f"main_{pk}_{gk}_{sch}_tol90": np.array(
                 [results["main_triple"][pk][gk][sch]["tolerable_closure_90d"]])
                for pk in ["A", "B", "C", "D", "E", "F"]
                for gk in ["KRAS", "IDH", "TP53"] for sch in ("continuous", "5on2off")})

    results["total_simulations_v13"] = int(total)
    results["model_changes"] = [
        "V13-1 genotype uptake multiplier g_up on tumour CH/CL only; N unchanged",
        "V13-2 three genotype parameter distributions (K/alt/u_L/g_up/r_mult); "
        "qualitative directions literature-based, numeric mapping assumed (no public data)",
        "V13-3 scans: main 6 profiles x 3 genotypes x triple x 2 schedules n=500; "
        "K x alt sweep 5x3 per genotype n=200; generic triple control n=500; "
        "mono control A/C n=300; paired perturbations A/C n=200",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v13 =", total)
    return results


if __name__ == "__main__":
    main()
