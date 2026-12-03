"""
分支 b15：v16 递送 x 基因型 x 滴定三重联合
================================================
定位：本文件是"假说 + 计算建模"研究的分支 b15，从 v16/b03 分出，
不是疗效证实。所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：在 v16 的递送 x 基因型（KRAS+IDH 双突变与 IDH 单独两档，
R=4 现实档与 R=25 前药档）之上叠加 v23/b05 的 N 反馈滴定，
回答滴定在三重联合里是加分、wash 还是减分（b10 的教训：滴定在
四部件全栈里是 wash，六画像均值 -0.3pp），以及三重联合是否比
b10 的四部件联合更干净（部件更少、收益是否接近）。

基础模型：逐字复用 v16 的非空间 ODE（v4 三药 + v09 递送 + v13 基因型；
不用 b10 的 v19 空间 ODE——b10 的数字含核心/边缘空间结构，
与 v16/b03 不可直接并表；本分支全部比较都在同一 v16 ODE 内配对进行）。
  H/L/N ODE；R_H=0.9/d、R_L=0.45/d、R_N=0.40/d；三药 = 糖药 + 自噬抑制
  (eff_auto=0.6) + FAO 抑制 (eff_fao=0.6)；终点与毒性定义与 v4/v09/v13/
  v16 完全一致（闭环 = H<0.15 且 H<0.3x对照、L 未接管；毒性 = 前 30 天
  N 谷值 < f1xN0 或 N30 < f2x对照 N30；可耐受闭环 = 闭环且非毒性）。
  画像 A-F 逐字沿用 v4。Euler dt=0.2 天，至 180 天。

本分支唯一新增 [B15-1] = N 反馈滴定（v23/b05/b10 的 rule_N 原样）：
  剂量水平 [0, 0.5, 0.75, 1.0, 1.25, 1.5]，起始 1.0，激进步长 2 级；
  每周评估一次（第 7/14/21... 天末），评估用本周 N 最小值 Nmin_w 与
  周末当前 N 值；毒性线 T = f1*N0（画像特异），裕度比 q = Nmin_w / T；
  q<1.10 暂停；q<M 下调；q>M+0.45 上调；M 按画像取 v23 推荐值
  （A/E 1.15，B/C/D/F 1.40）；暂停后按周末当前 N 值 q_now>=1.25
  从 0.5 恢复，刚恢复者当周豁免再调整；三药同乘剂量乘子（v23 的
  "方案剂量滴定"假设）。测量假设为每周精确测 N、无噪声、无延迟
  （v23 的乐观假设；b05 已证延迟一周让 N 反馈掉 8.7pp、月测伤人，
  故本分支的三重联合数字是滴定收益的乐观上界）。
  滴定臂为连续给药 + 剂量调节（无 5给2停模式），与 v23/b05/b10 一致。

基因型档 [B15-2]：
  IDH 单独：逐字沿用 v13/v16（K logU 0.20-0.90、alt U 0.00-0.25、
    u_L U 0.05-0.35、g_up U 0.60-0.90、r_mult x0.70）。
  KRAS+IDH 双突变：逐字沿用 b03 的 [B03-1] 主规则（mid）：
    K 几何平均 logU(0.10, 0.52)、alt 中点 U(0.20, 0.525)、
    u_L 几何平均 U(0.12, 0.50)、g_up 几何平均 U(0.88, 1.24)、
    r_mult x0.99。b03 已证：alt 规则无关（极差 <=3.2pp），
    K 规则决定一切（极差 12-57pp）——故本分支主分析用 mid，
    另设 K=kras 敏感性臂（K 取 KRAS 原样 logU 0.05-0.30）复核
    "解锁"结论是否随 K 规则翻转。
递送档 [B15-3]：R4 (E_T=2, E_N=0.5) 与 R25 (E_T=5, E_N=0.2)，
  逐字沿用 v16；另设 R1 (E_T=1, E_N=1.0) 作为"单滴定"臂
  （滴定 + 基因型、无递送），与三重联合配对比较。

扫描设计（合计见 results.json 的 total_simulations_b15）：
  G1 主臂：6 画像 x 2 基因型 x 2 R档 x 3 给药（固定持续 / 固定
    5给2停 / N 反馈滴定）x n=300 = 21,600 次。同画像-基因型内
    各臂共用同一批 base_P（同批随机数配对），臂间差异不受抽样
    噪声污染。n=300 时标准误 <=2.9pp；下文只有超过约 5pp 的差异
    才当作结论（v16 同款口径）。
  G2 单滴定臂：6 画像 x 2 基因型 x R1 x N 反馈滴定 x n=300
    = 3,600 次（与 G1 配对：同一批 base_P）。
  G3 验证臂 VAL：通用采样（v4/v23 采样框 K logU 0.05-1.0，
    g_up=1）x R1 x N 反馈滴定 x 6 画像 x n=300 = 1,800 次，
    与 v23/b05 的 N 反馈数字逐数对照（预期六画像均值约 29.9%）。
  G4 K 规则敏感性：KRAS+IDH，K=kras 规则，6 画像 x R4/R25 x
    {固定持续，N 反馈滴定} x n=300 = 7,200 次（与 G1 配对：
    除 K 外其余参数同一批抽样）。
  G5 配对扰动：A/B/C 画像 x KRAS+IDH(mid) x R4/R25 x
    {固定持续，N 反馈滴定} x {基线，最坏角落} x n=200 = 4,800 次。
    最坏角落 = Kx1.5、alt+0.15、药效x0.8、g_upx0.8、E_Tx0.8、
    E_Nx1.5（v16 G2 原样）。
  合计：21,600 + 3,600 + 1,800 + 7,200 + 4,800 = 39,000 次。

参数来源标注：
  定性方向有文献——KRAS 驱动糖酵解增强与 GLUT1 上调、谷氨酰胺依赖
  （Ying et al., Cell 2012；Son et al., Nature 2013）；IDH 突变产
  2-HG（Dang et al., Nature 2009）。K、alt、g_up、r_mult 的基因型数值
  未见公开数据，按假设处理（同 v13/v16/b03）。递送系数 E_T/E_N 同样
  未见针对本假说分子的公开数据，按假设处理；只有 R=4 档落在 FDG
  摄取比（2-5 倍）的文献量级范围内，R=25 的 E_N=0.2 是乐观假设。
  滴定阈值（M、暂停线 1.10、恢复线 1.25、上限 1.5、起始 1.0）全部是
  假设，未见公开数据（同 v23/b05）。双突变组合规则（几何平均/中点）
  未见公开数据，按假设处理（同 b03）。
  模型未计递送载体自身毒性、肿瘤核心灌注受限（v15 的两道关）、
  免疫、血糖波动、真实药代变异；N 房室粗糙，画像内相对比较比绝对值
  更可信（沿用 v4/v09/v13/v16 警告）。

作者：肿瘤代谢建模研究员（分支 b15）；日期：2026-12-03
"""

import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_SIMROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))
sys.path.insert(0, os.path.join(_SIMROOT, "versions", "v16"))
import simulate as v16  # noqa: E402  (v16 的 ODE 常数 / 画像 / 终点，逐字复用)

OUTDIR = _HERE
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 常数（逐字沿用 v16） ----------------
R_H = v16.R_H; R_L = v16.R_L; R_N = v16.R_N
D_H = v16.D_H; D_L = v16.D_L; D_N = v16.D_N
KCAP = v16.KCAP; K_N = v16.K_N; K_C = v16.K_C
K_ELIM_STD = v16.K_ELIM_STD; TAU2 = v16.TAU2
BETA_A = v16.BETA_A; BETA_F = v16.BETA_F; S0_STD = v16.S0_STD
T_END = v16.T_END; DT = v16.DT; NSTEP = v16.NSTEP
SNAP_DAYS = v16.SNAP_DAYS; SNAP_IDX = v16.SNAP_IDX
PROFILES = v16.PROFILES
PROF_OFF = v16.PROF_OFF
GENOTYPES = v16.GENOTYPES
DELIVERY = {"R1": dict(E_T=1.0, E_N=1.0, R=1.0),
            "R4": dict(E_T=2.0, E_N=0.5, R=4.0),
            "R25": dict(E_T=5.0, E_N=0.2, R=25.0)}

# ---------------- 滴定规则 [B15-1]：v23/b05/b10 rule_N 原样 ----------------
LEVELS = np.array([0.0, 0.5, 0.75, 1.0, 1.25, 1.5])
START_IDX = 3  # 1.0
MARGIN_BY_PROFILE = {"A": 1.15, "B": 1.40, "C": 1.40,
                     "D": 1.40, "E": 1.15, "F": 1.40}
TITR = dict(kind="tox", step=2, pause_q=1.10, resume_q=1.25)

# ---------------- 双突变规格 [B15-2]：逐字沿用 b03 ----------------
DOUBLE = {
    "KRAS_IDH": dict(
        K_lo=float(np.sqrt(0.05 * 0.20)), K_hi=float(np.sqrt(0.30 * 0.90)),
        uL_lo=float(np.sqrt(0.30 * 0.05)), uL_hi=float(np.sqrt(0.70 * 0.35)),
        g_up_lo=float(np.sqrt(1.30 * 0.60)), g_up_hi=float(np.sqrt(1.70 * 0.90)),
        r_mult=float(np.sqrt(1.40 * 0.70)),
        alt_mid=(0.20, 0.525)),
}
DOUBLE_OFF = {"KRAS_IDH": 404}
GENO_OFF = {"IDH": 202, "KRAS_IDH": 404, "GENERIC": 303}


def hill(C, K, n):
    return v16.hill(C, K, n)


def sched_on(t, code):
    return v16.sched_on(t, code)


def build_genotype(profile_key, genotype_key, n, seed=20261216, k_rule="mid"):
    """基因型抽样。IDH 沿用 v16.build_random；KRAS+IDH 沿用 b03.build_double
    （mid 规则）；k_rule='kras' 时 K 取 KRAS 原样，其余参数与 mid 同批抽样。
    GENERIC 为 v4/v23 通用采样框（验证臂用）。"""
    if genotype_key == "IDH":
        return v16.build_random(profile_key, "IDH", n=n, seed=seed)
    if genotype_key == "GENERIC":
        r = np.random.default_rng(seed + GENO_OFF["GENERIC"] + PROF_OFF[profile_key])
        K = np.exp(r.uniform(np.log(0.05), np.log(1.0), n))
        nn = r.uniform(2.0, 8.0, n)
        uL = r.uniform(0.10, 0.60, n)
        uN = r.uniform(0.05, 0.60, n)
        alt = r.uniform(0.0, 0.80, n)
        cL = r.uniform(0.5, 1.5, n)
        mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
        g_up = np.ones(n)
        return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
                "c_L": cL, "mu": mu, "g_up": g_up}
    if genotype_key == "KRAS_IDH":
        spec = DOUBLE["KRAS_IDH"]
        r = np.random.default_rng(seed + DOUBLE_OFF["KRAS_IDH"] + PROF_OFF[profile_key])
        if k_rule == "kras":
            K = np.exp(r.uniform(np.log(0.05), np.log(0.30), n))
        else:
            K = np.exp(r.uniform(np.log(spec["K_lo"]), np.log(spec["K_hi"]), n))
        nn = r.uniform(2.0, 8.0, n)
        uL = r.uniform(spec["uL_lo"], spec["uL_hi"], n)
        uN = r.uniform(0.05, 0.60, n)
        alt = r.uniform(*spec["alt_mid"], n)
        cL = r.uniform(0.5, 1.5, n)
        mu = np.exp(r.uniform(np.log(1e-5), np.log(1e-2), n))
        g_up = r.uniform(spec["g_up_lo"], spec["g_up_hi"], n)
        return {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt,
                "c_L": cL, "mu": mu, "g_up": g_up}
    raise ValueError(genotype_key)


def profile_bp(profile_key, genotype_key):
    prof = PROFILES[profile_key]
    if genotype_key == "IDH":
        r_mult = GENOTYPES["IDH"]["r_mult"]
    elif genotype_key == "KRAS_IDH":
        r_mult = DOUBLE["KRAS_IDH"]["r_mult"]
    else:
        r_mult = 1.0
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "r_mult": r_mult,
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}


def simulate_batch_titr(P, bp, titration=None, margin=None):
    """v16 simulate_batch + [B15-1] N 反馈滴定。
    titration=None 时与 v16.simulate_batch 逐数一致（固定给药）；
    titration 给定时为滴定臂（连续给药 + 每周剂量调节，无 5给2停模式）。
    返回与 v16 相同的 snapshot dict，滴定臂另附 mean_dose_mult /
    ever_paused_frac。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    g_up = P["g_up"]
    eff_a0 = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f0 = P["eff_fao"] * bp.get("eff_scale", 1.0)
    sched = P["sched"].astype(int)
    E_T = P["E_T"]; E_N = P["E_N"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rm = bp.get("r_mult", 1.0)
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

    # --- 滴定状态（v23/b05/b10 rule_N 原样，每周评估） ---
    is_titr = titration is not None
    dose_idx = np.full(m, START_IDX, dtype=int)
    dose_mult = np.ones(m)
    Nmin_period = N.copy()
    ever_paused = np.zeros(m, dtype=bool)
    dose_sum = np.zeros(m)
    T_line = bp.get("tox_f1", 0.50) * N0
    eval_every = int(round(7.0 / DT))  # 每周（35 步）

    for step in range(1, NSTEP + 1):
        t = step * DT
        if is_titr and step % eval_every == 0:
            q = Nmin_period / max(T_line, 1e-9)
            q_now = N / max(T_line, 1e-9)
            M = margin
            step_n = titration["step"]
            paused_now = dose_idx == 0
            resume = paused_now & (q_now >= titration["resume_q"])
            dose_idx = np.where(resume, 1, dose_idx)
            still_paused = paused_now & (~resume)
            active = (~still_paused) & (~resume)
            do_pause = active & (q < titration["pause_q"])
            do_down = active & (~do_pause) & (q < M)
            do_up = active & (~do_pause) & (~do_down) & (q > M + 0.45)
            dose_idx = np.where(do_pause, 0, dose_idx)
            dose_idx = np.where(do_down,
                                np.maximum(dose_idx - step_n, 0), dose_idx)
            dose_idx = np.where(do_up,
                                np.minimum(dose_idx + step_n, len(LEVELS) - 1),
                                dose_idx)
            dose_mult = LEVELS[dose_idx]
            ever_paused |= (dose_idx == 0)
            Nmin_period = N.copy()
        if is_titr:
            dose_sum += dose_mult
        # --- 本步给药 ---
        if is_titr:
            on = dose_mult > 0
            S_cur = np.where(on, dose_mult * S0, S_cur * np.exp(-k_elim * DT))
            eff_a = np.where(on, eff_a0 * dose_mult, 0.0)
            eff_f = np.where(on, eff_f0 * dose_mult, 0.0)
            E2a = E2a + (DT / TAU2) * (eff_a - E2a)
            E2f = E2f + (DT / TAU2) * (eff_f - E2f)
        else:
            on = sched_on(t, sched)
            S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
            E2a = E2a + (DT / TAU2) * (np.where(on, eff_a0, 0.0) - E2a)
            E2f = E2f + (DT / TAU2) * (np.where(on, eff_f0, 0.0) - E2f)
        # [V16-1] 递送 x 基因型：肿瘤侧 g_up*E_T，正常侧 E_N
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
        Nmin_period = np.minimum(Nmin_period, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            ptr += 1

    out = {"H": snap_H, "L": snap_L, "N": snap_N,
           "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
           "N_trough": N_trough}
    if is_titr:
        out["mean_dose_mult"] = dose_sum / NSTEP
        out["ever_paused"] = ever_paused
    return out


def summarise(name, res, bp):
    out = v16.summarise(name, res, bp)
    if "mean_dose_mult" in res:
        out["mean_dose_mult"] = float(res["mean_dose_mult"].mean())
        out["ever_paused_frac"] = float(res["ever_paused"].mean())
    return out


def run_arm(base_P, bp, delivery_key, sched=None, titration=None, margin=None):
    d = DELIVERY[delivery_key]
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), 2 if sched is None else sched, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), d["E_T"])
    P["E_N"] = np.full(len(base_P["K"]), d["E_N"])
    res = simulate_batch_titr(P, bp, titration=titration, margin=margin)
    return summarise(f"{delivery_key}", res, bp)


def main():
    results = {
        "branch": "b15",
        "parent": "v16/b03 (delivery x genotype) + v23/b05 (N-feedback titration)",
        "delivery": {k: {"E_T": v["E_T"], "E_N": v["E_N"], "R": v["R"]}
                     for k, v in DELIVERY.items()},
        "titration": {"rule": "N feedback rule_N (v23/b05/b10), aggressive step 2",
                      "levels": LEVELS.tolist(), "start": 1.0,
                      "pause_q": TITR["pause_q"], "resume_q": TITR["resume_q"],
                      "margin_by_profile": MARGIN_BY_PROFILE,
                      "measurement": "weekly exact N, no noise, no delay (optimistic, v23)"},
        "genotypes": {
            "IDH": {"K": "logU(0.20,0.90)", "alt": "U(0.00,0.25)",
                    "u_L": "U(0.05,0.35)", "g_up": "U(0.60,0.90)", "r_mult": 0.70},
            "KRAS_IDH_mid": {"K": "logU(0.10,0.52) geo-mean", "alt": "U(0.20,0.525) mid",
                             "u_L": "U(0.12,0.50) geo-mean", "g_up": "U(0.88,1.24) geo-mean",
                             "r_mult": 0.99},
            "KRAS_IDH_Kkras": {"K": "logU(0.05,0.30) KRAS as-is, rest = mid",
                               "note": "sensitivity only (b03: K rule decides everything)"},
        },
    }
    total = 0
    PROFS = ["A", "B", "C", "D", "E", "F"]
    GENOS = ["IDH", "KRAS_IDH"]

    # ---------- G0 验证：固定臂与 v16/b03 逐数对照 ----------
    # 固定持续/5给2停臂即 v16.simulate_batch 的同模型重跑（不同种子/不同 n，
    # 故只要求在抽样误差内一致，不要求逐数相等）；另做一次同种子同 n 的
    # 逐数复核：取 v16 的 build_random 种子与 n=500 跑一格对照。
    results["validation"] = {}
    pk, gk, dk = "B", "IDH", "R4"
    base_chk = v16.build_random(pk, gk, n=500)
    bp_chk = v16.profile_bp(pk, gk)
    d = DELIVERY[dk]
    P_chk = dict(base_chk)
    P_chk["eff_auto"] = np.full(500, 0.6); P_chk["eff_fao"] = np.full(500, 0.6)
    P_chk["sched"] = np.full(500, 2, dtype=int)
    P_chk["E_T"] = np.full(500, d["E_T"]); P_chk["E_N"] = np.full(500, d["E_N"])
    res_v16 = v16.simulate_batch(P_chk, bp_chk)
    res_b15 = simulate_batch_titr(P_chk, bp_chk, titration=None)
    s_v16 = v16.summarise("v16_orig", res_v16, bp_chk)
    s_b15 = summarise("b15_fixed", res_b15, bp_chk)
    results["validation"]["fixed_arm_exact_reproduction_B_IDH_R4_cont"] = {
        "v16_simulate_batch_tol90": s_v16["tolerable_closure_90d"],
        "v16_simulate_batch_tol180": s_v16["tolerable_closure_180d"],
        "b15_simulate_batch_titr_None_tol90": s_b15["tolerable_closure_90d"],
        "b15_simulate_batch_titr_None_tol180": s_b15["tolerable_closure_180d"],
        "max_abs_diff_pp": max(
            abs(s_v16["tolerable_closure_90d"] - s_b15["tolerable_closure_90d"]),
            abs(s_v16["tolerable_closure_180d"] - s_b15["tolerable_closure_180d"])) * 100,
    }
    print("[validation] fixed-arm exact reproduction max diff (pp):",
          results["validation"]["fixed_arm_exact_reproduction_B_IDH_R4_cont"]["max_abs_diff_pp"],
          flush=True)

    # ---------- G1 主臂：6 画像 x 2 基因型 x R4/R25 x 3 给药 x n=300 ----------
    results["main"] = {}
    for pk in PROFS:
        results["main"][pk] = {}
        for gk in GENOS:
            base_P = build_genotype(pk, gk, n=300)
            bp = profile_bp(pk, gk)
            results["main"][pk][gk] = {}
            for dk in ["R4", "R25"]:
                results["main"][pk][gk][dk] = {}
                for arm, kw in [("continuous", dict(sched=2)),
                                ("5on2off", dict(sched=3)),
                                ("titration", dict(titration=TITR,
                                                   margin=MARGIN_BY_PROFILE[pk]))]:
                    s = run_arm(base_P, bp, dk, **kw)
                    results["main"][pk][gk][dk][arm] = s
                    total += s["n"]
                    print(f"[main {pk} {gk} {dk} {arm}] tol90={s['tolerable_closure_90d']:.3f} "
                          f"tol180={s['tolerable_closure_180d']:.3f} "
                          f"closure90={s['closure_90d']:.3f} escape180={s['escape_180d']:.3f} "
                          f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- G2 单滴定臂：R1 x 滴定（与 G1 配对，同一批 base_P） ----------
    results["single_titration"] = {}
    for pk in PROFS:
        results["single_titration"][pk] = {}
        for gk in GENOS:
            base_P = build_genotype(pk, gk, n=300)
            bp = profile_bp(pk, gk)
            s = run_arm(base_P, bp, "R1", titration=TITR,
                        margin=MARGIN_BY_PROFILE[pk])
            results["single_titration"][pk][gk] = s
            total += s["n"]
            print(f"[single-titr {pk} {gk} R1] tol90={s['tolerable_closure_90d']:.3f} "
                  f"tol180={s['tolerable_closure_180d']:.3f} "
                  f"closure90={s['closure_90d']:.3f} escape180={s['escape_180d']:.3f} "
                  f"toxic={s['N_toxic_frac']:.3f}", flush=True)

    # ---------- G3 验证臂 VAL：通用采样 R1 滴定 vs v23/b05 N 反馈 ----------
    results["validation_generic_titration"] = {}
    for pk in PROFS:
        base_P = build_genotype(pk, "GENERIC", n=300)
        bp = profile_bp(pk, "GENERIC")
        s = run_arm(base_P, bp, "R1", titration=TITR,
                    margin=MARGIN_BY_PROFILE[pk])
        results["validation_generic_titration"][pk] = s
        total += s["n"]
        print(f"[VAL generic-titr {pk}] tol90={s['tolerable_closure_90d']:.3f} "
              f"tol180={s['tolerable_closure_180d']:.3f}", flush=True)
    # v23/b05 参考值（90 天可耐受闭环）：A 38.8 / B 32.6 / C 32.0 / D 30.0 /
    # E 15.8 / F 30.0（N 反馈；A/E 用 M115，其余 M140），均值 29.9%。
    results["validation_generic_titration"]["reference_v23_b05_N_feedback_tol90"] = {
        "A": 0.388, "B": 0.326, "C": 0.320, "D": 0.300, "E": 0.158, "F": 0.300,
        "mean": 0.299}

    # ---------- G4 K 规则敏感性：KRAS+IDH，K=kras ----------
    results["k_rule_sensitivity"] = {}
    for pk in PROFS:
        base_P = build_genotype(pk, "KRAS_IDH", n=300, k_rule="kras")
        bp = profile_bp(pk, "KRAS_IDH")
        results["k_rule_sensitivity"][pk] = {}
        for dk in ["R4", "R25"]:
            results["k_rule_sensitivity"][pk][dk] = {}
            for arm, kw in [("continuous", dict(sched=2)),
                            ("titration", dict(titration=TITR,
                                               margin=MARGIN_BY_PROFILE[pk]))]:
                s = run_arm(base_P, bp, dk, **kw)
                results["k_rule_sensitivity"][pk][dk][arm] = s
                total += s["n"]
                print(f"[Kkras {pk} {dk} {arm}] tol90={s['tolerable_closure_90d']:.3f} "
                      f"tol180={s['tolerable_closure_180d']:.3f}", flush=True)

    # ---------- G5 配对扰动：最坏角落（v16 G2 原样） ----------
    results["perturbation"] = {}
    for pk in ["A", "B", "C"]:
        results["perturbation"][pk] = {}
        base_P = build_genotype(pk, "KRAS_IDH", n=200, seed=20269916)
        bp = profile_bp(pk, "KRAS_IDH")
        for dk in ["R4", "R25"]:
            d = DELIVERY[dk]
            results["perturbation"][pk][dk] = {}
            arms = {
                "baseline": (dict(base_P), dict(bp), d["E_T"], d["E_N"]),
                "worst_corner": (
                    dict(base_P, K=base_P["K"] * 1.5,
                         alt=np.minimum(base_P["alt"] + 0.15, 0.95),
                         g_up=base_P["g_up"] * 0.8),
                    dict(bp, eff_scale=0.8),
                    d["E_T"] * 0.8, d["E_N"] * 1.5),
            }
            for aname, (Pmod, bpmod, et, en) in arms.items():
                results["perturbation"][pk][dk][aname] = {}
                for arm, kw in [("continuous", dict(sched=2)),
                                ("titration", dict(titration=TITR,
                                                   margin=MARGIN_BY_PROFILE[pk]))]:
                    P = dict(Pmod)
                    P["eff_auto"] = np.full(len(Pmod["K"]), 0.6)
                    P["eff_fao"] = np.full(len(Pmod["K"]), 0.6)
                    P["sched"] = np.full(len(Pmod["K"]),
                                         2 if kw.get("sched", 2) == 2 else 3,
                                         dtype=int)
                    P["E_T"] = np.full(len(Pmod["K"]), et)
                    P["E_N"] = np.full(len(Pmod["K"]), en)
                    res = simulate_batch_titr(
                        P, bpmod,
                        titration=kw.get("titration"),
                        margin=kw.get("margin"))
                    s = summarise(f"perturb_{aname}_{arm}", res, bpmod)
                    results["perturbation"][pk][dk][aname][arm] = s
                    total += s["n"]
            print(f"[perturb {pk} {dk}] cont base tol180="
                  f"{results['perturbation'][pk][dk]['baseline']['continuous']['tolerable_closure_180d']:.3f} "
                  f"-> worst "
                  f"{results['perturbation'][pk][dk]['worst_corner']['continuous']['tolerable_closure_180d']:.3f} | "
                  f"titr base tol180="
                  f"{results['perturbation'][pk][dk]['baseline']['titration']['tolerable_closure_180d']:.3f} "
                  f"-> worst "
                  f"{results['perturbation'][pk][dk]['worst_corner']['titration']['tolerable_closure_180d']:.3f}",
                  flush=True)

    # ---------- 派生：消融对照（去滴定 = 最好固定给药）与三方比较 ----------
    results["ablation"] = {}
    results["three_way"] = {}
    for pk in PROFS:
        results["ablation"][pk] = {}
        results["three_way"][pk] = {}
        for gk in GENOS:
            results["ablation"][pk][gk] = {}
            results["three_way"][pk][gk] = {}
            for dk in ["R4", "R25"]:
                trip = results["main"][pk][gk][dk]["titration"]
                cont = results["main"][pk][gk][dk]["continuous"]
                five = results["main"][pk][gk][dk]["5on2off"]
                single = results["single_titration"][pk][gk]
                best_fixed = max(cont["tolerable_closure_90d"],
                                 five["tolerable_closure_90d"])
                best_fixed180 = max(cont["tolerable_closure_180d"],
                                    five["tolerable_closure_180d"])
                results["ablation"][pk][gk][dk] = {
                    "triple_tol90": trip["tolerable_closure_90d"],
                    "triple_tol180": trip["tolerable_closure_180d"],
                    "best_fixed_tol90": best_fixed,
                    "best_fixed_tol180": best_fixed180,
                    "delta_triple_minus_best_fixed_pp_90d":
                        (trip["tolerable_closure_90d"] - best_fixed) * 100,
                    "delta_triple_minus_best_fixed_pp_180d":
                        (trip["tolerable_closure_180d"] - best_fixed180) * 100,
                    "delta_triple_minus_5on2off_pp_90d":
                        (trip["tolerable_closure_90d"] - five["tolerable_closure_90d"]) * 100,
                    "delta_triple_minus_5on2off_pp_180d":
                        (trip["tolerable_closure_180d"] - five["tolerable_closure_180d"]) * 100,
                    "mean_dose_mult": trip.get("mean_dose_mult"),
                    "ever_paused_frac": trip.get("ever_paused_frac"),
                }
                results["three_way"][pk][gk][dk] = {
                    "triple_tol90": trip["tolerable_closure_90d"],
                    "triple_tol180": trip["tolerable_closure_180d"],
                    "double_cont_tol90": cont["tolerable_closure_90d"],
                    "double_cont_tol180": cont["tolerable_closure_180d"],
                    "double_5on2_tol90": five["tolerable_closure_90d"],
                    "double_5on2_tol180": five["tolerable_closure_180d"],
                    "single_titration_R1_tol90": single["tolerable_closure_90d"],
                    "single_titration_R1_tol180": single["tolerable_closure_180d"],
                }
    # 六画像均值汇总
    results["means"] = {}
    for gk in GENOS:
        for dk in ["R4", "R25"]:
            for arm in ["continuous", "5on2off", "titration"]:
                m90 = np.mean([results["main"][pk][gk][dk][arm]["tolerable_closure_90d"]
                               for pk in PROFS])
                m180 = np.mean([results["main"][pk][gk][dk][arm]["tolerable_closure_180d"]
                                for pk in PROFS])
                results["means"][f"{gk}_{dk}_{arm}"] = {
                    "mean_tol90": float(m90), "mean_tol180": float(m180)}
            d90 = np.mean([results["ablation"][pk][gk][dk]["delta_triple_minus_best_fixed_pp_90d"]
                           for pk in PROFS])
            d180 = np.mean([results["ablation"][pk][gk][dk]["delta_triple_minus_best_fixed_pp_180d"]
                            for pk in PROFS])
            results["means"][f"{gk}_{dk}_ablation_delta_mean_pp"] = {
                "delta_90d": float(d90), "delta_180d": float(d180)}
        m90 = np.mean([results["single_titration"][pk][gk]["tolerable_closure_90d"]
                       for pk in PROFS])
        m180 = np.mean([results["single_titration"][pk][gk]["tolerable_closure_180d"]
                        for pk in PROFS])
        results["means"][f"{gk}_single_titration_R1"] = {
            "mean_tol90": float(m90), "mean_tol180": float(m180)}
    m90 = np.mean([results["validation_generic_titration"][pk]["tolerable_closure_90d"]
                   for pk in PROFS])
    m180 = np.mean([results["validation_generic_titration"][pk]["tolerable_closure_180d"]
                    for pk in PROFS])
    results["means"]["GENERIC_single_titration_R1_validation"] = {
        "mean_tol90": float(m90), "mean_tol180": float(m180),
        "reference_v23_b05_mean_tol90": 0.299}

    results["total_simulations_b15"] = int(total)
    results["model_changes"] = [
        "B15-1 titration: N-feedback rule_N (v23/b05/b10 verbatim); weekly "
        "exact-N measurement, no noise/delay (optimistic upper bound)",
        "B15-2 genotypes: IDH (v16 verbatim) + KRAS+IDH double mutant mid rule "
        "(b03 verbatim); K=kras sensitivity arm added",
        "B15-3 delivery R4/R25 (v16 verbatim); R1 = single-titration arm",
        "G1 main 6 profiles x 2 genotypes x 2 R x 3 dosing n=300 (21,600); "
        "G2 single titration R1 n=300 (3,600); G3 generic validation n=300 "
        "(1,800); G4 K=kras sensitivity n=300 (7,200); G5 worst corner "
        "A/B/C x KRAS+IDH x R4/R25 x 2 dosing x n=200 (4,800); total 39,000",
        "All comparisons paired within profile-genotype (same base_P); "
        "v16 non-spatial ODE used throughout so numbers are comparable to "
        "v16/b03 (b10 spatial-ODE numbers are NOT directly comparable)",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b15 =", total)
    return results


if __name__ == "__main__":
    main()
