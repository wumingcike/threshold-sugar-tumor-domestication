"""
v18：节食模拟（禁食模拟饮食 FMD）+ 阈值糖药（三药）
=====================================================
定位：本文件是“假说 + 计算建模”研究的第 18 个版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

基线模型：逐字沿用 v4（round4_simulate.py）：H 高代谢克隆 / L 低代谢
逃逸克隆 / N 正常增殖细胞；Hill 阈值抑制 + logistic 竞争 + H→L 突变；
R_H=0.9/d, R_L=0.45/d, R_N=0.40/d；三药 = 糖药 + 自噬抑制 0.6 + FAO
抑制 0.6（效应形式、画像定义 A–F、采样框 K~logU(0.05,1.0), n~U(2,8)
全部沿用 v4）。终点与毒性判据亦沿用 v4（闭环 90 天：H<0.15 且
H<0.3×对照且 L 未接管；可耐受闭环 = 闭环且非毒性）。

新增：禁食模块 [V18-1]–[V18-5]，三效应分开建模、可单独开关（消融臂）：

[V18-1] 禁食状态 f(t) ∈ [0,1]，三种方案：
    none     f = 0（无禁食，对照）
    cyclic   30 天周期：5 天禁食 (f=1) + 25 天恢复 (f=0)，从第 0 天开始
             —— Longo FMD 方案（5 天低热量 + 25 天正常饮食）
    CR       持续轻度热量限制：f = 0.5 恒定（全程一半强度）
[V18-2] 效应一 · 血糖基线 G0 下降 → 糖药竞争优势（开关 comp_on）：
    G0(t) = 5 mM × (1 − drop·f(t))，drop ∈ {0, 0.20, 0.40}。
    低糖下天然糖竞争减弱，肿瘤维持 GLUT 摄取、糖药相对占比上升：
    肿瘤胞内药物累积速率乘竞争因子 m_comp = 1/(1 − drop·f)，
    只作用于 H、L（CH、CL 的流入项），不作用于 N（N 的转运下调
    归入效应二）。drop=0.20 时 m_comp=1.25，drop=0.40 时为 1.67。
    文献锚点：Wei et al. 2017（Sci Transl Med）FMD 试验中，基线偏高者
    空腹血糖约降 11–12%（~12 mg/dl），IGF-1 约降 13–24%；基线正常者
    血糖几乎不动。因此 drop=0.20 已是乐观值（高于 FMD 实测），
    drop=0.40 是慷慨上限（接近断水禁食量级，FMD 未观测到），不是
    FMD 的实测值。m_comp = 1/(1−drop) 的函数形式为假设，未见公开数据。
[V18-3] 效应二 · 正常细胞保护（开关 prot_on，系数 prot ∈ {0,0.3,0.6}）：
    禁食时正常细胞进入保护态（differential stress resistance，
    Longo 组小鼠工作定性支持，人体无定量值）：对糖药的敏感性下降，
    建模为 N 的 Hill 抑制衰减 IN_eff = IN × (1 − prot·f)。
    即“毒性阈值上移”的药物效应等价形式。prot=0.3 即禁食期 N 的
    药物抑制打七折，prot=0.6 打四折。**系数为假设，未见公开数据，
    按假设处理。** 本轮不另行建模 N 增殖减慢对稳态的影响（会把
    N 稳态值推到毒性线之下、造成无药也判毒的刀锋假象，见 v4 §4.6）；
    保护只通过 IN 衰减进入模型，此为明确的建模取舍，见报告 §5。
    保护作用于治疗组与对照组中的 N（对照组无药，IN=0，不受影响）。
[V18-4] 效应三 · 肿瘤替代燃料代偿上升（开关 alt_on，系数
    delta_alt ∈ {0, 0.15, 0.30}）：
    低糖下肿瘤转向替代燃料：alt_fast = alt_eff + delta_alt·f·(1−alt_eff)，
    其中 alt_eff 为 FAO 抑制后的 alt（v4 形式 alt×(1−0.7·E2f)）。
    delta_alt=0.30 即禁食期替代燃料份额向 1 靠拢 30%。**系数为假设，
    未见公开数据，按假设处理。** 这是禁食可能帮倒忙的通道，必须算。
[V18-5] 营养不良风险（A 画像重点，系数 maln，单位 /d）：
    禁食期正常细胞额外死亡 dN += maln·f·N（治疗组与对照组同时作用，
    即禁食本身的消耗）。maln 扫 0 / 0.02 / 0.04。**系数为假设，未见
    公开数据。** 另设无药诊断臂（S0=0）量“禁食本身是否就把 N 压过
    毒性线”，与药物毒性分离。

给药方式编码（沿用 v4 的 2=持续、3=5给2停，新增）：
    5 = 对齐：只在禁食日给药（每 30 天周期的 5 天），其余停药
    6 = 错开：禁食日停药、恢复期 25 天给药
    对齐/错开臂只与 cyclic 禁食联用；CR 与无禁食下不定义。

诚实性声明：
- 模拟是理论验证，不是临床证据，更不是疗效证实。
- 全部禁食效应系数（m_comp 函数形式、prot、delta_alt、maln）均为
  假设值，未实测；只有 drop=0.20/0.40 的量级有文献参照（且 0.20
  已高于 FMD 实测）。
- 未建模：低糖对肿瘤基线生长的直接减慢（模型内肿瘤生长只由药物
  抑制门控，不由葡萄糖限制；见报告 §5——此取舍使禁食收益估计偏
  保守）、IGF-1 下降本身、免疫、酮体、真实依从性与体重下降。
- 不编造实验数据；阴性结果与不适用画像必须如实报告。

作者：肿瘤代谢建模研究员；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

SEED = 20261203
rng = np.random.default_rng(SEED)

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

SCHED_NAMES = {0: "7d", 1: "14d", 2: "continuous", 3: "5on2off",
                5: "aligned_fasting_days", 6: "offset_refeed_days"}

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
    # [V18] 5=对齐：只在 30 天周期的 5 个禁食日给药；6=错开：禁食日停药
    on = np.where(code == 5, (day % 30) < 5, on)
    on = np.where(code == 6, (day % 30) >= 5, on)
    return on


def fasting_f(t, mode):
    """[V18-1] 禁食状态 f(t)：none=0；cyclic=5 天 1 + 25 天 0；CR=0.5 恒定。"""
    if mode == "none":
        return 0.0
    if mode == "cyclic":
        return 1.0 if (np.floor(t) % 30) < 5 else 0.0
    if mode == "CR":
        return 0.5
    raise ValueError(mode)


# 默认禁食参数（无禁食）
FAST_NONE = dict(mode="none", drop=0.0, prot=0.0, delta_alt=0.0,
                 comp_on=False, prot_on=False, alt_on=False, maln=0.0)


def simulate_v18_batch(P, bp):
    """向量化 Euler 积分（180 天），v4 simulate_r4_batch + 禁食模块。
    bp 除 v4 字段外新增 fast: dict（见 FAST_NONE）。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f = P["eff_fao"] * bp.get("eff_scale", 1.0)
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)
    fast = bp.get("fast", FAST_NONE)
    fmode = fast["mode"]; drop = fast["drop"]; prot = fast["prot"]
    dalt = fast["delta_alt"]; maln = fast["maln"]
    comp_on = fast["comp_on"]; prot_on = fast["prot_on"]; alt_on = fast["alt_on"]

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
        f = fasting_f(t, fmode)  # [V18-1] 当日禁食状态（全批共用标量）
        # [V18-2] 竞争因子：只乘肿瘤胞内药物累积
        m_comp = (1.0 / (1.0 - drop * f)) if (comp_on and drop * f > 0) else 1.0
        on = sched_on(t, sched)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        CH += DT * (1.0 * m_comp * S_cur - K_C * CH)
        CL += DT * (uL * m_comp * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        # [V18-3] 正常细胞保护：N 的药物抑制衰减
        IN_eff = IN * (1.0 - prot * f) if prot_on else IN
        alt_eff = alt * (1.0 - 0.7 * E2f)  # v4 FAO
        # [V18-4] 肿瘤替代燃料代偿上升
        if alt_on and dalt * f > 0:
            alt_eff = alt_eff + dalt * f * (1.0 - alt_eff)
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f, 0.0)
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H
        # [V18-5] 营养不良：禁食期 N 额外死亡（治疗组与对照组同加）
        dN = rN * tox_factor * (1 - IN_eff) * N * (1 - N / K_N) - (D_N + maln * f) * N
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        dHc = rH * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = rL * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
        dNc = rN * Nc * (1 - Nc / K_N) - (D_N + maln * f) * Nc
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


def metrics_v18(res, bp, day):
    """与 v4 metrics_r4 同形。"""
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


def summarise_v18(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v18(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_30_mean"] = float(res["N"][SNAP_DAYS.index(30)].mean())
    out["Nc_30_mean"] = float(res["Nc"][SNAP_DAYS.index(30)].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    return out


# ---------------- 扫描构建（v4 同形） ----------------

def build_profile_random(profile_key, n=500, seed=SEED):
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


def run_arm(profile_key, base_P, sched=2, fast=None, regimen="triple"):
    """regimen: triple（三药 eff 0.6/0.6）/ nodrug（S0=0，无药诊断臂）。"""
    prof = PROFILES[profile_key]
    bp = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
          "k_elim": K_ELIM_STD * prof["k_elim_factor"],
          "S0": prof["S0"], "r_scale": prof["r_scale"],
          "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
          "fast": fast if fast is not None else FAST_NONE}
    P = dict(base_P)
    if regimen == "triple":
        P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
        P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    elif regimen == "nodrug":
        P["eff_auto"] = np.zeros(len(base_P["K"]))
        P["eff_fao"] = np.zeros(len(base_P["K"]))
        bp["S0"] = 0.0
    else:
        raise ValueError(regimen)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    res = simulate_v18_batch(P, bp)
    return summarise_v18(f"{profile_key}_{regimen}_sched{sched}", res, bp), res, P


def fast_spec(mode, drop, prot, delta_alt, maln=0.0,
              comp_on=True, prot_on=True, alt_on=True):
    return dict(mode=mode, drop=drop, prot=prot, delta_alt=delta_alt,
                comp_on=comp_on, prot_on=prot_on, alt_on=alt_on, maln=maln)


CENTRAL = dict(mode="cyclic", drop=0.20, prot=0.30, delta_alt=0.15)


def main():
    results = {}
    total = 0

    # ---------- V18-B0 基线复现：无禁食三药（6 画像 × 持续/5给2停，n=200） ----------
    results["V18_B0_baseline_no_fast"] = {}
    base200 = {pk: build_profile_random(pk, n=200) for pk in PROFILES}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        results["V18_B0_baseline_no_fast"][pk] = {}
        for sched in (2, 3):
            s, _, _ = run_arm(pk, base200[pk], sched=sched, fast=FAST_NONE)
            results["V18_B0_baseline_no_fast"][pk][f"sched{sched}"] = s
            total += s["n"]
            print(f"[B0 {pk} sched{sched}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
                  f"toxic={s['N_toxic_frac']:.3f}")

    # ---------- V18-B1 主析因：周期禁食 × drop × prot × delta_alt（A/B/C/E，持续，n=150） ----------
    results["V18_B1_factorial_cyclic"] = {}
    base150 = {pk: build_profile_random(pk, n=150) for pk in ["A", "B", "C", "E"]}
    for pk in ["A", "B", "C", "E"]:
        results["V18_B1_factorial_cyclic"][pk] = {}
        for drop in (0.20, 0.40):
            for prot in (0.0, 0.30, 0.60):
                for dalt in (0.0, 0.15, 0.30):
                    key = f"drop{drop}_prot{prot}_dalt{dalt}"
                    fs = fast_spec("cyclic", drop, prot, dalt)
                    s, _, _ = run_arm(pk, base150[pk], sched=2, fast=fs)
                    results["V18_B1_factorial_cyclic"][pk][key] = s
                    total += s["n"]
        print(f"[B1 {pk}] done: central tol90="
              f"{results['V18_B1_factorial_cyclic'][pk]['drop0.2_prot0.3_dalt0.15']['tolerable_closure_90d']:.3f} "
              f"vs B0 cont "
              f"{results['V18_B0_baseline_no_fast'][pk]['sched2']['tolerable_closure_90d']:.3f}")

    # ---------- V18-B2 持续轻度热量限制 CR（A/B/C/E，持续，n=150） ----------
    results["V18_B2_CR"] = {}
    cr_arms = {"CR_central_d0.2_p0.3_a0.15": fast_spec("CR", 0.20, 0.30, 0.15),
               "CR_alt_heavy_d0.2_p0.3_a0.30": fast_spec("CR", 0.20, 0.30, 0.30),
               "CR_strong_d0.4_p0.6_a0.15": fast_spec("CR", 0.40, 0.60, 0.15)}
    for pk in ["A", "B", "C", "E"]:
        results["V18_B2_CR"][pk] = {}
        for key, fs in cr_arms.items():
            s, _, _ = run_arm(pk, base150[pk], sched=2, fast=fs)
            results["V18_B2_CR"][pk][key] = s
            total += s["n"]
            print(f"[B2 {pk} {key}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"closure90={s['closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
                  f"toxic={s['N_toxic_frac']:.3f}")

    # ---------- V18-B3 消融臂：三效应单独开关（周期禁食 drop 0.20，持续，n=150） ----------
    results["V18_B3_ablation"] = {}
    abl_arms = {
        "full": fast_spec("cyclic", 0.20, 0.30, 0.15),
        "G_only": fast_spec("cyclic", 0.20, 0.30, 0.15,
                            comp_on=True, prot_on=False, alt_on=False),
        "Prot_only": fast_spec("cyclic", 0.20, 0.30, 0.15,
                               comp_on=False, prot_on=True, alt_on=False),
        "Alt_only": fast_spec("cyclic", 0.20, 0.30, 0.15,
                              comp_on=False, prot_on=False, alt_on=True),
    }
    for pk in ["A", "B", "C", "E"]:
        results["V18_B3_ablation"][pk] = {}
        for key, fs in abl_arms.items():
            s, _, _ = run_arm(pk, base150[pk], sched=2, fast=fs)
            results["V18_B3_ablation"][pk][key] = s
            total += s["n"]
            print(f"[B3 {pk} {key}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"closure90={s['closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
                  f"toxic={s['N_toxic_frac']:.3f}")

    # ---------- V18-B4 给药对齐/错开（周期禁食中央参数，A/B/C/E，n=150） ----------
    results["V18_B4_dosing_alignment"] = {}
    fs_central = fast_spec("cyclic", 0.20, 0.30, 0.15)
    for pk in ["A", "B", "C", "E"]:
        results["V18_B4_dosing_alignment"][pk] = {}
        for sched, sname in ((3, "5on2off"), (5, "aligned"), (6, "offset")):
            s, _, _ = run_arm(pk, base150[pk], sched=sched, fast=fs_central)
            results["V18_B4_dosing_alignment"][pk][sname] = s
            total += s["n"]
            print(f"[B4 {pk} {sname}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"closure90={s['closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- V18-B5 K 网格：K × alt × 禁食模式 × 给药（r=1.0 标准参数） ----------
    results["V18_B5_K_grid"] = {}
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.20, 0.40]
    grid_modes = {
        "none": FAST_NONE,
        "cyc_central": fast_spec("cyclic", 0.20, 0.30, 0.15),
        "cyc_drop0.4": fast_spec("cyclic", 0.40, 0.30, 0.15),
        "cyc_G_only": fast_spec("cyclic", 0.20, 0.30, 0.15,
                                comp_on=True, prot_on=False, alt_on=False),
        "cyc_Alt_only": fast_spec("cyclic", 0.20, 0.30, 0.15,
                                  comp_on=False, prot_on=False, alt_on=True),
        "cyc_Prot_only": fast_spec("cyclic", 0.20, 0.30, 0.15,
                                   comp_on=False, prot_on=True, alt_on=False),
    }
    rows = []
    for K in Ks:
        for a in alts:
            for gname in grid_modes:
                for sched in (2, 3):
                    rows.append((K, a, gname, sched))
    arr = np.array([(r[0], r[1], r[3]) for r in rows], dtype=float)
    gnames = [r[2] for r in rows]
    bp_std = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70}
    for gname, fs in grid_modes.items():
        msk = np.array([g == gname for g in gnames])
        P = {"K": arr[msk, 0], "n": np.full(msk.sum(), 4.0),
             "u_L": np.full(msk.sum(), 0.30), "u_N": np.full(msk.sum(), 0.20),
             "alt": arr[msk, 1], "c_L": np.full(msk.sum(), 1.0),
             "mu": np.full(msk.sum(), 1e-3),
             "eff_auto": np.full(msk.sum(), 0.6),
             "eff_fao": np.full(msk.sum(), 0.6),
             "sched": arr[msk, 2].astype(int)}
        bp = dict(bp_std); bp["fast"] = fs
        res = simulate_v18_batch(P, bp)
        # 按给药方式分别汇总
        for sched in (2, 3):
            m2 = P["sched"] == sched
            sub = {"H": res["H"][:, m2], "L": res["L"][:, m2],
                   "N": res["N"][:, m2], "Hc": res["Hc"][:, m2],
                   "L_c": res["L_c"][:, m2], "Nc": res["Nc"][:, m2],
                   "N_trough": res["N_trough"][m2]}
            s = summarise_v18(f"grid_{gname}_sched{sched}", sub, bp)
            results["V18_B5_K_grid"][f"{gname}_sched{sched}"] = s
            total += s["n"]
        # 按 K 分层（持续给药）
        m2 = P["sched"] == 2
        sub = {"H": res["H"][:, m2], "L": res["L"][:, m2],
               "N": res["N"][:, m2], "Hc": res["Hc"][:, m2],
               "L_c": res["L_c"][:, m2], "Nc": res["Nc"][:, m2],
               "N_trough": res["N_trough"][m2]}
        mm = metrics_v18(sub, bp, 90)
        Kg = P["K"][m2]
        byK = {}
        for K in Ks:
            mK = Kg == K
            byK[f"K{K}"] = {
                "n": int(mK.sum()),
                "closure_90d": float(mm["closure"][mK].mean()),
                "tolerable_closure_90d": float(mm["tolerable_closure"][mK].mean()),
                "escape_90d": float(mm["L_take"][mK].mean()),
                "N_toxic_frac": float(mm["toxic"][mK].mean()),
            }
        results["V18_B5_K_grid"][f"{gname}_byK_cont"] = byK
        print(f"[B5 {gname}] tol90 cont={results['V18_B5_K_grid'][f'{gname}_sched2']['tolerable_closure_90d']:.3f} "
              f"byK={ {k: round(v['tolerable_closure_90d'], 2) for k, v in byK.items()} }")

    # ---------- V18-B6 营养不良诊断：无药 + 禁食（A/B/C/E，n=200） ----------
    # 量禁食本身是否就把 N 压过毒性线（与药物毒性分离）；另加 A 画像有药 + maln 臂。
    results["V18_B6_malnutrition"] = {}
    for pk in ["A", "B", "C", "E"]:
        results["V18_B6_malnutrition"][pk] = {}
        for mode in ("cyclic", "CR"):
            for maln in (0.0, 0.02, 0.04):
                key = f"nodrug_{mode}_maln{maln}"
                fs = fast_spec(mode, 0.20, 0.30, 0.15, maln=maln)
                s, _, _ = run_arm(pk, base200[pk], sched=2, fast=fs, regimen="nodrug")
                results["V18_B6_malnutrition"][pk][key] = s
                total += s["n"]
                print(f"[B6 {pk} {key}] fasting_only_toxic={s['N_toxic_frac']:.3f} "
                      f"N30mean={s['N_30_mean']:.3f} (N0={PROFILES[pk]['N0']})")
    results["V18_B6_malnutrition_A_drug"] = {}
    for sched in (2, 3):
        for maln in (0.02, 0.04):
            key = f"drug_cyclic_central_maln{maln}_sched{sched}"
            fs = fast_spec("cyclic", 0.20, 0.30, 0.15, maln=maln)
            s, _, _ = run_arm("A", base150["A"], sched=sched, fast=fs)
            results["V18_B6_malnutrition_A_drug"][key] = s
            total += s["n"]
            print(f"[B6 A drug {key}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"toxic={s['N_toxic_frac']:.3f}")

    # ---------- V18-B7 D、F 画像中央禁食臂（补全六画像，n=150） ----------
    results["V18_B7_DF_central"] = {}
    base150_DF = {pk: build_profile_random(pk, n=150) for pk in ["D", "F"]}
    for pk in ["D", "F"]:
        s, _, _ = run_arm(pk, base150_DF[pk], sched=2, fast=fs_central)
        results["V18_B7_DF_central"][pk] = s
        total += s["n"]
        print(f"[B7 {pk} cyclic central cont] tol90={s['tolerable_closure_90d']:.3f} "
              f"closure90={s['closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    results["total_simulations_v18"] = int(total)
    results["model_changes"] = [
        "V18-1 fasting state f(t): none / cyclic 5d-on-25d-off per 30d / CR f=0.5 constant",
        "V18-2 G0 drop: G0=5mM*(1-drop*f), drop 0/0.20/0.40; tumour drug influx x 1/(1-drop*f) when comp_on",
        "V18-3 normal protection: IN_eff = IN*(1-prot*f), prot 0/0.30/0.60, when prot_on",
        "V18-4 tumour alt compensation: alt_eff += delta_alt*f*(1-alt_eff), delta_alt 0/0.15/0.30, when alt_on",
        "V18-5 malnutrition: extra N death maln*f, maln 0/0.02/0.04 per day, both arms; nodrug diagnostic arms",
        "V18-6 dosing sched 5 aligned (drug only on fasting days) / 6 offset (drug only on refeed days)",
        "Baseline ODE, triple-drug effects, profiles A-F, sampling frame and endpoints verbatim from v4",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v18 =", total)
    return results


if __name__ == "__main__":
    main()
