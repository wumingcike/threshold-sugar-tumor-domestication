"""
阈值糖代谢驯化疗法 — v22：代谢合成致死——糖酵解上下游双堵（HK2/PKM2 + 糖药）
================================================================================
定位：本文件是“假说 + 计算建模”研究的第 22 个版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：糖药堵葡萄糖“进口与累积”，HK2（上游磷酸化）与 PKM2（下游
丙酮酸生成）是糖酵解通量链的关键酶；双堵若与糖药刹车相乘/相加地压低通量，
肿瘤能量与生物合成前体同时枯竭，而正常细胞靠 HK1（与 PKM1）代偿——检验
HK2/PKM2 是协同还是像 v17 的 FASN 一样重复。

继承（与 v4/v17 逐字一致，复现核查见 main 末尾打印）：
- 基础 ODE：H/L/N 三群 + Hill 阈值抑制 + logistic 竞争 + H->L 突变；
  R_H=0.9/d, R_L=0.45/d, R_N=0.40/d, D=0.05, KCAP=K_N=1.0, dt=0.2, 至 180 天。
- 六类患者画像 A-F（r_scale/H0/L0/N0/毒性阈值/清除）逐字沿用 round4。
- 画像随机抽样：K ~ loguniform(0.05, 1.0), n ~ U(2, 8)，种子与画像偏移量
  与 round4/v17 相同（seed 20261206 + A11/B23/C37/D41/E53/F67），使同一画像
  的同一批随机抽样与 v4 三药臂逐例对应，可直接对照。
- 终点：90 天闭环 H<0.15 且 H<0.3×对照、L 未接管（L>=0.15 且 L>H 为逃逸）；
  毒性 = 30 天内 N 谷值 < f1×N0 或 N30 < f2×对照 N30；可耐受闭环 = 闭环且非毒性。
- v4 三药基准臂（糖+自噬 0.6 + FAO 0.6）效应形式逐字沿用 v3/v4：自噬附加
  死亡 0.30*E2a*I；FAO alt 降为 alt*(1-0.7*E2f)，L/H 附加死亡 0.10/0.03*E2f；
  N 生长率 ×(1-0.15*E2a-0.10*E2f)。

新增机制 [V22-1] 糖酵解通量模块（全部新系数均为假设，来源见报告 §2）：
- 通量 J_X = 摄取 × HK2 活性 × PKM2 分配。摄取以相对摄取比 u_X 计
  （u_H=1 归一化，u_L、u_N 为画像抽样值）；无药时 J_rel_X = 1（按克隆归一化）。
- HK2 抑制：肿瘤 H/L 的 HK2 活性 a_hk = 1 - eff_hk*E_hk；E_hk 为 HK2 抑制剂
  暴露，一阶趋近目标，tau2 = 0.5/ln2 天（与 v2/v3/v4 第二药相同量级假设）。
  eff_hk 扫 0/0.3/0.6/0.9。
- PKM2 调节两档（eff_pkm 固定 0.6 为主值，剂量分解见 §3.5）：
  (a) 抑制剂：堵下游，总通量因子 a_pkm = 1 - 0.6*eff_pkm*E_pkm
      （0.6 为假设：PKM2 抑制剂的通量压低幅度未见公开定量数据，按假设处理）。
  (b) 激活剂：促四聚体、总通量基本保留 a_tot = 1 - 0.05*eff_pkm*E_pkm，
      但分配转向氧化磷酸化，生物合成份额因子 f_bio = 1 - 0.5*eff_pkm*E_pkm；
      有效增殖通量 J_rel = a_hk * a_tot * f_bio。激活剂另设一条反噬通道：
      alt_eff = alt + (1-alt)*0.30*eff_pkm*E_pkm（推向 OXPHOS 提高了替代
      燃料/OXPHOS 通路的可用性，L 可能借此逃逸；系数 0.30 为假设）。
      抑制剂档 alt 不变。
- 正常细胞 HK1/PKM1 代偿 [V22-2]：N 的 HK2 活性 a_hk_N =
  1 - eff_hk*E_hk*(1-comp_hk_N)，comp_hk_N = 0.7（主模型假设：正常增殖细胞
  约 70% 的己糖激酶活性来自 HK1，对 HK2 抑制剂不敏感；未见公开定量数据，
  按假设处理）。N 的 PKM2 效应同样按 (1-comp_pkm_N) 缩放，comp_pkm_N = 0.8
  （正常细胞多用 PKM1；假设）。弱代偿敏感性臂 comp_hk_N=0.3、comp_pkm_N=0.3。
  主模型 N 不再另加 beta 毒性系数——N 的毒性已通过 J_rel_N 与 I_N 走通量，
  再加 beta 会双重计数；敏感性臂另加 beta_hk=0.15 检验。
- 增殖与通量的关系 [V22-3] 两种形式各算一遍（任务要求）：
  (M) 相乘：prolif_X = (1 - I_X) * J_rel_X。
  (A) 相加：prolif_X = max(0, J_rel_X - I_X)，即总抑制 = I_X + (1-J_rel_X)。
  无药时两式均为 1。L 的生长因子为 alt_eff + (1-alt_eff)*prolif_L；
  N 的生长因子为 prolif_N（再乘三药臂的毒性因子，如适用）。
- 重要建模选择（诚实标注）：胞内修饰糖 C_X 的累积只由摄取 u_X*S 决定，
  不受 HK2 抑制影响——即假设修饰糖类似物不是 HK2 的底物、或其累积不依赖
  HK2 磷酸化。若真实类似物需经 HK2 磷酸化才能滞留胞内，HK2 抑制会同时
  降低 C、削弱糖药刹车，双堵的收益只会比本模型更小；见报告 §5 局限性。
  本模型未建 ATP 池、乳酸外排与线粒体 OXPHOS 通量的显式动力学，通量只
  以归一化因子 J_rel 进入增殖项。

对照设计（本轮的核心）：
- 主对照：糖单药 vs 糖+HK2(0.6) vs 糖+PKM2抑制(0.6) vs 糖+PKM2激活(0.6)
  vs 糖+HK2+PKM2抑制（双堵-抑制）vs 糖+HK2+PKM2激活（双堵-激活）
  vs v4 三药基准 vs HK2+PKM2抑制（无糖药，通量单打）。
- 形式对照：同一双堵臂在相乘 (M) 与相加 (A) 两种形式下各算一遍（网格全算、
  画像 A/C/E 双堵臂加算），看结论是否依赖该假设。
- 剂量分解：双堵-抑制臂 eff_hk/pkm 0.3 与 0.9（A、C 画像）；弱代偿臂
  comp 0.3（A、E 画像双堵-抑制）。
- 基准复现：v4 三药臂应逐数复现 round4 报告值（n=250 vs 500 的抽样波动内）。

参数来源总表见 version_report.md §2；凡写“假设”的参数均未见公开定量数据。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

SEED = 20261206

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
# [V22-1] PKM2 通量系数（全部假设）
PKM_INH_COEF = 0.6    # 抑制剂档：总通量压低系数
PKM_ACT_TOT = 0.05    # 激活剂档：总通量保留（仅压低 5%）
PKM_ACT_BIO = 0.5     # 激活剂档：生物合成份额压低系数
PKM_ACT_ALT = 0.30    # 激活剂档：alt 上抬系数（反噬通道，假设）
# [V22-2] 正常细胞代偿系数（全部假设）
COMP_HK_N = 0.7    # 主模型：N 的 HK 活性中 HK1 占比
COMP_PKM_N = 0.8   # 主模型：N 的 PKM 活性中 PKM1 占比
BETA_HK_SENS = 0.15  # 敏感性臂：HK2 抑制对 N 的附加毒性系数（假设）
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


def simulate_v22_batch(P, bp):
    """向量化 Euler 积分（180 天）。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu,
       eff_hk, eff_pkm, pkm_mode (0=无, 1=抑制, 2=激活), sched,
       form (0=相乘, 1=相加), eff_auto, eff_fao。
    bp: 公共参数：H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2,
        sugar_on, comp_hk_N, comp_pkm_N, beta_hk。
    返回快照与指标；另记 90 天平均 J_rel_H/L/N（机制诊断）。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_hk = P["eff_hk"]; eff_pkm = P["eff_pkm"]
    pkm_mode = P["pkm_mode"].astype(int)
    form = P["form"].astype(int)  # 0 mult, 1 add; 全批同值
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    sugar_on = bp.get("sugar_on", True)
    comp_hk_N = bp.get("comp_hk_N", COMP_HK_N)
    comp_pkm_N = bp.get("comp_pkm_N", COMP_PKM_N)
    beta_hk = bp.get("beta_hk", 0.0)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    Ehk = np.zeros(m); Epkm = np.zeros(m); E2a = np.zeros(m); E2f = np.zeros(m)
    S_cur = np.full(m, S0 if sugar_on else 0.0)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    N_trough = N.copy()
    # 机制诊断：90 天时 J_rel 的快照（最后一次 90 天前的步进值）
    J_H90 = np.ones(m); J_L90 = np.ones(m); J_N90 = np.ones(m)
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        if sugar_on:
            S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        else:
            S_cur = np.zeros(m)
        Ehk = Ehk + (DT / TAU2) * (np.where(on, eff_hk, 0.0) - Ehk)
        Epkm = Epkm + (DT / TAU2) * (np.where(on, eff_pkm, 0.0) - Epkm)
        E2a = E2a + (DT / TAU2) * (np.where(on & sugar_on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on & sugar_on, eff_f, 0.0) - E2f)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)

        # ---- [V22-1] 糖酵解通量 J_rel ----
        a_hk = 1.0 - Ehk  # 肿瘤 H/L：eff_hk 已乘进 Ehk 的目标值（见下注）
        # 注：Ehk 趋近的目标是 eff_hk 本身（上式 Ehk 更新用 np.where(on, eff_hk, 0)），
        # 故 a_hk = 1 - Ehk 即 1 - eff_hk*暴露分数。PKM 同理。
        is_inh = (pkm_mode == 1)
        is_act = (pkm_mode == 2)
        a_pkm_tum = np.where(is_inh, 1.0 - PKM_INH_COEF * Epkm,
                             np.where(is_act, (1.0 - PKM_ACT_TOT * Epkm) * (1.0 - PKM_ACT_BIO * Epkm),
                                      np.ones(m)))
        J_H = a_hk * a_pkm_tum
        J_L = a_hk * a_pkm_tum
        # 正常细胞：HK1/PKM1 代偿 [V22-2]
        a_hk_N = 1.0 - (1.0 - comp_hk_N) * Ehk
        a_pkm_N = np.where(is_inh, 1.0 - PKM_INH_COEF * (1.0 - comp_pkm_N) * Epkm,
                           np.where(is_act, (1.0 - PKM_ACT_TOT * (1.0 - comp_pkm_N) * Epkm)
                                    * (1.0 - PKM_ACT_BIO * (1.0 - comp_pkm_N) * Epkm),
                                    np.ones(m)))
        J_N = a_hk_N * a_pkm_N
        if t <= 90.0:
            J_H90 = J_H.copy(); J_L90 = J_L.copy(); J_N90 = J_N.copy()

        # ---- [V22-3] 糖药刹车与通量下降的两种结合形式 ----
        if form[0] == 0:  # 相乘
            prol_H = (1.0 - IH) * J_H
            prol_L = (1.0 - IL) * J_L
            prol_N = (1.0 - IN) * J_N
        else:  # 相加
            prol_H = np.maximum(J_H - IH, 0.0)
            prol_L = np.maximum(J_L - IL, 0.0)
            prol_N = np.maximum(J_N - IN, 0.0)

        # 激活剂档的 alt 上抬（反噬通道）；三药臂的 FAO 另行处理
        alt_eff = alt.copy()
        alt_eff = np.where(is_act, alt + (1.0 - alt) * PKM_ACT_ALT * Epkm, alt_eff)
        alt_eff = alt_eff * (1.0 - 0.7 * E2f)  # v4 FAO（仅三药臂 E2f>0）
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f - beta_hk * Ehk, 0.0)
        dH = rH * prol_H * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * prol_L) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H
        dN = rN * tox_factor * prol_N * N * (1 - N / K_N) - D_N * N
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
            "N_trough": N_trough, "J_H90": J_H90, "J_L90": J_L90, "J_N90": J_N90}


def metrics_v22(res, bp, day):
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


def summarise_v22(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v22(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    out["J_H_mean_90d"] = float(res["J_H90"].mean())
    out["J_L_mean_90d"] = float(res["J_L90"].mean())
    out["J_N_mean_90d"] = float(res["J_N90"].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    return out


def build_profile_random(profile_key, n=250, seed=SEED):
    """画像随机抽样：与 v4/v17 同种子同偏移，逐例可对照。"""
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


def make_P(base, eff_hk=0.0, eff_pkm=0.0, pkm_mode=0, sched=2, form=0,
           eff_auto=0.0, eff_fao=0.0):
    P = dict(base)
    m = len(base["K"])
    P["eff_hk"] = np.full(m, eff_hk)
    P["eff_pkm"] = np.full(m, eff_pkm)
    P["pkm_mode"] = np.full(m, pkm_mode, dtype=int)
    P["sched"] = np.full(m, sched, dtype=int)
    P["form"] = np.full(m, form, dtype=int)
    P["eff_auto"] = np.full(m, eff_auto)
    P["eff_fao"] = np.full(m, eff_fao)
    return P


def profile_bp(profile_key, sugar_on=True, comp_hk_N=None, comp_pkm_N=None,
               beta_hk=0.0):
    prof = PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
            "sugar_on": sugar_on,
            "comp_hk_N": COMP_HK_N if comp_hk_N is None else comp_hk_N,
            "comp_pkm_N": COMP_PKM_N if comp_pkm_N is None else comp_pkm_N,
            "beta_hk": beta_hk}


# 方案定义：(eff_hk, eff_pkm, pkm_mode, eff_auto, eff_fao, sugar_on)
# pkm_mode: 0=无, 1=抑制, 2=激活
REGIMENS = {
    "mono": (0.0, 0.0, 0, 0.0, 0.0, True),
    "hk06": (0.6, 0.0, 0, 0.0, 0.0, True),
    "pkm_inh06": (0.0, 0.6, 1, 0.0, 0.0, True),
    "pkm_act06": (0.0, 0.6, 2, 0.0, 0.0, True),
    "dual_inh": (0.6, 0.6, 1, 0.0, 0.0, True),
    "dual_act": (0.6, 0.6, 2, 0.0, 0.0, True),
    "triple_v4": (0.0, 0.0, 0, 0.6, 0.6, True),
    "hk_pkm_only": (0.6, 0.6, 1, 0.0, 0.0, False),
}


def run_arm(base_in, profile_key, regimen, sched=2, form=0, eff_override=None,
            comp_hk_N=None, comp_pkm_N=None, beta_hk=0.0):
    eh, ep, pm, ea, ef, sugar_on = REGIMENS[regimen]
    if eff_override is not None:
        eh, ep = eff_override
    P = make_P(base_in, eh, ep, pm, sched, form, ea, ef)
    bp = profile_bp(profile_key, sugar_on=sugar_on, comp_hk_N=comp_hk_N,
                    comp_pkm_N=comp_pkm_N, beta_hk=beta_hk)
    res = simulate_v22_batch(P, bp)
    return summarise_v22(f"{profile_key}_{regimen}_s{sched}_f{form}", res, bp), res, P, bp


def main():
    results = {}
    total = 0

    # ---------- V22-G 网格：HK2 × PKM2 × K × alt × 给药 × 形式 ----------
    effs_hk = [0.0, 0.3, 0.6, 0.9]
    pkm_modes = [0, 1, 2]  # 无 / 抑制 / 激活（eff_pkm=0.6）
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.10, 0.20]
    scheds = [2, 3]
    rows = []
    for eh in effs_hk:
        for pm in pkm_modes:
            for K in Ks:
                for a in alts:
                    for s in scheds:
                        rows.append((eh, pm, K, a, s))
    arr = np.array(rows, dtype=float)
    grid_base = {"K": arr[:, 2], "n": np.full(len(arr), 4.0),
                 "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
                 "alt": arr[:, 3], "c_L": np.full(len(arr), 1.0),
                 "mu": np.full(len(arr), 1e-3)}
    bp_grid = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
               "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70,
               "sugar_on": True, "comp_hk_N": COMP_HK_N,
               "comp_pkm_N": COMP_PKM_N, "beta_hk": 0.0}
    grid_out = {}
    for form in (0, 1):
        fname = "mult" if form == 0 else "add"
        P = make_P(grid_base, 0.0, 0.0, 0, 2, form)
        P["eff_hk"] = arr[:, 0]
        P["pkm_mode"] = arr[:, 1].astype(int)
        P["eff_pkm"] = np.where(arr[:, 1] > 0, 0.6, 0.0)
        P["sched"] = arr[:, 4].astype(int)
        res = simulate_v22_batch(P, bp_grid)
        mm90 = metrics_v22(res, bp_grid, 90)
        # 按 (eff_hk, pkm_mode, sched) 分组汇总
        grid_out[fname] = {}
        for eh in effs_hk:
            for pm in pkm_modes:
                for s in scheds:
                    msk = (arr[:, 0] == eh) & (arr[:, 1] == pm) & (arr[:, 4] == s)
                    grid_out[fname][f"hk{eh}_pkm{pm}_s{s}"] = {
                        "n": int(msk.sum()),
                        "closure_90d": float(mm90["closure"][msk].mean()),
                        "tolerable_closure_90d": float(mm90["tolerable_closure"][msk].mean()),
                        "escape_90d": float(mm90["L_take"][msk].mean()),
                        "N_toxic_frac": float(mm90["toxic"][msk].mean()),
                        "J_H_mean_90d": float(res["J_H90"][msk].mean()),
                        "J_N_mean_90d": float(res["J_N90"][msk].mean()),
                    }
        # 按 K 分层（持续给药，全部 hk/pkm 组合的平均与双堵子集）
        grid_out[fname]["by_K_cont"] = {}
        for K in Ks:
            msk = (arr[:, 2] == K) & (arr[:, 4] == 2)
            grid_out[fname]["by_K_cont"][f"K{K}"] = {
                "n": int(msk.sum()),
                "closure_90d": float(mm90["closure"][msk].mean()),
                "tolerable_closure_90d": float(mm90["tolerable_closure"][msk].mean()),
                "escape_90d": float(mm90["L_take"][msk].mean()),
                "N_toxic_frac": float(mm90["toxic"][msk].mean()),
            }
            msk_d = msk & (arr[:, 0] == 0.6) & (arr[:, 1] == 1)
            grid_out[fname]["by_K_cont"][f"K{K}_dual_inh_only"] = {
                "n": int(msk_d.sum()),
                "closure_90d": float(mm90["closure"][msk_d].mean()),
                "tolerable_closure_90d": float(mm90["tolerable_closure"][msk_d].mean()),
                "escape_90d": float(mm90["L_take"][msk_d].mean()),
                "N_toxic_frac": float(mm90["toxic"][msk_d].mean()),
            }
        total += len(arr)
        print(f"[grid {fname}] n={len(arr)} "
              f"dual_inh cont tol90={grid_out[fname]['hk0.6_pkm1_s2']['tolerable_closure_90d']:.3f} "
              f"closure90={grid_out[fname]['hk0.6_pkm1_s2']['closure_90d']:.3f}")
    results["V22_G_grid"] = grid_out
    np.savez(os.path.join(OUTDIR, "v22_grid.npz"),
             grid_eff_hk=arr[:, 0], grid_pkm_mode=arr[:, 1], grid_K=arr[:, 2],
             grid_alt=arr[:, 3], grid_sched=arr[:, 4])

    # ---------- V22-P 画像随机抽样（持续给药主分析，相乘形式，n=250/臂） ----------
    results["V22_P_profiles_continuous_mult"] = {}
    stored = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_prof = build_profile_random(pk, n=250)
        results["V22_P_profiles_continuous_mult"][pk] = {}
        stored[pk] = {}
        for regimen in REGIMENS:
            s, res, P, bp = run_arm(base_prof, pk, regimen, sched=2, form=0)
            results["V22_P_profiles_continuous_mult"][pk][regimen] = s
            stored[pk][regimen] = (res, P, bp)
            total += s["n"]
            print(f"[{pk} {regimen} cont mult] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                  f"closure180={s['closure_180d']:.3f} J_H90={s['J_H_mean_90d']:.3f} "
                  f"J_N90={s['J_N_mean_90d']:.3f}")

    # ---------- V22-P2 画像 5给2停（A、B、C、E × dual_inh / dual_act / triple_v4） ----------
    results["V22_P2_profiles_5on2off_mult"] = {}
    for pk in ["A", "B", "C", "E"]:
        base_prof = build_profile_random(pk, n=250)
        results["V22_P2_profiles_5on2off_mult"][pk] = {}
        for regimen in ["dual_inh", "dual_act", "triple_v4"]:
            s, res, P, bp = run_arm(base_prof, pk, regimen, sched=3, form=0)
            results["V22_P2_profiles_5on2off_mult"][pk][regimen] = s
            total += s["n"]
            print(f"[{pk} {regimen} 5on2off mult] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- V22-D 分解与敏感性 ----------
    results["V22_D_decomposition"] = {}
    # (a) 相加形式：A、C、E 画像 dual_inh / dual_act，持续
    for pk in ["A", "C", "E"]:
        base_prof = build_profile_random(pk, n=250)
        for regimen in ["dual_inh", "dual_act"]:
            s, _, _, _ = run_arm(base_prof, pk, regimen, sched=2, form=1)
            results["V22_D_decomposition"][f"{pk}_{regimen}_add"] = s
            total += s["n"]
            print(f"[decomp {pk} {regimen} ADD] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")
    # (b) 剂量：dual_inh eff 0.3 / 0.9，A、C 画像，持续，相乘
    for pk in ["A", "C"]:
        base_prof = build_profile_random(pk, n=250)
        for eff in (0.3, 0.9):
            s, _, _, _ = run_arm(base_prof, pk, "dual_inh", sched=2, form=0,
                                 eff_override=(eff, eff))
            results["V22_D_decomposition"][f"{pk}_dual_inh_eff{eff}"] = s
            total += s["n"]
            print(f"[decomp {pk} dual_inh eff={eff}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} J_H90={s['J_H_mean_90d']:.3f}")
    # (c) 弱代偿：comp_hk=0.3/comp_pkm=0.3，A、E 画像 dual_inh，持续，相乘
    for pk in ["A", "E"]:
        base_prof = build_profile_random(pk, n=250)
        s, _, _, _ = run_arm(base_prof, pk, "dual_inh", sched=2, form=0,
                             comp_hk_N=0.3, comp_pkm_N=0.3)
        results["V22_D_decomposition"][f"{pk}_dual_inh_weakcomp"] = s
        total += s["n"]
        print(f"[decomp {pk} dual_inh weakcomp] closure90={s['closure_90d']:.3f} "
              f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
              f"J_N90={s['J_N_mean_90d']:.3f}")
    # (d) 弱代偿 + 附加 beta_hk=0.15：A 画像 dual_inh（双重计数检验）
    base_prof = build_profile_random("A", n=250)
    s, _, _, _ = run_arm(base_prof, "A", "dual_inh", sched=2, form=0,
                         comp_hk_N=0.3, comp_pkm_N=0.3, beta_hk=BETA_HK_SENS)
    results["V22_D_decomposition"]["A_dual_inh_weakcomp_beta015"] = s
    total += s["n"]
    print(f"[decomp A dual_inh weakcomp+beta] tol90={s['tolerable_closure_90d']:.3f} "
          f"toxic={s['N_toxic_frac']:.3f}")

    # ---------- 敏感性（Spearman）：F 画像 dual_inh 臂 ----------
    results["V22_S_sensitivity"] = {}
    for pk in ["A", "F"]:
        res, P, bp = stored[pk]["dual_inh"]
        mm = metrics_v22(res, bp, 90)
        sens = {}
        for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu"]:
            x = P[pname].astype(float)
            rc, _ = spearmanr(x, mm["closure"].astype(float))
            re_, _ = spearmanr(x, mm["L_take"].astype(float))
            rt, _ = spearmanr(x, mm["toxic"].astype(float))
            sens[pname] = {"spearman_closure_90d": float(rc),
                           "spearman_escape_90d": float(re_),
                           "spearman_N_toxic": float(rt)}
        results["V22_S_sensitivity"][pk] = sens

    # ---------- 基准复现核查：v4 三药臂 vs round4 报告 ----------
    results["reproduction_check_v4_triple"] = {
        "expected_round4": {
            "A": {"closure_90d": 1.000, "tolerable_90d": 0.254},
            "B": {"closure_90d": 0.772, "tolerable_90d": 0.244},
            "C": {"closure_90d": 0.612, "tolerable_90d": 0.122},
            "D": {"closure_90d": 0.716, "tolerable_90d": 0.136},
            "E": {"closure_90d": 0.764, "tolerable_90d": 0.122},
            "F": {"closure_90d": 0.680, "tolerable_90d": 0.150},
        },
        "v22_triple_v4_reproduced": {
            pk: {"closure_90d": results["V22_P_profiles_continuous_mult"][pk]["triple_v4"]["closure_90d"],
                 "tolerable_90d": results["V22_P_profiles_continuous_mult"][pk]["triple_v4"]["tolerable_closure_90d"]}
            for pk in ["A", "B", "C", "D", "E", "F"]
        },
        "note": "v22 的 triple_v4 臂与 v4 三药在数学上应完全一致（HK/PKM eff=0 时 "
                "J_rel=1、alt 不变）；差异只应来自 n=250 vs 500 的抽样波动。",
    }
    for pk in ["A", "B", "C", "D", "E", "F"]:
        got = results["V22_P_profiles_continuous_mult"][pk]["triple_v4"]
        exp = results["reproduction_check_v4_triple"]["expected_round4"][pk]
        print(f"[repro {pk} triple_v4] closure90={got['closure_90d']:.3f} (v4 {exp['closure_90d']:.3f}) "
              f"tol90={got['tolerable_closure_90d']:.3f} (v4 {exp['tolerable_90d']:.3f})")

    results["total_simulations_v22"] = int(total)
    results["model_changes"] = [
        "V22-1 glycolytic flux J_rel = HK2 activity x PKM2 allocation; HK2 eff 0/0.3/0.6/0.9; "
        "PKM2 inhibitor a=1-0.6*eff*E, activator a_tot=1-0.05*eff*E with f_bio=1-0.5*eff*E "
        "and alt uplift 0.30*eff*E (backfire channel)",
        "V22-2 normal-cell HK1/PKM1 compensation comp_hk_N=0.7, comp_pkm_N=0.8 (assumed); "
        "weak-compensation sensitivity comp=0.3; no extra beta in main model (flux already carries N toxicity)",
        "V22-3 sugar brake x flux decline in two forms: multiplicative (1-I)*J and additive max(0, J-I), "
        "grid run in both forms; profile dual arms re-run in additive form",
        "V22-4 head-to-head: mono vs HK2 vs PKM2-inh vs PKM2-act vs dual-inh vs dual-act vs v4 triple "
        "vs HK2+PKM2 without sugar",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v22 =", total)
    return results


if __name__ == "__main__":
    main()
