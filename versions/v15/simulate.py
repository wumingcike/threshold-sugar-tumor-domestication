"""
阈值糖代谢驯化疗法 — 第十五版本 v15：v09 深化——递送载体自身毒性 + 肿瘤核心灌注受限
========================================================================================
定位：本文件是“假说 + 计算建模”研究的第十五版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

背景（v09 结论，见 versions/v09/version_report.md）：
- v09 是第一批唯一阳性：降低正常细胞摄取 u_N 解开 K–毒性耦合，
  R=4（肿瘤浓度翻倍 + 正常组织浓度减半）+ 5给2停让 4/6 画像可耐受闭环
  超 50%，R=10–25 让全部 6 画像过 50%。
- 但 v09 报告明确写了两个未建模的 caveat：(1) 模型未计递送载体自身毒性；
  (2) 模型未计肿瘤核心灌注受限。本版本把这两个 caveat 建模进去，
  看 v09 的 R=4 结论是否还站得住。
- v4 三药基线：可耐受闭环 12–32%、最佳画像 31.6%。

本版本想法（一句话）：v09 的递送收益要过两道现实关——载体本身有毒，
且肿瘤核心灌注差会打折富集；两道关都建模进去后，看 R=4 还剩多少。

新增机制（V15-1 载体毒性，V15-2 核心/边缘两室），其余逐字沿用 v09/v4：

V15-1 载体毒性（carrier toxicity）：
  纳米载体 / 抗体偶联物本身有毒性（肝、肾、免疫），且毒性随剂量与富集
  系数上升。建模为正常细胞 N 生长率的附加线性抑制，与糖药毒性、
  第二/第三药毒性线性叠加（线性叠加是假设，沿用 v4 的做法；真实相互
  作用可能大于或小于线性）：
      tox_factor = max(1 - BETA_A*E2a - BETA_F*E2f - beta_car_eff*E_car, 0)
  其中 E_car 为载体暴露量，与 E2a/E2f 同样的一阶动力学（tau2，服药日
  趋向 1，停药日指数衰减）；beta_car_eff 为有效载体毒性系数：
      beta_car_eff = c * log2(R) / 2        (R > 1 时；R = 1 时为 0)
  c 为载体毒性系数（本轮扫 0 / 0.1 / 0.3）。对数形式是假设：
  载体用量随富集要求上升，但边际毒性递减（高 R 档不再按比例加毒）。
  在 R=4 时 beta_car_eff = c（定义点）；R=10 时 1.66c；R=25 时 2.32c；
  R=1（无递送、无载体）时为 0。
  参数来源：未见针对本假说分子的公开数据，按假设处理。量级参考：
  抗体偶联药物（ADC）的载体/连接子相关毒性（肝毒性、血液学毒性）是
  已知临床现象，但无法换算为本模型的 beta 系数；c=0.1 为“轻度载体
  毒性”（相当于第二药毒性系数的一半量级），c=0.3 为“重度载体毒性”
  （与糖药本身在低 K 时的毒性量级相当）。本轮的结论对 c 的取值做
  敏感性报告，不依赖某一个 c 值。

V15-2 核心/边缘两室（core/rim two-compartment perfusion limit）：
  肿瘤分边缘（灌注好）与核心（灌注差）两室；核心富集系数 = 边缘富集
  系数 × 灌注折扣 d：
      E_T_rim  = E_T
      E_T_core = E_T * d ，d ∈ {0.2, 0.5, 0.8, 1.0}
  初始核心占比 f_core = 0.5。依据：v3 空间模型（paper_full.md §2.7/§3，
  S1）中肿瘤核心在 90 天时平均占残留肿瘤的 48.6%，故取 0.5；
  v3 的灌注系数 g 取 0.1/0.2/0.4（核心血浆浓度 = g × 血浆浓度），
  本轮 d 的取值（0.2/0.5/0.8/1.0）覆盖了比 v3 更乐观的范围
  （d=0.8 为轻度灌注受限，d=1.0 为无灌注限制、即 v09 原模型）。
  两室除药物暴露外动力学相同（同一生长速率、同一竞争项——竞争用
  两室总量；同一突变率 mu，室间不迁移）。第二/第三药（游离小分子）
  在两室均匀作用——这是偏向药物一侧的乐观假设（真实游离药在核心
  同样灌注受限），见局限性。
  注意两点：(1) d 作用于核心的总糖药暴露（E_T*d*S），所以 d<1 时
  即使 R=1 基线臂的核心药物暴露也会下降——这与 v3 的结论一致
  （游离药本身在核心就灌注受限，v3 的 g 就是这么建模的）；
  报告中用分解表把“纯空间效应（R=1 时 d 的作用）”与“递送折扣的
  增量效应”分开，避免把两笔账混在一起。(2) 本轮有意不加入 v3 的
  核心生长放慢（0.6 倍）与室间迁移（0.02/d）：不加生长放慢使核心
  庇护所更强（对药物更悲观，是保守方向）；不加迁移同样使核心
  庇护所更强。且不加这两项时 d=1.0、c=0 精确复现 v09，可直接验证。

R 档位（与 v09 的 D0/D2/D3/D4 逐一对应，便于直接对照）：
  R=1:  (E_T=1, E_N=1.0)   v09 D0 基线（v4 三药对照）
  R=4:  (E_T=2, E_N=0.5)   v09 D2 转运体选择性上限
  R=10: (E_T=5, E_N=0.5)   v09 D3 前药下限
  R=25: (E_T=5, E_N=0.2)   v09 D4 前药上限

扫描设计（V15-2）：
- G1 递送网格：R ∈ {1,4,10,25} × c ∈ {0,0.1,0.3} × d ∈ {0.2,0.5,0.8,1.0}
  × K ∈ {0.05,0.15,0.30} × alt ∈ {0,0.2,0.4} × 给药 {持续, 5给2停}，
  r=1.0，n=4，u_L=0.30，u_N=0.20，三药。共 864 次。
  用途：机制分解（载体毒性单因素、灌注单因素、两者叠加）与 K 分层。
- G2 画像随机抽样：6 画像 × 4 档 R × 3 档 c × 4 档 d × 2 种给药 × 200 次
  = 115,200 次。采样框与种子逐字沿用 v09/v4（K ~ loguniform(0.05,1.0)，
  n ~ U(2,8)，u_L ~ U(0.10,0.60)，u_N ~ U(0.05,0.60)，alt ~ U(0,0.80)，
  c_L ~ U(0.5,1.5)，mu ~ loguniform(1e-5,1e-2)），因此 c=0、d=1.0 的臂
  与 v09 同种子、同分母，可直接验证复现。
- G3 核心占比敏感性：f_core ∈ {0.3, 0.5, 0.7} × R=4 × c ∈ {0,0.1,0.3}
  × d ∈ {0.2,0.5} × K ∈ {0.05,0.15,0.30} × 给药 {持续, 5给2停}，
  alt=0.2。共 108 次。
- 合计 116,172 次模拟。

验证（V15-3）：c=0、d=1.0 时模型数学上等价于 v09（两室暴露相同、
毒性附加项为零），同种子下 G2 的 R=4 臂应与 v09 报告表 3.3 的数字
逐数一致；程序在运行末尾自动核对并打印 PASS/FAIL。

诚实性声明（必读）：
- 载体毒性系数 c 与对数缩放形式全部是假设，没有针对本假说分子的
  实测数据；灌注折扣 d 的取值覆盖 v3 的量级，但核心占比 f_core=0.5
  与两室划分本身是简化（真实肿瘤灌注是连续梯度，不是两室）。
- 不挑参数角落：主结论用全画像抽样（K、alt、u_N 全分布），报告
  c=0.3、d=0.2 的最坏组合与 c=0、d=0.8 的最轻组合，不只报中间值。
- 若载体毒性或核心灌注把 v09 的收益吃掉大半，如实报告，不为好看
  挑参数角落。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import math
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
KCAP = 1.0
K_N = 1.0
K_C = 1.0
K_ELIM_STD = np.log(2) / 0.5   # 标准清除：半衰期 0.5 天
TAU2 = 0.5 / np.log(2)         # 第二药暴露时间常数（天）
BETA_A = 0.15                  # 自噬抑制对 N 的附加毒性系数（v2/v3 假设）
BETA_F = 0.10                  # FAO 抑制对 N 的附加毒性系数（v4 假设）
S0_STD = 1.0
F_CORE = 0.5                   # 初始核心占比（v3：90 天残留肿瘤核心平均占 48.6%）

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

SCHED_NAMES = {2: "continuous", 3: "5on2off"}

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

# ---------------- 递送设置（与 v09 的 D0/D2/D3/D4 对应） ----------------
# R -> (E_T, E_N)
DELIVERY_R = {
    1: dict(E_T=1.0, E_N=1.0, v09="D0_baseline"),
    4: dict(E_T=2.0, E_N=0.5, v09="D2_selective"),
    10: dict(E_T=5.0, E_N=0.5, v09="D3_prodrug_lo"),
    25: dict(E_T=5.0, E_N=0.2, v09="D4_prodrug_hi"),
}
R_VALS = [1, 4, 10, 25]
C_VALS = [0.0, 0.1, 0.3]        # 载体毒性系数
D_VALS = [0.2, 0.5, 0.8, 1.0]   # 灌注折扣


def beta_carrier(c, R):
    """[V15-1] 有效载体毒性系数：c * log2(R)/2（R>1），R=1 时为 0。"""
    if R <= 1 or c == 0.0:
        return 0.0
    return c * math.log2(R) / 2.0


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


def simulate_v15_batch(P, bp):
    """向量化 Euler 积分（180 天），v4 三药 + v09 递送 + V15-1 载体毒性 + V15-2 核心/边缘两室。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu,
       eff_auto, eff_fao, sched, E_T_rim, E_T_core, E_N, beta_car, f_core。
    bp: 本批公共参数 dict。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f = P["eff_fao"] * bp.get("eff_scale", 1.0)
    sched = P["sched"].astype(int)
    E_Tr = P["E_T_rim"]; E_Tc = P["E_T_core"]; E_N = P["E_N"]
    beta_car = P["beta_car"]
    f_core = P["f_core"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    # [V15-2] 肿瘤分边缘（rim）与核心（core）两室
    H_r = np.full(m, H0 * (1 - f_core)); H_c = np.full(m, H0 * f_core)
    L_r = np.full(m, L0 * (1 - f_core)); L_c = np.full(m, L0 * f_core)
    N = np.full(m, N0)
    CH_r = np.zeros(m); CH_c = np.zeros(m)
    CL_r = np.zeros(m); CL_c = np.zeros(m)
    CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m); Ecar = np.zeros(m)
    S_cur = np.full(m, S0)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_Hc_core = np.zeros((nsnap, m))   # 核心 H 占残留 H 的比例（诊断用）
    snap_H[0] = H_r + H_c; snap_L[0] = L_r + L_c; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    snap_Hc_core[0] = np.where((H_r + H_c) > 0, H_c / np.maximum(H_r + H_c, 1e-12), 0.0)
    N_trough = N.copy()
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        # [V15-1] 载体暴露：与第二药同一阶动力学，服药日趋向 1，停药日衰减
        Ecar = Ecar + (DT / TAU2) * (np.where(on, 1.0, 0.0) - Ecar)
        # [V15-2] 两室摄取：边缘 ×E_T_rim，核心 ×E_T_core（= E_T × d）
        CH_r += DT * (E_Tr * S_cur - K_C * CH_r)
        CH_c += DT * (E_Tc * S_cur - K_C * CH_c)
        CL_r += DT * (uL * E_Tr * S_cur - K_C * CL_r)
        CL_c += DT * (uL * E_Tc * S_cur - K_C * CL_c)
        CN += DT * (uN * E_N * S_cur - K_C * CN)
        IH_r = hill(CH_r, K, n); IH_c = hill(CH_c, K, n)
        IL_r = hill(CL_r, K, n); IL_c = hill(CL_c, K, n)
        IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)                       # FAO（v3）
        # 自噬死亡按各室自身抑制程度计；FAO 额外死亡两室相同（游离小分子均匀）
        dH_extra_r = 0.03 * E2f + 0.30 * E2a * IH_r
        dH_extra_c = 0.03 * E2f + 0.30 * E2a * IH_c
        dL_extra_r = 0.10 * E2f + 0.30 * E2a * IL_r
        dL_extra_c = 0.10 * E2f + 0.30 * E2a * IL_c
        # [V15-1] 载体毒性叠加进 N 的生长抑制
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f - beta_car * Ecar, 0.0)
        H_tot = H_r + H_c
        L_tot = L_r + L_c
        comp_H = 1 - (H_tot + cL * L_tot) / KCAP
        comp_L = 1 - (L_tot + H_tot) / KCAP
        dH_r = rH * (1 - IH_r) * H_r * comp_H - (D_H + dH_extra_r) * H_r - mu * H_r
        dH_c = rH * (1 - IH_c) * H_c * comp_H - (D_H + dH_extra_c) * H_c - mu * H_c
        dL_r = rL * (alt_eff + (1 - alt_eff) * (1 - IL_r)) * L_r * comp_L - (D_L + dL_extra_r) * L_r + mu * H_r
        dL_c = rL * (alt_eff + (1 - alt_eff) * (1 - IL_c)) * L_c * comp_L - (D_L + dL_extra_c) * L_c + mu * H_c
        dN = rN * tox_factor * (1 - IN) * N * (1 - N / K_N) - D_N * N
        H_r = np.maximum(H_r + DT * dH_r, 0.0)
        H_c = np.maximum(H_c + DT * dH_c, 0.0)
        L_r = np.maximum(L_r + DT * dL_r, 0.0)
        L_c = np.maximum(L_c + DT * dL_c, 0.0)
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
            snap_H[ptr] = H_r + H_c; snap_L[ptr] = L_r + L_c; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            snap_Hc_core[ptr] = np.where((H_r + H_c) > 0,
                                         H_c / np.maximum(H_r + H_c, 1e-12), 0.0)
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "H_core_frac": snap_Hc_core, "N_trough": N_trough}


def metrics_v15(res, bp, day):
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
            "H": H, "L": L, "Hc": Hc,
            "H_core_frac": res["H_core_frac"][idx]}


def summarise_v15(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v15(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    # 诊断：90 天残留 H 中核心占比（均值，H_tot>1e-6 的样本）
    mm90 = metrics_v15(res, bp, 90)
    frac = mm90["H_core_frac"]
    mask = mm90["H"] > 1e-6
    out["H_core_frac_90d_mean"] = float(frac[mask].mean()) if mask.any() else 0.0
    return out


def build_profile_random(profile_key, n=200, seed=20261203):
    """画像随机抽样，采样框与种子逐字沿用 v09/v4。"""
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


def run_arm(base_P, bp, R, c, d, sched, f_core=F_CORE):
    dlv = DELIVERY_R[R]
    P = dict(base_P)
    m = len(base_P["K"])
    P["eff_auto"] = np.full(m, 0.6)
    P["eff_fao"] = np.full(m, 0.6)
    P["sched"] = np.full(m, sched, dtype=int)
    P["E_T_rim"] = np.full(m, dlv["E_T"])
    P["E_T_core"] = np.full(m, dlv["E_T"] * d)
    P["E_N"] = np.full(m, dlv["E_N"])
    P["beta_car"] = np.full(m, beta_carrier(c, R))
    P["f_core"] = np.full(m, f_core)
    res = simulate_v15_batch(P, bp)
    return summarise_v15(f"R{R}_c{c}_d{d}_sched{sched}", res, bp), res


def main():
    results = {"version": "v15",
               "delivery_R": {str(k): v for k, v in DELIVERY_R.items()},
               "carrier_model": "beta_car_eff = c * log2(R)/2 (R>1), else 0; "
                                "E_car 1st-order exposure (tau2), N growth "
                                "tox_factor -= beta_car_eff * E_car (linear add-on)",
               "perfusion_model": "E_T_core = E_T * d; f_core = 0.5 "
                                  "(v3: core 48.6% of residual tumor at 90d); "
                                  "same growth both compartments, no migration "
                                  "(conservative: stronger sanctuary)",
               "assumptions": "c and log2 scaling: no public data for this molecule, "
                              "assumption. d range 0.2-1.0 covers v3 g=0.1-0.4 and more "
                              "optimistic values. Second/third drugs uniform across "
                              "rim/core (optimistic for drug)."}
    total = 0

    # ---------- G1 递送网格 ----------
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.20, 0.40]
    scheds = [2, 3]
    rows = []
    for R in R_VALS:
        for c in C_VALS:
            for d in D_VALS:
                for K in Ks:
                    for a in alts:
                        for s in scheds:
                            rows.append((R, c, d, K, a, s))
    arr = np.array(rows, dtype=float)
    m = len(arr)
    Pgrid = {"K": arr[:, 3], "n": np.full(m, 4.0),
             "u_L": np.full(m, 0.30), "u_N": np.full(m, 0.20),
             "alt": arr[:, 4], "c_L": np.full(m, 1.0),
             "mu": np.full(m, 1e-3),
             "eff_auto": np.full(m, 0.6),
             "eff_fao": np.full(m, 0.6),
             "sched": arr[:, 5].astype(int),
             "E_T_rim": np.array([DELIVERY_R[int(r)][ "E_T"] for r in arr[:, 0]]),
             "E_T_core": np.array([DELIVERY_R[int(r)]["E_T"] * dd
                                   for r, dd in zip(arr[:, 0], arr[:, 2])]),
             "E_N": np.array([DELIVERY_R[int(r)]["E_N"] for r in arr[:, 0]]),
             "beta_car": np.array([beta_carrier(cc, int(r))
                                   for r, cc in zip(arr[:, 0], arr[:, 1])]),
             "f_core": np.full(m, F_CORE)}
    bp_grid = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
               "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70}
    resg = simulate_v15_batch(Pgrid, bp_grid)
    mm90 = metrics_v15(resg, bp_grid, 90)
    mm180 = metrics_v15(resg, bp_grid, 180)
    total += m
    grid_out = {"n": int(m)}
    grid_out["by_R_c_d"] = {}
    for R in R_VALS:
        for c in C_VALS:
            for d in D_VALS:
                sel = (arr[:, 0] == R) & (arr[:, 1] == c) & (arr[:, 2] == d)
                grid_out["by_R_c_d"][f"R{R}_c{c:g}_d{d:g}"] = {
                    "n": int(sel.sum()),
                    "closure_90d": float(mm90["closure"][sel].mean()),
                    "tolerable_closure_90d": float(mm90["tolerable_closure"][sel].mean()),
                    "escape_90d": float(mm90["L_take"][sel].mean()),
                    "N_toxic_frac": float(mm90["toxic"][sel].mean()),
                    "closure_180d": float(mm180["closure"][sel].mean()),
                    "tolerable_closure_180d": float(mm180["tolerable_closure"][sel].mean()),
                }
    # 按 K 分层（持续给药，R=4）
    grid_out["by_K_R4_cont"] = {}
    for K in Ks:
        for c in C_VALS:
            for d in D_VALS:
                sel = (arr[:, 3] == K) & (arr[:, 0] == 4) & (arr[:, 1] == c) \
                    & (arr[:, 2] == d) & (arr[:, 5] == 2)
                grid_out["by_K_R4_cont"][f"K{K}_c{c:g}_d{d:g}"] = {
                    "n": int(sel.sum()),
                    "closure_90d": float(mm90["closure"][sel].mean()),
                    "tolerable_closure_90d": float(mm90["tolerable_closure"][sel].mean()),
                    "N_toxic_frac": float(mm90["toxic"][sel].mean()),
                }
    # 机制分解（持续给药，全 K/alt 平均）：只加毒 / 只加灌注 / 两者
    grid_out["decomposition_cont"] = {}
    for (R, c, d, lab) in [(4, 0.0, 1.0, "R4_v09_baseline"),
                           (4, 0.1, 1.0, "R4_carrier_c0.1_only"),
                           (4, 0.3, 1.0, "R4_carrier_c0.3_only"),
                           (4, 0.0, 0.5, "R4_perfusion_d0.5_only"),
                           (4, 0.0, 0.2, "R4_perfusion_d0.2_only"),
                           (4, 0.1, 0.5, "R4_both_c0.1_d0.5"),
                           (4, 0.3, 0.2, "R4_both_c0.3_d0.2"),
                           (1, 0.0, 0.5, "R1_perfusion_d0.5_only"),
                           (1, 0.0, 0.2, "R1_perfusion_d0.2_only")]:
        sel = (arr[:, 0] == R) & (arr[:, 1] == c) & (arr[:, 2] == d) & (arr[:, 5] == 2)
        grid_out["decomposition_cont"][lab] = {
            "n": int(sel.sum()),
            "closure_90d": float(mm90["closure"][sel].mean()),
            "tolerable_closure_90d": float(mm90["tolerable_closure"][sel].mean()),
            "escape_90d": float(mm90["L_take"][sel].mean()),
            "N_toxic_frac": float(mm90["toxic"][sel].mean()),
        }
    results["G1_delivery_grid"] = grid_out
    print(f"[G1 grid] n={m}")

    # ---------- G2 画像随机抽样 ----------
    results["G2_profiles"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=200)
        bp = profile_bp(pk)
        results["G2_profiles"][pk] = {}
        for R in R_VALS:
            results["G2_profiles"][pk][f"R{R}"] = {}
            for c in C_VALS:
                results["G2_profiles"][pk][f"R{R}"][f"c{c:g}"] = {}
                for d in D_VALS:
                    results["G2_profiles"][pk][f"R{R}"][f"c{c:g}"][f"d{d:g}"] = {}
                    for sched in (2, 3):
                        s, _ = run_arm(base_P, bp, R, c, d, sched)
                        results["G2_profiles"][pk][f"R{R}"][f"c{c:g}"][f"d{d:g}"][f"sched{sched}"] = s
                        total += s["n"]
        print(f"[{pk}] done, cumulative total={total}")

    # ---------- G3 核心占比敏感性（网格，R=4） ----------
    g3_rows = []
    for fc in [0.3, 0.5, 0.7]:
        for c in C_VALS:
            for d in [0.2, 0.5]:
                for K in Ks:
                    for s in scheds:
                        g3_rows.append((fc, c, d, K, s))
    arr3 = np.array(g3_rows, dtype=float)
    m3 = len(arr3)
    P3 = {"K": arr3[:, 3], "n": np.full(m3, 4.0),
          "u_L": np.full(m3, 0.30), "u_N": np.full(m3, 0.20),
          "alt": np.full(m3, 0.20), "c_L": np.full(m3, 1.0),
          "mu": np.full(m3, 1e-3),
          "eff_auto": np.full(m3, 0.6), "eff_fao": np.full(m3, 0.6),
          "sched": arr3[:, 4].astype(int),
          "E_T_rim": np.full(m3, 2.0),
          "E_T_core": 2.0 * arr3[:, 2],
          "E_N": np.full(m3, 0.5),
          "beta_car": np.array([beta_carrier(cc, 4) for cc in arr3[:, 1]]),
          "f_core": arr3[:, 0]}
    res3 = simulate_v15_batch(P3, bp_grid)
    mm3_90 = metrics_v15(res3, bp_grid, 90)
    total += m3
    g3_out = {"n": int(m3)}
    for fc in [0.3, 0.5, 0.7]:
        for c in C_VALS:
            for d in [0.2, 0.5]:
                sel = (arr3[:, 0] == fc) & (arr3[:, 1] == c) & (arr3[:, 2] == d)
                g3_out[f"fcore{fc}_c{c:g}_d{d:g}"] = {
                    "n": int(sel.sum()),
                    "closure_90d": float(mm3_90["closure"][sel].mean()),
                    "tolerable_closure_90d": float(mm3_90["tolerable_closure"][sel].mean()),
                    "N_toxic_frac": float(mm3_90["toxic"][sel].mean()),
                }
    results["G3_fcore_sensitivity"] = g3_out
    print(f"[G3 f_core] n={m3}")

    # ---------- 阈值分析：每种 (c,d) 场景下可耐受闭环 >50% 所需的最小 R ----------
    results["threshold_R_for_tol50"] = {}
    results["profiles_over_50_at_R4"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for c in C_VALS:
            for d in D_VALS:
                for sched in (2, 3):
                    best = None
                    for R in R_VALS:
                        tol = results["G2_profiles"][pk][f"R{R}"][f"c{c:g}"][f"d{d:g}"][f"sched{sched}"]["tolerable_closure_90d"]
                        if tol >= 0.50:
                            best = {"R": R, "tolerable_closure_90d": tol}
                            break
                    results["threshold_R_for_tol50"][f"{pk}_c{c:g}_d{d:g}_sched{sched}"] = best
    for c in C_VALS:
        for d in D_VALS:
            for sched in (2, 3):
                cnt = sum(1 for pk in ["A", "B", "C", "D", "E", "F"]
                          if results["G2_profiles"][pk]["R4"][f"c{c:g}"][f"d{d:g}"][f"sched{sched}"]["tolerable_closure_90d"] >= 0.50)
                results["profiles_over_50_at_R4"][f"c{c:g}_d{d:g}_sched{sched}"] = cnt

    # ---------- 验证：c=0、d=1.0 应逐数复现 v09 ----------
    v09_expected = {  # v09 报告表 3.3：R=4（D2）可耐受闭环 90 天
        ("A", 2): 0.430, ("A", 3): 0.505,
        ("B", 2): 0.585, ("B", 3): 0.540,
        ("C", 2): 0.455, ("C", 3): 0.450,
        ("D", 2): 0.565, ("D", 3): 0.570,
        ("E", 2): 0.340, ("E", 3): 0.420,
        ("F", 2): 0.565, ("F", 3): 0.590,
    }
    results["validation_vs_v09"] = {}
    ok = True
    for (pk, sched), exp in v09_expected.items():
        got = results["G2_profiles"][pk]["R4"]["c0"]["d1"]["sched%d" % sched]["tolerable_closure_90d"]
        match = abs(got - exp) < 1e-9
        ok = ok and match
        results["validation_vs_v09"][f"{pk}_sched{sched}"] = {
            "v09_expected": exp, "v15_c0_d1": got, "exact_match": bool(match)}
        print(f"[validate {pk} sched{sched}] v09={exp:.3f} v15(c0,d1)={got:.3f} "
              f"{'PASS' if match else 'FAIL'}")
    results["validation_vs_v09"]["overall"] = "PASS" if ok else "FAIL"
    print("VALIDATION vs v09:", "PASS" if ok else "FAIL")

    results["total_simulations_v15"] = int(total)
    results["v09_reference"] = {
        "note": "v09 R=4 (D2) + 5给2停：4/6 画像可耐受闭环 >50%（A 50.5%, B 54.0%, "
                "C 45.0%, D 57.0%, E 42.0%, F 59.0%）；持续给药 3/6 过 50%。",
        "R4_5on2off": {"A": 50.5, "B": 54.0, "C": 45.0, "D": 57.0, "E": 42.0, "F": 59.0},
        "R4_cont": {"A": 43.0, "B": 58.5, "C": 45.5, "D": 56.5, "E": 34.0, "F": 56.5}}
    results["v4_baseline_reference"] = {
        "note": "v4 三药分画像可耐受闭环（持续，n=500）：A 25.4%, B 24.4%, C 12.2%, "
                "D 13.6%, E 12.2%, F 15.0%；A 5给2停 31.6%。",
        "A": 25.4, "B": 24.4, "C": 12.2, "D": 13.6, "E": 12.2, "F": 15.0,
        "A_5on2off": 31.6}
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v15 =", total)
    return results


if __name__ == "__main__":
    main()
