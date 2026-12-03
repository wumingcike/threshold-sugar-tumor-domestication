"""
阈值糖代谢驯化疗法 — v05：乳酸转运阻断（MCT1 抑制）+ 阈值糖药
================================================================
定位：本文件是“假说 + 计算建模”研究的第五版（v05），不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：堵住肿瘤乳酸外排（MCT1 抑制）让胞内酸化，与阈值糖药的
增殖刹车协同；但正常细胞也靠 MCT 排乳酸，毒性可能吃掉全部收益。

与 v4 的关系（口径一致性，逐条注明）：
[V05-0] 基础 ODE 与 v1/v2/v3/v4 完全一致：H 高代谢克隆 / L 低代谢
      逃逸克隆 / N 正常增殖细胞；Hill 阈值抑制 + logistic 竞争 +
      H→L 突变；R_H=0.9/d, R_L=0.45/d, R_N=0.40/d；D=0.05；
      KCAP=K_N=1.0；终点定义与 v4 相同（90 天 H<0.15 且 <0.3×对照、
      L<0.15 为闭环；L≥0.15 且 L>H 为接管；毒性按画像 f1/f2）。
      MCT 抑制 = 0 时，本模型逐字还原 v4 单药（乳酸模块的过量酸化
      为 0、直接毒性为 0），因此 MCT=0 臂就是同框单药对照，可与
      v4 三药（可耐受闭环 12–32%）在同一口径下比较。
[V05-1] 乳酸模块（新增状态变量 La_H / La_L / La_N，胞内乳酸，归一化）：
      dLa_X/dt = PROD_X - (K_EFF*(1-E_mct) + K_LEAK) * La_X
      - PROD_X：单位细胞乳酸产生速率，与糖酵解通量成正比（假设，
        见参数表）。PROD_H=1.0（高糖酵解），PROD_L=0.35（低代谢
        克隆产乳酸少），PROD_N=0.60（正常增殖细胞产乳酸中等；
        红细胞/肌肉/脑等 MCT 依赖组织在 N 池里只作代表，未分池）。
        产生速率取常数（不随修饰糖 S 变化）：乳酸来自内源葡萄糖
        糖酵解，不是来自修饰糖本身；修饰糖只刹车增殖，不直接
        供乳酸。这是简化假设，见局限性。
      - K_EFF=1.0/d：MCT 介导的外排速率常数（假设；未见公开数据，
        按假设处理——无任何已发表的“体内有效外排速率常数”可
        直接换算成本模型的归一化单位）。
      - K_LEAK=0.05/d：非 MCT 泄漏/其他转运体（MCT4 等）残余外排
        （假设；作用是 E_mct=1 时乳酸不发散，并代表 MCT4 代偿的
        占位符——AZD3965 对 MCT4 在 10 uM 下无效，见文献依据）。
      - E_mct：MCT 抑制暴露，一阶趋近目标药效 eff_mct（给药日趋近
        eff_mct，停药日趋近 0），TAU_MCT = 0.5/ln2 天（与 v2/v3/v4
        的 tau2 同量级假设；AZD3965 人体半衰期未见公开数据，按
        假设处理）。
[V05-2] 酸化第二抑制因子（核心协同机制）：
      相对过量酸化 excess_X = La_X/La0_X - 1，其中 La0_X =
      PROD_X/(K_EFF+K_LEAK) 为 E_mct=0 时的稳态乳酸。定义为“相对
      过量”是为了让 MCT=0 时酸化抑制恰好为 0（对照干净），且
      协同全部归因于 MCT 抑制，而非基线乳酸。
      稳态过量（连续给药）：E=0.3→0.40，E=0.6→1.33，E=0.9→6.00。
      I_acid_X = excess^2 / (KA_EXCESS^2 + excess^2)，KA_EXCESS=1.5，
      Hill 陡度 m=2（假设；未见公开数据，按假设处理——无已发表
      的“胞内乳酸过量倍数→增殖抑制”定量曲线可标定）。
      稳态 I_acid：E=0.3→0.066，E=0.6→0.44，E=0.9→0.94。
      增殖乘子（程度不同，假设）：
        H: (1 - A_H * I_acid_H)，A_H = 0.80
        L: (1 - A_L * I_acid_L)，A_L = 0.35（L 糖酵解低、pH 调节
            相对好，酸化对其刹车弱——假设；这是 L 逃逸的第二条路）
        N: (1 - A_N * I_acid_N)，A_N = 0.50
      酸化只刹车、不加死亡（与阈值糖“只刹车不杀瘤”一致；不人为
      加死亡来抬高闭环率）。酸化乘子作用于 L 的全部生长（含替代
      燃料部分），理由是 pH 稳态是全细胞的，不只管葡萄糖支路
      （假设；若只作用于葡萄糖支路，L 逃逸会更严重，结论更阴性）。
      注：任务书中“酸化可能降低阈值 K 的有效值”在本版中以第二
      乘子的形式实现，未另设 K_eff = K*(1-…)——两者在数学上同向
      但不可同时叠加，否则协同会被双重计算；K_eff 形式见讨论。
[V05-3] 正常细胞 MCT 毒性（独立系数，假设）：
      N 生长率另乘 (1 - BETA_MCT * E_mct)，BETA_MCT = 0.25（假设；
      未见公开数据，按假设处理——代表红细胞溶血、视网膜、肌肉
      疲劳、心肌等 MCT1 依赖组织的在体毒性，这些在 N 单池里无法
      分辨，故用一个独立系数概括并做敏感性扫描 0–0.5）。
      因此 N 共受三重压制：糖药 Hill 抑制 I_N、酸化 A_N、直接
      MCT 毒性 BETA_MCT。三重叠加是本版最可能高估/低估毒性的
      地方，敏感性扫描见结果。
[V05-4] 给药方式：沿用 v2/v4 编码，主分析只用持续（2）与 5 给 2 停（3）。
      注意乳酸动力学的时间常数 tau_La = 1/(K_EFF*(1-E)+K_LEAK)：
      E=0.9 时 6.7 天、E=0.6 时 2.2 天、E=0.3 时 1.3 天——高强度
      MCT 抑制酸化得很慢，5 给 2 停的 2 天假期足以让乳酸大部
      回落，这是本版 5 给 2 停弱于持续给药的机制性原因（结果证实）。
[V05-5] 患者画像：逐字沿用 v4 的 A–F 定义（r_scale/H0/L0/N0/
      毒性阈值 f1,f2/清除），采样框亦沿用 v4（K~logU(0.05,1.0)，
      n~U(2,8)，u_L~U(0.1,0.6)，u_N~U(0.05,0.6)，alt~U(0,0.8)，
      c_L~U(0.5,1.5)，mu~logU(1e-5,1e-2)），种子与 v4 相同
      （20261206 + 画像偏移），使 MCT=0 臂可与 v4 单药数直接对照。
[V05-6] 对照臂：(a) MCT=0（单药对照）；(b) MCT 单药臂（S0=0，
      无糖药、只有 MCT 抑制），检验 MCT 抑制单独是否成事——
      若 MCT 单药闭环≈0，则协同全部来自“糖+MCT”联合，而非
      MCT 本身。

文献依据（仅用于量级/机制存在性，不用于标定本模型系数）：
- AZD3965 为强效选择性 MCT1 抑制剂：结合 Ki 1.6 nM，对 MCT2
  约 6 倍选择性，对 MCT4 在 10 uM 下无效；Raji 细胞乳酸外排
  IC50 5.12 nM（95% CI 3.76–6.97），100 nM 达最大外排抑制；
  体内使肿瘤内乳酸蓄积、抑制生长但未见肿瘤消退（仅靶向缺氧
  组分）。来源：Curtis 等，Oncotarget 2017（PMC5642474）。
- AZD3965 I 期（NCT01791595）：推荐 II 期剂量 10 mg 每日两次，
  客观缓解率 0%，疾病稳定率 23.1%（39 例可评估）；剂量限制性
  在靶毒性包括可逆性视网膜电图改变与肌钙蛋白升高；97.1%
  患者基线 MCT1/MCT4 共表达，MCT4 代偿上调是耐药机制。来源：
  综述（Sinobiodata 汇总的 I 期数据；二手来源，仅作量级参考）。
- 4T1 三阴性乳腺模型：AZD3965 增高瘤内乳酸、降低 Ki67，但对
  肿瘤体积总体效应小，且肺转移增加、白细胞计数下降。来源：
  AAPS J 2020（PMC8066402）。——该阴性信号与本版模型结论
  方向一致（MCT 抑制压 H 但不解决 L/转移）。
- 瘤内乳酸 10–40 mM，微环境 pH 6.0–7.0；MCT1 在红细胞、淋巴
  细胞、肠上皮、心肌、红肌纤维广泛表达；MCT1 抑制的安全顾虑
  包括运动性肌肉疲劳、高乳酸血症、视网膜毒性、溶血。来源：
  上述综述/评论（Gosset.ai MCT1/2/4 汇总；Koltai & Fliegel,
  Explor Target Antitumor Ther 2024）。
- 肿瘤细胞通过激活质子/乳酸转运体维持胞内碱性、胞外酸性的
  倒置 pH 梯度；抑制 pH 调节蛋白可造成胞内酸应激。来源：
  Front Oncol 2022（10.3389/fonc.2022.979154）。
- 其余全部系数（PROD、K_EFF、K_LEAK、KA_EXCESS、A_H/A_L/A_N、
  BETA_MCT、TAU_MCT）：未见公开数据，按假设处理。

诚实性声明（必读）：
- 模拟是理论验证，不是临床证据，更不是疗效证实。
- 乳酸模块的每一个新系数都是假设值，未实测；结论对这些系数
  敏感，敏感性扫描见结果——若真实酸化敏感性低于假设，协同
  会更小；若真实正常组织毒性高于假设，可耐受闭环会更低。
- 不编造实验数据；阴性结果与不适用画像必须如实报告；不许为
  好看挑参数角落——本报告同时报告全分布、按 K 分层与最坏角落。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261206)

# ---------------- 基础参数（与 v1–v4 一致） ----------------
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
TAU_MCT = 0.5 / np.log(2)   # [V05-1] MCT 暴露时间常数（假设，与 tau2 同量级）
S0_STD = 1.0

# ---------------- 乳酸模块参数（[V05-1]–[V05-3]，全部为假设） ----------------
PROD_H = 1.00   # H 单位细胞乳酸产生速率（归一化）
PROD_L = 0.35   # L 产乳酸少（低代谢克隆）
PROD_N = 0.60   # N 产乳酸中等（正常增殖细胞代表值）
K_EFF = 1.0     # MCT 介导外排速率常数 /d（假设）
K_LEAK = 0.05   # 非 MCT 残余外排 /d（假设；MCT4 代偿占位符）
KA_EXCESS = 1.5  # 半最大酸化抑制时的相对过量乳酸倍数（假设）
M_ACID = 2.0    # 酸化 Hill 陡度（假设）
A_H = 0.80      # H 酸化最大刹车分数（假设）
A_L = 0.35      # L 酸化最大刹车分数（假设；L 对酸化不敏感）
A_N = 0.50      # N 酸化最大刹车分数（假设）
BETA_MCT = 0.25  # N 的 MCT 直接毒性系数（假设；扫描 0–0.5）

# 稳态基线乳酸 La0 = PROD/(K_EFF+K_LEAK)
LA0_H = PROD_H / (K_EFF + K_LEAK)
LA0_L = PROD_L / (K_EFF + K_LEAK)
LA0_N = PROD_N / (K_EFF + K_LEAK)

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]
SCHED_NAMES = {0: "7d", 1: "14d", 2: "continuous", 3: "5on2off", 4: "7on7off"}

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
    on = np.where(code == 4, (day % 14) < 7, on)
    return on


def acid_inhibition(excess):
    """相对过量乳酸 -> 酸化抑制分数 I_acid（Hill，[V05-2]）。"""
    e = np.maximum(excess, 0.0)
    em = np.power(e, M_ACID)
    return em / (KA_EXCESS ** M_ACID + em)


def simulate_v05_batch(P, bp):
    """向量化 Euler 积分（180 天），含乳酸模块。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu,
       eff_mct, sched。
    bp: 公共参数：H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2,
        beta_mct, a_H, a_L, a_N（后四者可扰动做敏感性）。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_m = P["eff_mct"]
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)
    beta_mct = bp.get("beta_mct", BETA_MCT)
    a_H = bp.get("a_H", A_H); a_L = bp.get("a_L", A_L); a_N = bp.get("a_N", A_N)

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    LaH = np.full(m, LA0_H); LaL = np.full(m, LA0_L); LaN = np.full(m, LA0_N)
    E_mct = np.zeros(m)
    S_cur = np.full(m, S0)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_LaH = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    snap_LaH[0] = LaH
    N_trough = N.copy()
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E_mct = E_mct + (DT / TAU_MCT) * (np.where(on, eff_m, 0.0) - E_mct)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        # [V05-1] 乳酸动力学：产生恒定，外排被 MCT 抑制削弱
        k_out = K_EFF * (1.0 - E_mct) + K_LEAK
        LaH += DT * (PROD_H - k_out * LaH)
        LaL += DT * (PROD_L - k_out * LaL)
        LaN += DT * (PROD_N - k_out * LaN)
        # [V05-2] 相对过量 -> 酸化抑制
        IH_ac = acid_inhibition(LaH / LA0_H - 1.0)
        IL_ac = acid_inhibition(LaL / LA0_L - 1.0)
        IN_ac = acid_inhibition(LaN / LA0_N - 1.0)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        # [V05-3] N 的 MCT 直接毒性因子
        tox_mct = np.maximum(1.0 - beta_mct * E_mct, 0.0)
        dH = (rH * (1 - IH) * (1 - a_H * IH_ac) * H * (1 - (H + cL * L) / KCAP)
              - D_H * H - mu * H)
        dL = (rL * (alt + (1 - alt) * (1 - IL)) * (1 - a_L * IL_ac) * L
              * (1 - (L + H) / KCAP) - D_L * L + mu * H)
        dN = (rN * tox_mct * (1 - IN) * (1 - a_N * IN_ac) * N * (1 - N / K_N)
              - D_N * N)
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
            snap_LaH[ptr] = LaH
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "LaH": snap_LaH, "N_trough": N_trough}


def metrics_v05(res, bp, day):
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


def summarise_v05(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v05(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    out["LaH_mean_90d"] = float(res["LaH"][SNAP_DAYS.index(90)].mean())
    out["LaH_mean_30d"] = float(res["LaH"][SNAP_DAYS.index(30)].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    return out


def build_profile_random(profile_key, n=300, seed=20261206):
    """与 v4 相同的画像随机抽样（种子与偏移逐字沿用 v4）。"""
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


def profile_bp(profile_key, S0=1.0, **over):
    prof = PROFILES[profile_key]
    bp = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
          "k_elim": K_ELIM_STD * prof["k_elim_factor"],
          "S0": S0, "r_scale": prof["r_scale"],
          "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}
    bp.update(over)
    return bp


def run_arm(base_P, bp, eff_mct, sched=2):
    P = dict(base_P)
    P["eff_mct"] = np.full(len(base_P["K"]), eff_mct)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    res = simulate_v05_batch(P, bp)
    return summarise_v05(f"eff{eff_mct}_sched{sched}", res, bp), res, P


def main():
    results = {}
    total = 0

    # ---------- V05-G 网格：eff_mct × K × alt × 给药 × r_scale ----------
    effs = [0.0, 0.3, 0.6, 0.9]
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.10, 0.20, 0.40]
    scheds = [2, 3]
    rscales = [1.0, 0.25]
    rows = []
    for e in effs:
        for K in Ks:
            for a in alts:
                for s in scheds:
                    for rs in rscales:
                        rows.append((e, K, a, s, rs))
    arr = np.array(rows, dtype=float)
    Pg = {"K": arr[:, 1], "n": np.full(len(arr), 4.0),
          "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
          "alt": arr[:, 2], "c_L": np.full(len(arr), 1.0),
          "mu": np.full(len(arr), 1e-3),
          "eff_mct": arr[:, 0], "sched": arr[:, 3].astype(int)}
    grid_out = {}
    for rs in (1.0, 0.25):
        msk = arr[:, 4] == rs
        Psub = {k: v[msk] for k, v in Pg.items()}
        bp = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": rs, "tox_f1": 0.50, "tox_f2": 0.70}
        res = simulate_v05_batch(Psub, bp)
        s = summarise_v05(f"grid_rscale{rs}", res, bp)
        grid_out[f"rscale_{rs}"] = s
        total += s["n"]
        print(f"[grid r={rs}] n={s['n']} closure90={s['closure_90d']:.3f} "
              f"tol90={s['tolerable_closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
              f"toxic={s['N_toxic_frac']:.3f}", flush=True)
    # 网格按 eff_mct × K 分组（r=1.0，持续给药）——本版最重要的分层表
    bp_std = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70}
    for sched_code, sname in ((2, "cont"), (3, "5on2off")):
        msk = (arr[:, 4] == 1.0) & (arr[:, 3] == sched_code)
        Psub = {k: v[msk] for k, v in Pg.items()}
        resg = simulate_v05_batch(Psub, bp_std)
        mm90 = metrics_v05(resg, bp_std, 90)
        grid_out[f"by_eff_K_{sname}_r1"] = {}
        for e in effs:
            for K in Ks:
                m = (Psub["eff_mct"] == e) & (Psub["K"] == K)
                grid_out[f"by_eff_K_{sname}_r1"][f"eff{e}_K{K}"] = {
                    "n": int(m.sum()),
                    "closure_90d": float(mm90["closure"][m].mean()),
                    "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
                    "escape_90d": float(mm90["L_take"][m].mean()),
                    "N_toxic_frac": float(mm90["toxic"][m].mean()),
                    "LaH_mean_90d": float(resg["LaH"][SNAP_DAYS.index(90)][m].mean()),
                }
        # 按 eff_mct 单独分组（同口径，与 v4 网格可比）
        grid_out[f"by_eff_{sname}_r1"] = {}
        for e in effs:
            m = Psub["eff_mct"] == e
            grid_out[f"by_eff_{sname}_r1"][f"eff{e}"] = {
                "n": int(m.sum()),
                "closure_90d": float(mm90["closure"][m].mean()),
                "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
                "escape_90d": float(mm90["L_take"][m].mean()),
                "N_toxic_frac": float(mm90["toxic"][m].mean()),
            }
        print(f"[grid by_eff_K {sname}] done", flush=True)
    results["V05_grid"] = grid_out
    # 保存网格数据供绘图/复核
    msk = (arr[:, 4] == 1.0) & (arr[:, 3] == 2)
    Psub = {k: v[msk] for k, v in Pg.items()}
    resg = simulate_v05_batch(Psub, bp_std)
    mm90 = metrics_v05(resg, bp_std, 90)
    np.savez(os.path.join(OUTDIR, "v05_grid.npz"),
             eff=Psub["eff_mct"], K=Psub["K"], alt=Psub["alt"],
             closure90=mm90["closure"], escape90=mm90["L_take"],
             toxic90=mm90["toxic"], tol90=mm90["tolerable_closure"],
             LaH90=resg["LaH"][SNAP_DAYS.index(90)])

    # ---------- V05-P 画像随机抽样：6 画像 × 4 药效 × 2 给药，各 300 次 ----------
    results["V05_profiles"] = {}
    stored = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=300)
        bp = profile_bp(pk)
        results["V05_profiles"][pk] = {}
        stored[pk] = {}
        for sched_code, sname in ((2, "continuous"), (3, "5on2off")):
            results["V05_profiles"][pk][sname] = {}
            for eff in effs:
                s, res, P = run_arm(base_P, bp, eff, sched=sched_code)
                results["V05_profiles"][pk][sname][f"eff{eff}"] = s
                stored[(pk, sname, eff)] = (res, P, bp)
                total += s["n"]
                print(f"[{pk} {sname} eff={eff}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f} escape90={s['escape_90d']:.3f} "
                      f"toxic={s['N_toxic_frac']:.3f} closure180={s['closure_180d']:.3f}",
                      flush=True)

    # ---------- V05-M MCT 单药臂（S0=0，无糖药）：A、C 画像 ----------
    results["V05_mct_alone"] = {}
    for pk in ["A", "C"]:
        base_P = build_profile_random(pk, n=300)
        bp0 = profile_bp(pk, S0=0.0)
        results["V05_mct_alone"][pk] = {}
        for eff in [0.6, 0.9]:
            s, res, P = run_arm(base_P, bp0, eff, sched=2)
            results["V05_mct_alone"][pk][f"eff{eff}"] = s
            total += s["n"]
            print(f"[MCT-alone {pk} eff={eff}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}",
                  flush=True)

    # ---------- V05-S1 beta_mct 敏感性：A、E 画像，MCT 0.6 持续 ----------
    results["V05_sensitivity_beta_mct"] = {}
    for pk in ["A", "E"]:
        base_P = build_profile_random(pk, n=300)
        results["V05_sensitivity_beta_mct"][pk] = {}
        for beta in [0.0, 0.15, 0.25, 0.50]:
            bp_b = profile_bp(pk, beta_mct=beta)
            s, res, P = run_arm(base_P, bp_b, 0.6, sched=2)
            results["V05_sensitivity_beta_mct"][pk][f"beta{beta}"] = s
            total += s["n"]
            print(f"[beta {pk} beta={beta}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}",
                  flush=True)

    # ---------- V05-S2 酸化敏感性 a_H：A 画像，MCT 0.6 持续 ----------
    results["V05_sensitivity_aH"] = {}
    base_P = build_profile_random("A", n=300)
    for a_h in [0.40, 0.80, 1.00]:
        bp_a = profile_bp("A", a_H=a_h)
        s, res, P = run_arm(base_P, bp_a, 0.6, sched=2)
        results["V05_sensitivity_aH"][f"aH{a_h}"] = s
        total += s["n"]
        print(f"[aH A a_H={a_h}] closure90={s['closure_90d']:.3f} "
              f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}",
              flush=True)

    # ---------- V05-S3 敏感性（Spearman）：F 画像 MCT 0.6 持续 ----------
    resF, PF, bpF = stored[("F", "continuous", 0.6)]
    mmF = metrics_v05(resF, bpF, 90)
    sens = {}
    for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu"]:
        x = PF[pname].astype(float)
        rc, _ = spearmanr(x, mmF["closure"].astype(float))
        re_, _ = spearmanr(x, mmF["L_take"].astype(float))
        rt, _ = spearmanr(x, mmF["toxic"].astype(float))
        sens[pname] = {"spearman_closure_90d": float(rc),
                       "spearman_escape_90d": float(re_),
                       "spearman_N_toxic": float(rt)}
    results["V05_sensitivity_spearman_F_mct06_cont"] = sens

    # ---------- V05-R 最坏角落：F 画像 MCT 0.6 持续 ----------
    base_P = build_profile_random("F", n=200)
    Pworst = dict(base_P, K=base_P["K"] * 1.5,
                  alt=np.minimum(base_P["alt"] + 0.1, 0.9),
                  u_N=np.minimum(base_P["u_N"] + 0.1, 0.9))
    bpw = profile_bp("F", a_H=0.80 * 0.7)  # 酸化也弱三成（不利）
    s, res, P = run_arm(Pworst, bpw, 0.6, sched=2)
    results["V05_worst_corner_F_mct06_cont"] = s
    total += s["n"]
    print(f"[worst F mct06] closure90={s['closure_90d']:.3f} "
          f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}",
          flush=True)

    # ---------- v4 三药对照（报告用常数，逐字引自 round4_report.md） ----------
    results["v4_triple_reference_tolerable_closure_90d_continuous"] = {
        "A": 0.254, "B": 0.244, "C": 0.122, "D": 0.136, "E": 0.122, "F": 0.150,
        "A_5on2off": 0.316, "F_5on2off": 0.174,
        "source": "round4_report.md §4.2 / paper_full.md §3.7; grid 0.222"}
    results["total_simulations_v05"] = int(total)
    results["model_changes"] = [
        "V05-1 lactate module: dLa/dt = PROD - (K_EFF*(1-E_mct)+K_LEAK)*La; "
        "PROD_H=1.0, PROD_L=0.35, PROD_N=0.60; K_EFF=1.0/d, K_LEAK=0.05/d (all assumed)",
        "V05-2 acid second brake: excess=La/La0-1, I_acid=excess^2/(1.5^2+excess^2); "
        "H x(1-0.80*I_acid), L x(1-0.35*I_acid), N x(1-0.50*I_acid); brake only, no added death",
        "V05-3 N MCT direct toxicity: N growth x(1-0.25*E_mct), scanned beta=0/0.15/0.25/0.50",
        "V05-5 profiles A-F and sampling frame identical to v4 (same seeds); MCT=0 arm = mono control",
        "V05-6 MCT-alone arms (S0=0) for profiles A and C",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v05 =", total)
    return results


if __name__ == "__main__":
    main()
