"""
阈值糖代谢驯化疗法 — v10：氨基酸代谢：精氨酸剥夺（ADI-PEG20 类比）+ 阈值糖药
================================================================================
定位：本文件是“假说 + 计算建模”研究的第十版本，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

想法一句话：糖药刹能量、精氨酸剥夺断蛋白合成原料——双重代谢压力是否协同，
且只在 ASS1 缺失型肿瘤里成立？

与 v1-v4 / v09 的关系（口径一致性，逐条注明）：
[V10-0] 基础 ODE 与 v1/v2/v3/v4 完全一致：H 高代谢克隆 / L 低代谢逃逸克隆 /
      N 正常增殖细胞；Hill 阈值抑制 + logistic 竞争 + H→L 突变；
      R_H=0.9/d, R_L=0.45/d, R_N=0.40/d；D=0.05；KCAP=K_N=1.0。
      终点定义与 v4 相同（90 天 H<0.15 且 <0.3×对照、L<0.15 为闭环；
      L>=0.15 且 L>H 为接管；毒性按画像阈值；可耐受闭环=闭环且非毒性）。
      患者画像 A-F 定义逐字沿用 round4（r_scale/H0/L0/N0/毒性阈值/清除）。
      画像随机抽样采样框与 v4 相同：K ~ loguniform(0.05, 1.0)，
      n ~ U(2, 8)，u_L ~ U(0.10, 0.60)，u_N ~ U(0.05, 0.60)，
      alt ~ U(0, 0.80)，c_L ~ U(0.5, 1.5)，mu ~ loguniform(1e-5, 1e-2)。
      时间跨度 120 天（v4 为 180 天；本轮主终点为 90 天，120 天仅作
      90 天后短期稳定性快照，不与 v4 的 180 天数字直接对比）。
[V10-1] 精氨酸模块（本轮唯一新增机制）：
      - 血浆精氨酸 A(t)，归一化基线 A0=1。剥夺酶暴露 E_arg 按一阶动力学
        趋近目标药效 eff_arg（给药日趋近 eff_arg，停药日趋近 0），
        时间常数 tau2 与 v2/v3/v4 的第二药相同（0.5/ln2 天，假设）。
      - 血浆精氨酸目标值 A_tgt = 1 - DEP_MAX * E_arg，DEP_MAX=0.95。
        文献量级：ADI-PEG20 5 IU/小鼠肌注后 7 天血浆精氨酸检测不到
        （Ensor 等，见 Field 等 Molecules 2023, 28:2150 综述）；0.95 为
        该量级的类比，未按人体血浆浓度（~100 uM）标定。
        A(t) 以时间常数 TAU_A=2.0 天趋近目标值（假设：酶起效需数天；
        未见公开动力学数据，按假设处理）。
      - 增殖的精氨酸依赖因子 g_X(A)（Michaelis-Menten 型，归一化使 A=1
        时 g=1，即无药时不改变基线生长）：
            g_X(A) = [gmin_X + (1-gmin_X)*A/(A+K_A)]
                     / [gmin_X + (1-gmin_X)/(1+K_A)]，K_A=0.15（假设，
                     未见公开数据，按假设处理）。
        gmin 为精氨酸耗竭到底（A->0）时的残余增殖分数：
            ASS1 缺失型：gmin_H=0.05，gmin_L=0.15（肿瘤几乎完全依赖
              外源精氨酸；0.05/0.15 为假设：未见定量公开数据，按假设处理；
              文献只定性支持 ASS1 缺失细胞在精氨酸剥夺下生长停滞/死亡，
              见 Field 等 2023 综述）；
            ASS1 正常型：gmin_H=0.60，gmin_L=0.65（可自身合成精氨酸，
              但合成能力有限，剥夺仍有部分抑制；假设，未见公开数据）；
            正常细胞 N：gmin_N=0.85（可自身合成；假设）。
        ASS1 缺失比例 f（0/0.5/1）：gmin_H/L = f*gmin_缺失 + (1-f)*gmin_正常
        （混合肿瘤的线性插值，假设；真实混合克隆应为亚群分别建模，
        此处为一阶近似）。
      - 精氨酸耗竭对 N 的小幅直接毒性：N 生长率再乘 (1 - BETA_ARG*E_arg)，
        BETA_ARG=0.05（假设，小幅；注明假设）。N 的主要精氨酸效应已由
        g_N(A) 体现（gmin_N=0.85）。
      - 建模选择（保守性说明）：精氨酸剥夺在本模型里只做“增殖刹车”
        （乘在生长率上），不加额外死亡项。文献报道 ADI-PEG20 可诱导
        自噬与细胞死亡（Field 等 2023），故本建模低估了真实杀伤，是
        保守处理；若结论为阴性，该保守性不影响阴性判断的方向。
      - 未建模（明确列出）：ASS1 再表达耐药（文献已证实与 ADI-PEG20
        耐药相关，见 Field 等 2023；本轮 90-120 天窗口内未建模，长期
        结论会被高估）；精氨酸对 T 细胞/免疫的影响（v06 已证糖药压
        T 细胞，精氨酸剥夺对免疫的净效应未见定量数据，不建模）；
        一氧化氮通路；瓜氨酸再循环（ADI 产物瓜氨酸可被 ASS1 正常细胞
        再利用，ASS1 缺失细胞不能——本模型以 gmin 差异近似之）。
[V10-2] 三药叠加臂（V10-4）：三药效应数学形式逐字沿用 v3/v4（自噬
      0.30*E2a*I；FAO：alt*(1-0.7*E2f)，L 额外死亡 0.10*E2f、H 额外死亡
      0.03*E2f；N 毒性线性叠加 beta_a=0.15、beta_f=0.10，下限截断 0）。
      用于检验“精氨酸剥夺能否在 v4 最优方案之上再加收益”。
[V10-3] 给药方式：只用持续（2）与 5给2停（3），与 v4 主分析一致。
      糖药与剥夺酶共用同一给药日程（同一开关；假设：联合给药同步，
      未建模两种药不同的给药周期）。

诚实性声明（必读）：
- 模拟是理论验证，不是临床证据，更不是疗效证实。
- 精氨酸模块的全部定量参数（DEP_MAX 除外有文献量级支撑）均为假设值，
  未实测；ASS1 缺失/正常型的 gmin、K_A、TAU_A、BETA_ARG 均无公开数据。
- 不编造实验数据；阴性结果与不适用画像必须如实报告；不许为好看挑参数角落。
- 与 v4 三药的对照：v4 画像数字为 n=500/臂、180 天跨度；本轮为 n=250/臂、
  120 天跨度；90 天终点与采样框相同，故 90 天可耐受闭环可对照，
  但须注明抽样误差（n=250 时 ±~3 个百分点）与跨度差异。

作者：肿瘤代谢建模研究员（v10）；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261210)

# ---------------- 基础参数（与 v1-v4 一致） ----------------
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
TAU2 = 0.5 / np.log(2)         # 第二药/剥夺酶暴露时间常数（天）
BETA_A = 0.15                  # 自噬抑制对 N 的附加毒性系数（v4 沿用，假设）
BETA_F = 0.10                  # FAO 抑制对 N 的附加毒性系数（v4 沿用，假设）
S0_STD = 1.0

# ---------------- 精氨酸模块参数 [V10-1] ----------------
DEP_MAX = 0.95                 # 最大血浆精氨酸耗竭分数（文献量级类比，见文件头）
TAU_A = 2.0                    # 血浆精氨酸趋近目标值的时间常数（天，假设）
K_A = 0.15                     # 精氨酸依赖半饱和常数（归一化单位，假设）
GMIN_H_DEF = 0.05              # ASS1 缺失型 H：耗竭到底的残余增殖（假设）
GMIN_L_DEF = 0.15              # ASS1 缺失型 L（假设）
GMIN_H_NORM = 0.60             # ASS1 正常型 H（假设）
GMIN_L_NORM = 0.65             # ASS1 正常型 L（假设）
GMIN_N = 0.85                  # 正常细胞 N（假设）
BETA_ARG = 0.05                # 精氨酸剥夺对 N 的直接附加毒性系数（假设，小幅）

T_END = 120.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

SCHED_NAMES = {2: "continuous", 3: "5on2off"}

# ---------------- 患者画像（逐字沿用 round4） ----------------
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


def arg_factor(A, gmin):
    """[V10-1] 精氨酸依赖增殖因子，A=1 时归一化为 1。"""
    denom = gmin + (1.0 - gmin) / (1.0 + K_A)
    return (gmin + (1.0 - gmin) * A / (A + K_A)) / denom


def simulate_v10_batch(P, bp):
    """向量化 Euler 积分（120 天）。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu,
       eff_auto, eff_fao, eff_arg, ass1_frac, sched。
    bp: 本批公共参数：H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2。
    返回快照与指标。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]; eff_arg = P["eff_arg"]
    f_ass1 = P["ass1_frac"]
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    # [V10-1] 按 ASS1 缺失比例混合的残余增殖分数（逐元素）
    gmin_H = f_ass1 * GMIN_H_DEF + (1.0 - f_ass1) * GMIN_H_NORM
    gmin_L = f_ass1 * GMIN_L_DEF + (1.0 - f_ass1) * GMIN_L_NORM

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m); Earg = np.zeros(m)
    A_arg = np.ones(m)  # 血浆精氨酸，归一化基线 1
    S_cur = np.full(m, S0)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_A = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc; snap_A[0] = A_arg
    N_trough = N.copy()
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        Earg = Earg + (DT / TAU2) * (np.where(on, eff_arg, 0.0) - Earg)
        # [V10-1] 血浆精氨酸趋近目标值
        A_tgt = 1.0 - DEP_MAX * Earg
        A_arg = A_arg + (DT / TAU_A) * (A_tgt - A_arg)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        gH = arg_factor(A_arg, gmin_H)
        gL = arg_factor(A_arg, gmin_L)
        gN = arg_factor(A_arg, GMIN_N)
        alt_eff = alt * (1.0 - 0.7 * E2f)                       # v4 FAO
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH                 # v4 FAO + 自噬
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f
                                - BETA_ARG * Earg, 0.0)
        dH = rH * gH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) \
            - (D_H + dH_extra) * H - mu * H
        dL = rL * gL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L \
            * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H
        dN = rN * tox_factor * gN * (1 - IN) * N * (1 - N / K_N) - D_N * N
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
            snap_A[ptr] = A_arg
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "A_arg": snap_A, "N_trough": N_trough}


def metrics_v10(res, bp, day=90):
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


def summarise_v10(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 120):
        mm = metrics_v10(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    out["A_arg_mean_90d"] = float(res["A_arg"][SNAP_DAYS.index(90)].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    return out


def build_profile_random(profile_key, n=250, seed=20261210):
    """画像随机抽样，采样框与 v4 相同（见文件头 [V10-0]）。"""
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


def run_arm(base_P, bp, eff_arg, ass1_frac, sched, eff_auto=0.0, eff_fao=0.0):
    P = dict(base_P)
    m = len(base_P["K"])
    P["eff_auto"] = np.full(m, eff_auto)
    P["eff_fao"] = np.full(m, eff_fao)
    P["eff_arg"] = np.full(m, eff_arg)
    P["ass1_frac"] = np.full(m, ass1_frac)
    P["sched"] = np.full(m, sched, dtype=int)
    res = simulate_v10_batch(P, bp)
    return summarise_v10("arm", res, bp), res, P


def main():
    results = {}
    total = 0

    # ---------- V10-1 精氨酸网格 ----------
    # eff_arg {0,0.3,0.6,0.9} x f {0,0.5,1} x K {0.05,0.15,0.30}
    #        x alt {0,0.1,0.2} x sched {cont, 5on2off} = 216 格
    effs = [0.0, 0.3, 0.6, 0.9]
    fracs = [0.0, 0.5, 1.0]
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.10, 0.20]
    scheds = [2, 3]
    rows = []
    for ea in effs:
        for f in fracs:
            for K in Ks:
                for a in alts:
                    for s in scheds:
                        rows.append((ea, f, K, a, s))
    arr = np.array(rows, dtype=float)
    Pgrid = {"K": arr[:, 2], "n": np.full(len(arr), 4.0),
             "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
             "alt": arr[:, 3], "c_L": np.full(len(arr), 1.0),
             "mu": np.full(len(arr), 1e-3),
             "eff_auto": np.zeros(len(arr)), "eff_fao": np.zeros(len(arr)),
             "eff_arg": arr[:, 0], "ass1_frac": arr[:, 1],
             "sched": arr[:, 4].astype(int)}
    bp_std = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70}
    resg = simulate_v10_batch(Pgrid, bp_std)
    mm90 = metrics_v10(resg, bp_std, 90)
    total += len(arr)
    grid_out = {"n": int(len(arr))}
    # 按 eff_arg x f 分组（两种给药合并与分开都报）
    grid_out["by_eff_frac"] = {}
    for ea in effs:
        for f in fracs:
            m = (Pgrid["eff_arg"] == ea) & (Pgrid["ass1_frac"] == f)
            grid_out["by_eff_frac"][f"eff{ea}_f{f}"] = {
                "n": int(m.sum()),
                "closure_90d": float(mm90["closure"][m].mean()),
                "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
                "escape_90d": float(mm90["L_take"][m].mean()),
                "N_toxic_frac": float(mm90["toxic"][m].mean()),
            }
    # 按 K 分层（f=1 缺失型，持续给药）
    grid_out["by_K_deficient_cont"] = {}
    for K in Ks:
        m = (Pgrid["K"] == K) & (Pgrid["ass1_frac"] == 1.0) & (Pgrid["sched"] == 2)
        grid_out["by_K_deficient_cont"][f"K{K}"] = {
            "n": int(m.sum()),
            "closure_90d_by_eff": {str(ea): float(mm90["closure"][m & (Pgrid["eff_arg"] == ea)].mean())
                                   for ea in effs},
            "tolerable_90d_by_eff": {str(ea): float(mm90["tolerable_closure"][m & (Pgrid["eff_arg"] == ea)].mean())
                                     for ea in effs},
            "toxic_by_eff": {str(ea): float(mm90["toxic"][m & (Pgrid["eff_arg"] == ea)].mean())
                             for ea in effs},
        }
    results["V10_1_grid"] = grid_out
    print(f"[grid] n={len(arr)} overall closure90={mm90['closure'].mean():.3f} "
          f"tol90={mm90['tolerable_closure'].mean():.3f} "
          f"escape90={mm90['L_take'].mean():.3f} toxic={mm90['toxic'].mean():.3f}")
    for k, v in grid_out["by_eff_frac"].items():
        print(f"  [grid {k}] closure90={v['closure_90d']:.3f} tol90={v['tolerable_closure_90d']:.3f} "
              f"escape90={v['escape_90d']:.3f} toxic={v['N_toxic_frac']:.3f}")
    np.savez(os.path.join(OUTDIR, "v10_grid.npz"),
             eff_arg=Pgrid["eff_arg"], ass1_frac=Pgrid["ass1_frac"],
             K=Pgrid["K"], alt=Pgrid["alt"], sched=Pgrid["sched"],
             closure90=mm90["closure"], escape90=mm90["L_take"],
             toxic90=mm90["toxic"], tol90=mm90["tolerable_closure"])

    # ---------- V10-2 画像随机抽样 ----------
    # 6 画像 x ASS1{缺失 f=1, 正常 f=0} x {糖单药 eff=0, 糖+精氨酸剥夺 eff=0.6}
    #        x {持续, 5给2停} x 250 次 = 12,000 次
    results["V10_2_profiles"] = {}
    stored = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=250)
        bp = profile_bp(pk)
        results["V10_2_profiles"][pk] = {}
        stored[pk] = {}
        for ass1_name, f in [("deficient", 1.0), ("normal", 0.0)]:
            results["V10_2_profiles"][pk][ass1_name] = {}
            stored[pk][ass1_name] = {}
            for reg_name, ea in [("sugar_only", 0.0), ("sugar_plus_arg", 0.6)]:
                results["V10_2_profiles"][pk][ass1_name][reg_name] = {}
                for sched in [2, 3]:
                    s, res, P = run_arm(base_P, bp, ea, f, sched)
                    s["scan"] = f"{pk}_{ass1_name}_{reg_name}_sched{sched}"
                    results["V10_2_profiles"][pk][ass1_name][reg_name][
                        SCHED_NAMES[sched]] = s
                    stored[pk][ass1_name][(reg_name, sched)] = (res, P)
                    total += s["n"]
                    print(f"[{pk} {ass1_name} {reg_name} {SCHED_NAMES[sched]}] "
                          f"closure90={s['closure_90d']:.3f} tol90={s['tolerable_closure_90d']:.3f} "
                          f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                          f"A90={s['A_arg_mean_90d']:.3f}")

    # ---------- V10-3 药效扫描：A、C 画像缺失型 ----------
    # 2 画像 x eff {0,0.3,0.6,0.9} x {持续, 5给2停} x 250 次 = 4,000 次
    results["V10_3_eff_sweep"] = {}
    for pk in ["A", "C"]:
        base_P = build_profile_random(pk, n=250, seed=20261211)
        bp = profile_bp(pk)
        results["V10_3_eff_sweep"][pk] = {}
        for ea in effs:
            results["V10_3_eff_sweep"][pk][f"eff{ea}"] = {}
            for sched in [2, 3]:
                s, res, P = run_arm(base_P, bp, ea, 1.0, sched)
                s["scan"] = f"{pk}_def_eff{ea}_sched{sched}"
                results["V10_3_eff_sweep"][pk][f"eff{ea}"][SCHED_NAMES[sched]] = s
                total += s["n"]
                print(f"[sweep {pk} def eff{ea} {SCHED_NAMES[sched]}] "
                      f"closure90={s['closure_90d']:.3f} tol90={s['tolerable_closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- V10-4 三药叠加臂：A、C 画像 ----------
    # 2 画像 x ASS1{缺失, 正常} x {三药, 三药+精氨酸剥夺} x 持续 x 250 次 = 4,000 次
    results["V10_4_triple_addon"] = {}
    for pk in ["A", "C"]:
        base_P = build_profile_random(pk, n=250, seed=20261212)
        bp = profile_bp(pk)
        results["V10_4_triple_addon"][pk] = {}
        for ass1_name, f in [("deficient", 1.0), ("normal", 0.0)]:
            results["V10_4_triple_addon"][pk][ass1_name] = {}
            for reg_name, ea in [("triple", 0.0), ("triple_plus_arg", 0.6)]:
                s, res, P = run_arm(base_P, bp, ea, f, 2,
                                    eff_auto=0.6, eff_fao=0.6)
                s["scan"] = f"{pk}_{ass1_name}_{reg_name}_cont"
                results["V10_4_triple_addon"][pk][ass1_name][reg_name] = s
                total += s["n"]
                print(f"[triple {pk} {ass1_name} {reg_name} cont] "
                      f"closure90={s['closure_90d']:.3f} tol90={s['tolerable_closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- 敏感性：A 画像缺失型 糖+精氨酸剥夺 持续给药臂 ----------
    results["V10_2_sensitivity"] = {}
    for pk in ["A", "F"]:
        res, P = stored[pk]["deficient"][("sugar_plus_arg", 2)]
        bp = profile_bp(pk)
        mm = metrics_v10(res, bp, 90)
        sens = {}
        for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu"]:
            x = P[pname].astype(float)
            rc, _ = spearmanr(x, mm["closure"].astype(float))
            re_, _ = spearmanr(x, mm["L_take"].astype(float))
            rt, _ = spearmanr(x, mm["toxic"].astype(float))
            sens[pname] = {"spearman_closure_90d": float(rc),
                           "spearman_escape_90d": float(re_),
                           "spearman_N_toxic": float(rt)}
        results["V10_2_sensitivity"][pk] = sens

    # 保存画像绘图数据
    np.savez(os.path.join(OUTDIR, "v10_profiles.npz"),
             **{f"{pk}_{an}_{rn}_{sn}_tol": np.array(
                 [results["V10_2_profiles"][pk][an][rn][sn]["tolerable_closure_90d"]])
                for pk in ["A", "B", "C", "D", "E", "F"]
                for an in ["deficient", "normal"]
                for rn in ["sugar_only", "sugar_plus_arg"]
                for sn in ["continuous", "5on2off"]})

    results["total_simulations_v10"] = int(total)
    results["model_changes"] = [
        "V10-1 arginine module: plasma A(t) -> 1-0.95*E_arg (tau_A=2d); "
        "proliferation factor g_X(A) Michaelis-Menten, normalised g(1)=1; "
        "gmin_H/L deficient 0.05/0.15, normal 0.60/0.65, N 0.85; "
        "ASS1 fraction f mixes gmin linearly; N extra toxicity beta_arg=0.05",
        "V10-2 profiles A-F x ASS1{deficient,normal} x {sugar_only, sugar+arg0.6} "
        "x {continuous, 5on2off} x 250 (same sampling box as v4)",
        "V10-3 eff sweep 0/0.3/0.6/0.9 for profiles A,C deficient",
        "V10-4 triple add-on: triple (0.6,0.6) vs triple+arg0.6, profiles A,C, "
        "ASS1 deficient/normal, continuous",
        "Horizon 120d (v4: 180d); primary endpoint 90d, same definitions as v4",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v10 =", total)
    return results


if __name__ == "__main__":
    main()
