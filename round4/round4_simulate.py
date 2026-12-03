"""
阈值糖代谢驯化疗法 — 第四轮研究（v4）：以患者为中心、三药组合、可靠性检验
================================================================================
定位：本文件是“假说 + 计算建模”研究的第四轮，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

与前三轮的关系（口径一致性，逐条注明）：
[R4-0] 基础 ODE 与 v1/v2/v3 完全一致：H 高代谢克隆 / L 低代谢逃逸克隆 /
      N 正常增殖细胞；Hill 阈值抑制 + logistic 竞争 + H→L 突变；
      R_H=0.9/d, R_L=0.45/d, R_N=0.40/d；D=0.05；KCAP=K_N=1.0。
[R4-1] 三药组合：糖药 + 自噬抑制 + FAO 抑制。效应数学形式逐字沿用 v3：
      - FAO（v3-D1 机制 1）：alt_eff = alt*(1-0.7*E2f)；L 额外死亡
        0.10*E2f，H 额外死亡 0.03*E2f（系数为假设，未实测）。
      - 自噬抑制（v3-D1 机制 3）：被抑制的细胞额外死亡 dH += 0.30*E2a*I_H，
        dL += 0.30*E2a*I_L（系数为假设，未实测）。
      - 两个第二药各有自己的暴露 E2a / E2f，均一阶趋近目标值，
        tau2 = 0.5/ln2 天（与 v2/v3 相同量级假设）。
      - 正常细胞毒性叠加：N 生长率 × (1 - beta_a*E2a - beta_f*E2f)，
        beta_a=0.15（v2/v3 的 beta_N），beta_f=0.10（新增假设：
        FAO 抑制对正常细胞的附加毒性小于自噬抑制；未实测）。
        因子下限截断在 0（不能为负）。
[R4-2] 患者画像：6 类（A~F），每类有自己的 r_scale、初始瘤负荷
      H0/L0、正常细胞储备 N0、毒性阈值 (f1, f2)、清除率 k_elim、
      给药剂量 S0。画像定义与参数依据见 round4_report.md 第 2 节。
      毒性定义与 v1/v2/v3 相同形式，但阈值按画像调整：
      toxic = (N_trough_30d < f1*N0) | (N30 < f2*Nc30)。
      新增关键指标“可耐受闭环”= 闭环 且 非毒性：闭环但毒性超标的
      方案对体弱患者不可用，必须单独报告。
[R4-3] 给药方式：沿用 v2 编码 0=7天、1=14天、2=持续、3=5给2停、
      4=7给7停。本轮主分析只用持续（2，口服每日一次，居家可行）
      与 5给2停（3，口服周末停药，居家可行）；7天/14天为静脉输注
      方案，只在对照中出现——维持治疗不能靠天天住院输注（见
      patient_protocol.md 可行性一节）。模型本身不区分口服/静脉，
      区分写在方案文档里，见报告第 6 节。
[R4-4] 减瘤后维持：减瘤事件（手术：t=0 时 H0×0.1；化疗：t=14 天时
      H×0.2、L×0.5）同时作用于治疗组与对照组——对照组是“同样减瘤、
      但不吃维持药”的同一患者，这样闭环定义（H<0.3×对照）量的是
      维持药在减瘤之上的附加价值，而不是减瘤本身的功劳。
      同时报告绝对瘤负荷 H90<0.15 的比例，供临床解读。
[R4-5] 时间跨度延长到 180 天（v1/v2/v3 为 120 天），快照日
      0/7/14/30/60/90/120/180。F 画像（年轻、长期控制）以 180 天
      闭环为主要终点；其余画像以 90 天为主、180 天为辅。
[R4-6] 患者画像随机抽样的采样框与 v2 有一处不同，必须明说：
      K ~ loguniform(0.05, 1.0)，而 v2 用 (0.05, 4.0)。理由：v3-S3
      已证 K=1.0 时外周瘤所需血浆浓度已达 5 mM 安全线，K>1 的病例
      在任何可及浓度下都不可能闭环，属于结构性无望，混入分母只会
      稀释数字而不提供信息；患者画像抽样用“可测/可及”的范围。
      跨轮可比的数字是三药网格（K 格点与 v2/v3 相同）与双药对照臂。
      n ~ U(2, 8)（v3-D2 的现实窗口 n=4~8，放宽下限到 2）。

诚实性声明（必读）：
- 模拟是理论验证，不是临床证据，更不是疗效证实。
- 全部第二药/第三药效应系数均为假设值，未实测；三药毒性叠加
  形式（线性相加）也是假设，真实药物相互作用可能大于或小于
  线性叠加——这是本轮最大的不确定性之一，见报告局限性。
- 患者画像的参数设定是“典型值 + 分布”，不是任何真实患者的
  数据；画像结论是“这类患者在模型里表现如何”，不是对个体
  患者的预测。
- 不编造实验数据；阴性结果与不适用画像必须如实报告。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261206)

# ---------------- 基础参数（与 v1/v2/v3 一致） ----------------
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
BETA_A = 0.15                  # [R4-1] 自噬抑制对 N 的附加毒性系数（假设）
BETA_F = 0.10                  # [R4-1] FAO 抑制对 N 的附加毒性系数（假设）
S0_STD = 1.0

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

# 给药方式编码：0=7天，1=14天，2=持续，3=5给2停，4=7给7停
SCHED_NAMES = {0: "7d", 1: "14d", 2: "continuous", 3: "5on2off", 4: "7on7off"}

# ---------------- 患者画像（R4-2） ----------------
# 字段：r_scale, H0, L0, N0, tox_f1, tox_f2, k_elim_factor(相对标准),
#       S0, label, basis（参数依据，简写；详见报告）
PROFILES = {
    "A": dict(label="A_老年体弱慢生长_低负荷",
              r_scale=0.25, H0=0.02, L0=0.001, N0=0.50,
              tox_f1=0.70, tox_f2=0.85, k_elim_factor=1.0, S0=1.0,
              basis="慢生长(Tpot~3d, r_scale 0.25, v2-D5); 低负荷; 老年体弱: "
                    "骨髓储备低(N0=0.50), 毒性阈值收紧"),
    "B": dict(label="B_术后微小残留病灶",
              r_scale=0.50, H0=0.005, L0=0.0005, N0=0.60,
              tox_f1=0.50, tox_f2=0.70, k_elim_factor=1.0, S0=1.0,
              basis="手术已切除 95% 以上瘤体, 残留 H0=0.005; 生长中等; "
                    "体能尚可, 标准毒性阈值"),
    "C": dict(label="C_转移性快生长_高负荷_需快速缩瘤",
              r_scale=1.00, H0=0.30, L0=0.010, N0=0.60,
              tox_f1=0.50, tox_f2=0.70, k_elim_factor=1.0, S0=1.0,
              basis="快生长(r=0.9/d), 高负荷 H0=0.30; 需 30 天内缩瘤缓解症状, "
                    "另设 H30<0.15 与 H90<0.05 终点"),
    "D": dict(label="D_肝肾功能不全_清除慢",
              r_scale=0.50, H0=0.08, L0=0.002, N0=0.50,
              tox_f1=0.65, tox_f2=0.80, k_elim_factor=0.5, S0=1.0,
              basis="肝肾清除减半(半衰期 0.5->1.0 天), 药物暴露升高; "
                    "储备低(N0=0.50), 毒性阈值收紧; 另设减量臂 S0=0.5"),
    "E": dict(label="E_合并症多_只能耐受低毒方案",
              r_scale=0.50, H0=0.08, L0=0.002, N0=0.60,
              tox_f1=0.80, tox_f2=0.90, k_elim_factor=1.0, S0=1.0,
              basis="生长/负荷与标准病例相同, 唯一区别是毒性上限极严: "
                    "正常细胞 30 天谷值低于 80% 即判毒性"),
    "F": dict(label="F_年轻体健_要求长期控制",
              r_scale=0.75, H0=0.08, L0=0.002, N0=0.60,
              tox_f1=0.50, tox_f2=0.70, k_elim_factor=1.0, S0=1.0,
              basis="体能好, 标准毒性阈值; 主要终点为 180 天长期控制, "
                    "生长偏快(r_scale 0.75)"),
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


def simulate_r4_batch(P, bp):
    """向量化 Euler 积分（180 天）。
    P: dict，值均为长度 m 的数组：K, n, u_L, u_N, alt, c_L, mu,
       eff_auto, eff_fao, sched。
    bp: 本批公共参数 dict：H0, L0, N0, k_elim, S0, r_scale(标量或数组),
        debulk_day(None 或天数), debulk_H, debulk_L, eff_scale。
    返回快照与指标。"""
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
    debulk_day = bp.get("debulk_day", None)
    debulk_H = bp.get("debulk_H", 1.0)
    debulk_L = bp.get("debulk_L", 1.0)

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
    debulk_done = False
    debulk_done_c = False

    for step in range(1, NSTEP + 1):
        t = step * DT
        # [R4-4] 减瘤事件：治疗组与对照组同时执行
        if debulk_day is not None and (not debulk_done) and t >= debulk_day:
            H = H * debulk_H; L = L * debulk_L
            debulk_done = True
        if debulk_day is not None and (not debulk_done_c) and t >= debulk_day:
            Hc = Hc * debulk_H; Lc = Lc * debulk_L
            debulk_done_c = True
        on = sched_on(t, sched)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)                       # [R4-1] FAO
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH                 # FAO + 自噬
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


def metrics_r4(res, bp, day):
    """day: 90 或 180。返回该日闭环/逃逸/毒性/可耐受闭环等。"""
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


def summarise_r4(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_r4(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    # C 画像专用终点：30 天缩瘤、90 天深度缓解
    idx30 = SNAP_DAYS.index(30)
    out["shrink30_H_lt_015"] = float((res["H"][idx30] < 0.15).mean())
    out["deep90_H_lt_005"] = float((res["H"][SNAP_DAYS.index(90)] < 0.05).mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    return out


# ---------------- 扫描构建 ----------------

def build_triple_grid():
    """R4-1 三药网格：eff_auto × eff_fao × K × alt × 给药 × r_scale。"""
    effs = [0.0, 0.3, 0.6, 0.9]
    Ks = [0.05, 0.15, 0.30]
    alts = [0.0, 0.20, 0.40]
    scheds = [2, 3]
    rscales = [1.0, 0.25]
    rows = []
    for ea in effs:
        for ef in effs:
            for K in Ks:
                for a in alts:
                    for s in scheds:
                        for rs in rscales:
                            rows.append((ea, ef, K, a, s, rs))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 2], "n": np.full(len(arr), 4.0),
         "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
         "alt": arr[:, 3], "c_L": np.full(len(arr), 1.0),
         "mu": np.full(len(arr), 1e-3),
         "eff_auto": arr[:, 0], "eff_fao": arr[:, 1],
         "sched": arr[:, 4].astype(int)}
    return P, arr


def build_profile_random(profile_key, n=500, seed=20261206):
    """R4-2 画像随机抽样。采样框见 [R4-6]。
    注意：不用 hash(profile_key) 派生种子（Python 字符串 hash 每次
    进程随机，不可复现），改用固定映射。"""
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


def profile_bp(profile_key, regimen, sched=2):
    """把画像 + 方案翻译成 P 的药效列与 bp 公共参数。
    regimen: mono / dual_auto / dual_fao / triple / triple_lowdose。"""
    prof = PROFILES[profile_key]
    bp = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
          "k_elim": K_ELIM_STD * prof["k_elim_factor"],
          "S0": prof["S0"], "r_scale": prof["r_scale"],
          "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
          "debulk_day": None}
    eff = {"mono": (0.0, 0.0), "dual_auto": (0.6, 0.0),
           "dual_fao": (0.0, 0.6), "triple": (0.6, 0.6),
           "triple_lowdose": (0.6, 0.6)}[regimen]
    if regimen == "triple_lowdose":
        bp["S0"] = 0.5
        bp["eff_scale"] = 0.7
    return eff, bp, sched


def run_profile_arm(profile_key, regimen, base_P, sched=2):
    eff, bp, _ = profile_bp(profile_key, regimen, sched)
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), eff[0])
    P["eff_fao"] = np.full(len(base_P["K"]), eff[1])
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    res = simulate_r4_batch(P, bp)
    return summarise_r4(f"{profile_key}_{regimen}_sched{sched}", res, bp), res, P


def main():
    results = {}
    total = 0

    # ---------- R4-1 三药网格 ----------
    Pg, arr = build_triple_grid()
    # 网格分两批跑（r_scale=1.0 与 0.25），bp 其余为标准值
    grid_out = {}
    for rs in (1.0, 0.25):
        msk = arr[:, 5] == rs
        Psub = {k: v[msk] for k, v in Pg.items()}
        bp = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": rs, "tox_f1": 0.50, "tox_f2": 0.70,
              "debulk_day": None}
        res = simulate_r4_batch(Psub, bp)
        s = summarise_r4(f"triple_grid_rscale{rs}", res, bp)
        grid_out[f"rscale_{rs}"] = s
        total += s["n"]
        print(f"[triple_grid r={rs}] n={s['n']} closure90={s['closure_90d']:.3f} "
              f"tolerable90={s['tolerable_closure_90d']:.3f} "
              f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")
    # 网格按 eff_auto × eff_fao 分组（r=1.0，持续给药）
    bp_std = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70,
              "debulk_day": None}
    msk = (arr[:, 5] == 1.0) & (arr[:, 4] == 2)
    Psub = {k: v[msk] for k, v in Pg.items()}
    resg = simulate_r4_batch(Psub, bp_std)
    mm90 = metrics_r4(resg, bp_std, 90)
    mm180 = metrics_r4(resg, bp_std, 180)
    grid_out["by_eff_cont_r1"] = {}
    for ea in [0.0, 0.3, 0.6, 0.9]:
        for ef in [0.0, 0.3, 0.6, 0.9]:
            m = (Psub["eff_auto"] == ea) & (Psub["eff_fao"] == ef)
            grid_out["by_eff_cont_r1"][f"auto{ea}_fao{ef}"] = {
                "n": int(m.sum()),
                "closure_90d": float(mm90["closure"][m].mean()),
                "tolerable_closure_90d": float(mm90["tolerable_closure"][m].mean()),
                "escape_90d": float(mm90["L_take"][m].mean()),
                "N_toxic_frac": float(mm90["toxic"][m].mean()),
                "closure_180d": float(mm180["closure"][m].mean()),
                "tolerable_closure_180d": float(mm180["tolerable_closure"][m].mean()),
            }
    # 网格：慢生长切片（r=0.25，持续给药）按 eff 分组
    msk25 = (arr[:, 5] == 0.25) & (arr[:, 4] == 2)
    Psub25 = {k: v[msk25] for k, v in Pg.items()}
    bp25 = dict(bp_std); bp25["r_scale"] = 0.25
    res25 = simulate_r4_batch(Psub25, bp25)
    mm90_25 = metrics_r4(res25, bp25, 90)
    grid_out["by_eff_cont_r025"] = {}
    for ea in [0.0, 0.3, 0.6, 0.9]:
        for ef in [0.0, 0.3, 0.6, 0.9]:
            m = (Psub25["eff_auto"] == ea) & (Psub25["eff_fao"] == ef)
            grid_out["by_eff_cont_r025"][f"auto{ea}_fao{ef}"] = {
                "n": int(m.sum()),
                "closure_90d": float(mm90_25["closure"][m].mean()),
                "tolerable_closure_90d": float(mm90_25["tolerable_closure"][m].mean()),
                "escape_90d": float(mm90_25["L_take"][m].mean()),
                "N_toxic_frac": float(mm90_25["toxic"][m].mean()),
            }
    results["R4_1_triple_grid"] = grid_out
    np.savez(os.path.join(OUTDIR, "round4_grid.npz"),
             grid_eff_auto=Psub["eff_auto"], grid_eff_fao=Psub["eff_fao"],
             grid_K=Psub["K"], grid_alt=Psub["alt"],
             grid_closure90=mm90["closure"], grid_escape90=mm90["L_take"],
             grid_toxic90=mm90["toxic"], grid_tol90=mm90["tolerable_closure"],
             grid_closure180=mm180["closure"], grid_tol180=mm180["tolerable_closure"],
             grid25_eff_auto=Psub25["eff_auto"], grid25_eff_fao=Psub25["eff_fao"],
             grid25_K=Psub25["K"], grid25_alt=Psub25["alt"],
             grid25_closure90=mm90_25["closure"], grid25_tol90=mm90_25["tolerable_closure"],
             grid25_escape90=mm90_25["L_take"], grid25_toxic90=mm90_25["toxic"])

    # ---------- R4-2 画像随机抽样：主分析（持续给药） ----------
    results["R4_2_profiles_continuous"] = {}
    stored_profiles = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        results["R4_2_profiles_continuous"][pk] = {}
        stored_profiles[pk] = {}
        for regimen in ["mono", "dual_auto", "dual_fao", "triple"]:
            s, res, P = run_profile_arm(pk, regimen, base_P, sched=2)
            results["R4_2_profiles_continuous"][pk][regimen] = s
            stored_profiles[pk][regimen] = (res, P)
            total += s["n"]
            print(f"[{pk} {regimen} cont] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                  f"closure180={s['closure_180d']:.3f}")
        # D、E 另设减量三药臂
        if pk in ("D", "E"):
            s, res, P = run_profile_arm(pk, "triple_lowdose", base_P, sched=2)
            results["R4_2_profiles_continuous"][pk]["triple_lowdose"] = s
            stored_profiles[pk]["triple_lowdose"] = (res, P)
            total += s["n"]
            print(f"[{pk} triple_lowdose cont] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # 5给2停对照：A 与 F 画像（居家可行性的第二种给药方式）
    results["R4_2_profiles_5on2off"] = {}
    for pk in ["A", "F"]:
        base_P = build_profile_random(pk, n=500)
        results["R4_2_profiles_5on2off"][pk] = {}
        for regimen in ["mono", "dual_auto", "dual_fao", "triple"]:
            s, res, P = run_profile_arm(pk, regimen, base_P, sched=3)
            results["R4_2_profiles_5on2off"][pk][regimen] = s
            total += s["n"]
            print(f"[{pk} {regimen} 5on2off] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # 画像内敏感性（Spearman）：以 F 画像三药臂为例 + A 画像三药臂
    results["R4_2_sensitivity"] = {}
    for pk in ["A", "F"]:
        res, P = stored_profiles[pk]["triple"]
        mm = metrics_r4(res, dict(PROFILES[pk], tox_f1=PROFILES[pk]["tox_f1"],
                                  tox_f2=PROFILES[pk]["tox_f2"]), 90)
        y_c = mm["closure"].astype(float)
        y_e = mm["L_take"].astype(float)
        y_t = mm["toxic"].astype(float)
        sens = {}
        for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu"]:
            x = P[pname].astype(float)
            rc, _ = spearmanr(x, y_c)
            re_, _ = spearmanr(x, y_e)
            rt, _ = spearmanr(x, y_t)
            sens[pname] = {"spearman_closure_90d": float(rc),
                           "spearman_escape_90d": float(re_),
                           "spearman_N_toxic": float(rt)}
        results["R4_2_sensitivity"][pk] = sens

    # 保存画像数据（绘图用）：F 与 A 三药臂、全部画像三药臂 90 天指标
    prof_rows = []
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for regimen in ["mono", "dual_auto", "dual_fao", "triple"]:
            res, P = stored_profiles[pk][regimen]
            eff, bp, _ = profile_bp(pk, regimen, 2)
            mm = metrics_r4(res, bp, 90)
            prof_rows.append((pk, regimen, mm["closure"], mm["L_take"],
                              mm["toxic"], mm["tolerable_closure"], mm["H"]))
    np.savez(os.path.join(OUTDIR, "round4_profiles.npz"),
             F_triple_K=stored_profiles["F"]["triple"][1]["K"],
             F_triple_alt=stored_profiles["F"]["triple"][1]["alt"],
             F_triple_closure=metrics_r4(
                 stored_profiles["F"]["triple"][0],
                 dict(PROFILES["F"], tox_f1=0.50, tox_f2=0.70), 90)["closure"],
             A_triple_K=stored_profiles["A"]["triple"][1]["K"],
             A_triple_alt=stored_profiles["A"]["triple"][1]["alt"],
             A_triple_closure=metrics_r4(
                 stored_profiles["A"]["triple"][0],
                 dict(PROFILES["A"], tox_f1=0.70, tox_f2=0.85), 90)["closure"])

    # ---------- R4-3 减瘤后维持（C 画像参数） ----------
    results["R4_3_debulking"] = {}
    base_C = build_profile_random("C", n=500)
    profC = PROFILES["C"]
    bpC = {"H0": profC["H0"], "L0": profC["L0"], "N0": profC["N0"],
           "k_elim": K_ELIM_STD, "S0": 1.0, "r_scale": profC["r_scale"],
           "tox_f1": 0.50, "tox_f2": 0.70, "debulk_day": None}
    arms = [
        ("C_full_mono", (0.0, 0.0), dict(bpC)),
        ("C_full_triple", (0.6, 0.6), dict(bpC)),
        ("C_surgery_triple", (0.6, 0.6),
         dict(bpC, H0=profC["H0"] * 0.1, L0=profC["L0"] * 0.1)),
        ("C_surgery_mono", (0.0, 0.0),
         dict(bpC, H0=profC["H0"] * 0.1, L0=profC["L0"] * 0.1)),
        ("C_chemo_triple", (0.6, 0.6),
         dict(bpC, debulk_day=14.0, debulk_H=0.2, debulk_L=0.5)),
        ("C_chemo_nodrug", (0.0, 0.0),
         dict(bpC, debulk_day=14.0, debulk_H=0.2, debulk_L=0.5)),
    ]
    for name, eff, bp_arm in arms:
        P = dict(base_C)
        P["eff_auto"] = np.full(len(base_C["K"]), eff[0])
        P["eff_fao"] = np.full(len(base_C["K"]), eff[1])
        P["sched"] = np.full(len(base_C["K"]), 2, dtype=int)
        res = simulate_r4_batch(P, bp_arm)
        s = summarise_r4(name, res, bp_arm)
        results["R4_3_debulking"][name] = s
        total += s["n"]
        print(f"[{name}] closure90={s['closure_90d']:.3f} tol90={s['tolerable_closure_90d']:.3f} "
              f"shrink30={s['shrink30_H_lt_015']:.3f} deep90={s['deep90_H_lt_005']:.3f} "
              f"H90mean={s['H_mean_90d']:.3f}")

    # ---------- R4-4 鲁棒性：单因素扰动 + 最坏角落 ----------
    results["R4_4_robustness"] = {}
    for pk in ["A", "F"]:
        prof = PROFILES[pk]
        base_P = build_profile_random(pk, n=200)
        bp0 = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
               "k_elim": K_ELIM_STD * prof["k_elim_factor"],
               "S0": prof["S0"], "r_scale": prof["r_scale"],
               "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
               "debulk_day": None}
        def run_arm(Pmod, bpmod):
            P = dict(Pmod)
            P["eff_auto"] = np.full(len(Pmod["K"]), 0.6)
            P["eff_fao"] = np.full(len(Pmod["K"]), 0.6)
            P["sched"] = np.full(len(Pmod["K"]), 2, dtype=int)
            res = simulate_r4_batch(P, bpmod)
            return summarise_r4("robust", res, bpmod)
        base_s = run_arm(base_P, bp0)
        results["R4_4_robustness"][pk] = {"baseline_triple": base_s}
        total += base_s["n"]
        print(f"[robust {pk} baseline] closure90={base_s['closure_90d']:.3f} "
              f"tol90={base_s['tolerable_closure_90d']:.3f}")
        perturbs = {
            "K_x0.7": (dict(base_P, K=base_P["K"] * 0.7), dict(bp0)),
            "K_x1.5": (dict(base_P, K=base_P["K"] * 1.5), dict(bp0)),
            "alt_minus0.1": (dict(base_P, alt=np.maximum(base_P["alt"] - 0.1, 0.0)), dict(bp0)),
            "alt_plus0.1": (dict(base_P, alt=np.minimum(base_P["alt"] + 0.1, 0.9)), dict(bp0)),
            "eff_x0.8": (dict(base_P), dict(bp0, eff_scale=0.8)),
            "r_x0.75": (dict(base_P), dict(bp0, r_scale=prof["r_scale"] * 0.75)),
            "r_x1.25": (dict(base_P), dict(bp0, r_scale=prof["r_scale"] * 1.25)),
            "uN_plus0.1": (dict(base_P, u_N=np.minimum(base_P["u_N"] + 0.1, 0.9)), dict(bp0)),
            "kelim_x0.7": (dict(base_P), dict(bp0, k_elim=bp0["k_elim"] * 0.7)),
            "kelim_x1.5": (dict(base_P), dict(bp0, k_elim=bp0["k_elim"] * 1.5)),
        }
        for pname, (Pmod, bpmod) in perturbs.items():
            s = run_arm(Pmod, bpmod)
            results["R4_4_robustness"][pk][pname] = s
            total += s["n"]
            print(f"[robust {pk} {pname}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"delta_vs_base={s['closure_90d'] - base_s['closure_90d']:+.3f}")
        # 最坏角落：全部不利因素同时出现
        Pworst = dict(base_P, K=base_P["K"] * 1.5,
                      alt=np.minimum(base_P["alt"] + 0.1, 0.9),
                      u_N=np.minimum(base_P["u_N"] + 0.1, 0.9))
        bpworst = dict(bp0, eff_scale=0.8, r_scale=prof["r_scale"] * 1.25,
                       k_elim=bp0["k_elim"] * 0.7)
        sw = run_arm(Pworst, bpworst)
        results["R4_4_robustness"][pk]["worst_corner_all_adverse"] = sw
        total += sw["n"]
        print(f"[robust {pk} worst_corner] closure90={sw['closure_90d']:.3f} "
              f"tol90={sw['tolerable_closure_90d']:.3f}")

    results["total_simulations_round4"] = int(total)
    results["model_changes"] = [
        "R4-1 triple: autophagy (0.30*E2a*I) + FAO (alt*0.7, extra deaths) "
        "with separate exposures E2a/E2f; N toxicity additive beta_a=0.15, beta_f=0.10",
        "R4-2 six patient profiles A-F with own r_scale/H0/L0/N0/tox thresholds/clearance",
        "R4-3 debulking events (surgery H0x0.1; chemo day14 Hx0.2 Lx0.5) applied to "
        "treatment AND control arms",
        "R4-4 horizon extended to 180d; tolerable_closure metric added",
        "R4-6 profile random sampling K~logU(0.05,1.0), n~U(2,8) (differs from v2; stated)",
    ]
    with open(os.path.join(OUTDIR, "round4_results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE round4_results.json; TOTAL round4 =", total)
    return results


if __name__ == "__main__":
    main()
