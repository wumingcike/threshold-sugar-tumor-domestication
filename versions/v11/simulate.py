"""
v11: 糖药(三药骨架) + 抗血管生成(VEGF抑制) —— 双刃剑建模
================================================================
定位:本文件是"假说 + 计算建模"研究的第 11 版本,不是疗效证实。
所有结论只在模型假设下成立,不能外推为人体疗效。

背景与张力:
- v3 空间模型已证实灌注越差闭环越糟(核心成半个庇护所,闭环 0.9%
  对匹配 ODE 对照 4.2%;g=0.1/0.2 时闭环 0%)。
- 抗血管生成一面"饿瘤子"(血供减少→营养供给下降→H/L 生长变慢),
  一面又降低肿瘤灌注→糖药更难到达核心→庇护所扩大。本版本检验
  净效应是正是负,以及是否存在"血管正常化窗口"。

基础模型:逐字沿用 v4 三药(round4_simulate.py):H/L/N 三群 ODE,
Hill 阈值抑制 + logistic 竞争 + H->L 突变;R_H=0.9/d,R_L=0.45/d,
R_N=0.40/d;三药骨架 eff_auto=eff_fao=0.6(自噬 0.30*E2a*I 附加死亡;
FAO:alt*(1-0.7*E2f),L 附加死亡 0.10*E2f,H 附加死亡 0.03*E2f);
画像 A-F 定义、毒性判据与终点定义与 v4 完全相同;采样框
K~logU(0.05,1.0),n~U(2,8)。a=0 臂即 v4 三药内对照(同批随机
抽样、同一批种子),跨臂比较为配对比较。

血管模块(新增,V11-1~V11-5;全部系数均为假设,未见公开数据):
[V11-1] 抗血管生成暴露 E_v:一阶趋近目标值(给药日趋近 a,停药日
  趋近 0),时间常数 tau2=0.5/ln2 天(与第二药相同量级假设)。a 为
  抗血管生成药效(0/0.15/0.3/0.45/0.6/0.9)。
[V11-2] 灌注系数 g(代价面——递送):g = 1 - 0.55*E_v + norm_gain,
  截断到 [0.20, 1.20]。肿瘤有效血浆浓度 S_tumor = S_cur * g,
  正常组织浓度不变(S_cur)。系数 0.55 为假设:强效(a=0.9,无窗口)
  时 g≈0.50,即到达肿瘤的糖药浓度减半。量级依据:抗血管生成后
  肿瘤灌注下降是文献定性共识(贝伐珠单抗可降低肿瘤血流与血管
  密度),但"下降 50%"这一具体数值未见针对本假说分子的公开数据,
  按假设处理;敏感性上 g 系数 0.55 与生长系数 0.45 的相对大小
  决定净效应方向,见报告第 4.4 节的系数扫描说明。
[V11-3] 营养供给(收益面——饿瘤子):r_H、r_L 同乘 (1 - 0.45*E_v)。
  系数 0.45 为假设:强效时肿瘤生长速率降 40.5%。依据:血管生成
  抑制减少营养供给、减慢生长是定性共识,定量系数未见公开数据,
  按假设处理。N(正常组织,不在肿瘤微环境内)生长速率不受影响。
[V11-4] 缺氧上调阈值(代价面——缺氧):hyp = max(0, 1-g);肿瘤侧
  有效阈值 K_eff = K*(1 + 0.80*hyp),用于 H 与 L 的 Hill 抑制,
  N 仍用原 K(正常组织不缺氧)。系数 0.80 为假设:强效无窗口时
  hyp≈0.50,K_eff≈1.40*K。依据:HIF-1α 上调糖酵解是文献定性共识,
  但"阈值上调 40%"无公开数据,按假设处理;方向假设为"缺氧使刹车
  更难踩下"(糖酵解通量上调,需更高胞内累积才刹车),反向假设
  (缺氧上调 GLUT 摄取、反而帮药)未建模,见报告局限性。
[V11-5] 血管正常化窗口(假设待检验):norm_gain =
  0.30*exp(-((E_v-0.30)/0.15)^2)(窗口开启时);峰值在 E_v=0.30 处
  +0.30,宽度 sigma=0.15。含义:低剂量抗血管生成短暂改善灌注,
  g 可超过 1(峰值时 a=0.3: g=1-0.165+0.30=1.135)。峰值 +0.30、
  中心 0.30、宽度 0.15 全部为假设,未见公开数据。窗口是否"存在"
  的检验方法:比较 a=0.3 臂在窗口开启 vs 关闭下的表现——若优势
  只在开启时出现,则窗口是假设输入的产物,不是模型涌现的结论;
  另用 a=0.15/0.45 细扫窗口形状。
[V11-6] 抗血管生成对 N 的附加毒性: N 生长率因子再减 0.05*E_v
  (VEGF 抑制的高血压/蛋白尿类全身毒性的粗糙占位,系数为假设,
  故意取小值 0.05 以免夸大代价)。第二/第三药的递送假设不受 g
  影响(小分子假设;若计入则代价更大,本假设偏向抗血管生成一方,
  见报告第 4.5 节)。
[V11-7] 消融臂(三种效应分开建模):开关 use_growth/use_delivery/
  use_hypoxia 可单独关闭任一效应,定量归因净效应的来源。

诚实性声明:
- 全部血管模块系数均为假设值,未实测;净效应的正负对"递送系数
  0.55 vs 生长系数 0.45"的相对大小敏感,报告给出翻转边界。
- 单隔室 g 是全肿瘤平均灌注,未建模核心/边缘空间结构;v3 已证
  核心庇护所使闭环更差,故本版本的 g 模型对闭环率的估计偏乐观。
- 不编造实验数据;阴性结果与不适用画像必须如实报告。

作者:肿瘤代谢建模研究员;日期:2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数(与 v4 一致) ----------------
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
BETA_V = 0.05            # [V11-6] 抗血管生成对 N 的附加毒性系数(假设,小值)
S0_STD = 1.0

# ---------------- 血管模块系数(全部为假设,见文件头) ----------------
G_DELIV = 0.55           # [V11-2] 灌注下降系数: g = 1 - 0.55*E_v + norm
G_GROWTH = 0.45          # [V11-3] 生长减慢系数: r *= (1 - 0.45*E_v)
G_HYPOX = 0.80           # [V11-4] 缺氧上调阈值系数: K_eff = K*(1+0.80*hyp)
NORM_PEAK = 0.30         # [V11-5] 正常化窗口峰值增益
NORM_CENTER = 0.30       # [V11-5] 窗口中心 E_v
NORM_SIGMA = 0.15        # [V11-5] 窗口宽度
G_MIN, G_MAX = 0.20, 1.20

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


def simulate_v11_batch(P, bp, vasc):
    """向量化 Euler 积分(180 天)。
    P: dict,值均为长度 m 的数组:K, n, u_L, u_N, alt, c_L, mu,
       eff_auto, eff_fao, sched, a_vegf(抗血管生成药效)。
    bp: 公共参数 dict:H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2。
    vasc: dict: use_growth/use_delivery/use_hypoxia/window_on 布尔开关,
       及可选系数覆盖 g_deliv/g_growth/g_hypox/norm_peak。
    返回快照与指标。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]
    sched = P["sched"].astype(int)
    a_v = P["a_vegf"]
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH0 = R_H * rs; rL0 = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    g_deliv = vasc.get("g_deliv", G_DELIV)
    g_growth = vasc.get("g_growth", G_GROWTH)
    g_hypox = vasc.get("g_hypox", G_HYPOX)
    norm_peak = vasc.get("norm_peak", NORM_PEAK) if vasc.get("window_on", True) else 0.0
    use_g = vasc.get("use_growth", True)
    use_d = vasc.get("use_delivery", True)
    use_h = vasc.get("use_hypoxia", True)

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m); Ev = np.zeros(m)
    S_cur = np.full(m, S0)
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    nsnap = len(SNAP_DAYS)
    snap_H = np.zeros((nsnap, m)); snap_L = np.zeros((nsnap, m))
    snap_N = np.zeros((nsnap, m)); snap_Hc = np.zeros((nsnap, m))
    snap_Lc = np.zeros((nsnap, m)); snap_Nc = np.zeros((nsnap, m))
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    snap_g = np.zeros((nsnap, m)); snap_g[0] = 1.0
    N_trough = N.copy()
    ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
        E2a = E2a + (DT / TAU2) * (np.where(on, eff_a, 0.0) - E2a)
        E2f = E2f + (DT / TAU2) * (np.where(on, eff_f, 0.0) - E2f)
        Ev = Ev + (DT / TAU2) * (np.where(on, a_v, 0.0) - Ev)
        # ---- 血管模块 [V11-2]~[V11-5] ----
        norm_gain = norm_peak * np.exp(-((Ev - NORM_CENTER) / NORM_SIGMA) ** 2)
        g = 1.0 - (g_deliv * Ev if use_d else 0.0) + norm_gain
        g = np.clip(g, G_MIN, G_MAX)
        hyp = np.maximum(0.0, 1.0 - g)
        K_eff = K * (1.0 + (g_hypox * hyp if use_h else 0.0))
        growth_fac = (1.0 - g_growth * Ev) if use_g else np.ones(m)
        rH = rH0 * growth_fac
        rL = rL0 * growth_fac
        S_tum = S_cur * g
        # ---- 胞内浓度:肿瘤用 S_tum,正常组织用 S_cur ----
        CH += DT * (1.0 * S_tum - K_C * CH)
        CL += DT * (uL * S_tum - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K_eff, n); IL = hill(CL, K_eff, n); IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - 0.7 * E2f)
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        tox_factor = np.maximum(1.0 - BETA_A * E2a - BETA_F * E2f - BETA_V * Ev, 0.0)
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - (D_H + dH_extra) * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - (D_L + dL_extra) * L + mu * H
        dN = rN * tox_factor * (1 - IN) * N * (1 - N / K_N) - D_N * N
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        dHc = rH0 * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = rL0 * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
        dNc = rN * Nc * (1 - Nc / K_N) - D_N * Nc
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            snap_g[ptr] = g
            ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "N_trough": N_trough, "g": snap_g}


def metrics_v11(res, bp, day):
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


def summarise_v11(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v11(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    idx90 = SNAP_DAYS.index(90)
    out["g_mean_90d"] = float(res["g"][idx90].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    return out


def build_profile_random(profile_key, n=150, seed=20261206):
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


def run_arm(base_P, bp, a_vegf, sched, vasc):
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    P["a_vegf"] = np.full(len(base_P["K"]), a_vegf)
    res = simulate_v11_batch(P, bp, vasc)
    return summarise_v11(f"a{a_vegf}_sched{sched}", res, bp), res, P


FULL = {"use_growth": True, "use_delivery": True, "use_hypoxia": True, "window_on": True}


def main():
    results = {}
    total = 0

    # ---------- G1 网格:消融分解(固定参数,持续与 5给2停) ----------
    # a in {0.3,0.6,0.9} x K{0.05,0.15,0.30} x alt{0,0.1,0.2} x sched{2,3} = 54/变体
    results["G1_ablation_grid"] = {}
    variants = {
        "full_window_on": FULL,
        "full_window_off": dict(FULL, window_on=False),
        "growth_only": {"use_growth": True, "use_delivery": False, "use_hypoxia": False, "window_on": False},
        "delivery_only": {"use_growth": False, "use_delivery": True, "use_hypoxia": False, "window_on": False},
        "hypoxia_only": {"use_growth": False, "use_delivery": False, "use_hypoxia": True, "window_on": False},
        "growth_plus_delivery": {"use_growth": True, "use_delivery": True, "use_hypoxia": False, "window_on": False},
    }
    bp_std = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70}
    for vname, vasc in variants.items():
        results["G1_ablation_grid"][vname] = {}
        for a_v in (0.3, 0.6, 0.9):
            for sched in (2, 3):
                rows = []
                for K in (0.05, 0.15, 0.30):
                    for alt in (0.0, 0.1, 0.2):
                        rows.append((K, alt))
                arr = np.array(rows, dtype=float)
                P = {"K": arr[:, 0], "n": np.full(len(arr), 4.0),
                     "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
                     "alt": arr[:, 1], "c_L": np.full(len(arr), 1.0),
                     "mu": np.full(len(arr), 1e-3),
                     "eff_auto": np.full(len(arr), 0.6),
                     "eff_fao": np.full(len(arr), 0.6),
                     "sched": np.full(len(arr), sched, dtype=int),
                     "a_vegf": np.full(len(arr), a_v)}
                res = simulate_v11_batch(P, bp_std, vasc)
                s = summarise_v11(f"{vname}_a{a_v}_s{sched}", res, bp_std)
                key = f"a{a_v}_sched{sched}"
                results["G1_ablation_grid"][vname][key] = s
                total += s["n"]
        # a=0 对照(同网格,无血管效应;变体间应相同,取 full_window_on 的值复核)
        rows = [(K, alt) for K in (0.05, 0.15, 0.30) for alt in (0.0, 0.1, 0.2)]
        arr = np.array(rows, dtype=float)
        for sched in (2, 3):
            P = {"K": arr[:, 0], "n": np.full(len(arr), 4.0),
                 "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
                 "alt": arr[:, 1], "c_L": np.full(len(arr), 1.0),
                 "mu": np.full(len(arr), 1e-3),
                 "eff_auto": np.full(len(arr), 0.6),
                 "eff_fao": np.full(len(arr), 0.6),
                 "sched": np.full(len(arr), sched, dtype=int),
                 "a_vegf": np.zeros(len(arr))}
            res = simulate_v11_batch(P, bp_std, FULL)
            s = summarise_v11(f"a0_s{sched}", res, bp_std)
            results["G1_ablation_grid"][vname][f"a0.0_sched{sched}"] = s
            total += s["n"]
        print(f"[G1 {vname}] done; e.g. a0.6 cont tol90="
              f"{results['G1_ablation_grid'][vname]['a0.6_sched2']['tolerable_closure_90d']:.3f}")

    # ---------- G1b 窗口细扫网格: a in {0,0.15,0.3,0.45,0.6,0.9} ----------
    results["G1b_window_fine_grid"] = {}
    for window_on in (True, False):
        for sched in (2, 3):
            for a_v in (0.0, 0.15, 0.3, 0.45, 0.6, 0.9):
                rows = [(K, alt) for K in (0.05, 0.15, 0.30) for alt in (0.0, 0.1, 0.2)]
                arr = np.array(rows, dtype=float)
                P = {"K": arr[:, 0], "n": np.full(len(arr), 4.0),
                     "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
                     "alt": arr[:, 1], "c_L": np.full(len(arr), 1.0),
                     "mu": np.full(len(arr), 1e-3),
                     "eff_auto": np.full(len(arr), 0.6),
                     "eff_fao": np.full(len(arr), 0.6),
                     "sched": np.full(len(arr), sched, dtype=int),
                     "a_vegf": np.full(len(arr), a_v)}
                vasc = dict(FULL, window_on=window_on)
                res = simulate_v11_batch(P, bp_std, vasc)
                s = summarise_v11(f"win{window_on}_a{a_v}_s{sched}", res, bp_std)
                results["G1b_window_fine_grid"][f"window_{'on' if window_on else 'off'}_a{a_v}_sched{sched}"] = s
                total += s["n"]
    print("[G1b] window fine grid done")

    # ---------- G2 画像随机抽样:主臂 ----------
    # 6 画像 x a{0,0.3,0.6,0.9} x sched{cont,5on2off} x n=150
    results["G2_profiles"] = {}
    stored = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=150)
        bp = profile_bp(pk)
        results["G2_profiles"][pk] = {}
        stored[pk] = {}
        for a_v in (0.0, 0.3, 0.6, 0.9):
            for sched in (2, 3):
                s, res, P = run_arm(base_P, bp, a_v, sched, FULL)
                key = f"a{a_v}_sched{sched}"
                results["G2_profiles"][pk][key] = s
                stored[pk][key] = (res, P, bp)
                total += s["n"]
        print(f"[G2 {pk}] a0 cont tol90={results['G2_profiles'][pk]['a0.0_sched2']['tolerable_closure_90d']:.3f} "
              f"a0.3 cont tol90={results['G2_profiles'][pk]['a0.3_sched2']['tolerable_closure_90d']:.3f} "
              f"a0.6 cont tol90={results['G2_profiles'][pk]['a0.6_sched2']['tolerable_closure_90d']:.3f} "
              f"a0.9 cont tol90={results['G2_profiles'][pk]['a0.9_sched2']['tolerable_closure_90d']:.3f}")

    # ---------- G3 窗口细扫画像臂: a in {0.15,0.45},窗口开/关 ----------
    # 6 画像 x a{0.15,0.45} x sched{2,3} x n=100,窗口开与关各一套
    results["G3_window_profiles"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=100, seed=20261206)
        bp = profile_bp(pk)
        results["G3_window_profiles"][pk] = {}
        for window_on in (True, False):
            for a_v in (0.15, 0.45):
                for sched in (2, 3):
                    vasc = dict(FULL, window_on=window_on)
                    s, res, P = run_arm(base_P, bp, a_v, sched, vasc)
                    key = f"window_{'on' if window_on else 'off'}_a{a_v}_sched{sched}"
                    results["G3_window_profiles"][pk][key] = s
                    total += s["n"]
        print(f"[G3 {pk}] win-on a0.15 5on2off tol90="
              f"{results['G3_window_profiles'][pk]['window_on_a0.15_sched3']['tolerable_closure_90d']:.3f} "
              f"win-off a0.15 5on2off tol90="
              f"{results['G3_window_profiles'][pk]['window_off_a0.15_sched3']['tolerable_closure_90d']:.3f}")

    # ---------- G4 窗口关对照:a=0.3 窗口关闭(画像,n=100) ----------
    results["G4_window_off_a03"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=100, seed=20261206)
        bp = profile_bp(pk)
        results["G4_window_off_a03"][pk] = {}
        for sched in (2, 3):
            s, res, P = run_arm(base_P, bp, 0.3, sched, dict(FULL, window_on=False))
            results["G4_window_off_a03"][pk][f"a0.3_sched{sched}"] = s
            total += s["n"]
    print("[G4] window-off a=0.3 done")

    # ---------- 敏感性: A/C 画像 a=0.3 持续臂 Spearman ----------
    results["sensitivity"] = {}
    for pk in ["A", "C"]:
        res, P, bp = stored[pk]["a0.3_sched2"]
        mm = metrics_v11(res, bp, 90)
        sens = {}
        for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu"]:
            x = P[pname].astype(float)
            rc, _ = spearmanr(x, mm["closure"].astype(float))
            rt, _ = spearmanr(x, mm["toxic"].astype(float))
            rte, _ = spearmanr(x, mm["tolerable_closure"].astype(float))
            sens[pname] = {"spearman_closure_90d": float(rc),
                           "spearman_N_toxic": float(rt),
                           "spearman_tolerable_closure_90d": float(rte)}
        results["sensitivity"][pk] = sens

    results["total_simulations_v11"] = int(total)
    results["vascular_params"] = {
        "g_deliv": G_DELIV, "g_growth": G_GROWTH, "g_hypox": G_HYPOX,
        "norm_peak": NORM_PEAK, "norm_center": NORM_CENTER, "norm_sigma": NORM_SIGMA,
        "beta_v": BETA_V, "g_clip": [G_MIN, G_MAX],
        "source_note": "全部血管模块系数均为假设,未见针对本假说分子的公开数据;"
                       "定性方向(灌注下降/营养减少/HIF 上调糖酵解/血管正常化)"
                       "有文献定性共识,定量系数按假设处理。",
    }
    results["model_changes"] = [
        "V11-1 Ev exposure first-order toward a (tau2 same as v2/v3)",
        "V11-2 perfusion g = 1 - 0.55*Ev + norm_gain, clipped [0.20,1.20]; "
        "S_tumor = S*g, normal tissue unchanged",
        "V11-3 nutrient starvation: r_H,r_L *= (1 - 0.45*Ev)",
        "V11-4 hypoxia: hyp=max(0,1-g); K_eff = K*(1+0.80*hyp) for H/L only",
        "V11-5 normalization window: norm_gain = 0.30*exp(-((Ev-0.30)/0.15)^2)",
        "V11-6 N toxicity adds -0.05*Ev; triple backbone eff_auto=eff_fao=0.6 (v4)",
        "V11-7 ablation switches use_growth/use_delivery/use_hypoxia/window_on",
    ]
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    # 保存绘图用数组:各画像 a 扫描的可耐受闭环(持续与 5给2停)
    np.savez(os.path.join(OUTDIR, "v11_data.npz"),
             **{f"{pk}_a{a}_s{s}_tol90": np.array(
                 [results["G2_profiles"][pk][f"a{a}_sched{s}"]["tolerable_closure_90d"]])
                for pk in ["A", "B", "C", "D", "E", "F"]
                for a in (0.0, 0.3, 0.6, 0.9) for s in (2, 3)})
    print("WROTE results.json; TOTAL v11 =", total)
    return results


if __name__ == "__main__":
    main()
