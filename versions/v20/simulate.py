"""
阈值糖代谢驯化疗法 — v20：ASCT2 转运抑制（谷氨酰胺进口）+ 阈值糖药
================================================================================
定位：本文件是“假说 + 计算建模”研究的 v20，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

背景与继承：
[V20-0] 基础 ODE、终点、六类患者画像 A-F、画像随机抽样采样框与种子
      与 v4/v08 逐字相同（K ~ loguniform(0.05,1.0)，n ~ U(2,8)；
      种子 20261206 + 画像偏移量），三药部分逐字沿用 v4：
      自噬抑制给被糖药抑制的细胞加死亡 0.30*E2a*I；FAO 给 L/H 加
      死亡 0.10/0.03*E2f；暴露一阶趋近 tau2 = 0.5/ln2 天。
      本版本的三药-v4 臂应复现 v4 数字（A 100%/25.4% 等），作为核查。
[V20-1] 核心改动：alt 拆成两路，按权重相加（不是 v08 的乘法）。
      alt = alt_gln + alt_fao，其中 alt_gln = alt*w_gln（谷氨酰胺路），
      alt_fao = alt*w_fao（脂肪酸路），w_gln + w_fao = 1，主模型 w=0.5/0.5。
      alt_eff(split) = alt * [ w_gln*(1 - E_t_eff) + w_fao*(1 - 0.7*E2f) ]
      E_t_eff = E_t*(1 - comp)，E_t 为 ASCT2 抑制暴露（一阶趋近目标 eff_t），
      comp 为其他转运体（SNAT1/SNAT2/LAT1）代偿上调系数（0 或 0.5）。
      “摄取受限”形式：ASCT2 抑制降低谷氨酰胺路的摄取上限——谷氨酰胺
      路的贡献正比于未被堵住的摄取份额 (1 - E_t_eff)，而不是降低胞内
      谷氨酰胺的代谢速率（那是 v08 GLS 酶抑制的形式）。
      关键后果（必须明说）：拆分后 FAO 只堵它自己那一半 alt，三药
      （split）基线因此弱于 v4 三药（v4 的 FAO 作用于整条 alt，等于
      默认 FAO 能堵谷氨酰胺路——拆分纠正了这一高估）。所以转运抑制
      的增益必须先对“内部分拆三药”比较，再对 v4 外部基准比较；
      两个比较都报告，不只报好看的那个。
[V20-2] 直接对照臂：酶抑制（v08 逐字复现）。
      alt_eff(enzyme) = alt*(1 - 0.7*E2f)*(1 - 1.0*E2g)，E2g 趋近 eff_g，
      GLS 无附加死亡，beta_g = 0.15。同一批画像抽样、同一给药方式、
      同一 eff（0.6）下，转运臂与酶臂逐例配对比较。
[V20-3] 正常细胞毒性：ASCT2 抑制对 N 的附加毒性系数 beta_t。
      主臂 beta_t = 0.05（低毒性假设：正常细胞谷氨酰胺摄取多经其他
      转运体）。另设同毒性对照臂 beta_t = 0.15（与 GLS 的 beta_g 相同），
      用来分离“机制是否更有效”与“毒性假设是否更宽容”——如果转运
      只在 beta_t=0.05 时赢、在 beta_t=0.15 时不赢，赢的是毒性假设，
      不是转运机制。N 生长率 × max(1 - (0.15*E2a + 0.10*E2f
      + beta_t*E_t [+ beta_g*E2g]), 0)，线性叠加（v4 形式，假设）。
[V20-4] 代偿臂：comp = 0.5，即其他转运体上调把 ASCT2 抑制的有效
      药效砍掉一半（E_t_eff = 0.5*E_t）。文献依据见报告第 1.4 节：
      ASCT2 敲除后 SNAT1/SNAT2 经 GCN2 上调可完全代偿（143B 细胞），
      comp=0.5 是保守取值，不是上限。
[V20-5] 给药方式：持续（2）与 5 给 2 停（3）；时间跨度 180 天，dt=0.2 天。

文献依据（检索 2026-12-03；仅作量级/方向参考，不能换算为模型 eff）：
- ASCT2 (SLC1A5) 在多种肿瘤高表达、与不良预后相关（Br J Cancer 2020,
  122:82-93, HNSCC；V-9302 为竞争性 ASCT2 抑制剂，细胞系 EC50 约 9-25 uM）。
- 但 ASCT2 在正常组织并非“低表达”：肺、骨骼肌、大肠、肾、睾丸、T 细胞、
  脑、脂肪组织均有蛋白表达（Solvo Biotechnology 转运体条目综述）。
  本任务书“正常组织低表达”的说法被文献削弱——beta_t=0.05 的选择性
  假设因此是未经证实的乐观假设，报告中必须降级表述，见报告第 5 节。
- 代偿有实测先例：ASCT2 基因敲除后，143B 骨肉瘤细胞经 GCN2 依赖途径
  上调 SNAT1/SNAT2，标准培养基下净谷氨酰胺摄取与生长不受影响，
  异种移植 25 天平均瘤体与野生型无差异（J Biol Chem 2019,
  DOI 10.1074/jbc.RA118.006378, PMID 30635397）；HCC1806 细胞则无此
  代偿。代偿是细胞系依赖的，不是普遍为零也不是普遍完全。
- V-9302 除 ASCT2 外还抑制 SNAT2/LAT1（供应商综述，二手来源），
  真实抑制剂的选择性本身就不干净；本模型把 ASCT2 抑制当作干净的
  单靶点处理，是乐观简化。
- 两路权重 w_gln/w_fao、beta_t、comp 的数值：未见公开数据，按假设处理。

诚实性声明：模拟是理论验证，不是临床证据。不编造实验数据；
阴性结果如实报告；不许为好看挑参数角落。
作者：肿瘤代谢建模研究员（v20）；日期：2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261220)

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
BETA_G = 0.15   # [V20-2] GLS 酶抑制对 N 的附加毒性系数（v08 沿用值，假设）
BETA_T_MAIN = 0.05   # [V20-3] ASCT2 转运抑制主臂：低毒性假设（未实测）
BETA_T_SAME = 0.15   # [V20-3] 同毒性对照：与 beta_g 相同，分离机制与毒性假设
S0_STD = 1.0
W_GLN_MAIN = 0.5     # [V20-1] 主模型两路权重 50/50（假设）

T_END = 180.0
DT = 0.2
NSTEP = int(T_END / DT)
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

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

V4_TRIPLE_TOL90_CONT = {"A": 0.254, "B": 0.244, "C": 0.122,
                        "D": 0.136, "E": 0.122, "F": 0.150}
V4_TRIPLE_CLOSURE90_CONT = {"A": 1.000, "B": 0.772, "C": 0.612,
                            "D": 0.716, "E": 0.764, "F": 0.680}
V4_TRIPLE_TOL90_5ON2 = {"A": 0.316, "F": 0.174}  # 仅 A/F 在 v4 报告了 5给2停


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


def simulate_v20_batch(P, bp):
    """向量化 Euler 积分（180 天）。
    P: K, n, u_L, u_N, alt, c_L, mu, eff_auto, eff_fao, eff_trans, eff_gls,
       sched, w_gln, comp, beta_t, beta_g（均为长度 m 的数组或标量）。
    bp: H0, L0, N0, k_elim, S0, r_scale, tox_f1, tox_f2, mode
        ("v4" | "split" | "enzyme")。
    mode="v4": alt_eff = alt*(1-0.7*E2f)，转运/酶药均不起作用（v4 三药原样）。
    mode="split": [V20-1] alt_eff = alt*[w*(1-E_t*(1-comp)) + (1-w)*(1-0.7*E2f)]。
    mode="enzyme": [V20-2] alt_eff = alt*(1-0.7*E2f)*(1-1.0*E2g)（v08 逐字）。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff_a = P["eff_auto"]; eff_f = P["eff_fao"]
    eff_t = P["eff_trans"]; eff_g = P["eff_gls"]
    sched = P["sched"].astype(int)
    w_gln = P["w_gln"]; comp = P["comp"]
    beta_t = P["beta_t"]; beta_g = P["beta_g"]
    mode = bp.get("mode", "split")
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
    k_elim = bp.get("k_elim", K_ELIM_STD)
    S0 = bp.get("S0", S0_STD)
    H0 = bp.get("H0", 0.08); L0 = bp.get("L0", 0.002); N0 = bp.get("N0", 0.60)

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2a = np.zeros(m); E2f = np.zeros(m); E2t = np.zeros(m); E2g = np.zeros(m)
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
        E2t = E2t + (DT / TAU2) * (np.where(on, eff_t, 0.0) - E2t)
        E2g = E2g + (DT / TAU2) * (np.where(on, eff_g, 0.0) - E2g)
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        if mode == "v4":
            alt_eff = alt * (1.0 - 0.7 * E2f)
        elif mode == "enzyme":
            alt_eff = alt * (1.0 - 0.7 * E2f) * (1.0 - 1.0 * E2g)
        else:  # "split" [V20-1]
            gln_factor = 1.0 - E2t * (1.0 - comp)   # 摄取受限：堵进口上限
            fao_factor = 1.0 - 0.7 * E2f
            alt_eff = alt * (w_gln * gln_factor + (1.0 - w_gln) * fao_factor)
        dH_extra = 0.03 * E2f + 0.30 * E2a * IH
        dL_extra = 0.10 * E2f + 0.30 * E2a * IL
        penalty = BETA_A * E2a + BETA_F * E2f + beta_t * E2t + beta_g * E2g
        tox_factor = np.maximum(1.0 - penalty, 0.0)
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


def metrics_v20(res, bp, day):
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


def summarise_v20(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics_v20(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    return out


def build_profile_random(profile_key, n=500, seed=20261206):
    """与 v4/v08 逐字相同的画像随机抽样（种子与偏移量相同）。"""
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


def profile_bp(profile_key, mode="split"):
    prof = PROFILES[profile_key]
    return {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
            "k_elim": K_ELIM_STD * prof["k_elim_factor"],
            "S0": prof["S0"], "r_scale": prof["r_scale"],
            "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"],
            "mode": mode}


def _arr(x, m):
    return np.full(m, float(x))


def run_arm(profile_key, base_P, eff_a=0.6, eff_f=0.6, eff_t=0.0, eff_g=0.0,
            sched=2, mode="split", w_gln=W_GLN_MAIN, comp=0.0,
            beta_t=0.0, beta_g=0.0):
    bp = profile_bp(profile_key, mode=mode)
    m = len(base_P["K"])
    P = dict(base_P)
    P["eff_auto"] = _arr(eff_a, m); P["eff_fao"] = _arr(eff_f, m)
    P["eff_trans"] = _arr(eff_t, m); P["eff_gls"] = _arr(eff_g, m)
    P["sched"] = np.full(m, sched, dtype=int)
    P["w_gln"] = _arr(w_gln, m); P["comp"] = _arr(comp, m)
    P["beta_t"] = _arr(beta_t, m); P["beta_g"] = _arr(beta_g, m)
    res = simulate_v20_batch(P, bp)
    name = (f"{profile_key}_a{eff_a}_f{eff_f}_t{eff_t}_g{eff_g}_s{sched}_"
            f"{mode}_w{w_gln}_c{comp}_bt{beta_t}")
    return summarise_v20(name, res, bp), res


def main():
    results = {"version": "v20",
               "regimen": "sugar + autophagy + FAO + ASCT2 transport inhibition"}
    total = 0

    # ---------- G1 转运网格：eff_t × K × alt × 给药（split, w=0.5, beta_t=0.05） ----------
    grid_rows = []
    for et in [0.0, 0.3, 0.6, 0.9]:
        for K in [0.05, 0.15, 0.30]:
            for a in [0.0, 0.1, 0.2, 0.4]:
                for s in [2, 3]:
                    grid_rows.append((et, K, a, s))
    grid_out = {}
    for (et, K, a, s) in grid_rows:
        P = {"K": np.array([K]), "n": np.array([4.0]),
             "u_L": np.array([0.30]), "u_N": np.array([0.20]),
             "alt": np.array([a]), "c_L": np.array([1.0]),
             "mu": np.array([1e-3]),
             "eff_auto": np.array([0.6]), "eff_fao": np.array([0.6]),
             "eff_trans": np.array([et]), "eff_gls": np.array([0.0]),
             "sched": np.array([s], dtype=int),
             "w_gln": np.array([0.5]), "comp": np.array([0.0]),
             "beta_t": np.array([BETA_T_MAIN]), "beta_g": np.array([0.0])}
        bp = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70,
              "mode": "split"}
        res = simulate_v20_batch(P, bp)
        sm = summarise_v20(f"grid_t{et}_K{K}_alt{a}_s{s}", res, bp)
        grid_out[f"t{et}_K{K}_alt{a}_s{s}"] = sm
        total += 1
    results["G1_transport_grid"] = grid_out
    print(f"[G1 transport grid] n={len(grid_rows)}", flush=True)

    # G1 酶对照网格：同一格点，eff_g 代替 eff_t（v08 形式，beta_g=0.15）
    grid_e_out = {}
    for (eg, K, a, s) in grid_rows:
        P = {"K": np.array([K]), "n": np.array([4.0]),
             "u_L": np.array([0.30]), "u_N": np.array([0.20]),
             "alt": np.array([a]), "c_L": np.array([1.0]),
             "mu": np.array([1e-3]),
             "eff_auto": np.array([0.6]), "eff_fao": np.array([0.6]),
             "eff_trans": np.array([0.0]), "eff_gls": np.array([eg]),
             "sched": np.array([s], dtype=int),
             "w_gln": np.array([0.5]), "comp": np.array([0.0]),
             "beta_t": np.array([0.0]), "beta_g": np.array([BETA_G])}
        bp = {"H0": 0.08, "L0": 0.002, "N0": 0.60, "k_elim": K_ELIM_STD,
              "S0": 1.0, "r_scale": 1.0, "tox_f1": 0.50, "tox_f2": 0.70,
              "mode": "enzyme"}
        res = simulate_v20_batch(P, bp)
        sm = summarise_v20(f"grid_e_g{eg}_K{K}_alt{a}_s{s}", res, bp)
        grid_e_out[f"g{eg}_K{K}_alt{a}_s{s}"] = sm
        total += 1
    results["G1_enzyme_grid_control"] = grid_e_out
    print(f"[G1 enzyme grid] n={len(grid_rows)}", flush=True)

    def _agg(grid, prefix, keyfn):
        agg = {}
        for et in [0.0, 0.3, 0.6, 0.9]:
            for s in [2, 3]:
                vals = [v for k, v in grid.items()
                        if k.startswith(keyfn(et)) and k.endswith(f"_s{s}")]
                agg[f"{prefix}{et}_s{s}"] = {
                    "n": len(vals),
                    "closure_90d": float(np.mean([v["closure_90d"] for v in vals])),
                    "tolerable_closure_90d": float(np.mean([v["tolerable_closure_90d"] for v in vals])),
                    "escape_90d": float(np.mean([v["escape_90d"] for v in vals])),
                    "N_toxic_frac": float(np.mean([v["N_toxic_frac"] for v in vals])),
                }
        return agg
    results["G1_transport_aggregated"] = _agg(grid_out, "t", lambda e: f"t{e}_")
    results["G1_enzyme_aggregated"] = _agg(grid_e_out, "g", lambda e: f"g{e}_")
    # G1 按 K 分层（持续给药）：转运 vs 酶
    g1_byK = {}
    for K in [0.05, 0.15, 0.30]:
        for et in [0.0, 0.6, 0.9]:
            vt = [v for k, v in grid_out.items()
                  if k.startswith(f"t{et}_K{K}_") and k.endswith("_s2")]
            ve = [v for k, v in grid_e_out.items()
                  if k.startswith(f"g{et}_K{K}_") and k.endswith("_s2")]
            g1_byK[f"K{K}_t{et}"] = {
                "n": len(vt),
                "closure_90d": float(np.mean([v["closure_90d"] for v in vt])),
                "tolerable_closure_90d": float(np.mean([v["tolerable_closure_90d"] for v in vt])),
                "escape_90d": float(np.mean([v["escape_90d"] for v in vt])),
                "N_toxic_frac": float(np.mean([v["N_toxic_frac"] for v in vt])),
            }
            g1_byK[f"K{K}_g{et}"] = {
                "n": len(ve),
                "closure_90d": float(np.mean([v["closure_90d"] for v in ve])),
                "tolerable_closure_90d": float(np.mean([v["tolerable_closure_90d"] for v in ve])),
                "escape_90d": float(np.mean([v["escape_90d"] for v in ve])),
                "N_toxic_frac": float(np.mean([v["N_toxic_frac"] for v in ve])),
            }
    results["G1_by_K_continuous"] = g1_byK

    # ---------- G2 药效组合立方：自噬 × FAO × ASCT2（split）+ 酶对照 ----------
    combos = [
        ("mono", 0.0, 0.0, 0.0, 0.0, "split"),
        ("fao_only", 0.0, 0.6, 0.0, 0.0, "split"),
        ("trans_only", 0.0, 0.0, 0.6, 0.0, "split"),
        ("fao_trans", 0.0, 0.6, 0.6, 0.0, "split"),
        ("auto_only", 0.6, 0.0, 0.0, 0.0, "split"),
        ("auto_trans", 0.6, 0.0, 0.6, 0.0, "split"),
        ("triple_split", 0.6, 0.6, 0.0, 0.0, "split"),
        ("quad_trans", 0.6, 0.6, 0.6, 0.0, "split"),
        ("quad_enzyme", 0.6, 0.6, 0.0, 0.6, "enzyme"),
    ]
    g2_out = {}
    for (cname, ea, ef, et, eg, mode) in combos:
        for K in [0.05, 0.15, 0.30]:
            for a in [0.2, 0.4]:
                P = {"K": np.array([K]), "n": np.array([4.0]),
                     "u_L": np.array([0.30]), "u_N": np.array([0.20]),
                     "alt": np.array([a]), "c_L": np.array([1.0]),
                     "mu": np.array([1e-3]),
                     "eff_auto": np.array([ea]), "eff_fao": np.array([ef]),
                     "eff_trans": np.array([et]), "eff_gls": np.array([eg]),
                     "sched": np.array([2], dtype=int),
                     "w_gln": np.array([0.5]), "comp": np.array([0.0]),
                     "beta_t": np.array([BETA_T_MAIN if et > 0 else 0.0]),
                     "beta_g": np.array([BETA_G if eg > 0 else 0.0])}
                bp = {"H0": 0.08, "L0": 0.002, "N0": 0.60,
                      "k_elim": K_ELIM_STD, "S0": 1.0, "r_scale": 1.0,
                      "tox_f1": 0.50, "tox_f2": 0.70, "mode": mode}
                res = simulate_v20_batch(P, bp)
                sm = summarise_v20(f"g2_{cname}_K{K}_alt{a}", res, bp)
                g2_out[f"{cname}_K{K}_alt{a}"] = sm
                total += 1
    g2_agg = {}
    for (cname, *_rest) in combos:
        vals = [v for k, v in g2_out.items() if k.startswith(cname + "_K")]
        g2_agg[cname] = {
            "n": len(vals),
            "closure_90d": float(np.mean([v["closure_90d"] for v in vals])),
            "tolerable_closure_90d": float(np.mean([v["tolerable_closure_90d"] for v in vals])),
            "escape_90d": float(np.mean([v["escape_90d"] for v in vals])),
            "N_toxic_frac": float(np.mean([v["N_toxic_frac"] for v in vals])),
        }
    results["G2_efficacy_cube"] = g2_out
    results["G2_aggregated"] = g2_agg
    print(f"[G2 cube] n={len(g2_out)}", flush=True)

    # ---------- P1 画像随机抽样：持续给药（8 臂 × 6 画像 × 500） ----------
    arms_cont = [
        ("triple_v4", dict(mode="v4", eff_t=0.0, eff_g=0.0, beta_t=0.0, beta_g=0.0)),
        ("triple_split", dict(mode="split", eff_t=0.0, eff_g=0.0, beta_t=0.0, beta_g=0.0)),
        ("trans_t0.3_b0.05", dict(mode="split", eff_t=0.3, eff_g=0.0, beta_t=BETA_T_MAIN, beta_g=0.0)),
        ("trans_t0.6_b0.05", dict(mode="split", eff_t=0.6, eff_g=0.0, beta_t=BETA_T_MAIN, beta_g=0.0)),
        ("trans_t0.9_b0.05", dict(mode="split", eff_t=0.9, eff_g=0.0, beta_t=BETA_T_MAIN, beta_g=0.0)),
        ("trans_t0.6_b0.15", dict(mode="split", eff_t=0.6, eff_g=0.0, beta_t=BETA_T_SAME, beta_g=0.0)),
        ("trans_t0.6_comp0.5", dict(mode="split", eff_t=0.6, eff_g=0.0, beta_t=BETA_T_MAIN, beta_g=0.0, comp=0.5)),
        ("enzyme_g0.6", dict(mode="enzyme", eff_t=0.0, eff_g=0.6, beta_t=0.0, beta_g=BETA_G)),
    ]
    results["P1_profiles_continuous"] = {}
    base_draws = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        base_draws[pk] = base_P
        results["P1_profiles_continuous"][pk] = {}
        for (aname, kw) in arms_cont:
            s, _res = run_arm(pk, base_P, sched=2, **kw)
            results["P1_profiles_continuous"][pk][aname] = s
            total += s["n"]
            print(f"[P1 {pk} {aname} cont] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                  f"tol180={s['tolerable_closure_180d']:.3f}", flush=True)

    # ---------- P2 画像随机抽样：5 给 2 停（4 臂 × 6 画像 × 500） ----------
    arms_5on2 = [
        ("triple_v4", dict(mode="v4", eff_t=0.0, eff_g=0.0, beta_t=0.0, beta_g=0.0)),
        ("triple_split", dict(mode="split", eff_t=0.0, eff_g=0.0, beta_t=0.0, beta_g=0.0)),
        ("trans_t0.6_b0.05", dict(mode="split", eff_t=0.6, eff_g=0.0, beta_t=BETA_T_MAIN, beta_g=0.0)),
        ("enzyme_g0.6", dict(mode="enzyme", eff_t=0.0, eff_g=0.6, beta_t=0.0, beta_g=BETA_G)),
    ]
    results["P2_profiles_5on2off"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = base_draws[pk]
        results["P2_profiles_5on2off"][pk] = {}
        for (aname, kw) in arms_5on2:
            s, _res = run_arm(pk, base_P, sched=3, **kw)
            results["P2_profiles_5on2off"][pk][aname] = s
            total += s["n"]
            print(f"[P2 {pk} {aname} 5on2off] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}",
                  flush=True)

    # ---------- P3 两路权重敏感性：A、C 画像 × w_gln 0.3/0.7 ----------
    results["P3_weight_sensitivity"] = {}
    for pk in ["A", "C"]:
        base_P = base_draws[pk]
        results["P3_weight_sensitivity"][pk] = {}
        for w in [0.3, 0.7]:
            for (aname, kw) in [
                    ("triple_split", dict(mode="split", eff_t=0.0, beta_t=0.0)),
                    ("trans_t0.6_b0.05", dict(mode="split", eff_t=0.6, beta_t=BETA_T_MAIN)),
                    ("trans_t0.6_comp0.5", dict(mode="split", eff_t=0.6, beta_t=BETA_T_MAIN, comp=0.5))]:
                s, _res = run_arm(pk, base_P, sched=2, w_gln=w, **kw)
                results["P3_weight_sensitivity"][pk][f"w{w}_{aname}"] = s
                total += s["n"]
                print(f"[P3 {pk} w{w} {aname}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}",
                      flush=True)

    # ---------- 边际提升汇总 ----------
    marginal = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        cont = results["P1_profiles_continuous"][pk]
        p2 = results["P2_profiles_5on2off"][pk]
        m = {
            "v4_reported_triple_tol90_cont": V4_TRIPLE_TOL90_CONT[pk],
            "v4_reported_triple_closure90_cont": V4_TRIPLE_CLOSURE90_CONT[pk],
            "v20_reproduced_triple_v4_tol90_cont": cont["triple_v4"]["tolerable_closure_90d"],
            "v20_reproduced_triple_v4_closure90_cont": cont["triple_v4"]["closure_90d"],
            "triple_split_tol90_cont": cont["triple_split"]["tolerable_closure_90d"],
            "triple_split_closure90_cont": cont["triple_split"]["closure_90d"],
            "rebasing_drop_tol_pp_split_vs_v4": 100 * (cont["triple_split"]["tolerable_closure_90d"] - cont["triple_v4"]["tolerable_closure_90d"]),
            "trans_t0.6_b0.05_tol90_cont": cont["trans_t0.6_b0.05"]["tolerable_closure_90d"],
            "trans_t0.6_b0.05_closure90_cont": cont["trans_t0.6_b0.05"]["closure_90d"],
            "trans_t0.6_b0.05_escape90_cont": cont["trans_t0.6_b0.05"]["escape_90d"],
            "trans_t0.6_b0.05_toxic_cont": cont["trans_t0.6_b0.05"]["N_toxic_frac"],
            "marginal_trans_vs_split_tol_pp": 100 * (cont["trans_t0.6_b0.05"]["tolerable_closure_90d"] - cont["triple_split"]["tolerable_closure_90d"]),
            "marginal_trans_vs_v4_tol_pp": 100 * (cont["trans_t0.6_b0.05"]["tolerable_closure_90d"] - V4_TRIPLE_TOL90_CONT[pk]),
            "marginal_trans_vs_split_closure_pp": 100 * (cont["trans_t0.6_b0.05"]["closure_90d"] - cont["triple_split"]["closure_90d"]),
            "trans_t0.6_b0.15_tol90_cont": cont["trans_t0.6_b0.15"]["tolerable_closure_90d"],
            "marginal_trans_b0.15_vs_split_tol_pp": 100 * (cont["trans_t0.6_b0.15"]["tolerable_closure_90d"] - cont["triple_split"]["tolerable_closure_90d"]),
            "trans_t0.6_comp0.5_tol90_cont": cont["trans_t0.6_comp0.5"]["tolerable_closure_90d"],
            "marginal_trans_comp_vs_split_tol_pp": 100 * (cont["trans_t0.6_comp0.5"]["tolerable_closure_90d"] - cont["triple_split"]["tolerable_closure_90d"]),
            "enzyme_g0.6_tol90_cont": cont["enzyme_g0.6"]["tolerable_closure_90d"],
            "enzyme_g0.6_closure90_cont": cont["enzyme_g0.6"]["closure_90d"],
            "enzyme_g0.6_escape90_cont": cont["enzyme_g0.6"]["escape_90d"],
            "enzyme_g0.6_toxic_cont": cont["enzyme_g0.6"]["N_toxic_frac"],
            "marginal_enzyme_vs_v4_tol_pp": 100 * (cont["enzyme_g0.6"]["tolerable_closure_90d"] - V4_TRIPLE_TOL90_CONT[pk]),
            "trans_minus_enzyme_tol_pp": 100 * (cont["trans_t0.6_b0.05"]["tolerable_closure_90d"] - cont["enzyme_g0.6"]["tolerable_closure_90d"]),
            "trans_b0.15_minus_enzyme_tol_pp": 100 * (cont["trans_t0.6_b0.15"]["tolerable_closure_90d"] - cont["enzyme_g0.6"]["tolerable_closure_90d"]),
            "trans_minus_enzyme_closure_pp": 100 * (cont["trans_t0.6_b0.05"]["closure_90d"] - cont["enzyme_g0.6"]["closure_90d"]),
            "best_trans_tol90_cont": max(cont[a]["tolerable_closure_90d"] for a in
                                         ["trans_t0.3_b0.05", "trans_t0.6_b0.05", "trans_t0.9_b0.05"]),
            "trans_t0.6_b0.05_tol90_5on2off": p2["trans_t0.6_b0.05"]["tolerable_closure_90d"],
            "trans_t0.6_b0.05_closure90_5on2off": p2["trans_t0.6_b0.05"]["closure_90d"],
            "triple_split_tol90_5on2off": p2["triple_split"]["tolerable_closure_90d"],
            "enzyme_g0.6_tol90_5on2off": p2["enzyme_g0.6"]["tolerable_closure_90d"],
            "triple_v4_tol90_5on2off": p2["triple_v4"]["tolerable_closure_90d"],
        }
        marginal[pk] = m
    results["marginal_vs_v4_and_split"] = marginal

    results["total_simulations_v20"] = int(total)
    results["model_changes"] = [
        "V20-1 alt split into two additive routes: alt_eff = alt*[w_gln*(1-E_t*(1-comp)) + (1-w_gln)*(1-0.7*E2f)], w_gln=0.5 main; ASCT2 blocks glutamine-route uptake ceiling, FAO blocks fatty-acid route only",
        "V20-2 enzyme control arm (v08 verbatim): alt_eff = alt*(1-0.7*E2f)*(1-1.0*E2g), beta_g=0.15, same draws/eff/schedules as transport arm",
        "V20-3 beta_t=0.05 main (low-toxicity hypothesis: normal glutamine uptake via other transporters) + beta_t=0.15 same-toxicity control to separate mechanism from toxicity assumption",
        "V20-4 compensation arm comp=0.5: other transporters (SNAT1/SNAT2/LAT1) upregulate, halving effective ASCT2 blockade",
        "V20-5 profiles A-F, sampling frame and seeds identical to v4/v08 so triple_v4 arm reproduces v4; schedules continuous and 5on2off; horizon 180 d, dt=0.2 d",
        "V20-6 weight sensitivity P3: w_gln=0.3/0.7 for profiles A and C",
    ]
    results["parameter_sources"] = {
        "ASCT2 overexpression in many cancers; V-9302 competitive ASCT2 inhibitor, cell EC50 ~9-25 uM": "文献：Br J Cancer 2020, 122:82-93; 供应商综述（二手来源，仅量级参考）；不能换算为模型 eff_t；eff_t=0.9 为乐观假设，0.3-0.6 更稳妥",
        "ASCT2 ubiquitous in normal tissue (lung, muscle, intestine, kidney, T cells, brain, adipose)": "文献：Solvo Biotechnology 转运体条目综述；削弱'正常组织低表达'假设，beta_t=0.05 因此是未经证实的乐观假设",
        "ASCT2 KO compensated by SNAT1/SNAT2 upregulation via GCN2 (143B cells; no compensation in HCC1806)": "文献：J Biol Chem 2019, DOI 10.1074/jbc.RA118.006378, PMID 30635397；comp=0.5 为保守取值，不是上限",
        "w_gln=0.5, beta_t=0.05/0.15, comp=0.5": "假设：两路权重、正常细胞转运毒性系数、代偿系数均未见公开数据，按假设处理",
        "tau2, beta_a=0.15, beta_f=0.10, base ODE, profiles": "假设（v1-v4 沿用值）；见 paper_full.md 表 2.11",
    }
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v20 =", total, flush=True)
    return results


if __name__ == "__main__":
    main()
