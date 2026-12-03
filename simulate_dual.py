"""
阈值依赖性修饰糖 + 替代燃料阻断剂 — 双药 ODE 模型与大规模模拟（v2）
====================================================================
基于 v1（simulate.py）的扩展。改动处（与 v1 的差异，逐条注明）：
[D1] 新增第二种药：替代燃料阻断剂（机制类比：谷氨酰胺酶抑制剂
     如 CB-839 / DON 类，或脂肪酸氧化抑制剂；是机制类比，不是
     指定具体化合物）。它把 L 的替代燃料分数从 alt 降为
     alt_eff = alt * (1 - E2)，E2 为第二药暴露（0~eff2）。
[D2] E2 暴露动力学：一阶趋近目标值，时间常数 tau2 = 0.5/ln2 天
     （半衰期 0.5 天，假设，与糖药相同量级；真实药代未知）。
[D3] 第二药对正常细胞的附加毒性：N 的生长率乘以 (1 - beta_N*E2)，
     beta_N = 0.15（假设值，未实测；用于检验“双药压住 L 却压垮 N”
     的新两难）。
[D4] 给药方式扩展为 5 种：7天、14天、持续、5给2停、7给7停。
     糖药血浆浓度 S(t) 在间歇给药时按开关周期升降：给药日 S=S0，
     停药日按 k_elim 指数衰减（v1 的 7/14天/持续情形与本实现完全一致）。
[D5] 新增慢生长检验臂：r 缩放 0.25 倍（r_H=0.225/d，倍增 ~3.1 天，
     接近文献潜在倍增时间 Tpot 2-4 天的量级；v1 的 r_H=0.9/d 对应
     倍增 ~0.8 天，比真实肿瘤快得多，见论文参数表讨论）。
[D6] 其余与 v1 完全相同：Hill 阈值抑制、logistic 竞争、H→L 突变、
     终点定义（90 天 H<0.15 且 <0.3×对照、L<0.15 为闭环成立；
     L>=0.15 且 L>H 为接管；N 毒性定义不变；反弹仅统计 7/14 天
     有限给药组）。

诚实性声明（必读）：
- 本文件是理论模型验证，不是临床证据，更不是疗效证实。
- 所有参数均为假设值或文献量级估计；第二药的 eff2、beta_N、
  tau2 均为假设，未实测。CB-839 的文献 IC50（酶 24 nM 量级，
  敏感细胞系 26-49 nM，耐药系可达 >10 uM）只说明“谷氨酰胺酶
  抑制在敏感系中可达 nM 级 potency”，不能直接换算为本模型
  的 eff2（替代燃料阻断分数）。
- 不编造实验数据；模拟结果只能回答“在该模型假设下，双药相对
  单药能把闭环率抬高多少、代价是什么”，不能外推为人体疗效。

作者：计算生物学与肿瘤建模助手；日期：2026-12-03
"""

import json
import os

import numpy as np
from scipy.stats import spearmanr

OUTDIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "")
FIGDIR = os.path.join(OUTDIR, "simulation_figures")
os.makedirs(FIGDIR, exist_ok=True)

rng = np.random.default_rng(20261204)

# ---------------- 固定参数（与 v1 相同，除非注明） ----------------
R_H = 0.9    # /d
R_L = 0.45   # /d
R_N = 0.40   # /d
D_H = 0.05
D_L = 0.05
D_N = 0.05
KCAP = 1.0
K_N = 1.0
K_C = 1.0
K_ELIM = np.log(2) / 0.5
TAU2 = 0.5 / np.log(2)   # [D2] 第二药暴露时间常数（天）
BETA_N = 0.15            # [D3] 第二药对 N 的附加毒性系数（假设）
S0 = 1.0
H0, L0, N0 = 0.08, 0.002, 0.60

T_END = 120.0
DT = 0.2
NSTEP = int(T_END / DT)
TIME = np.arange(NSTEP + 1) * DT
SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120]
SNAP_IDX = [int(d / DT) for d in SNAP_DAYS]

# 给药方式编码：0=7天，1=14天，2=持续，3=5给2停，4=7给7停
SCHED_NAMES = {0: "7d", 1: "14d", 2: "continuous", 3: "5on2off", 4: "7on7off"}


def hill(C, K, n):
    Cn = np.power(np.maximum(C, 0.0), n)
    Kn = np.power(K, n)
    return Cn / (Kn + Cn)


def sched_on(t, code):
    """t: 标量或数组（天）；code: int 数组。返回 bool 数组（是否给药日）。"""
    t = np.asarray(t, dtype=float)
    code = np.asarray(code)
    on = np.zeros(np.broadcast(t, code).shape, dtype=bool)
    # 逐编码处理（向量化）
    on = np.where(code == 2, True, on)
    on = np.where(code == 0, t < 7.0, on)
    on = np.where(code == 1, t < 14.0, on)
    day = np.floor(t)
    on = np.where(code == 3, (day % 7) < 5, on)
    on = np.where(code == 4, (day % 14) < 7, on)
    return on


def simulate_dual_batch(P):
    """向量化 Euler 积分。
    P: dict，值均为长度 m 的数组。新增键：eff2（第二药效 0~0.9）、
    sched（给药方式编码）、r_scale（生长速率缩放，默认 1.0）。
    返回快照与指标。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    eff2 = P["eff2"]; sched = P["sched"].astype(int)
    r_scale = P.get("r_scale", np.ones(m))
    beta_N = P.get("beta_N", np.full(m, BETA_N))  # [D3b] 每例可调，默认 0.15
    rH = R_H * r_scale; rL = R_L * r_scale; rN = R_N * r_scale

    H = np.full(m, H0); L = np.full(m, L0); N = np.full(m, N0)
    CH = np.zeros(m); CL = np.zeros(m); CN = np.zeros(m)
    E2 = np.zeros(m)          # 第二药暴露
    off_time = np.zeros(m)    # 停药后经过的天数（用于 S 衰减）
    Hc = np.full(m, H0); Lc = np.full(m, L0); Nc = np.full(m, N0)

    snap_H = np.zeros((len(SNAP_DAYS), m))
    snap_L = np.zeros((len(SNAP_DAYS), m))
    snap_N = np.zeros((len(SNAP_DAYS), m))
    snap_Hc = np.zeros((len(SNAP_DAYS), m))
    snap_Lc = np.zeros((len(SNAP_DAYS), m))
    snap_Nc = np.zeros((len(SNAP_DAYS), m))
    snap_CH = np.zeros((len(SNAP_DAYS), m))
    snap_E2 = np.zeros((len(SNAP_DAYS), m))
    N_trough = N.copy()
    snap_H[0] = H; snap_L[0] = L; snap_N[0] = N
    snap_Hc[0] = Hc; snap_Lc[0] = Lc; snap_Nc[0] = Nc
    snap_CH[0] = CH; snap_E2[0] = E2
    snap_ptr = 1

    for step in range(1, NSTEP + 1):
        t = step * DT
        on = sched_on(t, sched)
        # 糖药血浆浓度：给药日 S0，停药后指数衰减
        off_time = np.where(on, 0.0, off_time + DT)
        S = np.where(on, S0, S0 * np.exp(-K_ELIM * off_time))
        # 第二药暴露：一阶趋近 eff2（给药日）或 0（停药日）
        target = np.where(on, eff2, 0.0)
        E2 = E2 + DT * (target - E2) / TAU2
        # 胞内浓度
        CH = CH + DT * (1.0 * S - K_C * CH)
        CL = CL + DT * (uL * S - K_C * CL)
        CN = CN + DT * (uN * S - K_C * CN)
        IH = hill(CH, K, n); IL = hill(CL, K, n); IN = hill(CN, K, n)
        alt_eff = alt * (1.0 - E2)   # [D1]
        crowd_H = H + cL * L
        crowd_L = L + H
        dH = rH * (1 - IH) * H * (1 - crowd_H / KCAP) - D_H * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - crowd_L / KCAP) - D_L * L + mu * H
        dN = rN * (1 - IN) * (1 - beta_N * E2) * N * (1 - N / K_N) - D_N * N  # [D3]
        H = np.maximum(H + DT * dH, 0.0)
        L = np.maximum(L + DT * dL, 0.0)
        N = np.maximum(N + DT * dN, 0.0)
        # 对照（无药；E2=0，alt 不变）
        dHc = rH * Hc * (1 - (Hc + cL * Lc) / KCAP) - D_H * Hc - mu * Hc
        dLc = rL * Lc * (1 - (Lc + Hc) / KCAP) - D_L * Lc + mu * Hc
        dNc = rN * Nc * (1 - Nc / K_N) - D_N * Nc
        Hc = np.maximum(Hc + DT * dHc, 0.0)
        Lc = np.maximum(Lc + DT * dLc, 0.0)
        Nc = np.maximum(Nc + DT * dNc, 0.0)
        if t <= 30.0:
            N_trough = np.minimum(N_trough, N)
        if snap_ptr < len(SNAP_DAYS) and step == SNAP_IDX[snap_ptr]:
            snap_H[snap_ptr] = H; snap_L[snap_ptr] = L; snap_N[snap_ptr] = N
            snap_Hc[snap_ptr] = Hc; snap_Lc[snap_ptr] = Lc; snap_Nc[snap_ptr] = Nc
            snap_CH[snap_ptr] = CH; snap_E2[snap_ptr] = E2
            snap_ptr += 1

    return {"H": snap_H, "L": snap_L, "N": snap_N,
            "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
            "CH": snap_CH, "E2": snap_E2, "N_trough": N_trough}


def metrics_from_snap(res, day_idx):
    H = res["H"][day_idx]; L = res["L"][day_idx]; Hc = res["Hc"][day_idx]
    H_supp = (H < 0.15) & (H < 0.3 * np.maximum(Hc, 1e-9))
    L_take = (L >= 0.15) & (L > H)
    closure = H_supp & (~L_take)
    return {"H_supp": H_supp, "L_take": L_take, "closure": closure,
            "H": H, "L": L, "Hc": Hc}


def summarise_dual(name, res, P):
    out = {"scan": name, "n": int(len(P["K"]))}
    idx30 = SNAP_DAYS.index(30); idx60 = SNAP_DAYS.index(60); idx90 = SNAP_DAYS.index(90)
    for lab, idx in [("30d", idx30), ("60d", idx60), ("90d", idx90)]:
        mm = metrics_from_snap(res, idx)
        out[f"closure_{lab}"] = float(mm["closure"].mean())
        out[f"escape_{lab}"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{lab}"] = float(mm["H_supp"].mean())
        out[f"H_mean_{lab}"] = float(mm["H"].mean())
        out[f"L_mean_{lab}"] = float(mm["L"].mean())
    N30 = res["N"][idx30]; Nc30 = res["Nc"][idx30]
    toxic = (res["N_trough"] < 0.5 * N0) | (N30 < 0.7 * np.maximum(Nc30, 1e-9))
    out["N_toxic_frac"] = float(toxic.mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_30_mean"] = float(N30.mean())
    # 反弹：仅 7 天 / 14 天有限给药组（与 v1 定义一致）
    idx7 = SNAP_DAYS.index(7); idx14 = SNAP_DAYS.index(14)
    finite = (P["sched"] == 0) | (P["sched"] == 1)
    H_end = np.where(P["sched"] == 0, res["H"][idx7], res["H"][idx14])
    Hc_end = np.where(P["sched"] == 0, res["Hc"][idx7], res["Hc"][idx14])
    supp_at_end = finite & (H_end < 0.15) & (H_end < 0.3 * np.maximum(Hc_end, 1e-9))
    H90 = res["H"][idx90]; Hc90 = res["Hc"][idx90]
    rebound = supp_at_end & ((H90 > 0.30) | (H90 > 0.5 * np.maximum(Hc90, 1e-9)))
    denom = int(supp_at_end.sum())
    out["rebound_n_denominator"] = denom
    out["rebound_frac_of_suppressed"] = float(rebound.sum() / denom) if denom > 0 else float("nan")
    return out


# ---------------- 扫描 F：eff2 × 给药方式 × K × alt ----------------
def build_scan_F():
    eff2s = np.array([0.0, 0.3, 0.6, 0.9])
    scheds = np.array([0, 1, 2, 3, 4])
    Ks = np.array([0.05, 0.15, 0.30])
    alts = np.array([0.0, 0.1, 0.2, 0.4])
    rows = []
    for e in eff2s:
        for s in scheds:
            for K in Ks:
                for a in alts:
                    rows.append((e, s, K, a))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 2], "n": np.full(len(arr), 4.0),
         "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
         "alt": arr[:, 3], "c_L": np.full(len(arr), 1.0),
         "mu": np.full(len(arr), 1e-3), "eff2": arr[:, 0],
         "sched": arr[:, 1].astype(int), "r_scale": np.ones(len(arr))}
    return P


def build_scan_G():
    """eff2 精细扫描（乐观角落附近）：eff2 × K × alt × 给药方式。"""
    eff2s = np.array([0.0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.9])
    Ks = np.array([0.05, 0.10, 0.15, 0.20, 0.30])
    alts = np.array([0.0, 0.10, 0.20])
    scheds = np.array([2, 3])
    rows = []
    for e in eff2s:
        for K in Ks:
            for a in alts:
                for s in scheds:
                    rows.append((e, K, a, s))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 1], "n": np.full(len(arr), 4.0),
         "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
         "alt": arr[:, 2], "c_L": np.full(len(arr), 1.0),
         "mu": np.full(len(arr), 1e-3), "eff2": arr[:, 0],
         "sched": arr[:, 3].astype(int), "r_scale": np.ones(len(arr))}
    return P


def build_scan_H():
    """慢生长检验：r 缩放 0.25× vs 1.0×（[D5]）。"""
    rscales = np.array([1.0, 0.25])
    eff2s = np.array([0.0, 0.6, 0.9])
    Ks = np.array([0.05, 0.15, 0.30])
    alts = np.array([0.0, 0.2, 0.4])
    scheds = np.array([2, 0])
    rows = []
    for rs in rscales:
        for e in eff2s:
            for K in Ks:
                for a in alts:
                    for s in scheds:
                        rows.append((rs, e, K, a, s))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 2], "n": np.full(len(arr), 4.0),
         "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
         "alt": arr[:, 3], "c_L": np.full(len(arr), 1.0),
         "mu": np.full(len(arr), 1e-3), "eff2": arr[:, 1],
         "sched": arr[:, 4].astype(int), "r_scale": arr[:, 0]}
    return P


def build_scan_I():
    """[D3b] 第二药正常毒性系数敏感性：beta_N × eff2 × K × 给药方式。
    检验“双药压住 L 却压垮 N”的新两难是否存在、以及在 beta_N 多大时出现。"""
    beta_Ns = np.array([0.0, 0.15, 0.30, 0.60])
    eff2s = np.array([0.6, 0.9])
    Ks = np.array([0.05, 0.15])
    scheds = np.array([2, 3])
    rows = []
    for b in beta_Ns:
        for e in eff2s:
            for K in Ks:
                for s in scheds:
                    rows.append((b, e, K, s))
    arr = np.array(rows, dtype=float)
    P = {"K": arr[:, 2], "n": np.full(len(arr), 4.0),
         "u_L": np.full(len(arr), 0.30), "u_N": np.full(len(arr), 0.20),
         "alt": np.full(len(arr), 0.20), "c_L": np.full(len(arr), 1.0),
         "mu": np.full(len(arr), 1e-3), "eff2": arr[:, 1],
         "sched": arr[:, 3].astype(int), "r_scale": np.ones(len(arr)),
         "beta_N": arr[:, 0]}
    return P


def build_random_dual(n=1600):
    K = np.exp(rng.uniform(np.log(0.05), np.log(4.0), n))
    nn = rng.uniform(1.0, 8.0, n)
    uL = rng.uniform(0.10, 0.60, n)
    uN = rng.uniform(0.05, 0.60, n)
    alt = rng.uniform(0.0, 0.80, n)
    cL = rng.uniform(0.5, 1.5, n)
    mu = np.exp(rng.uniform(np.log(1e-5), np.log(1e-2), n))
    eff2 = rng.uniform(0.0, 0.9, n)
    sched = rng.choice(np.array([0, 1, 2, 3, 4]), size=n)
    P = {"K": K, "n": nn, "u_L": uL, "u_N": uN, "alt": alt, "c_L": cL,
         "mu": mu, "eff2": eff2, "sched": sched,
         "r_scale": np.ones(n)}
    return P


def single_trajectory_dual(P_one, T_end=120.0, dt=0.1):
    """单例全时间轨迹（作图用）。返回 time, H, L, N, CH, S, E2。"""
    K = P_one["K"]; n = P_one["n"]; uL = P_one["u_L"]; uN = P_one["u_N"]
    alt = P_one["alt"]; cL = P_one["c_L"]; mu = P_one["mu"]
    eff2 = P_one["eff2"]; sched = np.array([P_one["sched"]])
    rs = P_one.get("r_scale", 1.0)
    rH, rL, rN = R_H * rs, R_L * rs, R_N * rs
    nstep = int(T_end / dt)
    H, L, N = H0, L0, N0
    CH, CL, CN, E2 = 0.0, 0.0, 0.0, 0.0
    off = 0.0
    Hs, Ls, Ns, CHs, Ss, E2s = [], [], [], [], [], []
    for step in range(nstep + 1):
        t = step * dt
        on = bool(sched_on(t, sched)[0])
        off = 0.0 if on else off + dt
        S = S0 if on else S0 * np.exp(-K_ELIM * off)
        E2 = E2 + dt * ((eff2 if on else 0.0) - E2) / TAU2
        Hs.append(H); Ls.append(L); Ns.append(N); CHs.append(CH); Ss.append(S); E2s.append(E2)
        if step == nstep:
            break
        CH += dt * (1.0 * S - K_C * CH)
        CL += dt * (uL * S - K_C * CL)
        CN += dt * (uN * S - K_C * CN)
        IH = hill(np.array([CH]), np.array([K]), np.array([n]))[0]
        IL = hill(np.array([CL]), np.array([K]), np.array([n]))[0]
        IN = hill(np.array([CN]), np.array([K]), np.array([n]))[0]
        alt_eff = alt * (1.0 - E2)
        dH = rH * (1 - IH) * H * (1 - (H + cL * L) / KCAP) - D_H * H - mu * H
        dL = rL * (alt_eff + (1 - alt_eff) * (1 - IL)) * L * (1 - (L + H) / KCAP) - D_L * L + mu * H
        dN = rN * (1 - IN) * (1 - BETA_N * E2) * N * (1 - N / K_N) - D_N * N
        H = max(H + dt * dH, 0.0); L = max(L + dt * dL, 0.0); N = max(N + dt * dN, 0.0)
    t_out = np.arange(nstep + 1) * dt
    return t_out, np.array(Hs), np.array(Ls), np.array(Ns), np.array(CHs), np.array(Ss), np.array(E2s)


def main():
    results = {}
    summaries = []
    scans = [("F_eff2_sched_K_alt_grid", build_scan_F()),
             ("G_eff2_fine_sweep", build_scan_G()),
             ("H_slow_growth_check", build_scan_H()),
             ("I_betaN_sensitivity", build_scan_I()),
             ("R2_random_dual_1600", build_random_dual(1600))]
    stored = {}
    for name, P in scans:
        res = simulate_dual_batch(P)
        s = summarise_dual(name, res, P)
        summaries.append(s)
        stored[name] = (P, res)
        print(f"[{name}] n={s['n']} closure90={s['closure_90d']:.3f} "
              f"escape90={s['escape_90d']:.3f} N_toxic={s['N_toxic_frac']:.3f} "
              f"rebound_of_supp={s['rebound_frac_of_suppressed']:.3f} "
              f"(denom={s['rebound_n_denominator']})")

    total_n = sum(s["n"] for s in summaries)
    results["total_simulations_dual"] = int(total_n)
    results["scans"] = summaries
    results["model_changes"] = ["D1 alt_eff=alt*(1-E2)", "D2 E2 first-order tau=0.5/ln2 d",
                                "D3 N growth x(1-0.15*E2)", "D4 5 schedules incl 5on2off/7on7off",
                                "D5 slow-growth arm r_scale=0.25"]

    # ---- 随机抽样：单药 vs 双药对照（同一随机样本内按 eff2 分层） ----
    Pr, resr = stored["R2_random_dual_1600"]
    idx90 = SNAP_DAYS.index(90)
    mmr = metrics_from_snap(resr, idx90)
    N30 = resr["N"][SNAP_DAYS.index(30)]; Nc30 = resr["Nc"][SNAP_DAYS.index(30)]
    toxr = (resr["N_trough"] < 0.5 * N0) | (N30 < 0.7 * np.maximum(Nc30, 1e-9))

    def frac(mask):
        if mask.sum() == 0:
            return {"n": 0, "closure_90d": float("nan"), "escape_90d": float("nan"),
                    "H_suppressed_90d": float("nan"), "N_toxic_frac": float("nan")}
        return {"n": int(mask.sum()),
                "closure_90d": float(mmr["closure"][mask].mean()),
                "escape_90d": float(mmr["L_take"][mask].mean()),
                "H_suppressed_90d": float(mmr["H_supp"][mask].mean()),
                "N_toxic_frac": float(toxr[mask].mean())}

    results["random_dual_stratified"] = {
        "all": frac(np.ones(len(Pr["K"]), dtype=bool)),
        "eff2_eq_0_bin": frac(Pr["eff2"] < 0.05),
        "eff2_0.05_0.3": frac((Pr["eff2"] >= 0.05) & (Pr["eff2"] < 0.3)),
        "eff2_0.3_0.6": frac((Pr["eff2"] >= 0.3) & (Pr["eff2"] < 0.6)),
        "eff2_0.6_0.9": frac(Pr["eff2"] >= 0.6),
        "eff2_ge_0.9_bin": frac(Pr["eff2"] >= 0.85),
        "sched_7d": frac(Pr["sched"] == 0),
        "sched_14d": frac(Pr["sched"] == 1),
        "sched_cont": frac(Pr["sched"] == 2),
        "sched_5on2off": frac(Pr["sched"] == 3),
        "sched_7on7off": frac(Pr["sched"] == 4),
        "sched_cont_eff2_ge06": frac((Pr["sched"] == 2) & (Pr["eff2"] >= 0.6)),
        "sched_cont_eff2_lt03": frac((Pr["sched"] == 2) & (Pr["eff2"] < 0.3)),
        "sched_5on2off_eff2_ge06": frac((Pr["sched"] == 3) & (Pr["eff2"] >= 0.6)),
        "alt_ge04_eff2_ge06": frac((Pr["alt"] >= 0.4) & (Pr["eff2"] >= 0.6)),
        "alt_ge04_eff2_lt03": frac((Pr["alt"] >= 0.4) & (Pr["eff2"] < 0.3)),
    }
    # 随机抽样敏感性（Spearman）
    y_close = mmr["closure"].astype(float)
    y_esc = mmr["L_take"].astype(float)
    y_tox = toxr.astype(float)
    sens = {}
    for pname in ["K", "n", "u_L", "u_N", "alt", "c_L", "mu", "eff2", "sched"]:
        x = Pr[pname].astype(float)
        rc, _ = spearmanr(x, y_close)
        re_, _ = spearmanr(x, y_esc)
        rt, _ = spearmanr(x, y_tox)
        sens[pname] = {"spearman_closure_90d": float(rc),
                       "spearman_escape_90d": float(re_),
                       "spearman_N_toxic": float(rt)}
    results["sensitivity_spearman_dual_random"] = sens

    # ---- 扫描 F：按 eff2 分组（单药 vs 双药） ----
    Pf, resf = stored["F_eff2_sched_K_alt_grid"]
    mmf = metrics_from_snap(resf, idx90)
    N30f = resf["N"][SNAP_DAYS.index(30)]; Nc30f = resf["Nc"][SNAP_DAYS.index(30)]
    toxf = (resf["N_trough"] < 0.5 * N0) | (N30f < 0.7 * np.maximum(Nc30f, 1e-9))
    results["scanF_by_eff2"] = {}
    for e in [0.0, 0.3, 0.6, 0.9]:
        msk = Pf["eff2"] == e
        results["scanF_by_eff2"][str(e)] = {
            "n": int(msk.sum()),
            "closure_90d": float(mmf["closure"][msk].mean()),
            "escape_90d": float(mmf["L_take"][msk].mean()),
            "H_suppressed_90d": float(mmf["H_supp"][msk].mean()),
            "N_toxic_frac": float(toxf[msk].mean()),
            "H_mean_90d": float(mmf["H"][msk].mean()),
            "L_mean_90d": float(mmf["L"][msk].mean()),
        }
    # 扫描 F：按给药方式 × eff2（K=0.15, alt=0.2 切片）
    results["scanF_sched_x_eff2_K015_alt02"] = {}
    for s in [0, 1, 2, 3, 4]:
        for e in [0.0, 0.3, 0.6, 0.9]:
            msk = (Pf["sched"] == s) & (Pf["eff2"] == e) & (Pf["K"] == 0.15) & (Pf["alt"] == 0.2)
            results["scanF_sched_x_eff2_K015_alt02"][f"sched{s}_eff2_{e}"] = {
                "n": int(msk.sum()),
                "closure_90d": float(mmf["closure"][msk].mean()) if msk.sum() else float("nan"),
                "escape_90d": float(mmf["L_take"][msk].mean()) if msk.sum() else float("nan"),
                "N_toxic_frac": float(toxf[msk].mean()) if msk.sum() else float("nan"),
            }
    # 扫描 F：K × alt 热图数据（持续给药，eff2=0 vs 0.6）
    results["scanF_heatmap_cont"] = {}
    for e in [0.0, 0.6]:
        for K in [0.05, 0.15, 0.30]:
            for a in [0.0, 0.10, 0.20, 0.40]:
                msk = (Pf["sched"] == 2) & (Pf["eff2"] == e) & (Pf["K"] == K) & (Pf["alt"] == a)
                results["scanF_heatmap_cont"][f"eff2_{e}_K_{K}_alt_{a}"] = {
                    "n": int(msk.sum()),
                    "closure_90d": float(mmf["closure"][msk].mean()) if msk.sum() else float("nan"),
                    "escape_90d": float(mmf["L_take"][msk].mean()) if msk.sum() else float("nan"),
                }

    # ---- 扫描 G：eff2 曲线（K=0.15, alt=0.2，持续 vs 5on2off） ----
    Pg, resg = stored["G_eff2_fine_sweep"]
    mmg = metrics_from_snap(resg, idx90)
    N30g = resg["N"][SNAP_DAYS.index(30)]; Nc30g = resg["Nc"][SNAP_DAYS.index(30)]
    toxg = (resg["N_trough"] < 0.5 * N0) | (N30g < 0.7 * np.maximum(Nc30g, 1e-9))
    results["scanG_eff2_curve_K015_alt02"] = {}
    for s in [2, 3]:
        for e in [0.0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.9]:
            msk = (Pg["sched"] == s) & (Pg["eff2"] == e) & (Pg["K"] == 0.15) & (Pg["alt"] == 0.2)
            results["scanG_eff2_curve_K015_alt02"][f"sched{s}_eff2_{e}"] = {
                "n": int(msk.sum()),
                "closure_90d": float(mmg["closure"][msk].mean()) if msk.sum() else float("nan"),
                "escape_90d": float(mmg["L_take"][msk].mean()) if msk.sum() else float("nan"),
                "N_toxic_frac": float(toxg[msk].mean()) if msk.sum() else float("nan"),
            }
    # 扫描 G：按 eff2 分组（全部 K/alt/给药方式）
    results["scanG_by_eff2"] = {}
    for e in [0.0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.9]:
        msk = Pg["eff2"] == e
        results["scanG_by_eff2"][str(e)] = {
            "n": int(msk.sum()),
            "closure_90d": float(mmg["closure"][msk].mean()),
            "escape_90d": float(mmg["L_take"][msk].mean()),
            "N_toxic_frac": float(toxg[msk].mean()),
        }

    # ---- 扫描 H：慢生长检验 ----
    Ph, resh = stored["H_slow_growth_check"]
    mmh = metrics_from_snap(resh, idx90)
    N30h = resh["N"][SNAP_DAYS.index(30)]; Nc30h = resh["Nc"][SNAP_DAYS.index(30)]
    toxh = (resh["N_trough"] < 0.5 * N0) | (N30h < 0.7 * np.maximum(Nc30h, 1e-9))
    results["scanH_slow_growth"] = {}
    for rs in [1.0, 0.25]:
        for e in [0.0, 0.6, 0.9]:
            msk = (Ph["r_scale"] == rs) & (Ph["eff2"] == e)
            results["scanH_slow_growth"][f"rscale_{rs}_eff2_{e}"] = {
                "n": int(msk.sum()),
                "closure_90d": float(mmh["closure"][msk].mean()),
                "escape_90d": float(mmh["L_take"][msk].mean()),
                "N_toxic_frac": float(toxh[msk].mean()),
            }
    # 慢生长下按给药方式分层（持续 vs 7天）
    results["scanH_by_sched"] = {}
    for rs in [1.0, 0.25]:
        for s in [2, 0]:
            for e in [0.0, 0.9]:
                msk = (Ph["r_scale"] == rs) & (Ph["sched"] == s) & (Ph["eff2"] == e)
                results["scanH_by_sched"][f"rscale_{rs}_sched{s}_eff2_{e}"] = {
                    "n": int(msk.sum()),
                    "closure_90d": float(mmh["closure"][msk].mean()),
                    "escape_90d": float(mmh["L_take"][msk].mean()),
                }

    # ---- 扫描 I：beta_N 敏感性（新两难是否存在） ----
    Pi, resi = stored["I_betaN_sensitivity"]
    mmi = metrics_from_snap(resi, idx90)
    N30i = resi["N"][SNAP_DAYS.index(30)]; Nc30i = resi["Nc"][SNAP_DAYS.index(30)]
    toxi = (resi["N_trough"] < 0.5 * N0) | (N30i < 0.7 * np.maximum(Nc30i, 1e-9))
    results["scanI_betaN"] = {}
    for b in [0.0, 0.15, 0.30, 0.60]:
        msk = Pi["beta_N"] == b
        results["scanI_betaN"][str(b)] = {
            "n": int(msk.sum()),
            "closure_90d": float(mmi["closure"][msk].mean()),
            "escape_90d": float(mmi["L_take"][msk].mean()),
            "N_toxic_frac": float(toxi[msk].mean()),
            "N_trough_mean": float(resi["N_trough"][msk].mean()),
        }
    results["scanI_betaN_by_sched"] = {}
    for b in [0.0, 0.15, 0.30, 0.60]:
        for s in [2, 3]:
            msk = (Pi["beta_N"] == b) & (Pi["sched"] == s)
            results["scanI_betaN_by_sched"][f"betaN_{b}_sched{s}"] = {
                "n": int(msk.sum()),
                "closure_90d": float(mmi["closure"][msk].mean()),
                "N_toxic_frac": float(toxi[msk].mean()),
            }

    with open(os.path.join(OUTDIR, "results_dual.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results_dual.json; total dual =", total_n)

    # 保存绘图用数据
    np.savez(os.path.join(OUTDIR, "scan_data_dual.npz"),
             F_K=Pf["K"], F_eff2=Pf["eff2"], F_sched=Pf["sched"], F_alt=Pf["alt"],
             F_closure90=mmf["closure"], F_escape90=mmf["L_take"],
             F_H90=mmf["H"], F_L90=mmf["L"], F_toxic=toxf,
             G_eff2=Pg["eff2"], G_K=Pg["K"], G_alt=Pg["alt"], G_sched=Pg["sched"],
             G_closure90=mmg["closure"], G_escape90=mmg["L_take"], G_toxic=toxg,
             R2_K=Pr["K"], R2_eff2=Pr["eff2"], R2_sched=Pr["sched"], R2_alt=Pr["alt"],
             R2_closure90=mmr["closure"], R2_escape90=mmr["L_take"], R2_toxic=toxr,
             R2_H90=mmr["H"], R2_L90=mmr["L"],
             I_betaN=Pi["beta_N"], I_eff2=Pi["eff2"], I_sched=Pi["sched"], I_K=Pi["K"],
             I_closure90=mmi["closure"], I_escape90=mmi["L_take"], I_toxic=toxi,
             I_Ntrough=resi["N_trough"])
    print("WROTE scan_data_dual.npz")
    return results, stored


if __name__ == "__main__":
    main()
