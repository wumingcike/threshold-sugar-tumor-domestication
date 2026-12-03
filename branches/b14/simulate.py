"""
b14: v23 滴定 (N 反馈, b05 最优规则) + v09 递送联合
================================================================================
定位: “假说 + 计算建模”, 不是疗效证实, 不是临床指南。
父版本: v23 (滴定) + v09 (降毒递送); 方法学父分支: b05 (滴定规则与稳健性)。
本分支只改一件事, 其余逐字复用 b05/v23:
  把 N 反馈滴定 (b05 最优规则: 按画像 M, A/E=1.15, B/C/D/F=1.40, 激进步长 2 级)
  与 v09 递送 (R=4: E_T=2, E_N=0.5; R=10: E_T=5, E_N=0.5) 联合。

模型基础: 与 v23/b05/round4 逐字一致 —— R_H=0.9/d, R_L=0.45/d,
  R_N=0.40/d; Hill 阈值 K、替代燃料 alt、H->L 突变 mu; 三药
  (糖 + 自噬 + FAO); 毒性 = (30 天内 N 谷值 < f1*N0) 或 (N30 < f2*对照 N30);
  闭环 = 90/180 天 H<0.15 且 <0.3x对照、且 L 未接管; 给药持续或 5给2停。
  画像 A-F 参数逐字取自 round4 PROFILES; 随机抽样采样框与 v4/v23/b05 相同:
  K~logU(0.05,1.0)、n~U(2,8)、u_L~U(0.10,0.60)、u_N~U(0.05,0.60)、
  alt~U(0,0.80)、c_L~U(0.5,1.5)、mu~logU(1e-5,1e-2), 每画像每臂 500 次,
  同批患者 (seed 20261206, 与 b05/v23 同批) 作配对比较。

递送模块 [V09-1, 逐字复用 v09]:
  dC_H/dt = E_T*S - k_c*C_H; dC_L/dt = u_L*E_T*S - k_c*C_L;
  dC_N/dt = u_N*E_N*S - k_c*C_N。
  R=4 (E_T=2, E_N=0.5): 转运体选择性档上限, 唯一有文献量级支撑的档
  (FDG 肿瘤/肝 SUV 比约 2-5 倍, paper_full.md §2.11)。
  R=10 (E_T=5, E_N=0.5): 前药下限档, 未见针对本假说分子的公开数据,
  按假设处理。两档共用 E_N=0.5 —— 这是有意的控制: R=4 与 R=10 只差
  E_T, 因此两档之差只量 E_T (肿瘤富集) 的边际贡献, E_N 的贡献由
  R=1->R=4 的跳变量出。v09 已证真正的第一变量是 E_N 不是 R,
  本分支不重复扫 E_N, 只在联合框架下验证该结论是否仍然成立
  (R=4->R=10 若几乎不动, 即 E_T 边际递减的证据)。

滴定规则 [b05 rule_N, 逐字复用]:
  N 反馈 (毒性反馈): q = 本周 N 最小值 / 毒性线 (f1*N0); q<1.10 暂停;
  q<M 下调; q>M+0.45 上调; 其余维持; 激进步长 2 级; 暂停后按周末
  当前 N 值 q_now>=1.25 从 0.5 恢复, 刚恢复者当周豁免再调整。
  M 按画像取 v23/b05 推荐值: A/E=1.15, B/C/D/F=1.40。
  剂量水平 LEVELS=[0, 0.5, 0.75, 1.0, 1.25, 1.5], 起始 1.0, 三药同乘。
  补充臂 (仅 A 画像, 敏感性, 非主比较): H 反馈 (v23 原样) + 递送 R4/R10,
  因为 v23 里 A 画像 H 反馈 50.2% 是单滴定的最好数字, 不测它会漏掉
  A 画像的联合最优; 报告中明确标注为补充, 不计入主结论。

稳健性扰动 [b05 S3 原样, 只取任务点名的两项]:
  - delay1wk: 决策用上一周的测量; 第一周尚无历史测量时剂量维持起始值。
  - monthly: 评估间隔从 7 天改为 28 天, 期间剂量不变。
  扰动只改变“测得的”信号, 不改变真实 ODE 状态与毒性判据。
  问: 递送是否让滴定更抗扰动 —— 毒性基数低了, 延迟的毒性代价是否变小。
  判据: 联合臂的扰动掉幅 (pp) 是否小于单滴定臂的掉幅, 且扰动后绝对值
  是否仍高于单项。

实验设计:
  S1 主比较: 9 臂 x 6 画像 x 500 = 27,000 次。
    固定臂 (6): 持续/5给2停 x R1/R4/R10 (R1 = 无递送)。
    滴定臂 (3): titr_N x R1/R4/R10。
    补充: A 画像 H 反馈 x R4/R10 = 1,000 次。
  S2 稳健性: titr_N x R1/R4/R10 x {delay1wk, monthly} x 6 画像 x 500
    = 18,000 次。扰动种子按画像/臂固定 (pert_seed), 可复现。
  S3 确定性网格: K {0.05, 0.15, 0.30} x alt {0, 0.1, 0.2}, 每画像标准参数,
    4 臂 (titr_N R1, titr_N R4, titr_N R10, fixed_5on2off R4) x 6 画像 x 9 格
    = 216 次。问: K=0.05 毒角落联合是否仍全灭 (v09 解析式 E_N*=K/(u_N*S0)
    预言: 网格 u_N=0.20 时 K=0.05 需 E_N<=0.25, R4/R10 的 E_N=0.5 不够)。
  合计 46,216 次。
  统计口径: 每臂 n=500, 比例标准误约 2.2pp; 小于 ~4pp 的差值与零无异。
  验证: S1 的 titr_N R1 与固定 R1 臂应与 b05 S1 逐数一致; fixed_5on2off
    R4/R10 应与 v09 G2 (n=200, 不同种子) 在抽样误差 (~±5pp) 内一致;
    偏差 >0.5pp (b05) 即停下检查。

作者: 分支研究员 b14; 日期: 2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数 (与 v4/v23/b05 一致) ----------------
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

LEVELS = np.array([0.0, 0.5, 0.75, 1.0, 1.25, 1.5])
START_IDX = 3  # 1.0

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

# v23/b05 推荐的按画像裕度目标: M140 配 B/C/D/F, M115 配 A/E
MARGIN_BY_PROFILE = {"A": 1.15, "B": 1.40, "C": 1.40,
                     "D": 1.40, "E": 1.15, "F": 1.40}

# v09 递送档 (E_T, E_N, R); R4 与 R10 共用 E_N=0.5, 只差 E_T
DELIVERY = {
    "R1": dict(E_T=1.0, E_N=1.0, R=1.0, mech="无递送"),
    "R4": dict(E_T=2.0, E_N=0.5, R=4.0, mech="转运体选择性上限 (a)"),
    "R10": dict(E_T=5.0, E_N=0.5, R=10.0, mech="前药下限 (b)"),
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


def simulate_batch(P, bp, titration=None, perturb=None):
    """向量化 Euler 积分 (180 天), ODE 与 b05/v23 逐字一致, 仅加 [V09-1] 递送。

    P 另含 E_T / E_N (标量或数组; 缺省为 1)。递送只改糖药摄取项:
      CH += DT*(E_T*S - k_c*CH); CL += DT*(u_L*E_T*S - k_c*CL);
      CN += DT*(u_N*E_N*S - k_c*CN)。第二/三药暴露不受 E_T/E_N 影响。
    titration: None 或 {"kind": "tox"|"H", "step": 2, "margin": M,
      "pause_q": 1.10, "resume_q": 1.25, "down_q_H": 1.25} (b05 原样)。
    perturb: None 或 {"noise": 0.0, "delay_evals": 0/1,
      "interval_days": 7/28, "seed": int} (b05 原样; 本分支只用 delay/monthly)。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
    E_T = np.broadcast_to(np.asarray(P.get("E_T", 1.0), dtype=float), (m,))
    E_N = np.broadcast_to(np.asarray(P.get("E_N", 1.0), dtype=float), (m,))
    eff_a0 = P["eff_auto"] * bp.get("eff_scale", 1.0)
    eff_f0 = P["eff_fao"] * bp.get("eff_scale", 1.0)
    sched = P["sched"].astype(int)
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = R_H * rs; rL = R_L * rs; rN = R_N * rs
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

    is_titr = titration is not None
    dose_idx = np.full(m, START_IDX, dtype=int)
    dose_mult = np.ones(m)
    Nmin_period = N.copy()
    ever_paused = np.zeros(m, dtype=bool)
    dose_sum = np.zeros(m)
    T_line = bp.get("tox_f1", 0.50) * N0

    pert = perturb or {}
    noise = float(pert.get("noise", 0.0))
    delay_evals = int(pert.get("delay_evals", 0))
    interval_days = int(pert.get("interval_days", 7))
    eval_every = int(round(interval_days / DT))
    prng = np.random.default_rng(pert.get("seed", 0)) if (
        noise > 0 or delay_evals > 0 or interval_days != 7) else None
    hist_q, hist_qnow, hist_H = [], [], []

    for step in range(1, NSTEP + 1):
        t = step * DT
        if is_titr and step % eval_every == 0:
            q_true = Nmin_period / max(T_line, 1e-9)
            q_now_true = N / max(T_line, 1e-9)
            H_true = H.copy()
            if prng is not None and noise > 0:
                q_m = q_true * (1.0 + prng.uniform(-noise, noise, m))
                q_now_m = q_now_true * (1.0 + prng.uniform(-noise, noise, m))
                H_m = np.maximum(
                    H_true * (1.0 + prng.uniform(-noise, noise, m)), 0.0)
            else:
                q_m, q_now_m, H_m = q_true, q_now_true, H_true
            hist_q.append(q_m); hist_qnow.append(q_now_m); hist_H.append(H_m)
            use_idx = len(hist_q) - 1 - delay_evals
            if use_idx < 0:
                pass
            else:
                q = hist_q[use_idx]
                q_now = hist_qnow[use_idx]
                H_sig = hist_H[use_idx]
                step_n = titration["step"]
                kind = titration["kind"]
                paused_now = dose_idx == 0
                resume = paused_now & (q_now >= titration["resume_q"])
                dose_idx = np.where(resume, 1, dose_idx)
                still_paused = paused_now & (~resume)
                active = (~still_paused) & (~resume)
                do_pause = active & (q < titration["pause_q"])
                if kind == "tox":
                    M = titration["margin"]
                    do_down = active & (~do_pause) & (q < M)
                    do_up = active & (~do_pause) & (~do_down) & (q > M + 0.45)
                elif kind == "H":
                    do_down_safe = active & (~do_pause) & (q < titration["down_q_H"])
                    do_up = active & (~do_pause) & (~do_down_safe) & (H_sig > 0.15)
                    do_down = active & (~do_pause) & (~do_down_safe) & (H_sig < 0.05)
                    do_down = do_down_safe | do_down
                else:
                    raise ValueError(f"unknown titration kind {kind}")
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
        if is_titr:
            on = dose_mult > 0
            S_target = np.where(on, dose_mult * S0, 0.0)
            S_cur = np.where(on, S_target, S_cur * np.exp(-k_elim * DT))
            eff_a = np.where(on, eff_a0 * dose_mult, 0.0)
            eff_f = np.where(on, eff_f0 * dose_mult, 0.0)
            E2a = E2a + (DT / TAU2) * (eff_a - E2a)
            E2f = E2f + (DT / TAU2) * (eff_f - E2f)
        else:
            on = sched_on(t, sched)
            S_cur = np.where(on, S0, S_cur * np.exp(-k_elim * DT))
            E2a = E2a + (DT / TAU2) * (np.where(on, eff_a0, 0.0) - E2a)
            E2f = E2f + (DT / TAU2) * (np.where(on, eff_f0, 0.0) - E2f)
        # [V09-1] 递送: 肿瘤侧 xE_T, 正常侧 xE_N
        CH += DT * (E_T * S_cur - K_C * CH)
        CL += DT * (uL * E_T * S_cur - K_C * CL)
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


def metrics(res, bp, day):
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


def summarise(name, res, bp):
    out = {"scan": name, "n": int(len(res["H"][0]))}
    for day in (90, 180):
        mm = metrics(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
    out["N_trough_mean"] = float(res["N_trough"].mean())
    out["N_180_mean"] = float(res["N"][SNAP_DAYS.index(180)].mean())
    if "mean_dose_mult" in res:
        out["mean_dose_mult"] = float(res["mean_dose_mult"].mean())
        out["ever_paused_frac"] = float(res["ever_paused"].mean())
    return out


def build_profile_random(profile_key, n=500, seed=20261206):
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


def titration_for(profile_key, kind):
    base = dict(step=2, pause_q=1.10, resume_q=1.25, down_q_H=1.25)
    if kind == "tox":
        return dict(base, kind="tox", margin=MARGIN_BY_PROFILE[profile_key])
    if kind == "H":
        return dict(base, kind="H")
    raise ValueError(kind)


# 固定给药: (sched_code, S0, eff_scale); 2=持续, 3=5给2停
FIXED_SCHEDS = {"fixed_cont": dict(sched=2, S0=1.0, eff_scale=1.0),
                "fixed_5on2off": dict(sched=3, S0=1.0, eff_scale=1.0)}

PERTURBATIONS = [
    ("delay1wk", dict(noise=0.0, delay_evals=1, interval_days=7)),
    ("monthly", dict(noise=0.0, delay_evals=0, interval_days=28)),
]
PROF_OFF = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}
DELIV_IDX = {"R1": 0, "R4": 1, "R10": 2}


def run_arm(profile_key, base_P, delivery_key="R1", titration=None,
            fixed=None, perturb=None):
    prof = PROFILES[profile_key]
    bp = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
          "k_elim": K_ELIM_STD * prof["k_elim_factor"],
          "S0": fixed.get("S0", 1.0) if fixed else 1.0,
          "r_scale": prof["r_scale"],
          "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}
    if fixed:
        bp["eff_scale"] = fixed.get("eff_scale", 1.0)
    d = DELIVERY[delivery_key]
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]),
                         fixed["sched"] if fixed else 2, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), d["E_T"])
    P["E_N"] = np.full(len(base_P["K"]), d["E_N"])
    res = simulate_batch(P, bp, titration=titration, perturb=perturb)
    return summarise("", res, bp)


def pert_seed(profile_key, delivery_key, pert_name):
    pi = [p[0] for p in PERTURBATIONS].index(pert_name)
    return 81000 + PROF_OFF[profile_key] * 100 + DELIV_IDX[delivery_key] * 10 + pi


def main():
    results = {"branch": "b14", "parent_versions": ["v23", "v09"],
               "method_parent": "b05",
               "margin_by_profile": MARGIN_BY_PROFILE,
               "delivery": DELIVERY}
    total = 0

    # ---------- S1: 主比较 9 臂 x 6 画像 x 500 ----------
    results["S1_profiles"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        results["S1_profiles"][pk] = {}
        for sched_key, fixed in FIXED_SCHEDS.items():
            for dk in ["R1", "R4", "R10"]:
                arm = f"{sched_key}_{dk}"
                s = run_arm(pk, base_P, delivery_key=dk, fixed=fixed)
                results["S1_profiles"][pk][arm] = s
                total += s["n"]
                print(f"[S1 {pk} {arm}] tol90={s['tolerable_closure_90d']:.3f} "
                      f"clo90={s['closure_90d']:.3f} esc90={s['escape_90d']:.3f} "
                      f"tox={s['N_toxic_frac']:.3f} tol180={s['tolerable_closure_180d']:.3f}",
                      flush=True)
        for dk in ["R1", "R4", "R10"]:
            arm = f"titr_N_{dk}"
            s = run_arm(pk, base_P, delivery_key=dk,
                        titration=titration_for(pk, "tox"))
            results["S1_profiles"][pk][arm] = s
            total += s["n"]
            print(f"[S1 {pk} {arm}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"clo90={s['closure_90d']:.3f} esc90={s['escape_90d']:.3f} "
                  f"tox={s['N_toxic_frac']:.3f} tol180={s['tolerable_closure_180d']:.3f} "
                  f"dose={s.get('mean_dose_mult', float('nan')):.2f} "
                  f"paused={s.get('ever_paused_frac', float('nan')):.2f}",
                  flush=True)
        if pk == "A":
            # 补充臂 (敏感性, 非主比较): A 画像 H 反馈 + 递送
            for dk in ["R4", "R10"]:
                arm = f"titr_H_{dk}"
                s = run_arm(pk, base_P, delivery_key=dk,
                            titration=titration_for(pk, "H"))
                results["S1_profiles"][pk][arm] = s
                total += s["n"]
                print(f"[S1-suppl A {arm}] tol90={s['tolerable_closure_90d']:.3f} "
                      f"clo90={s['closure_90d']:.3f} esc90={s['escape_90d']:.3f} "
                      f"tox={s['N_toxic_frac']:.3f} tol180={s['tolerable_closure_180d']:.3f} "
                      f"dose={s.get('mean_dose_mult', float('nan')):.2f}",
                      flush=True)

    # ---------- 验证 1: 与 b05 S1 逐数对照 (同批患者, 同代码路径) ----------
    b05_ref = json.load(open(os.path.join(
        os.path.dirname(OUTDIR), "b05", "results.json"), encoding="utf-8"))
    val = {}
    maxdiff = 0.0
    arm_map = {"fixed_cont_R1": "fixed_cont", "fixed_5on2off_R1": "fixed_5on2off",
               "titr_N_R1": "rule_N"}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        for my_arm, b05_arm in arm_map.items():
            ref = b05_ref["S1_profiles"][pk][b05_arm]["tolerable_closure_90d"]
            got = results["S1_profiles"][pk][my_arm]["tolerable_closure_90d"]
            d = abs(got - ref)
            maxdiff = max(maxdiff, d)
            val[f"{pk}_{my_arm}"] = {"b05_reported": ref, "b14_reproduced": got,
                                     "abs_diff": d}
    results["validation_vs_b05"] = {"max_abs_diff_tol90": maxdiff,
                                    "per_arm": val,
                                    "pass_threshold_pp": 0.5,
                                    "passed": bool(maxdiff <= 0.005)}
    print(f"[validation vs b05] max abs diff tol90 = {maxdiff:.4f} "
          f"passed={maxdiff <= 0.005}", flush=True)

    # ---------- 验证 2: 与 v09 G2 交叉核对 (不同种子 n=200, 只要求抽样误差内) ----------
    results["validation_vs_v09_note"] = (
        "v09 G2 为 n=200、种子 20261203 的另一批患者, 与本分支 n=500、"
        "种子 20261206 的同批患者不可逐数对照; 核对口径为抽样误差内 "
        "(~±5pp)。v09 报告表 3.3 的 5给2停可耐受闭环: R4 A 50.5/B 54.0/"
        "C 45.0/D 57.0/E 42.0/F 59.0; R10 A 50.5/B 70.0/C 68.0/D 65.5/"
        "E 54.0/F 74.5。本分支 S1 的 fixed_5on2off_R4/R10 见 S1_profiles, "
        "逐画像差值在 S1_vs_v09_crosscheck 中列出。")
    cross = {}
    v09_5on2 = {"R4": {"A": 0.505, "B": 0.540, "C": 0.450, "D": 0.570,
                       "E": 0.420, "F": 0.590},
                "R10": {"A": 0.505, "B": 0.700, "C": 0.680, "D": 0.655,
                        "E": 0.540, "F": 0.745}}
    for dk in ["R4", "R10"]:
        for pk in ["A", "B", "C", "D", "E", "F"]:
            ref = v09_5on2[dk][pk]
            got = results["S1_profiles"][pk][f"fixed_5on2off_{dk}"]["tolerable_closure_90d"]
            cross[f"{pk}_{dk}"] = {"v09_reported_n200": ref,
                                   "b14_n500": got, "diff_pp": (got - ref) * 100.0}
    results["S1_vs_v09_crosscheck"] = cross
    maxcross = max(abs(v["diff_pp"]) for v in cross.values())
    print(f"[crosscheck vs v09] max |diff| = {maxcross:.1f}pp", flush=True)

    # ---------- S2: 稳健性 titr_N x R1/R4/R10 x {delay1wk, monthly} ----------
    results["S2_robustness"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        results["S2_robustness"][pk] = {}
        for dk in ["R1", "R4", "R10"]:
            results["S2_robustness"][pk][f"titr_N_{dk}"] = {}
            for pert_name, pert_spec in PERTURBATIONS:
                pert = dict(pert_spec)
                pert["seed"] = pert_seed(pk, dk, pert_name)
                s = run_arm(pk, base_P, delivery_key=dk,
                            titration=titration_for(pk, "tox"), perturb=pert)
                results["S2_robustness"][pk][f"titr_N_{dk}"][pert_name] = s
                total += s["n"]
                print(f"[S2 {pk} titr_N_{dk} {pert_name}] "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"clo90={s['closure_90d']:.3f} esc90={s['escape_90d']:.3f} "
                      f"tox={s['N_toxic_frac']:.3f} tol180={s['tolerable_closure_180d']:.3f}",
                      flush=True)

    # S2 汇总: 六画像平均可耐受闭环 90 天及掉幅
    summ = {}
    for dk in ["R1", "R4", "R10"]:
        arm = f"titr_N_{dk}"
        clean = float(np.mean(
            [results["S1_profiles"][pk][arm]["tolerable_closure_90d"]
             for pk in ["A", "B", "C", "D", "E", "F"]]))
        clean_tox = float(np.mean(
            [results["S1_profiles"][pk][arm]["N_toxic_frac"]
             for pk in ["A", "B", "C", "D", "E", "F"]]))
        summ[arm] = {"clean_mean_tol90": clean, "clean_mean_tox": clean_tox,
                     "perturbations": {}}
        for pert_name, _ in PERTURBATIONS:
            vals = [results["S2_robustness"][pk][arm][pert_name]
                    ["tolerable_closure_90d"] for pk in ["A", "B", "C", "D", "E", "F"]]
            toxs = [results["S2_robustness"][pk][arm][pert_name]
                    ["N_toxic_frac"] for pk in ["A", "B", "C", "D", "E", "F"]]
            m = float(np.mean(vals))
            summ[arm]["perturbations"][pert_name] = {
                "mean_tol90": m, "drop_pp_vs_clean": (m - clean) * 100.0,
                "mean_tox": float(np.mean(toxs)),
                "tox_rise_pp_vs_clean": (float(np.mean(toxs)) - clean_tox) * 100.0,
                "per_profile_tol90": {pk: results["S2_robustness"][pk][arm]
                                      [pert_name]["tolerable_closure_90d"]
                                      for pk in ["A", "B", "C", "D", "E", "F"]},
                "per_profile_tox": {pk: results["S2_robustness"][pk][arm]
                                    [pert_name]["N_toxic_frac"]
                                    for pk in ["A", "B", "C", "D", "E", "F"]}}
    results["S2_summary_mean_tol90"] = summ

    # ---------- S3: 确定性网格 K x alt ----------
    results["S3_grid_K_alt"] = {}
    grid_arms = [("titr_N_R1", dict(delivery_key="R1",
                                    titration_kind="tox")),
                 ("titr_N_R4", dict(delivery_key="R4",
                                     titration_kind="tox")),
                 ("titr_N_R10", dict(delivery_key="R10",
                                      titration_kind="tox")),
                 ("fixed_5on2off_R4", dict(delivery_key="R4",
                                            titration_kind=None))]
    for pk in ["A", "B", "C", "D", "E", "F"]:
        results["S3_grid_K_alt"][pk] = {}
        for K in [0.05, 0.15, 0.30]:
            for alt in [0.0, 0.1, 0.2]:
                base_P = {"K": np.array([K]), "n": np.array([4.0]),
                          "u_L": np.array([0.30]), "u_N": np.array([0.20]),
                          "alt": np.array([alt]), "c_L": np.array([1.0]),
                          "mu": np.array([1e-3])}
                cell = {}
                for arm_name, spec in grid_arms:
                    if spec["titration_kind"]:
                        s = run_arm(pk, base_P, delivery_key=spec["delivery_key"],
                                    titration=titration_for(pk, spec["titration_kind"]))
                    else:
                        s = run_arm(pk, base_P, delivery_key=spec["delivery_key"],
                                    fixed=FIXED_SCHEDS["fixed_5on2off"])
                    cell[arm_name] = {k: s[k] for k in
                                      ("closure_90d", "tolerable_closure_90d",
                                       "escape_90d", "N_toxic_frac",
                                       "closure_180d", "tolerable_closure_180d")}
                    total += 1
                results["S3_grid_K_alt"][pk][f"K{K}_alt{alt}"] = cell
        print(f"[grid {pk} done]", flush=True)

    results["total_simulations_b14"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b14 =", total)


if __name__ == "__main__":
    main()
