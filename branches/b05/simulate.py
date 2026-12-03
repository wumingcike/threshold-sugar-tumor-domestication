"""
b05: v23 的滴定规则与稳健性 (titration rules & robustness)
================================================================================
定位: “假说 + 计算建模”, 不是疗效证实, 不是临床指南。
父版本: v23 (个体化剂量滴定)。本分支只改两件事, 其余逐字复用 v23:
  (1) 增加第三种滴定规则 H+N 双反馈 (dual feedback);
  (2) 在最优规则 (及另两条规则作对照) 上加现实扰动: 测量噪声、
      一周延迟、每月测一次 (而非每周)。

模型基础: 与 v23 / round4 (v4) 逐字一致 —— R_H=0.9/d, R_L=0.45/d,
  R_N=0.40/d; Hill 阈值 K、替代燃料 alt、H->L 突变 mu; 三药
  (糖 + 自噬 + FAO); 毒性 = (30 天内 N 谷值 < f1*N0) 或 (N30 < f2*对照 N30);
  闭环 = 90/180 天 H<0.15 且 <0.3x对照、且 L 未接管; 给药持续或 5给2停。
  画像 A-F 参数逐字取自 round4 PROFILES; 随机抽样采样框与 v4/v23 相同:
  K~logU(0.05,1.0)、n~U(2,8)、u_L~U(0.10,0.60)、u_N~U(0.05,0.60)、
  alt~U(0,0.80)、c_L~U(0.5,1.5)、mu~logU(1e-5,1e-2), 每画像每臂 500 次。

三条滴定规则 (全部激进步长 2 级; v23 已证激进全面胜温和, 故三条规则
一律取激进, 不给任何一条规则留步长借口):
  (a) H 反馈 (rule_H): v23 原样。H>0.15 上调; H<0.05 下调; 其余维持;
      安全覆盖 q<1.10 暂停、q<1.25 下调 (不管 H 多高)。
  (b) N 反馈 (rule_N): v23 毒性反馈滴定原样, 裕度目标 M 按画像取 v23
      推荐值 —— A/E 用 M=1.15, B/C/D/F 用 M=1.40 (v23 第 2.4 节:
      M140 只对 B/C/D/F 胜出, 对 A/E 反而更差; 没有放之四海的 M)。
      q = 本周 N 最小值 / 毒性线 (f1*N0); q<1.10 暂停; q<M 下调;
      q>M+0.45 上调; 其余维持。暂停后按周末当前 N 值 q_now>=1.25
      从 0.5 恢复, 刚恢复者当周豁免再调整 (v23 第 1.4 节的两处修正)。
  (c) H+N 双反馈 (rule_dual_cons, 本分支主规则): “共识才动 + 安全硬线”。
      暂停/恢复与 (a)(b) 相同; 安全覆盖 q<1.25 下调 (不管 H)。
      其余情况下只有两路信号同向才调剂量: 上调须 H>0.15 且 q>M+0.45
      同时成立; 下调须 H<0.05 且 q<M 同时成立; 信号冲突或任一信号
      处在维持带时维持剂量。设计意图: 单一信号 (尤其 H) 对 L 逃逸
      是盲的 (v23 第 2.5 节), 共识规则用“不动”对冲单信号误判。
      另设保守型变体 (rule_dual_consrv, 定义敏感性): 上调仍须双信号
      同意, 下调任一信号同意即下调 (H<0.05 或 q<M)——“加量保守、
      减量积极”。两变体同跑, 结论是否依赖双反馈的具体定义一目了然。
  剂量水平 LEVELS=[0, 0.5, 0.75, 1.0, 1.25, 1.5], 起始 1.0, 三药同乘
  (v23 的“方案剂量滴定”假设, 见局限性)。

稳健性扰动 [B05-1] (全部参数均为假设, 未见公开数据):
  - 噪声 noise10 / noise20: 每次评估时, 测得的 q、q_now、H 各乘一个
    独立的均匀扰动 U(-level, +level), level=0.10 或 0.20。真实世界
    血常规分析变异 (CV) 约 2-5%, 但模型里的 N 是单一增殖池、不是
    某项化验值, 从池到可测标志物的映射误差未知; ±10% 是乐观扰动,
    ±20% 是压力测试, 不是实测误差率。H 侧同理: 真实标志物
    (ctDNA/影像) 与真实 H 负荷的关系未建模, 同量级噪声对 H 反馈
    是乐观假设, 其稳健性数字是上限, 不是下限。
  - 延迟 delay1: 决策用上一周的测量 (延迟一周); 尚无历史测量时
    (第一周) 剂量维持在起始值不动。延迟作用于全部信号, 含安全暂停线。
  - 月测 monthly: 评估间隔从 7 天改为 28 天, 期间剂量不变。
  - 叠加 combined: 噪声 ±10% + 月测 + 延迟一个评估周期 (即 4 周,
    因月测下不存在“1 周前”的测量; 与 delay1 的一周延迟不是同一量,
    报告中明说)。这是最接近现实门诊节奏的组合。
  扰动只改变“测得的”信号, 不改变真实 ODE 状态与毒性判据
  (毒性仍按真实 N 谷值判定)——测不准不会把已发生的毒性测没。

实验设计:
  S1 主比较: 7 臂 (3 固定对照 + 4 滴定) x 6 画像 x 500 = 21,000 次。
  S2 确定性网格: K {0.05, 0.15, 0.30} x alt {0, 0.1, 0.2},
    每画像标准参数, 7 臂 x 6 画像 x 9 格 = 378 次。
  S3 稳健性: 4 条滴定规则 x 5 种扰动 x 6 画像 x 500 = 60,000 次。
  合计 81,378 次。
  验证: S1 的固定臂与 H 反馈臂应与 v23 报告逐数一致 (同批患者、
  同代码路径); N 反馈臂应与 v23 的 M115 臂 (A/E) / M140 臂 (B/C/D/F)
  逐数一致; 偏差 >0.5pp 即停下检查。

作者: 分支研究员 b05; 日期: 2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

# ---------------- 基础参数 (与 v4/v23 一致) ----------------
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

# v23 推荐的按画像裕度目标 (v23 第 2.4 节): M140 配 B/C/D/F, M115 配 A/E
MARGIN_BY_PROFILE = {"A": 1.15, "B": 1.40, "C": 1.40,
                     "D": 1.40, "E": 1.15, "F": 1.40}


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
    """向量化 Euler 积分 (180 天), ODE 与 v23 simulate_batch 逐字一致。

    titration: None (固定剂量) 或 dict:
      {"kind": "tox"|"H"|"dual_cons"|"dual_consrv", "step": 2,
       "margin": M (tox/dual 用), "pause_q": 1.10, "resume_q": 1.25,
       "down_q_H": 1.25}
    perturb: None (v23 原样: 每周精确测量) 或 dict:
      {"noise": 0.0/0.10/0.20, "delay_evals": 0/1,
       "interval_days": 7/28, "seed": int}
      noise 为每次评估的均匀乘性扰动半宽; delay_evals 为决策滞后的
      评估周期数; interval_days 为评估间隔。"""
    m = len(P["K"])
    K = P["K"]; n = P["n"]
    uL = P["u_L"]; uN = P["u_N"]
    alt = P["alt"]; cL = P["c_L"]; mu = P["mu"]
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

    # --- 滴定 / 扰动状态 ---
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
    # 测量历史: 每次评估存入 (q_meas, q_now_meas, H_meas); 延迟时取旧条目
    hist_q, hist_qnow, hist_H = [], [], []

    for step in range(1, NSTEP + 1):
        t = step * DT
        # 每评估周期末评估一次 (第 interval/2*interval/... 天末)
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
                # 尚无可用 (已延迟) 的测量: 剂量不动 (含暂停者继续暂停)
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
                elif kind in ("dual_cons", "dual_consrv"):
                    M = titration["margin"]
                    do_down_safe = active & (~do_pause) & (q < titration["down_q_H"])
                    do_up = (active & (~do_pause) & (~do_down_safe)
                             & (H_sig > 0.15) & (q > M + 0.45))
                    if kind == "dual_cons":
                        # 共识才下调: H 说降且 N 说降
                        do_down_elec = (active & (~do_pause) & (~do_down_safe)
                                        & (H_sig < 0.05) & (q < M))
                    else:
                        # 保守变体: 任一信号说降即下调
                        do_down_elec = (active & (~do_pause) & (~do_down_safe)
                                        & ((H_sig < 0.05) | (q < M)))
                    do_down = do_down_safe | do_down_elec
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
        # --- 本步给药 (与 v23 逐字一致) ---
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
        CH += DT * (1.0 * S_cur - K_C * CH)
        CL += DT * (uL * S_cur - K_C * CL)
        CN += DT * (uN * S_cur - K_C * CN)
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


# ---------------- 臂定义 ----------------
def titration_for(profile_key, kind):
    base = dict(step=2, pause_q=1.10, resume_q=1.25, down_q_H=1.25)
    if kind == "tox":
        return dict(base, kind="tox", margin=MARGIN_BY_PROFILE[profile_key])
    if kind == "H":
        return dict(base, kind="H")
    if kind == "dual_cons":
        return dict(base, kind="dual_cons", margin=MARGIN_BY_PROFILE[profile_key])
    if kind == "dual_consrv":
        return dict(base, kind="dual_consrv", margin=MARGIN_BY_PROFILE[profile_key])
    raise ValueError(kind)


FIXED_ARMS = [
    ("fixed_cont", dict(sched=2, S0=1.0, eff_scale=1.0)),
    ("fixed_5on2off", dict(sched=3, S0=1.0, eff_scale=1.0)),
    ("fixed_lowdose", dict(sched=2, S0=0.5, eff_scale=0.7)),
]
TITR_ARMS = ["rule_H", "rule_N", "rule_dual_cons", "rule_dual_consrv"]
KIND_OF = {"rule_H": "H", "rule_N": "tox",
           "rule_dual_cons": "dual_cons", "rule_dual_consrv": "dual_consrv"}

PERTURBATIONS = [
    ("noise10", dict(noise=0.10, delay_evals=0, interval_days=7)),
    ("noise20", dict(noise=0.20, delay_evals=0, interval_days=7)),
    ("delay1wk", dict(noise=0.0, delay_evals=1, interval_days=7)),
    ("monthly", dict(noise=0.0, delay_evals=0, interval_days=28)),
    ("combined", dict(noise=0.10, delay_evals=1, interval_days=28)),
]
PROF_OFF = {"A": 11, "B": 23, "C": 37, "D": 41, "E": 53, "F": 67}
ARM_IDX = {a: i for i, a in enumerate(TITR_ARMS)}


def run_arm(profile_key, base_P, titration=None, fixed=None, perturb=None):
    prof = PROFILES[profile_key]
    bp = {"H0": prof["H0"], "L0": prof["L0"], "N0": prof["N0"],
          "k_elim": K_ELIM_STD * prof["k_elim_factor"],
          "S0": fixed.get("S0", 1.0) if fixed else 1.0,
          "r_scale": prof["r_scale"],
          "tox_f1": prof["tox_f1"], "tox_f2": prof["tox_f2"]}
    if fixed:
        bp["eff_scale"] = fixed.get("eff_scale", 1.0)
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]),
                         fixed["sched"] if fixed else 2, dtype=int)
    res = simulate_batch(P, bp, titration=titration, perturb=perturb)
    return summarise("", res, bp)


def pert_seed(profile_key, arm_key, pert_name):
    pi = [p[0] for p in PERTURBATIONS].index(pert_name)
    return 71000 + PROF_OFF[profile_key] * 100 + ARM_IDX[arm_key] * 10 + pi


def main():
    results = {"branch": "b05", "parent_version": "v23",
               "margin_by_profile": MARGIN_BY_PROFILE}
    total = 0

    # ---------- S1: 主比较 7 臂 x 6 画像 x 500 ----------
    results["S1_profiles"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        results["S1_profiles"][pk] = {}
        for arm_key, fixed in FIXED_ARMS:
            s = run_arm(pk, base_P, titration=None, fixed=fixed)
            results["S1_profiles"][pk][arm_key] = s
            total += s["n"]
            print(f"[S1 {pk} {arm_key}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"clo90={s['closure_90d']:.3f} esc90={s['escape_90d']:.3f} "
                  f"tox={s['N_toxic_frac']:.3f} tol180={s['tolerable_closure_180d']:.3f}",
                  flush=True)
        for arm_key in TITR_ARMS:
            s = run_arm(pk, base_P,
                        titration=titration_for(pk, KIND_OF[arm_key]))
            results["S1_profiles"][pk][arm_key] = s
            total += s["n"]
            print(f"[S1 {pk} {arm_key}] tol90={s['tolerable_closure_90d']:.3f} "
                  f"clo90={s['closure_90d']:.3f} esc90={s['escape_90d']:.3f} "
                  f"tox={s['N_toxic_frac']:.3f} tol180={s['tolerable_closure_180d']:.3f} "
                  f"dose={s.get('mean_dose_mult', float('nan')):.2f} "
                  f"paused={s.get('ever_paused_frac', float('nan')):.2f}",
                  flush=True)

    # ---------- 验证: 与 v23 报告逐数对照 ----------
    # v23 S1 表 (可耐受闭环 90 天): 固定三臂 + H 反馈激进; N 反馈按画像
    # 取 M115 (A/E) / M140 (B/C/D/F) 的激进臂。
    v23_ref = {
        "A": {"fixed_cont": 0.254, "fixed_5on2off": 0.316, "fixed_lowdose": 0.290,
              "rule_H": 0.502, "rule_N": 0.388},
        "B": {"fixed_cont": 0.244, "fixed_5on2off": 0.218, "fixed_lowdose": 0.146,
              "rule_H": 0.226, "rule_N": 0.326},
        "C": {"fixed_cont": 0.122, "fixed_5on2off": 0.118, "fixed_lowdose": 0.084,
              "rule_H": 0.064, "rule_N": 0.320},
        "D": {"fixed_cont": 0.136, "fixed_5on2off": 0.154, "fixed_lowdose": 0.124,
              "rule_H": 0.134, "rule_N": 0.300},
        "E": {"fixed_cont": 0.122, "fixed_5on2off": 0.126, "fixed_lowdose": 0.116,
              "rule_H": 0.116, "rule_N": 0.158},
        "F": {"fixed_cont": 0.150, "fixed_5on2off": 0.174, "fixed_lowdose": 0.156,
              "rule_H": 0.120, "rule_N": 0.300},
    }
    val = {}
    maxdiff = 0.0
    for pk in v23_ref:
        for arm_key, ref in v23_ref[pk].items():
            got = results["S1_profiles"][pk][arm_key]["tolerable_closure_90d"]
            d = abs(got - ref)
            maxdiff = max(maxdiff, d)
            val[f"{pk}_{arm_key}"] = {"v23_reported": ref, "b05_reproduced": got,
                                      "abs_diff": d}
    results["validation_vs_v23"] = {"max_abs_diff_tol90": maxdiff,
                                    "per_arm": val,
                                    "pass_threshold_pp": 0.5,
                                    "passed": bool(maxdiff <= 0.005)}
    print(f"[validation vs v23] max abs diff tol90 = {maxdiff:.4f} "
          f"passed={maxdiff <= 0.005}", flush=True)

    # ---------- S2: 确定性网格 K x alt ----------
    results["S2_grid_K_alt"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        results["S2_grid_K_alt"][pk] = {}
        for K in [0.05, 0.15, 0.30]:
            for alt in [0.0, 0.1, 0.2]:
                base_P = {"K": np.array([K]), "n": np.array([4.0]),
                          "u_L": np.array([0.30]), "u_N": np.array([0.20]),
                          "alt": np.array([alt]), "c_L": np.array([1.0]),
                          "mu": np.array([1e-3])}
                cell = {}
                for arm_key, fixed in FIXED_ARMS:
                    s = run_arm(pk, base_P, titration=None, fixed=fixed)
                    cell[arm_key] = {k: s[k] for k in
                                     ("closure_90d", "tolerable_closure_90d",
                                      "escape_90d", "N_toxic_frac",
                                      "closure_180d", "tolerable_closure_180d")}
                    total += 1
                for arm_key in TITR_ARMS:
                    s = run_arm(pk, base_P,
                                titration=titration_for(pk, KIND_OF[arm_key]))
                    cell[arm_key] = {k: s[k] for k in
                                     ("closure_90d", "tolerable_closure_90d",
                                      "escape_90d", "N_toxic_frac",
                                      "closure_180d", "tolerable_closure_180d")}
                    cell[arm_key]["mean_dose_mult"] = s.get("mean_dose_mult")
                    total += 1
                results["S2_grid_K_alt"][pk][f"K{K}_alt{alt}"] = cell
        print(f"[grid {pk} done]", flush=True)

    # ---------- S3: 稳健性 4 规则 x 5 扰动 x 6 画像 x 500 ----------
    results["S3_robustness"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        results["S3_robustness"][pk] = {}
        for arm_key in TITR_ARMS:
            results["S3_robustness"][pk][arm_key] = {}
            for pert_name, pert_spec in PERTURBATIONS:
                pert = dict(pert_spec)
                pert["seed"] = pert_seed(pk, arm_key, pert_name)
                s = run_arm(pk, base_P,
                            titration=titration_for(pk, KIND_OF[arm_key]),
                            perturb=pert)
                results["S3_robustness"][pk][arm_key][pert_name] = s
                total += s["n"]
                print(f"[S3 {pk} {arm_key} {pert_name}] "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"clo90={s['closure_90d']:.3f} esc90={s['escape_90d']:.3f} "
                      f"tox={s['N_toxic_frac']:.3f} tol180={s['tolerable_closure_180d']:.3f}",
                      flush=True)

    # S3 汇总: 六画像平均可耐受闭环 (90 天) 及相对干净基线的掉幅 (pp)
    summ = {}
    for arm_key in TITR_ARMS:
        clean_mean = float(np.mean(
            [results["S1_profiles"][pk][arm_key]["tolerable_closure_90d"]
             for pk in ["A", "B", "C", "D", "E", "F"]]))
        summ[arm_key] = {"clean_mean_tol90": clean_mean, "perturbations": {}}
        for pert_name, _ in PERTURBATIONS:
            vals = [results["S3_robustness"][pk][arm_key][pert_name]
                    ["tolerable_closure_90d"] for pk in ["A", "B", "C", "D", "E", "F"]]
            m = float(np.mean(vals))
            summ[arm_key]["perturbations"][pert_name] = {
                "mean_tol90": m, "drop_pp_vs_clean": (m - clean_mean) * 100.0,
                "per_profile_tol90": {pk: results["S3_robustness"][pk][arm_key]
                                      [pert_name]["tolerable_closure_90d"]
                                      for pk in ["A", "B", "C", "D", "E", "F"]}}
    results["S3_summary_mean_tol90"] = summ

    results["total_simulations_b05"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b05 =", total)


if __name__ == "__main__":
    main()
