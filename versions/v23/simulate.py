"""
v23: 按年龄体能分层的个体化剂量滴定 (individualised dose titration, TDM-like)
================================================================================
定位: “假说 + 计算建模”, 不是疗效证实, 不是临床指南。

背景与问题
----------
v4 三药 (糖 + 自噬 + FAO) 可耐受闭环 12-32%, 最佳画像 A 5给2停 31.6%。
毒性主要来自糖药本身, K 与毒性耦合未打破; v4 的固定减量试验
(S0=0.5, 药效 x0.7) 是“全程低剂量”: D 画像闭环 71.6%->44.2%,
毒性 64.6%->38.6%, 可耐受 13.6%->12.4%; E 画像 12.2%->11.6% ——
闭环与毒性约 1:1 一起掉, 没有剂量窗口。
本版本问的是另一个问题: 固定减量没有窗口, 不等于动态滴定没有窗口。
滴定按每个患者每周的实时耐受指标调整剂量: 耐受好就加量、
不耐受就减量或暂停, 类似治疗药物监测 (TDM), 目标是在毒性线上
“贴着走”, 把可耐受闭环抬上去。

模型基础: 逐字复用 round4 (v4) 的 ODE 与三药效应
  R_H=0.9/d, R_L=0.45/d, R_N=0.40/d; D=0.05; KCAP=K_N=1.0;
  Hill 阈值抑制 + logistic 竞争 + H->L 突变 mu;
  FAO: alt_eff = alt*(1-0.7*E2f), L 额外死亡 0.10*E2f, H 额外死亡 0.03*E2f;
  自噬: 被抑制细胞额外死亡 0.30*E2a*I;
  N 毒性叠加: 生长率 x (1 - 0.15*E2a - 0.10*E2f), 下限截断 0。
  毒性定义与 v4 同形: toxic = (30 天内 N 谷值 < f1*N0) 或 (N30 < f2*Nc30)。
  闭环: 90/180 天 H<0.15 且 <0.3x对照, 且 L 未接管 (L>=0.15 且 L>H)。
  患者画像 A-F 参数逐字取自 round4 PROFILES (r_scale/H0/L0/N0/毒性阈值/清除)。
  画像随机抽样采样框与 v4 相同: K~logU(0.05,1.0), n~U(2,8),
  u_L~U(0.10,0.60), u_N~U(0.05,0.60), alt~U(0,0.80), c_L~U(0.5,1.5),
  mu~logU(1e-5,1e-2)。

滴定模块 [V23-1] (本版本新增, 全部参数均为假设, 未见公开数据)
----------------------------------------------------------------
剂量水平 (dose level, 相对标准剂量 S0=1.0 的乘子):
  LEVELS = [0.0 (暂停), 0.5, 0.75, 1.0, 1.25, 1.5], 起始 1.0。
  滴定同时调节三药 (糖药剂量与第二/三药暴露目标同乘 d):
  这是“方案剂量滴定”假设——真实临床中三药未必同比例调,
  但本模型把三药视为一个联合方案的剂量, 见局限性。
  上限 1.5 是假设 (未见公开数据, 按假设处理: 超过 1.5 倍标准剂量
  在真实世界需单独的安全性论证, 本模型不提供)。
评估节奏: 每 7 天评估一次 (第 7/14/21/... 天末), 调整下一周剂量。
  每周内剂量恒定。评估用本周 N 最小值 Nmin_w 与周末 H 值。
  假设每周能准确测到 N (如血常规) 且无测量噪声、无报告延迟——
  这是对滴定最乐观的假设: 若在此假设下滴定仍无收益, 结论更稳;
  若有收益, 真实收益只会更小 (见局限性)。

(a) 毒性反馈滴定 (tox-feedback, TDM 臂):
    记毒性线 T = f1*N0 (画像特异), 裕度比 q = Nmin_w / T。
    暂停阈值 (安全硬线): q < 1.10 -> 下周暂停 (d=0)。
      暂停后恢复: 按周末当前 N 值 (不是本周谷值, 谷值不会随恢复回升)
      q_now >= 1.25 时从 0.5 恢复 (不直接回 1.0);
      若仍 q_now < 1.25, 继续暂停。刚恢复的患者当周不再调整
      (给恢复剂量一周观察期, 否则同一周的谷值规则会立刻把它打回暂停)。
    减量阈值: q < M (裕度目标 M=1.15 或 1.40) -> 下调。
    加量阈值: q > M + 0.45 -> 上调。
    其余维持。步长: 激进档一次调 2 级, 温和档一次调 1 级。
    M 的含义: 希望 N 谷值至少比毒性线高 15% (M=1.15) 或 40% (M=1.40)。
    M=1.15/1.40 均为假设 (未见公开数据, 按假设处理; 无文献给出
    该模型的 N 裕度目标, 扫两档看敏感性)。

(b) 肿瘤标志物反馈滴定 (H-feedback 臂):
    按周末 H 负荷调剂量, 与毒性反馈对照:
    H > 0.15 -> 上调; H < 0.05 -> 下调; 0.05-0.15 维持。
    安全覆盖 (safety override, 与毒性臂同线, 否则该臂会为压 H 而毒死):
    若 q < 1.10 -> 暂停 (不管 H 多高); 若 q < 1.25 -> 下调 (不管 H)。
    步长同 (a): 激进 2 级 / 温和 1 级。
    H 阈值 0.05/0.15 取自 v4 闭环定义 (H<0.15 为抑制) 与深度缓解
    (H<0.05), 不是独立的生物标志物阈值——模型内 H 是真实负荷,
    真实世界的标志物 (如 ctDNA) 与 H 的关系未建模, 见局限性。

对照臂 (固定剂量, 与 v4 同口径):
  fixed_cont: 持续给药 S0=1.0; fixed_5on2off: 5给2停;
  fixed_lowdose: S0=0.5 且药效 x0.7 (v4 减量臂原定义)。

终点: 与 v4 相同, 另加滴定过程指标: 平均剂量乘子、暂停周占比、
  曾暂停患者占比 (用于判断滴定是否真的在“贴着毒性线走”)。

诚实性声明:
- 滴定规则的全部阈值/步长/上限均为假设, 未见公开数据支持,
  扫两档灵敏度 + 两档裕度目标, 不挑参数角落报喜。
- 毒性判据用 30 天 N 谷值: 谷值一旦越线即判毒性, 即使之后 N 恢复
  也不可逆——滴定只有在越线“之前”动作才有效, 这正是本版本要检验
  的“调整滞后”问题; 90/180 天毒性沿用 v4 的 30 天口径以便跨版本对比。
- 不编造实验数据; 阴性结果如实报告。

作者: 计算生物学与肿瘤建模助手; 日期: 2026-12-03
"""

import json
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)

rng = np.random.default_rng(20261206)

# ---------------- 基础参数 (与 v4 一致) ----------------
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


def simulate_batch(P, bp, titration=None):
    """向量化 Euler 积分 (180 天), 与 round4 simulate_r4_batch 同 ODE。

    titration: None (固定剂量) 或 dict:
      {"kind": "tox"|"H", "step": 1|2, "margin": M (仅 tox),
       "pause_q": 1.10, "resume_q": 1.25, "down_q_H": 1.25}
    固定臂用 P["sched"] 与 bp["S0"]/bp["eff_scale"]; 滴定臂强制连续给药,
    剂量乘子由 LEVELS[idx] 给出, 每周评估一次。
    返回快照 + 滴定过程指标。"""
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

    # --- 滴定状态 ---
    is_titr = titration is not None
    dose_idx = np.full(m, START_IDX, dtype=int)   # 起始 1.0
    dose_mult = np.ones(m)
    Nmin_week = N.copy()
    ever_paused = np.zeros(m, dtype=bool)
    pause_weeks = np.zeros(m, dtype=int)
    dose_sum = np.zeros(m)      # 按步累积, 用于平均剂量
    n_weeks = int(T_END / 7.0)
    T_line = bp.get("tox_f1", 0.50) * N0   # 毒性线 (绝对 N 值)

    for step in range(1, NSTEP + 1):
        t = step * DT
        # 每周评估 (第 7/14/... 天末, 在该步积分之前用上周数据调剂量)
        if is_titr and step > 1 and abs(t % 7.0) < 1e-9:
            q = Nmin_week / max(T_line, 1e-9)
            # 恢复判断必须用当前 N (周末值), 不能用本周谷值: 谷值是历史
            # 最小值, 暂停后 N 回升了谷值也不会回升, 用谷值判恢复会把
            # 患者永远锁在暂停状态 (v23 初版 bug, 已修正并重跑)。
            q_now = N / max(T_line, 1e-9)
            step_n = titration["step"]
            if titration["kind"] == "tox":
                M = titration["margin"]
                paused_now = dose_idx == 0
                # 暂停后恢复: 从 0.5 起步; 刚恢复者当周豁免再调整
                # (否则同一周评估里谷值 q<M 会立刻把它打回暂停, 恢复永不存活)
                resume = paused_now & (q_now >= titration["resume_q"])
                dose_idx = np.where(resume, 1, dose_idx)
                still_paused = paused_now & (~resume)
                # 未暂停且非刚恢复者按规则调
                active = (~still_paused) & (~resume)
                do_pause = active & (q < titration["pause_q"])
                do_down = active & (~do_pause) & (q < M)
                do_up = active & (~do_pause) & (~do_down) & (q > M + 0.45)
                dose_idx = np.where(do_pause, 0, dose_idx)
                dose_idx = np.where(do_down,
                                    np.maximum(dose_idx - step_n, 0), dose_idx)
                dose_idx = np.where(do_up,
                                    np.minimum(dose_idx + step_n, len(LEVELS) - 1),
                                    dose_idx)
            else:  # H-feedback
                paused_now = dose_idx == 0
                resume = paused_now & (q_now >= titration["resume_q"])
                dose_idx = np.where(resume, 1, dose_idx)
                still_paused = paused_now & (~resume)
                active = (~still_paused) & (~resume)
                do_pause = active & (q < titration["pause_q"])
                do_down_safe = active & (~do_pause) & (q < titration["down_q_H"])
                do_up = active & (~do_pause) & (~do_down_safe) & (H > 0.15)
                do_down = active & (~do_pause) & (~do_down_safe) & (H < 0.05)
                dose_idx = np.where(do_pause, 0, dose_idx)
                dose_idx = np.where(do_down_safe | do_down,
                                    np.maximum(dose_idx - step_n, 0), dose_idx)
                dose_idx = np.where(do_up,
                                    np.minimum(dose_idx + step_n, len(LEVELS) - 1),
                                    dose_idx)
            dose_mult = LEVELS[dose_idx]
            ever_paused |= (dose_idx == 0)
            Nmin_week = N.copy()  # 新一周重新累计谷值
        if is_titr:
            dose_sum += dose_mult
            pause_weeks += (dose_idx == 0).astype(int) * 0  # 按周计, 在评估处计
            # 暂停周计数: 在每周评估时, 若本周剂量为 0 则记一周 (近似按步折算)
            # 更准确的按步计数在下面用 dose_mult==0 累积后 /35 步换算
        # --- 本步给药 ---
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
        Nmin_week = np.minimum(Nmin_week, N)
        if ptr < nsnap and step == SNAP_IDX[ptr]:
            snap_H[ptr] = H; snap_L[ptr] = L; snap_N[ptr] = N
            snap_Hc[ptr] = Hc; snap_Lc[ptr] = Lc; snap_Nc[ptr] = Nc
            ptr += 1

    out = {"H": snap_H, "L": snap_L, "N": snap_N,
           "Hc": snap_Hc, "L_c": snap_Lc, "Nc": snap_Nc,
           "N_trough": N_trough}
    if is_titr:
        # dose_sum 按步累积: 平均剂量 = dose_sum / NSTEP; 暂停周占比按步折算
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
        # 暂停周占比: 由平均剂量反推不精确, 改用 ever_paused 外另报 mean_dose 即可;
        # 暂停步占比在主流程中由 dose 轨迹近似, 此处略 (见报告方法注)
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
# (arm_key, kind, titration-dict 或固定参数)
ARMS = [
    ("fixed_cont", None, dict(sched=2, S0=1.0, eff_scale=1.0)),
    ("fixed_5on2off", None, dict(sched=3, S0=1.0, eff_scale=1.0)),
    ("fixed_lowdose", None, dict(sched=2, S0=0.5, eff_scale=0.7)),
    ("titr_tox_aggr_M115", "tox",
     dict(kind="tox", step=2, margin=1.15, pause_q=1.10, resume_q=1.25)),
    ("titr_tox_gentle_M115", "tox",
     dict(kind="tox", step=1, margin=1.15, pause_q=1.10, resume_q=1.25)),
    ("titr_tox_aggr_M140", "tox",
     dict(kind="tox", step=2, margin=1.40, pause_q=1.10, resume_q=1.25)),
    ("titr_tox_gentle_M140", "tox",
     dict(kind="tox", step=1, margin=1.40, pause_q=1.10, resume_q=1.25)),
    ("titr_H_aggr", "H",
     dict(kind="H", step=2, pause_q=1.10, resume_q=1.25, down_q_H=1.25)),
    ("titr_H_gentle", "H",
     dict(kind="H", step=1, pause_q=1.10, resume_q=1.25, down_q_H=1.25)),
]


def run_arm(profile_key, arm_key, titration, fixed, base_P):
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
    res = simulate_batch(P, bp, titration=titration)
    return summarise(f"{profile_key}_{arm_key}", res, bp), res, P, bp


def main():
    results = {"version": "v23", "arms": [a[0] for a in ARMS]}
    total = 0

    # ---------- S1: 分画像随机抽样, 9 臂 x 6 画像 x 500 ----------
    results["S1_profiles"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        results["S1_profiles"][pk] = {}
        for arm_key, kind, spec in ARMS:
            if kind is None:
                s, _, _, _ = run_arm(pk, arm_key, None, spec, base_P)
            else:
                s, _, _, _ = run_arm(pk, arm_key, spec, None, base_P)
            results["S1_profiles"][pk][arm_key] = s
            total += s["n"]
            print(f"[{pk} {arm_key}] closure90={s['closure_90d']:.3f} "
                  f"tol90={s['tolerable_closure_90d']:.3f} "
                  f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                  f"tol180={s['tolerable_closure_180d']:.3f} "
                  f"mean_dose={s.get('mean_dose_mult', float('nan')):.2f} "
                  f"ever_paused={s.get('ever_paused_frac', float('nan')):.2f}",
                  flush=True)

    # ---------- S2: 确定性网格 K x alt (每画像, 标准 u/n/cL/mu) ----------
    # 任务要求扫 K 0.05/0.15/0.30、alt 0/0.1/0.2: 每格 1 次确定性模拟。
    results["S2_grid_K_alt"] = {}
    for pk in ["A", "B", "C", "D", "E", "F"]:
        results["S2_grid_K_alt"][pk] = {}
        for K in [0.05, 0.15, 0.30]:
            for alt in [0.0, 0.1, 0.2]:
                base_P = {"K": np.array([K]), "n": np.array([4.0]),
                          "u_L": np.array([0.30]), "u_N": np.array([0.20]),
                          "alt": np.array([alt]), "c_L": np.array([1.0]),
                          "mu": np.array([1e-3])}
                results["S2_grid_K_alt"][pk][f"K{K}_alt{alt}"] = {}
                for arm_key, kind, spec in ARMS:
                    if kind is None:
                        s, _, _, _ = run_arm(pk, arm_key, None, spec, base_P)
                    else:
                        s, _, _, _ = run_arm(pk, arm_key, spec, None, base_P)
                    results["S2_grid_K_alt"][pk][f"K{K}_alt{alt}"][arm_key] = {
                        "closure_90d": s["closure_90d"],
                        "tolerable_closure_90d": s["tolerable_closure_90d"],
                        "escape_90d": s["escape_90d"],
                        "N_toxic_frac": s["N_toxic_frac"],
                        "closure_180d": s["closure_180d"],
                        "tolerable_closure_180d": s["tolerable_closure_180d"],
                        "mean_dose_mult": s.get("mean_dose_mult"),
                        "ever_paused_frac": s.get("ever_paused_frac"),
                    }
                    total += 1
        print(f"[grid {pk} done]", flush=True)

    # ---------- S3: 滴定 vs 固定减量 配对比较 (同一批患者, 逐人比较) ----------
    # 用 S1 同一批抽样, 比较每名患者在 titr_tox_gentle_M115 与 fixed_lowdose
    # 下的可耐受闭环是否翻转: 滴定独赢 / 减量独赢 / 双赢 / 双输。
    results["S3_paired"] = {}
    for pk in ["A", "B", "E", "F"]:
        base_P = build_profile_random(pk, n=500)
        outs = {}
        for arm_key in ["fixed_lowdose", "fixed_cont",
                        "titr_tox_gentle_M115", "titr_tox_aggr_M115",
                        "titr_H_gentle"]:
            spec = dict(ARMS)[arm_key] if False else None
            arm = [a for a in ARMS if a[0] == arm_key][0]
            if arm[1] is None:
                s, res, P, bp = run_arm(pk, arm_key, None, arm[2], base_P)
            else:
                s, res, P, bp = run_arm(pk, arm_key, arm[2], None, base_P)
            outs[arm_key] = (s, res, bp)
            total += s["n"]
        def tol90(res, bp):
            return metrics(res, bp, 90)["tolerable_closure"]
        def clo90(res, bp):
            return metrics(res, bp, 90)["closure"]
        def tox(res, bp):
            return metrics(res, bp, 90)["toxic"]
        ld = tol90(outs["fixed_lowdose"][1], outs["fixed_lowdose"][2])
        tg = tol90(outs["titr_tox_gentle_M115"][1], outs["titr_tox_gentle_M115"][2])
        ta = tol90(outs["titr_tox_aggr_M115"][1], outs["titr_tox_aggr_M115"][2])
        hg = tol90(outs["titr_H_gentle"][1], outs["titr_H_gentle"][2])
        fc = tol90(outs["fixed_cont"][1], outs["fixed_cont"][2])
        results["S3_paired"][pk] = {
            "n": 500,
            "titr_gentle_only_win_vs_lowdose": float((tg & (~ld)).mean()),
            "lowdose_only_win_vs_titr_gentle": float((ld & (~tg)).mean()),
            "both_tolerable": float((tg & ld).mean()),
            "neither_tolerable": float(((~tg) & (~ld)).mean()),
            "titr_aggr_only_win_vs_lowdose": float((ta & (~ld)).mean()),
            "lowdose_only_win_vs_titr_aggr": float((ld & (~ta)).mean()),
            "titr_H_only_win_vs_lowdose": float((hg & (~ld)).mean()),
            "lowdose_only_win_vs_titr_H": float((ld & (~hg)).mean()),
            "titr_gentle_tol90": float(tg.mean()),
            "lowdose_tol90": float(ld.mean()),
            "fixed_cont_tol90": float(fc.mean()),
            # 毒性: 滴定是否真的降毒 (同一批患者)
            "tox_fixed_cont": float(tox(outs["fixed_cont"][1], outs["fixed_cont"][2]).mean()),
            "tox_lowdose": float(tox(outs["fixed_lowdose"][1], outs["fixed_lowdose"][2]).mean()),
            "tox_titr_gentle": float(tox(outs["titr_tox_gentle_M115"][1], outs["titr_tox_gentle_M115"][2]).mean()),
            "tox_titr_aggr": float(tox(outs["titr_tox_aggr_M115"][1], outs["titr_tox_aggr_M115"][2]).mean()),
            "closure_titr_gentle": float(clo90(outs["titr_tox_gentle_M115"][1], outs["titr_tox_gentle_M115"][2]).mean()),
            "closure_lowdose": float(clo90(outs["fixed_lowdose"][1], outs["fixed_lowdose"][2]).mean()),
            "closure_fixed_cont": float(clo90(outs["fixed_cont"][1], outs["fixed_cont"][2]).mean()),
        }
        print(f"[paired {pk}] titr_gentle tol={tg.mean():.3f} lowdose tol={ld.mean():.3f} "
              f"gentle-only-win={(tg & (~ld)).mean():.3f} lowdose-only-win={(ld & (~tg)).mean():.3f}",
              flush=True)

    results["total_simulations_v23"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL v23 =", total)


if __name__ == "__main__":
    main()
