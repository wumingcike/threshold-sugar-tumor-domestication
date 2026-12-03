"""
Round 5 主线：b10 最终方案（双部件 + 固定 5给2停，R4 档）加压验证
====================================================================
定位：本文件是“假说 + 计算建模”研究的第五轮主线模拟，不是疗效证实，
不是临床指南，不是医疗建议。所有结论只在模型假设下成立，不能外推为
人体疗效。

基础模型：逐字复用 branches/next_round/b10_next/simulate.py（即 v19
核心/边缘空间 ODE + v16 基因型 + v09 递送 x v19/b04 酶切前药 + v23/b05
N 反馈滴定；画像 A-F、终点定义、采样框、种子 20261216 与 b10_next 完全
一致，同画像-基因型内各臂共用同一批 base_P）。本轮只在它之上加 [R5]
扩展（全部写死在本文件里，见下）；ODE、dt=0.2、毒性定义（前 30 天 N
谷值 / N30）、终点定义与 b10_next 逐字相同。

[R5-1] horizon 180 -> 365 天：改写 b10n 模块的 T_END / NSTEP /
       SNAP_DAYS / SNAP_IDX（b03_next 同款做法）。90/180 天数字应与
       b10_next 在同一抽样下逐格相等（验证臂见 main() 末尾；若不等，
       说明 horizon 改动污染了 90/180 天结果，必须停下检查）。
[R5-2] h x E_N 因子化：前药 Hill 系数 h = 2/4/6（b10_next 只做了
       h=5，未做敏感性，本轮补上）；E_N 轴取 b02_next 的最终有效正常
       暴露值 0.1/0.2/0.35/0.5，直接作为 E_N（与 b02 口径一致）。
       注意——这是**解耦处理**：真实模型里 h 通过 a_N 同时决定 E_N，
       本轮为做 c x d x h x E_N 全因子网格，把 E_N 轴独立出来，h 只
       通过肿瘤侧激活 a_core/a_rim 起作用（E_T_core/E_T_rim 仍由 h
       决定）。解耦是建模选择，不是实测的相互作用；耦合口径的对照臂
       （h=2/4/6，E_N 由 h 导出，与 b10_next 原式相同）见 §A-suppl，
       两口径的差异在报告中明说。
[R5-3] 给药形态扩展：沿用 b10n 的 sched_on，但加新编码——4: 3给1停、
       5: 6给1停、6: 4给3停、7: 2给1停；2: 持续给药、3: 5给2停（原样）。
       “固定”在本轮指剂量固定为 1.0 倍（不滴定），与给药日程无关；
       滴定仍为 v23/b05 rule_N 原样。
[R5-4] C 画像放疗先行（v21 口径，先放后糖）：常规分割 50 Gy / 25 次
       （2 Gy x 25，5次/周，33 天），LQ 模型逐字沿用 v21（H alpha=0.30/
       beta=0.03；L alpha=0.18/beta=0.018；N alpha=0.20/beta=0.02；
       sens=0，即不假设增敏——v21 已证伪增敏）。放疗期（33 天）用标量
       单池 ODE 预模拟每例患者的 H/L 再生长（无药，I=0），放疗杀伤只
       在分割日施加，得到放疗结束时的 H33/L33，作为药物维持期的初始
       负荷（H0/L0 按比例缩放；对照 Hc/Lc 不缩放——对照是“无任何治疗”
       的反事实，365 天时对照基本饱和，缩放与否对终点影响 <1pp，见
       局限性）。N 池不缩放：N 的 logistic 恢复（rN=0.40/天）使野内 N
       在 33 天内基本恢复，且 v21 放疗单药的急性毒性为 0%，故 N 抑
       制不计入药物维持期的初始条件（若真实 N 未恢复，本臂会高估放
       疗收益，见报告 §4）。药物维持期计 365 天（总时间 398 天，自
       放疗第 0 天起算；报告中写明口径）。
[R5-5] 毒性判据不动：仍是前 30 天（药物维持期前 30 天）N 谷值 <
       f1*N0 或 N30 < f2*对照 N。365 天可耐受闭环 = 365 天闭环且非毒性。

扫描设计（n 见各节；同画像-基因型内各臂共用同一批 base_P，配对比较）：
  A) 全现实关卡网格：固定 5给2停，R4，双部件；c {0,0.05,0.1,0.2,0.3}
     x d {0.1,0.5,0.9} x h {2,4,6} x E_N {0.1,0.2,0.35,0.5} = 180 组合
     x 6 画像 x 2 基因型 x n=100 = 216,000 次。
     补充 A-suppl：h 耦合口径（E_N 由 h 导出），干净关卡，h {2,4,6}
     x 6 x 2 x n=200 = 7,200 次。
  B) C 画像专属：C 画像单列，14 臂（不同给药、不同 R 档、先放后糖
     及其组合）x 2 基因型 x n=200 = 5,600 次；另最好角（h=6, E_N=0.1,
     c=0）3 臂 x 2 x n=200 = 1,200 次。合计 6,800 次。
  C) c 阈值：固定 5给2停，b10_next 基线（R4, h=5, E_N 由 h 导出
     =0.082, d=1），c {0,0.02,0.04,0.06,0.08,0.10,0.12,0.15,0.18,
     0.22,0.26,0.30,0.35,0.40} 14 档 x 6 x 2 x n=200 = 33,600 次。
  D) 给药形态再确认：CONT / 5ON2OFF / 6ON1OFF / 3ON1OFF / 4ON3OFF /
     2ON1OFF / TITR 7 种 x 干净与中度压力（c=0.1,d=0.5）2 种 x 6 x 2
     x n=200 = 33,600 次。
  验证臂：F-R4 / T-R4（b10_next 基线）x 6 x 2 x n=200 = 4,800 次，
     与 b10_next results.json 逐格比对 90/180 天。
  合计约 301,000 次（精确数见 results.json）。

统计口径与 b10_next 相同：n=200 时 50% 附近标准误约 3.5pp，n=100 时
约 5pp；只有超过约 5pp 的差异才当作结论；同批随机数配对，臂间差异
不受抽样噪声污染。A 节网格用 n=100（每画像每组合为 KRAS+IDH 共 200
例，画像均值标准误约 3.5pp）；B/C/D 节用 n=200。

诚实性声明：
- 全部数字仍建立在 b10_next 的假设映射上（递送系数、基因型->K/alt
  映射、酶切 h/leak=0.03、滴定阈值 M、载体毒性对数形式、灌注两室
  划分），其中 h=5 与 E_N=0.082 两处比任何单版本的最乐观档还要乐观；
  本轮新增的 h 档、E_N 档、c/d 网格、放疗 LQ 系数同样是假设（v21/v15
  原量级），未见针对本假说分子的实测数据。
- h 与 E_N 的解耦（[R5-2]）、放疗期标量预模拟（[R5-4]）、N 恢复假设
  （[R5-4]）三处是建模选择，不是实测的相互作用；真实值可能大于或
  小于本轮的设定。
- 模型未计免疫、血糖波动、真实药代变异；N 房室粗糙，画像内相对比较
  比绝对值更可信；本报告所有结论只在模型假设下成立，不是临床证据。

作者：Round 5 主线研究员；日期：2026-12-03
"""

import json
import math
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.expanduser(
    "~/workspace/tumor-threshold-sim/branches/next_round/b10_next"))
import simulate as b10n  # noqa: E402  (b10_next 模型逐字复用)

# ---------------- [R5-1] horizon 180 -> 365 天 ----------------
b10n.T_END = 365.0
b10n.NSTEP = int(365.0 / b10n.DT)
b10n.SNAP_DAYS = [0, 7, 14, 30, 60, 90, 120, 180, 270, 365]
b10n.SNAP_IDX = [int(d / b10n.DT) for d in b10n.SNAP_DAYS]
DAYS = (90, 180, 270, 365)

OUTDIR = _HERE
os.makedirs(OUTDIR, exist_ok=True)
B10N_DIR = os.path.expanduser(
    "~/workspace/tumor-threshold-sim/branches/next_round/b10_next")

PROFILES = ["A", "B", "C", "D", "E", "F"]

# ---------------- [R5-3] 给药日程扩展 ----------------
# b10n.sched_on 只支持 code 2（持续）与 3（5给2停）；本轮加 4/5/6/7。
# simulate_next_batch 按模块全局名调用 sched_on，故覆盖 b10n.sched_on
# 即可（函数体内其余 ODE 代码不动）。
def sched_on_r5(t, code):
    t = np.asarray(t, dtype=float)
    code = np.asarray(code)
    on = np.zeros(np.broadcast(t, code).shape, dtype=bool)
    on = np.where(code == 2, True, on)
    day = np.floor(t)
    on = np.where(code == 3, (day % 7) < 5, on)   # 5给2停（原样）
    on = np.where(code == 4, (day % 4) < 3, on)   # 3给1停
    on = np.where(code == 5, (day % 7) < 6, on)   # 6给1停
    on = np.where(code == 6, (day % 7) < 4, on)   # 4给3停
    on = np.where(code == 7, (day % 3) < 2, on)   # 2给1停
    return on

b10n.sched_on = sched_on_r5
SCHED = {"CONT": 2, "5ON2OFF": 3, "3ON1OFF": 4, "6ON1OFF": 5,
         "4ON3OFF": 6, "2ON1OFF": 7}

# ---------------- [R5-2] h x E_N 因子化 ----------------
# 与 b10n.combined_coefficients 同式，唯二改动：h 可变；E_N 可直接指定
# （en_override 不为 None 时，E_N = en_override，h 只作用于肿瘤侧）。
def act_ph(pH, h, pH50):
    return 1.0 / (1.0 + np.power(10.0, h * (np.asarray(pH, dtype=float) - pH50)))

def combined_r5(delivery_key="R4", h=5, en_override=None, d=1.0):
    dd = b10n.DELIVERY[delivery_key]
    p = dict(b10n.PRODRUG)
    p["h"] = h
    a_core = p["cap"] * float(act_ph(p["pH_T"] - 0.3, p["h"], p["pH50"]))
    a_rim = p["cap"] * float(act_ph(p["pH_T"] + 0.3, p["h"], p["pH50"]))
    a_N_raw = p["cap"] * float(act_ph(7.4, p["h"], p["pH50"]))
    a_N_eff = min(1.0, a_N_raw + p["leak"] * (1.0 - a_N_raw))
    E_Tc = min(dd["E_T"] * p["A"] * a_core, b10n.E_T_CAP) * d
    E_Tr = min(dd["E_T"] * p["A"] * a_rim, b10n.E_T_CAP)
    if en_override is not None:
        E_N = float(en_override)
    else:
        E_N = dd["E_N"] * p["A"] * a_N_eff
    R_eff = (0.5 * (E_Tc + E_Tr)) / E_N if E_N > 0 else float("inf")
    return {"E_T_core": E_Tc, "E_T_rim": E_Tr, "E_N": E_N, "R_eff": R_eff,
            "act_core": a_core, "act_rim": a_rim, "act_N_eff": a_N_eff,
            "E_T_del": dd["E_T"], "E_N_del": dd["E_N"], "d": d, "h": h,
            "en_override": en_override}

# ---------------- [R5-4] 放疗先行：33 天标量预模拟 ----------------
# v21 LQ 系数逐字（sens=0，不假设增敏）；25 次分割，2 Gy/次，5次/周。
RT_ALPHA = {"H": 0.30, "L": 0.18}
RT_BETA = {"H": 0.03, "L": 0.018}
RT_FRAC_DAYS = [d for w in range(5) for d in range(w * 7, w * 7 + 5)]  # 0..32
RT_DOSE = 2.0

def rt_debulk_scales(P, bp):
    """放疗期标量预模拟：无药单池 H/L，分割日施加 LQ 杀伤，期间再生长。
    返回 (sH, sL)：放疗结束时 H/L 相对治疗前初始值的比例（逐例向量）。
    用 b10n 的生长常数与画像 r_scale、基因型 r_mult/alt/c_L。"""
    m = len(P["K"])
    rs = bp["r_scale"]
    rs = rs if np.ndim(rs) else np.full(m, rs)
    rH = b10n.R_H * rs * P["r_mult"]
    rL = b10n.R_L * rs * P["r_mult"]
    H = np.full(m, bp["H0"])
    L = np.full(m, bp["L0"])
    cL = P["c_L"]; mu = P["mu"]; alt = P["alt"]
    sfH = math.exp(-RT_ALPHA["H"] * RT_DOSE - RT_BETA["H"] * RT_DOSE ** 2)
    sfL = math.exp(-RT_ALPHA["L"] * RT_DOSE - RT_BETA["L"] * RT_DOSE ** 2)
    dt = b10n.DT
    frac_set = set(RT_FRAC_DAYS)
    # 按天推进：分割日的 5 个步长开始前先施加当日分割杀伤，再生长。
    for day in range(33):
        if day in frac_set:
            H = H * sfH
            L = L * sfL
        for _ in range(int(1.0 / dt)):
            dH = (rH * H * (1 - (H + cL * L) / b10n.CAP)
                  - (b10n.D_H) * H - mu * H)
            dL = (rL * L * (1 - (L + H) / b10n.CAP)
                  - (b10n.D_L) * L + mu * H)
            H = np.maximum(H + dt * dH, 0.0)
            L = np.maximum(L + dt * dL, 0.0)
    sH = np.where(bp["H0"] > 0, H / bp["H0"], 0.0)
    sL = np.where(bp["L0"] > 0, L / bp["L0"], 0.0)
    return sH, sL

# ---------------- 365 天终点 ----------------
def summarise365(res, bp):
    out = {"n": int(len(res["H"][0]))}
    for day in DAYS:
        mm = b10n.metrics(res, bp, day)
        out[f"closure_{day}d"] = float(mm["closure"].mean())
        out[f"escape_{day}d"] = float(mm["L_take"].mean())
        out[f"H_suppressed_{day}d"] = float(mm["H_supp"].mean())
        out[f"N_toxic_frac"] = float(mm["toxic"].mean())
        out[f"tolerable_closure_{day}d"] = float(mm["tolerable_closure"].mean())
        out[f"H_mean_{day}d"] = float(mm["H"].mean())
        out[f"L_mean_{day}d"] = float(mm["L"].mean())
        out[f"rim_escape_{day}d"] = float(mm["rim_escape"].mean())
    t90 = out["tolerable_closure_90d"]; t365 = out["tolerable_closure_365d"]
    out["tol_retention_365_over_90"] = float(t365 / t90) if t90 > 0 else None
    out["tol_drop_pp_90_to_365"] = float((t90 - t365) * 100)
    if "mean_dose_mult" in res:
        out["mean_dose_mult"] = float(res["mean_dose_mult"].mean())
        out["ever_paused_frac"] = float(res["ever_paused"].mean())
    return out

def run_cell(pk, gk, coeffs, dosing="5ON2OFF", carrier_beta=0.0, n=200,
             rt_first=False):
    """一格模拟。dosing: 'TITR' 或 SCHED 的键。rt_first: 先放后糖
    （仅 C 画像臂用；H0/L0 按 rt_debulk_scales 缩放后作为药物维持期
    初始负荷；对照不缩放，见 [R5-4]）。"""
    base_P = b10n.build_random(pk, gk, n=n)
    bp = b10n.profile_bp(pk)
    if rt_first:
        sH, sL = rt_debulk_scales(base_P, bp)
        # 注意：base_P 是逐例抽样，sH/sL 是逐例向量；H0/L0 是标量画像值，
        # 但 simulate_next_batch 用 bp 的 H0/L0 作为全体初始值，无法逐例
        # 设初值——故用均值缩放（逐例缩放的离散度在报告局限性中注明）。
        bp = dict(bp, H0=float(bp["H0"] * float(np.mean(sH))),
                  L0=float(bp["L0"] * float(np.mean(sL))))
        run_cell.last_rt_scales = (float(np.mean(sH)), float(np.mean(sL)),
                                   float(np.median(sH)), float(np.median(sL)))
    P = dict(base_P)
    m = len(base_P["K"])
    P["eff_auto"] = np.full(m, 0.6)
    P["eff_fao"] = np.full(m, 0.6)
    if dosing == "TITR":
        P["sched"] = np.full(m, 2, dtype=int)
        titr = b10n.titration_for(pk)
    else:
        P["sched"] = np.full(m, SCHED[dosing], dtype=int)
        titr = None
    res = b10n.simulate_next_batch(P, bp, coeffs, titration=titr,
                                   carrier_beta=carrier_beta)
    s = summarise365(res, bp)
    if dosing == "TITR":
        s["mean_dose_mult"] = float(res["mean_dose_mult"].mean())
        s["ever_paused_frac"] = float(res["ever_paused"].mean())
    return s

def profile_mean(cells, field):
    return float(np.mean([cells[gk][field] for gk in cells]))

def main():
    total = 0
    results = {
        "branch": "round5_main",
        "idea": "b10 最终方案（双部件 + 固定 5给2停，R4 档）加压验证："
                "全现实关卡 c x d x h x E_N 网格（365 天）、C 画像专属"
                "方案、载体毒性 c 阈值、给药形态再确认",
        "model": "b10_next simulate.py verbatim + [R5-1] horizon 365d + "
                 "[R5-2] h x E_N factorial (E_N override) + [R5-3] extra "
                 "schedules + [R5-4] RT-first scalar pre-sim (v21 LQ)",
        "endpoint": "tolerable closure at 365d (closure & non-toxic); "
                    "toxicity defined by first-30d N trough / N30 as in b10",
        "n_note": "section A n=100/cell (200/profile/combo); B/C/D n=200/cell",
    }

    # ---------- 机制表：h x E_N 因子下的联合暴露 ----------
    results["mechanism_r5"] = {}
    for h in (2, 4, 5, 6):
        for en in (0.1, 0.2, 0.35, 0.5):
            c = combined_r5("R4", h=h, en_override=en, d=1.0)
            results["mechanism_r5"][f"h{h}_EN{en}"] = {
                k: (round(v, 4) if isinstance(v, float) else v)
                for k, v in c.items()}
    for h in (2, 4, 5, 6):
        c = combined_r5("R4", h=h, en_override=None, d=1.0)
        results["mechanism_r5"][f"h{h}_ENcoupled"] = {
            k: (round(v, 4) if isinstance(v, float) else v)
            for k, v in c.items()}
        print(f"[mech h={h} coupled] E_Tc={c['E_T_core']:.2f} "
              f"E_Tr={c['E_T_rim']:.2f} E_N={c['E_N']:.4f} "
              f"R_eff={c['R_eff']:.1f}", flush=True)

    # ---------- 验证臂：F-R4 / T-R4 必须逐格复现 b10_next 的 90/180 天 ----------
    b10n_res = json.load(open(os.path.join(B10N_DIR, "results.json"),
                              encoding="utf-8"))
    results["validation_vs_b10next"] = {}
    maxdiff = 0.0
    for arm_key, dosing in (("F-R4", "5ON2OFF"), ("T-R4", "TITR")):
        coeffs = combined_r5("R4", h=5, en_override=None, d=1.0)
        cells = {}
        for pk in PROFILES:
            cells[pk] = {}
            for gk in ("KRAS", "IDH"):
                s = run_cell(pk, gk, coeffs, dosing=dosing, n=200)
                cells[pk][gk] = s
                total += s["n"]
                for fld in ("tolerable_closure_90d", "tolerable_closure_180d",
                            "closure_90d", "escape_90d", "N_toxic_frac"):
                    d0 = abs(s[fld] - b10n_res["arms"][arm_key]["profiles"][pk][gk][fld])
                    maxdiff = max(maxdiff, d0)
        results["validation_vs_b10next"][arm_key] = {
            "tol365_by_profile": {pk: profile_mean(cells[pk], "tolerable_closure_365d")
                                  for pk in PROFILES},
            "tol90_by_profile": {pk: profile_mean(cells[pk], "tolerable_closure_90d")
                                 for pk in PROFILES},
            "tol180_by_profile": {pk: profile_mean(cells[pk], "tolerable_closure_180d")
                                  for pk in PROFILES},
            "mean_tol365": float(np.mean([profile_mean(cells[pk], "tolerable_closure_365d")
                                          for pk in PROFILES])),
            "mean_tol90": float(np.mean([profile_mean(cells[pk], "tolerable_closure_90d")
                                         for pk in PROFILES])),
            "cells": cells,
        }
        print(f"[validation {arm_key}] mean tol365="
              f"{results['validation_vs_b10next'][arm_key]['mean_tol365']:.3f} "
              f"tol90={results['validation_vs_b10next'][arm_key]['mean_tol90']:.3f}",
              flush=True)
    results["validation_vs_b10next"]["per_cell_max_abs_diff_90_180d"] = float(maxdiff)
    results["validation_vs_b10next"]["passed_exact"] = bool(maxdiff == 0.0)
    print(f"[validation] max abs diff vs b10_next (90/180d) = {maxdiff:.6f}",
          flush=True)

    # ================= A) 全现实关卡网格（固定 5给2停，R4） =================
    C_LEVELS = (0.0, 0.05, 0.1, 0.2, 0.3)
    D_LEVELS = (0.1, 0.5, 0.9)
    H_LEVELS = (2, 4, 6)
    EN_LEVELS = (0.1, 0.2, 0.35, 0.5)
    results["section_A"] = {"grid": {"c": list(C_LEVELS), "d": list(D_LEVELS),
                                     "h": list(H_LEVELS), "E_N": list(EN_LEVELS)},
                            "dosing": "fixed 5ON2OFF, R4, dual-component",
                            "n_per_cell": 100,
                            "combos": {}}
    for cval in C_LEVELS:
        cbeta = b10n.beta_carrier(cval, b10n.R_DEL["R4"])
        for dval in D_LEVELS:
            for h in H_LEVELS:
                for en in EN_LEVELS:
                    key = f"c{cval}_d{dval}_h{h}_EN{en}"
                    coeffs = combined_r5("R4", h=h, en_override=en, d=dval)
                    combo = {"c": cval, "d": dval, "h": h, "E_N": en,
                             "carrier_beta": cbeta, "coeffs": coeffs,
                             "profiles": {}}
                    for pk in PROFILES:
                        cells = {}
                        for gk in ("KRAS", "IDH"):
                            s = run_cell(pk, gk, coeffs, dosing="5ON2OFF",
                                         carrier_beta=cbeta, n=100)
                            cells[gk] = s
                            total += s["n"]
                        combo["profiles"][pk] = {
                            "tol365": profile_mean(cells, "tolerable_closure_365d"),
                            "tol180": profile_mean(cells, "tolerable_closure_180d"),
                            "tol90": profile_mean(cells, "tolerable_closure_90d"),
                            "closure365": profile_mean(cells, "closure_365d"),
                            "escape365": profile_mean(cells, "escape_365d"),
                            "toxic": profile_mean(cells, "N_toxic_frac"),
                            "tol365_KRAS": cells["KRAS"]["tolerable_closure_365d"],
                            "tol365_IDH": cells["IDH"]["tolerable_closure_365d"],
                        }
                    combo["mean_tol365"] = float(np.mean(
                        [combo["profiles"][pk]["tol365"] for pk in PROFILES]))
                    combo["mean_tol90"] = float(np.mean(
                        [combo["profiles"][pk]["tol90"] for pk in PROFILES]))
                    results["section_A"]["combos"][key] = combo
                    print(f"[A {key}] mean_tol365={combo['mean_tol365']:.3f} "
                          + " ".join(f"{pk}={combo['profiles'][pk]['tol365']:.2f}"
                                     for pk in PROFILES), flush=True)

    # A 派生：塌点表（分画像；站住 >=0.80，摇晃 0.50-0.80，塌 <0.50）
    def band(v):
        return "stands" if v >= 0.80 else ("shaky" if v >= 0.50 else "collapsed")
    results["section_A"]["collapse_table"] = {}
    for pk in PROFILES:
        vals = [(k, v["profiles"][pk]["tol365"])
                for k, v in results["section_A"]["combos"].items()]
        n_stand = sum(1 for _, v in vals if v >= 0.80)
        n_shaky = sum(1 for _, v in vals if 0.50 <= v < 0.80)
        n_coll = sum(1 for _, v in vals if v < 0.50)
        best = max(vals, key=lambda kv: kv[1])
        worst = min(vals, key=lambda kv: kv[1])
        # 最好肿瘤角（h=6, E_N=0.1, d=0.9）下 c 扫描；最差肿瘤角反之
        def corner_tol(cval, h, en, dval):
            return results["section_A"]["combos"][
                f"c{cval}_d{dval}_h{h}_EN{en}"]["profiles"][pk]["tol365"]
        best_corner = [(cval, corner_tol(cval, 6, 0.1, 0.9)) for cval in C_LEVELS]
        worst_corner = [(cval, corner_tol(cval, 2, 0.5, 0.1)) for cval in C_LEVELS]
        results["section_A"]["collapse_table"][pk] = {
            "n_stands_ge80": n_stand, "n_shaky_50_80": n_shaky,
            "n_collapsed_lt50": n_coll,
            "best_combo": {"key": best[0], "tol365": best[1]},
            "worst_combo": {"key": worst[0], "tol365": worst[1]},
            "best_tumour_corner_h6_EN0.1_d0.9_by_c": best_corner,
            "worst_tumour_corner_h2_EN0.5_d0.1_by_c": worst_corner,
        }
    all_means = [(k, v["mean_tol365"])
                 for k, v in results["section_A"]["combos"].items()]
    results["section_A"]["best_combo_overall"] = max(all_means, key=lambda kv: kv[1])
    results["section_A"]["worst_combo_overall"] = min(all_means, key=lambda kv: kv[1])
    results["section_A"]["n_combos_mean_ge80"] = sum(
        1 for _, v in all_means if v >= 0.80)
    results["section_A"]["n_combos_mean_lt50"] = sum(
        1 for _, v in all_means if v < 0.50)

    # A-suppl：h 耦合口径（E_N 由 h 导出），干净关卡
    results["section_A_supp_coupled_h"] = {}
    for h in H_LEVELS:
        coeffs = combined_r5("R4", h=h, en_override=None, d=1.0)
        row = {}
        for pk in PROFILES:
            cells = {}
            for gk in ("KRAS", "IDH"):
                s = run_cell(pk, gk, coeffs, dosing="5ON2OFF", n=200)
                cells[gk] = s
                total += s["n"]
            row[pk] = {"tol365": profile_mean(cells, "tolerable_closure_365d"),
                       "tol90": profile_mean(cells, "tolerable_closure_90d"),
                       "toxic": profile_mean(cells, "N_toxic_frac")}
        row["mean_tol365"] = float(np.mean([row[pk]["tol365"] for pk in PROFILES]))
        results["section_A_supp_coupled_h"][f"h{h}"] = row
        print(f"[A-supp coupled h={h}] mean_tol365={row['mean_tol365']:.3f}",
              flush=True)

    # ================= B) C 画像专属方案 =================
    # 基线：干净关卡 b10_next 口径（h=5，E_N 导出 0.082，d=1，c=0）；
    # 另在中度压力（c=0.1, d=0.5）下复核关键臂。
    results["section_B"] = {"profile": "C", "arms": {}}
    base_coeffs = combined_r5("R4", h=5, en_override=None, d=1.0)
    mod_coeffs = combined_r5("R4", h=5, en_override=None, d=0.5)
    mod_beta = b10n.beta_carrier(0.1, b10n.R_DEL["R4"])
    best_coeffs = combined_r5("R4", h=6, en_override=0.1, d=1.0)
    b_arms = [
        ("C_5ON2OFF_R4_clean", dict(coeffs=base_coeffs, dosing="5ON2OFF")),
        ("C_CONT_R4_clean", dict(coeffs=base_coeffs, dosing="CONT")),
        ("C_TITR_R4_clean", dict(coeffs=base_coeffs, dosing="TITR")),
        ("C_6ON1OFF_R4_clean", dict(coeffs=base_coeffs, dosing="6ON1OFF")),
        ("C_3ON1OFF_R4_clean", dict(coeffs=base_coeffs, dosing="3ON1OFF")),
        ("C_2ON1OFF_R4_clean", dict(coeffs=base_coeffs, dosing="2ON1OFF")),
        ("C_5ON2OFF_R6_clean", dict(
            coeffs=combined_r5("R6", h=5, en_override=None, d=1.0),
            dosing="5ON2OFF")),
        ("C_5ON2OFF_R10_clean", dict(
            coeffs=combined_r5("R10", h=5, en_override=None, d=1.0),
            dosing="5ON2OFF")),
        ("C_TITR_R6_clean", dict(
            coeffs=combined_r5("R6", h=5, en_override=None, d=1.0),
            dosing="TITR")),
        ("C_TITR_R10_clean", dict(
            coeffs=combined_r5("R10", h=5, en_override=None, d=1.0),
            dosing="TITR")),
        ("C_RTfirst_5ON2OFF_R4_clean", dict(coeffs=base_coeffs, dosing="5ON2OFF",
                                            rt_first=True)),
        ("C_RTfirst_TITR_R4_clean", dict(coeffs=base_coeffs, dosing="TITR",
                                         rt_first=True)),
        ("C_RTfirst_5ON2OFF_R6_clean", dict(
            coeffs=combined_r5("R6", h=5, en_override=None, d=1.0),
            dosing="5ON2OFF", rt_first=True)),
        ("C_RTfirst_CONT_R4_clean", dict(coeffs=base_coeffs, dosing="CONT",
                                         rt_first=True)),
        ("C_5ON2OFF_R4_mod", dict(coeffs=mod_coeffs, dosing="5ON2OFF",
                                  carrier_beta=mod_beta)),
        ("C_TITR_R4_mod", dict(coeffs=mod_coeffs, dosing="TITR",
                               carrier_beta=mod_beta)),
        ("C_RTfirst_5ON2OFF_R4_mod", dict(coeffs=mod_coeffs, dosing="5ON2OFF",
                                          carrier_beta=mod_beta, rt_first=True)),
        ("C_5ON2OFF_R4_bestcorner", dict(coeffs=best_coeffs, dosing="5ON2OFF")),
        ("C_TITR_R4_bestcorner", dict(coeffs=best_coeffs, dosing="TITR")),
        ("C_RTfirst_5ON2OFF_R4_bestcorner", dict(coeffs=best_coeffs,
                                                 dosing="5ON2OFF", rt_first=True)),
    ]
    for arm_key, spec in b_arms:
        cells = {}
        for gk in ("KRAS", "IDH"):
            s = run_cell("C", gk, spec["coeffs"], dosing=spec["dosing"],
                         carrier_beta=spec.get("carrier_beta", 0.0),
                         n=200, rt_first=spec.get("rt_first", False))
            cells[gk] = s
            total += s["n"]
        row = {"tol365": profile_mean(cells, "tolerable_closure_365d"),
               "tol180": profile_mean(cells, "tolerable_closure_180d"),
               "tol90": profile_mean(cells, "tolerable_closure_90d"),
               "closure365": profile_mean(cells, "closure_365d"),
               "escape365": profile_mean(cells, "escape_365d"),
               "toxic": profile_mean(cells, "N_toxic_frac"),
               "tol365_KRAS": cells["KRAS"]["tolerable_closure_365d"],
               "tol365_IDH": cells["IDH"]["tolerable_closure_365d"],
               "spec": {k: (v if not isinstance(v, dict) else
                            {kk: vv for kk, vv in v.items()})
                        for k, v in spec.items() if k != "coeffs"},
               "rt_scales_mean_median": getattr(run_cell, "last_rt_scales", None)
               if spec.get("rt_first") else None}
        results["section_B"]["arms"][arm_key] = row
        print(f"[B {arm_key}] tol365={row['tol365']:.3f} "
              f"closure365={row['closure365']:.3f} escape365={row['escape365']:.3f} "
              f"tox={row['toxic']:.3f}", flush=True)

    # ================= C) c 阈值（固定 5给2停，b10_next 基线） =================
    C_SCAN = (0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15, 0.18,
              0.22, 0.26, 0.30, 0.35, 0.40)
    results["section_C"] = {"dosing": "fixed 5ON2OFF, R4, h=5, E_N coupled 0.082, d=1",
                            "c_levels": list(C_SCAN), "by_profile": {}}
    c_coeffs = combined_r5("R4", h=5, en_override=None, d=1.0)
    for pk in PROFILES:
        series = []
        for cval in C_SCAN:
            cbeta = b10n.beta_carrier(cval, b10n.R_DEL["R4"])
            cells = {}
            for gk in ("KRAS", "IDH"):
                s = run_cell(pk, gk, c_coeffs, dosing="5ON2OFF",
                             carrier_beta=cbeta, n=200)
                cells[gk] = s
                total += s["n"]
            series.append((cval, profile_mean(cells, "tolerable_closure_365d"),
                           profile_mean(cells, "N_toxic_frac")))
        results["section_C"]["by_profile"][pk] = [
            {"c": cval, "tol365": tol, "toxic": tox} for cval, tol, tox in series]
        print(f"[C {pk}] " + " ".join(f"c{cval}:{tol:.2f}"
              for cval, tol, _ in series), flush=True)

    def crossing(series, level):
        """tol365 首次跌破 level 时的 c（相邻两点线性插值）；c=0 已在
        level 下记 0.0；扫到 0.40 仍未跌破记 '>0.40'。"""
        pts = [(d["c"], d["tol365"]) for d in series]
        if pts[0][1] < level:
            return 0.0
        for (c0, v0), (c1, v1) in zip(pts, pts[1:]):
            if v1 < level <= v0:
                if v0 == v1:
                    return c0
                return c0 + (v0 - level) / (v0 - v1) * (c1 - c0)
        return ">0.40"
    results["section_C"]["thresholds"] = {}
    for pk in PROFILES:
        series = results["section_C"]["by_profile"][pk]
        results["section_C"]["thresholds"][pk] = {
            "c_at_tol365_80pct": crossing(series, 0.80),
            "c_at_tol365_50pct": crossing(series, 0.50),
        }

    # ================= D) 给药形态再确认 =================
    DOSINGS = ["CONT", "5ON2OFF", "6ON1OFF", "3ON1OFF", "4ON3OFF", "2ON1OFF", "TITR"]
    results["section_D"] = {"dosings": DOSINGS, "arms": {}}
    d_clean = combined_r5("R4", h=5, en_override=None, d=1.0)
    d_mod = combined_r5("R4", h=5, en_override=None, d=0.5)
    for pressure, coeffs, cbeta in (("clean", d_clean, 0.0),
                                    ("moderate_c0.1_d0.5", d_mod, mod_beta)):
        for dosing in DOSINGS:
            row = {"profiles": {}}
            for pk in PROFILES:
                cells = {}
                for gk in ("KRAS", "IDH"):
                    s = run_cell(pk, gk, coeffs, dosing=dosing,
                                 carrier_beta=cbeta, n=200)
                    cells[gk] = s
                    total += s["n"]
                row["profiles"][pk] = {
                    "tol365": profile_mean(cells, "tolerable_closure_365d"),
                    "tol90": profile_mean(cells, "tolerable_closure_90d"),
                    "toxic": profile_mean(cells, "N_toxic_frac"),
                    "mean_dose_mult": profile_mean(cells, "mean_dose_mult")
                    if dosing == "TITR" else 1.0,
                }
            row["mean_tol365"] = float(np.mean(
                [row["profiles"][pk]["tol365"] for pk in PROFILES]))
            row["mean_tol90"] = float(np.mean(
                [row["profiles"][pk]["tol90"] for pk in PROFILES]))
            results["section_D"]["arms"][f"{dosing}_{pressure}"] = row
            print(f"[D {dosing}_{pressure}] mean_tol365={row['mean_tol365']:.3f} "
                  + " ".join(f"{pk}={row['profiles'][pk]['tol365']:.2f}"
                             for pk in PROFILES), flush=True)
    # D 派生：滴定相对固定 5给2停的差值（分画像、两种压力）
    results["section_D"]["titration_delta_vs_5on2off_pp"] = {}
    for pressure in ("clean", "moderate_c0.1_d0.5"):
        t = results["section_D"]["arms"][f"TITR_{pressure}"]["profiles"]
        f = results["section_D"]["arms"][f"5ON2OFF_{pressure}"]["profiles"]
        results["section_D"]["titration_delta_vs_5on2off_pp"][pressure] = {
            "by_profile": {pk: (t[pk]["tol365"] - f[pk]["tol365"]) * 100
                           for pk in PROFILES},
            "mean_pp": float(np.mean([(t[pk]["tol365"] - f[pk]["tol365"]) * 100
                                      for pk in PROFILES])),
        }

    results["total_simulations_round5_main"] = int(total)
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL round5 main =", total)
    return results

if __name__ == "__main__":
    main()
