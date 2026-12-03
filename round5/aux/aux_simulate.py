"""
Round 5 辅线：b03 K 窗口验证（aux）
=====================================
定位：假说 + 计算建模，不是疗效证实，不是临床证据。全部结论只在模型假设下成立。

复用模型（与 b03_next 同一模型，不另起一套）：
  - 基础 ODE / 画像 / 终点 / 毒性定义：逐字复用 v16 simulate.py
    （H/L/N ODE，R_H=0.9/d、R_L=0.45/d、R_N=0.40/d，三药 = 糖药 +
    自噬抑制 eff_auto=0.6 + FAO 抑制 eff_fao=0.6，Euler dt=0.2 天，
    毒性 = 前 30 天 N 谷值 / N30，终点 = 可耐受闭环/闭环/逃逸/毒性）。
  - 双突变抽样：逐字复用 b03_next simulate.py 的 build_combo /
    profile_bp_combo / run_arm / summarise_long（KRAS+IDH 几何平均
    组合规则，alt=mid），horizon 365 天（b03_next 已把 v16 的
    T_END/NSTEP/SNAP_DAYS/SNAP_IDX 改为 365 天，本辅线不改）。
  - 加载方式：v16 先以模块名 'simulate' 占位，再用 importlib 以别名
    b03n_sim 加载 b03_next/simulate.py，避免两个同名 simulate.py
    的循环导入（直接 import 会把 b03_next 自己的文件当成 v16）。

相对 b03_next 的改动（全部注明，见 MODEL_CHANGES）：
  [AUX-1] K 再加密：新增 K=0.35（0.30 与 0.42 之间）；K=0.23/0.30/0.42
          由 b03_next 的 n=300 重跑为 n=500（同一抽样流，前 300 个
          抽样与 b03_next 逐值相同，多出的 200 个是同一 RNG 流的延续；
          SE 由 ≤2.9pp 降到 ≤2.2pp）。
  [AUX-2] 窗口外加密：新增 K=0.17（0.12 与 0.23 之间）与 K=0.50
          （0.42 与 0.60 之间），用于判断边界是断崖还是渐变；
          K=0.12/0.60 由 n=300 重跑为 n=500。
  [AUX-3] A 画像专属方案（新给药/新递送/新剂量，均在原模型参数上改，
          不改 ODE）：
          - 新给药码 sched=4：3给4停（每周给药 3 天，(day%7)<3）；
            sched=5：5给9停（每 14 天给药 5 天，(day%14)<5）。
            实现为对 v16.sched_on 的 monkey-patch，码 2（持续）/码 3
            （5给2停）的逻辑逐字照抄原函数，只加两支。
          - 新递送档 R10（E_T=5.0, E_N=0.5，v16 已有档位，本轮首次
            用于 KRAS+IDH）与假设性 R50（E_T=10.0, E_N=0.2，超出
            v09 前药上限 R25，纯假设压力测试，报告中明确标注）。
          - 减量：bp["S0"] 由 1.0 降为 0.7 / 0.5（糖药暴露量缩放；
            simulate_batch 里 S_cur 以 S0 为给药期目标值，故 S0 缩放
            等价于剂量缩放；其余参数不动）。
  [AUX-4] 单亲对照：标准 R4/R25 臂沿用 b03_next results.json 里
          n=500 的单亲重跑值（同一模型、同一抽样种子，不重复跑）；
          A 专属方案的单亲对照必须在同一新条件下重跑（新给药/新
          递送/新剂量下的 KRAS/IDH 单亲），本轮新跑，见 section C。

主终点：365 天可耐受闭环（闭环且无毒性）。“超过双亲”口径与 b03/b03_next
相同：同一画像、同一 R 档、同一给药、同一天数，可耐受闭环同时超过
两个单亲 ≥5pp 才算超过（n=500 时 SE≤2.2pp）。

参数依据：KRAS/IDH 定性方向沿用 b03 §2.2（Ying 2012、Son 2013、
Dang 2009；KRAS+IDH 在肝内胆管癌队列互斥罕见，Lowery 2018）；
双突变几何平均组合规则与 K/alt/u_L/g_up/r_mult 数值全部是假设，
未见公开数据；E_T/E_N 只有 R4 档落在 FDG 摄取比（2–5 倍）文献量级内；
R50、3给4停、5给9停、减量 S0=0.5/0.7 均为本轮新增假设，无文献依据。

作者：round5 辅线研究员（b03 K 窗口验证）；日期：2026-12-03
"""

import importlib.util
import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_SIMROOT = os.path.abspath(os.path.join(_HERE, "..", ".."))

# --- 加载 v16（占住模块名 'simulate'），再别名加载 b03_next ---
sys.path.insert(0, os.path.join(_SIMROOT, "versions", "v16"))
import simulate as v16  # noqa: E402  (v16 本体)

_spec = importlib.util.spec_from_file_location(
    "b03n_sim",
    os.path.join(_SIMROOT, "branches", "next_round", "b03_next", "simulate.py"))
b03n = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(b03n)
assert b03n.v16 is v16 and v16.T_END == 365.0

# --- [AUX-3] 新给药码：只加 sched 4/5，码 2/3 逻辑逐字照抄 v16.sched_on ---
_orig_sched_on = v16.sched_on


def _sched_on_aux(t, code):
    t = np.asarray(t, dtype=float)
    code = np.asarray(code)
    on = np.zeros(np.broadcast(t, code).shape, dtype=bool)
    on = np.where(code == 2, True, on)
    day = np.floor(t)
    on = np.where(code == 3, (day % 7) < 5, on)
    on = np.where(code == 4, (day % 7) < 3, on)    # 3给4停（新增）
    on = np.where(code == 5, (day % 14) < 5, on)   # 5给9停（新增）
    return on


v16.sched_on = _sched_on_aux

OUTDIR = _HERE
FIGDIR = os.path.join(_HERE, "aux_figures")
os.makedirs(FIGDIR, exist_ok=True)

PROFILES = ["A", "B", "C", "D", "E", "F"]
SCHED_NAMES = {2: "continuous", 3: "5on2off", 4: "3on4off", 5: "5on9off"}
DELIVERY_STD = {"R4": (2.0, 0.5), "R25": (5.0, 0.2)}

with open(os.path.join(_SIMROOT, "branches", "next_round", "b03_next",
                       "results.json"), encoding="utf-8") as f:
    B03N = json.load(f)

TOTAL = [0]  # 新增模拟次数计数器


def strip(s):
    """去掉 H/L 均值，只留终点率，减小 results.json 体积。"""
    return {k: v for k, v in s.items()
            if not (k.startswith("H_mean_") or k.startswith("L_mean_"))}


def run_combo_fixedK(pk, kval, E_T, E_N, sched, n=500, dose=1.0):
    """KRAS+IDH 固定 K 一臂；dose 为 bp S0 缩放（1.0=原剂量）。"""
    base = b03n.build_combo(pk, "KRAS_IDH", n=n, alt_rule="mid")
    base = dict(base, K=np.full(n, kval))
    bp = b03n.profile_bp_combo(pk, "KRAS_IDH")
    if dose != 1.0:
        bp = dict(bp, S0=bp["S0"] * dose)
    s = b03n.run_arm(base, bp, E_T, E_N, sched)
    TOTAL[0] += s["n"]
    return strip(s)


def run_single(pk, gk, E_T, E_N, sched, n=500, dose=1.0):
    """KRAS/IDH 单亲一臂（v16.build_random 原样抽样）。"""
    base = v16.build_random(pk, gk, n=n)
    bp = v16.profile_bp(pk, gk)
    if dose != 1.0:
        bp = dict(bp, S0=bp["S0"] * dose)
    s = b03n.run_arm(base, bp, E_T, E_N, sched)
    TOTAL[0] += s["n"]
    return strip(s)


def parent_best(pk, dk, sched_name, day=365):
    """标准 R4/R25 臂的双亲最好值（沿用 b03_next n=500 单亲重跑）。"""
    kr = B03N["single_parents"]["KRAS"][pk][dk][sched_name][f"tolerable_closure_{day}d"]
    idh = B03N["single_parents"]["IDH"][pk][dk][sched_name][f"tolerable_closure_{day}d"]
    return kr, idh, max(kr, idh)


def beats_entry(arm, pk, dk, sched_name, day=365):
    kr, idh, best = parent_best(pk, dk, sched_name, day)
    tol = arm[f"tolerable_closure_{day}d"]
    return {"tol": tol, "kras_single": kr, "idh_single": idh,
            "best_parent": best,
            "beats_both_pp": float((tol - best) * 100),
            "beats_both_5pp": bool(tol - best >= 0.05),
            "closure": arm[f"closure_{day}d"],
            "escape": arm[f"escape_{day}d"],
            "toxic": arm["N_toxic_frac"]}


def main():
    results = {
        "branch": "round5_aux_b03_K_window",
        "parent": "b03_next (v16)",
        "horizon_days": 365,
        "n_per_arm": 500,
        "model_changes": [
            "[AUX-1] K再加密：新增K=0.35；K=0.23/0.30/0.42 由b03_next n=300重跑为n=500（同一抽样流，前300个抽样逐值相同）",
            "[AUX-2] 窗口外加密：新增K=0.17/0.50；K=0.12/0.60 由n=300重跑为n=500",
            "[AUX-3] A专属：新给药码sched=4（3给4停）/sched=5（5给9停，v16.sched_on monkey-patch，码2/3逻辑照抄）；新递送R10(E_T=5,E_N=0.5，v16已有档位）与假设性R50(E_T=10,E_N=0.2，超v09上限）；减量bp S0=0.7/0.5",
            "[AUX-4] 标准臂双亲沿用b03_next results.json n=500单亲重跑值；A专属方案单亲对照在同一新条件下新跑",
            "其余：ODE/画像/毒性/终点/双突变几何平均组合规则逐字复用b03_next/v16；horizon 365天",
        ],
    }

    # ---------- 复核：与 b03_next 逐格对照（应为 0.0pp） ----------
    rep = {}
    base = b03n.build_combo("B", "KRAS_IDH", n=500, alt_rule="mid")
    bp = b03n.profile_bp_combo("B", "KRAS_IDH")
    s = b03n.run_arm(base, bp, 2.0, 0.5, 3)
    TOTAL[0] += s["n"]
    rep["kras_idh_mid_B_R4_5on2off_tol365"] = float(s["tolerable_closure_365d"])
    rep["kras_idh_mid_B_R4_5on2off_tol365_b03_next"] = float(
        B03N["kras_idh_mid"]["B"]["R4"]["5on2off"]["tolerable_closure_365d"])
    rep["kras_idh_mid_diff_pp"] = float(
        (s["tolerable_closure_365d"] - B03N["kras_idh_mid"]["B"]["R4"]["5on2off"]["tolerable_closure_365d"]) * 100)
    s_idh = run_single("A", "IDH", 2.0, 0.5, 3, n=500)
    rep["idh_single_A_R4_5on2off_tol365"] = float(s_idh["tolerable_closure_365d"])
    rep["idh_single_A_R4_5on2off_tol365_b03_next"] = float(
        B03N["single_parents"]["IDH"]["A"]["R4"]["5on2off"]["tolerable_closure_365d"])
    rep["idh_single_diff_pp"] = float(
        (s_idh["tolerable_closure_365d"] - B03N["single_parents"]["IDH"]["A"]["R4"]["5on2off"]["tolerable_closure_365d"]) * 100)
    results["replication_check"] = rep
    print("REPLICATION:", rep, flush=True)

    # ---------- (a) K 窗口再加密：K=0.23/0.30/0.35/0.42，六画像，R4/R25 × 2 给药 ----------
    results["section_a_K_refined"] = {}
    results["section_a_beats_365"] = {}
    for pk in PROFILES:
        results["section_a_K_refined"][pk] = {}
        for kval in (0.23, 0.30, 0.35, 0.42):
            results["section_a_K_refined"][pk][str(kval)] = {}
            for dk, (et, en) in DELIVERY_STD.items():
                results["section_a_K_refined"][pk][str(kval)][dk] = {}
                for sched in (2, 3):
                    arm = run_combo_fixedK(pk, kval, et, en, sched, n=500)
                    results["section_a_K_refined"][pk][str(kval)][dk][SCHED_NAMES[sched]] = arm
                    results["section_a_beats_365"][f"{pk}_K{kval}_{dk}_{SCHED_NAMES[sched]}"] = \
                        beats_entry(arm, pk, dk, SCHED_NAMES[sched], day=365)
        print(f"[a {pk}] R4 5on2off tol365 by K: " + ", ".join(
            f"{k}:{results['section_a_K_refined'][pk][str(k)]['R4']['5on2off']['tolerable_closure_365d']:.3f}"
            for k in (0.23, 0.30, 0.35, 0.42)), flush=True)

    # ---------- (b) 窗口外失效：K=0.12/0.17/0.50/0.60，R4 × 2 给药 ----------
    results["section_b_outside_window"] = {}
    results["section_b_beats_365"] = {}
    for pk in PROFILES:
        results["section_b_outside_window"][pk] = {}
        for kval in (0.12, 0.17, 0.50, 0.60):
            results["section_b_outside_window"][pk][str(kval)] = {}
            for sched in (2, 3):
                arm = run_combo_fixedK(pk, kval, 2.0, 0.5, sched, n=500)
                results["section_b_outside_window"][pk][str(kval)][SCHED_NAMES[sched]] = arm
                results["section_b_beats_365"][f"{pk}_K{kval}_R4_{SCHED_NAMES[sched]}"] = \
                    beats_entry(arm, pk, "R4", SCHED_NAMES[sched], day=365)
        print(f"[b {pk}] R4 5on2off tol365 K=0.12/0.17/0.50/0.60: " + ", ".join(
            f"{k}:{results['section_b_outside_window'][pk][str(k)]['5on2off']['tolerable_closure_365d']:.3f}"
            for k in (0.12, 0.17, 0.50, 0.60)), flush=True)

    # ---------- (b) 派生：365 天 R4 5给2停全 K 曲线（新跑 + b03_next 两端） ----------
    curve = {}
    for pk in PROFILES:
        row = {}
        for kval in (0.12, 0.17, 0.23, 0.30, 0.35, 0.42, 0.50, 0.60):
            src = results["section_a_K_refined"] if kval in (0.23, 0.30, 0.35, 0.42) \
                else results["section_b_outside_window"]
            arm = src[pk][str(kval)]["R4"]["5on2off"] if kval in (0.23, 0.30, 0.35, 0.42) \
                else src[pk][str(kval)]["5on2off"]
            row[str(kval)] = beats_entry(arm, pk, "R4", "5on2off", day=365)
        # b03_next 两端（n=300，仅作曲线端点参考，标注来源）
        for kval in (0.05, 0.08, 0.90):
            arm = B03N["k_fixed_scan"][pk][str(kval)]["R4"]["5on2off"]
            e = beats_entry(arm, pk, "R4", "5on2off", day=365)
            e["source"] = "b03_next n=300"
            row[str(kval)] = e
        curve[pk] = row
    results["K_curve_365_R4_5on2off"] = curve
    # 每画像 365 天成立区间（新跑 8 点，≥5pp 口径）
    window = {}
    for pk in PROFILES:
        good = [float(k) for k in ("0.12", "0.17", "0.23", "0.3", "0.35", "0.42", "0.5", "0.6")
                if curve[pk][k]["beats_both_5pp"]]
        window[pk] = {"beats_both_K_365d_R4_5on2off": good,
                      "range_365d": [min(good), max(good)] if good else None}
    results["K_window_365d_R4_5on2off_new8"] = window
    common = sorted(set(window["B"]["beats_both_K_365d_R4_5on2off"])
                    & set(window["C"]["beats_both_K_365d_R4_5on2off"])
                    & set(window["D"]["beats_both_K_365d_R4_5on2off"])
                    & set(window["E"]["beats_both_K_365d_R4_5on2off"])
                    & set(window["F"]["beats_both_K_365d_R4_5on2off"]))
    results["K_window_365d_R4_5on2off_common_B_to_F"] = common
    results["K_window_365d_R4_5on2off_common_all6"] = sorted(
        set(common) & set(window["A"]["beats_both_K_365d_R4_5on2off"]))
    print("WINDOW 365d R4 5on2off:", window, "common B-F:", common, flush=True)

    # ---------- (c) A 画像专属方案 ----------
    # 方案定义：(E_T, E_N, sched, dose, 标注)
    variants = {
        "baseline_R4_5on2off": (2.0, 0.5, 3, 1.0, "基线（section a 同格，不新跑组合，只补单亲对照时引用）"),
        "R10_5on2off": (5.0, 0.5, 3, 1.0, "换递送档：R10（E_T=5,E_N=0.5，v16已有档位）"),
        "R50_5on2off": (10.0, 0.2, 3, 1.0, "换递送档：假设性R50（E_T=10,E_N=0.2，超v09前药上限，仅压力测试）"),
        "R4_3on4off": (2.0, 0.5, 4, 1.0, "换给药形态：3给4停（新增sched=4）"),
        "R4_5on9off": (2.0, 0.5, 5, 1.0, "换给药形态：5给9停（新增sched=5，每14天给5天）"),
        "R4_5on2off_dose0.7": (2.0, 0.5, 3, 0.7, "减量：S0=0.7"),
        "R4_5on2off_dose0.5": (2.0, 0.5, 3, 0.5, "减量：S0=0.5"),
        "R25_3on4off": (5.0, 0.2, 4, 1.0, "换递送+换给药：R25 + 3给4停"),
    }
    results["section_c_A_rescue"] = {}
    for vname, (et, en, sched, dose, note) in variants.items():
        entry = {"note": note, "E_T": et, "E_N": en,
                 "sched": SCHED_NAMES[sched], "dose_S0": dose, "by_K": {}}
        # 单亲对照（同一新条件下新跑；基线用 b03_next 单亲值，不新跑）
        parents = {}
        for gk in ("KRAS", "IDH"):
            if vname == "baseline_R4_5on2off":
                parents[gk] = B03N["single_parents"][gk]["A"]["R4"]["5on2off"]["tolerable_closure_365d"]
            else:
                parents[gk] = run_single("A", gk, et, en, sched, n=500, dose=dose)["tolerable_closure_365d"]
        entry["parents_tol365"] = parents
        entry["best_parent_tol365"] = max(parents.values())
        for kval in (0.23, 0.30):
            if vname == "baseline_R4_5on2off":
                arm = results["section_a_K_refined"]["A"][str(kval)]["R4"]["5on2off"]
            else:
                arm = run_combo_fixedK("A", kval, et, en, sched, n=500, dose=dose)
            tol = arm["tolerable_closure_365d"]
            entry["by_K"][str(kval)] = {
                "tol365": tol, "closure365": arm["closure_365d"],
                "escape365": arm["escape_365d"], "toxic": arm["N_toxic_frac"],
                "beats_both_pp": float((tol - max(parents.values())) * 100),
                "beats_both_5pp": bool(tol - max(parents.values()) >= 0.05),
            }
        results["section_c_A_rescue"][vname] = entry
        print(f"[c A {vname}] parents={parents} " + ", ".join(
            f"K{k}: tol={entry['by_K'][str(k)]['tol365']:.3f} beats={entry['by_K'][str(k)]['beats_both_pp']:+.1f}pp"
            for k in (0.23, 0.30)), flush=True)

    results["total_simulations_aux"] = int(TOTAL[0])
    results["counts"] = {
        "section_a": 4 * 6 * 2 * 2 * 500,
        "section_b": 4 * 6 * 2 * 500,
        "section_c_combo": 7 * 2 * 500,
        "section_c_parents": 7 * 2 * 500,
        "replication": 2 * 500,
    }
    with open(os.path.join(OUTDIR, "aux_results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE aux_results.json; TOTAL aux =", TOTAL[0])
    return results


if __name__ == "__main__":
    main()
