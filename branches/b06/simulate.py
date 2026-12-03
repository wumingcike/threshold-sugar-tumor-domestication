"""
分支 b06：v15 的载体毒性与灌注组合
=====================================
定位：本文件是“假说 + 计算建模”研究的分支模拟，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

父版本：v15（v09 现实检验：载体毒性 c + 核心灌注折扣 d）。
v15 结论：R=4 在中度组合压力 (c=0.1, d=0.5) 下 0/6 画像过 50%，
六画像平均可耐受闭环 29.5%；R=25 在中度压力下救回 B/C/D/F
（85.0%/73.0%/84.5%/81.0%），A、E 归零。

本分支 b06 问三个问题（全部沿用 v15 模型，逐字复用其代码与采样框，
不改任何机制，只扫新的参数组合）：
  Q1 三档压力场景：轻度 (c=0.02, d=0.9)、中度 (c=0.1, d=0.5，即 v15
     基准)、重度 (c=0.2, d=0.3)，在 R=4、25 两档下分六画像报告
     可耐受闭环 / 逃逸 / 毒性（持续与 5给2停）。
  Q2 载体改进：d=0.5 固定，c 从 0.1 降到 0.05、0.02（另加 c=0 作
     无载体毒性上限对照）时，R=4 与 R=25 的可耐受闭环回升几个百分点。
  Q3 临界值：c 与 d 各自的临界值——超过多少则任何 R（R∈{1,4,10,25}，
     5给2停口径）都过不了 50% 可耐受闭环。c 临界扫 d=0.5 固定；
     d 临界扫 c=0.1 固定。单调性保证：c 只影响 N 毒性（不影响闭环），
     d 只影响肿瘤闭环（不影响毒性），故 max_R 可耐受闭环随 c 升 / d 降
     单调不增，临界值以区间形式报告。

参数来源（诚实标注）：
- c、d 全部是假设，没有针对本假说分子的实测数据（沿用 v15 §2.2）：
  c=0.1 为轻度载体毒性（约为第二药毒性系数的一半量级），c=0.3 为重度；
  d 取值覆盖 v3 灌注系数 g=0.1/0.2/0.4 的量级并向乐观方向延伸。
  本分支新增的 c=0.02 / 0.05 / 0.15 / 0.2 / 0.4 与 d=0.9 / 0.7 / 0.6 /
  0.4 / 0.3 / 0.1 同样是假设网格点，只用于定位临界区间，不代表实测值。
- 轻度场景 (c=0.02, d=0.9)：c 取 v15 轻度档 (0.1) 的 1/5，d 取比 v15
  最轻档 (0.8) 更乐观一档；重度场景 (c=0.2, d=0.3)：c 介于 v15 轻度
  与重度之间，d 介于 v15 中度与重度之间。两档均非 v15 原扫点，是本
  分支为“组合场景”新设的档位，定义见 results.json。
- 其余参数（画像定义、采样框 K~loguniform(0.05,1.0)、n~U(2,8)、
  eff_auto=eff_fao=0.6、beta_car=c*log2(R)/2、f_core=0.5）逐字沿用 v15/v09/v4。

扫描设计（每臂 n=200，同 v15 种子，可直接对照）：
- G1 三档压力场景：6 画像 x R{4,25} x 场景{轻/中/重} x 给药{持续,5给2停}
  = 72 臂。
- G2 载体改进：6 画像 x R{4,25} x c{0, 0.02, 0.05}（d=0.5 固定）
  x 给药{持续,5给2停} = 72 臂；c=0.1 对照来自 G1。
- G3 c 临界：6 画像 x R{1,4,10,25} x c{0,0.02,0.05,0.1,0.15,0.2,0.3,0.4}
  （d=0.5 固定，5给2停）= 192 臂（含与 G1/G2 重合臂，去重后执行）。
- G4 d 临界：6 画像 x R{1,4,10,25} x d{1.0,0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1}
  （c=0.1 固定，5给2停）= 240 臂（含与 G1 重合臂，去重后执行）。
- 去重后唯一臂数与总模拟次数见 results.json 的 "total_simulations_b06"。
  重合臂只跑一次、结果复用，不重复计入总数。

验证（V15 复现）：中度场景 R=4/R=25 的 5给2停臂应与 v15 报告表 3.1/§3.3
逐数一致（R=4：A 33.0 / B 35.5 / C 25.0 / D 33.5 / E 18.0 / F 32.0；
R=25：A 0.0 / B 85.0 / C 73.0 / D 84.5 / E 0.0 / F 81.0）。程序末尾自动核对。
"""

import importlib.util
import json
import math
import os

import numpy as np

OUTDIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUTDIR, exist_ok=True)
V15_PATH = os.path.expanduser(
    "~/workspace/tumor-threshold-sim/versions/v15/simulate.py")
spec = importlib.util.spec_from_file_location("v15_sim", V15_PATH)
v15 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v15)

PROFILES = ["A", "B", "C", "D", "E", "F"]
PROFILE_LABELS = {k: v15.PROFILES[k]["label"] for k in PROFILES}
N_PER_ARM = 200

SCENARIOS = {
    "mild": {"c": 0.02, "d": 0.9, "label": "轻度 (c=0.02, d=0.9)"},
    "moderate": {"c": 0.1, "d": 0.5, "label": "中度 (c=0.1, d=0.5, v15 基准)"},
    "severe": {"c": 0.2, "d": 0.3, "label": "重度 (c=0.2, d=0.3)"},
}
C_CRIT_GRID = [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4]
D_CRIT_GRID = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1]
R_CRIT = [1, 4, 10, 25]

_cache = {}
_runs_executed = [0]


def run_cached(pk, R, c, d, sched):
    """跑一臂（n=200，同 v15 种子）；重合臂只跑一次，结果复用。"""
    key = (pk, R, round(float(c), 6), round(float(d), 6), int(sched))
    if key in _cache:
        return _cache[key]
    base_P = v15.build_profile_random(pk, n=N_PER_ARM)
    bp = v15.profile_bp(pk)
    s, _ = v15.run_arm(base_P, bp, R, c, d, sched)
    _runs_executed[0] += 1
    # 只保留报告需要的字段，避免 results.json 过大
    out = {
        "n": s["n"],
        "closure_90d": s["closure_90d"],
        "tolerable_closure_90d": s["tolerable_closure_90d"],
        "escape_90d": s["escape_90d"],
        "N_toxic_frac": s["N_toxic_frac"],
        "closure_180d": s["closure_180d"],
        "tolerable_closure_180d": s["tolerable_closure_180d"],
        "H_core_frac_90d_mean": s["H_core_frac_90d_mean"],
    }
    _cache[key] = out
    return out


def main():
    results = {
        "branch": "b06",
        "parent_version": "v15",
        "idea": "v15 的载体毒性与灌注组合：三档压力场景 x R=4/25；"
                "载体改进 c 0.1->0.05/0.02 时 R 恢复多少；c 与 d 各自的临界值。",
        "model": "逐字复用 v15 simulate.py（v4 三药 + v09 递送 + V15-1 载体毒性 "
                 "beta_car=c*log2(R)/2 + V15-2 核心/边缘两室 E_T_core=E_T*d，"
                 "f_core=0.5）；采样框与种子逐字沿用 v09/v4，每臂 n=200。",
        "scenarios": {k: {"c": v["c"], "d": v["d"], "label": v["label"]}
                      for k, v in SCENARIOS.items()},
        "parameter_sources": {
            "c_grid": "假设，无针对本假说分子的实测数据（沿用 v15 §2.2；"
                      "c=0.1 轻度约为第二药毒性系数的一半量级，c=0.3 重度与糖药"
                      "低 K 时毒性量级相当）。新增 c=0.02/0.05/0.15/0.2/0.4 为"
                      "定位临界区间而设的假设网格点。",
            "d_grid": "假设，取值覆盖 v3 灌注系数 g=0.1/0.2/0.4 的量级并向乐观"
                      "方向延伸（沿用 v15 §2.2）。新增 d=0.9/0.7/0.6/0.4/0.1 为"
                      "定位临界区间而设的假设网格点。",
            "mild_severe_definitions": "本分支新设：轻度 (c=0.02, d=0.9) 为 v15 "
                      "轻度档的更乐观组合；重度 (c=0.2, d=0.3) 介于 v15 中度与"
                      "重度之间。均非 v15 原扫点。",
            "R_values": "R=4 (E_T=2, E_N=0.5)、R=25 (E_T=5, E_N=0.2)，与 v09 "
                        "D2/D4 逐一对应；临界扫描另加 R=1 (1, 1.0) 与 R=10 (5, 0.5)。",
        },
        "profiles": PROFILE_LABELS,
        "n_per_arm": N_PER_ARM,
    }

    # ---------- G1 三档压力场景 ----------
    results["G1_scenarios"] = {}
    for pk in PROFILES:
        results["G1_scenarios"][pk] = {}
        for scen_key, scen in SCENARIOS.items():
            results["G1_scenarios"][pk][scen_key] = {}
            for R in (4, 25):
                results["G1_scenarios"][pk][scen_key][f"R{R}"] = {}
                for sched in (2, 3):
                    results["G1_scenarios"][pk][scen_key][f"R{R}"][f"sched{sched}"] = \
                        run_cached(pk, R, scen["c"], scen["d"], sched)
        print(f"[G1 {pk}] done, arms executed={_runs_executed[0]}", flush=True)

    # ---------- G2 载体改进：d=0.5 固定，c=0 / 0.02 / 0.05（c=0.1 对照在 G1） ----------
    results["G2_carrier_improvement"] = {}
    for pk in PROFILES:
        results["G2_carrier_improvement"][pk] = {}
        for c in (0.0, 0.02, 0.05):
            results["G2_carrier_improvement"][pk][f"c{c:g}"] = {}
            for R in (4, 25):
                results["G2_carrier_improvement"][pk][f"c{c:g}"][f"R{R}"] = {}
                for sched in (2, 3):
                    results["G2_carrier_improvement"][pk][f"c{c:g}"][f"R{R}"][f"sched{sched}"] = \
                        run_cached(pk, R, c, 0.5, sched)
        print(f"[G2 {pk}] done, arms executed={_runs_executed[0]}", flush=True)

    # 载体改进的回升量（百分点，相对 c=0.1 中度场景，d=0.5 固定）
    results["G2_recovery_pp"] = {}
    for pk in PROFILES:
        results["G2_recovery_pp"][pk] = {}
        for R in (4, 25):
            results["G2_recovery_pp"][pk][f"R{R}"] = {}
            for sched in (2, 3):
                base = results["G1_scenarios"][pk]["moderate"][f"R{R}"][f"sched{sched}"]["tolerable_closure_90d"]
                row = {"baseline_c0.1": base}
                for c in (0.02, 0.05, 0.0):
                    val = results["G2_carrier_improvement"][pk][f"c{c:g}"][f"R{R}"][f"sched{sched}"]["tolerable_closure_90d"]
                    row[f"c{c:g}"] = val
                    row[f"recovery_pp_c{c:g}_vs_c0.1"] = round((val - base) * 100, 1)
                results["G2_recovery_pp"][pk][f"R{R}"][f"sched{sched}"] = row

    # ---------- G3 c 临界：d=0.5 固定，5给2停，R∈{1,4,10,25} ----------
    results["G3_c_critical"] = {"d_fixed": 0.5, "sched": 3, "R_values": R_CRIT,
                                "c_grid": C_CRIT_GRID, "by_profile": {}}
    for pk in PROFILES:
        results["G3_c_critical"]["by_profile"][pk] = {}
        for c in C_CRIT_GRID:
            results["G3_c_critical"]["by_profile"][pk][f"c{c:g}"] = {}
            best = 0.0
            best_R = None
            for R in R_CRIT:
                s = run_cached(pk, R, c, 0.5, 3)
                results["G3_c_critical"]["by_profile"][pk][f"c{c:g}"][f"R{R}"] = s
                if s["tolerable_closure_90d"] > best:
                    best = s["tolerable_closure_90d"]
                    best_R = R
            results["G3_c_critical"]["by_profile"][pk][f"c{c:g}"]["max_over_R"] = best
            results["G3_c_critical"]["by_profile"][pk][f"c{c:g}"]["best_R"] = best_R
        print(f"[G3 {pk}] done, arms executed={_runs_executed[0]}", flush=True)

    # ---------- G4 d 临界：c=0.1 固定，5给2停，R∈{1,4,10,25} ----------
    results["G4_d_critical"] = {"c_fixed": 0.1, "sched": 3, "R_values": R_CRIT,
                                "d_grid": D_CRIT_GRID, "by_profile": {}}
    for pk in PROFILES:
        results["G4_d_critical"]["by_profile"][pk] = {}
        for d in D_CRIT_GRID:
            results["G4_d_critical"]["by_profile"][pk][f"d{d:g}"] = {}
            best = 0.0
            best_R = None
            for R in R_CRIT:
                s = run_cached(pk, R, 0.1, d, 3)
                results["G4_d_critical"]["by_profile"][pk][f"d{d:g}"][f"R{R}"] = s
                if s["tolerable_closure_90d"] > best:
                    best = s["tolerable_closure_90d"]
                    best_R = R
            results["G4_d_critical"]["by_profile"][pk][f"d{d:g}"]["max_over_R"] = best
            results["G4_d_critical"]["by_profile"][pk][f"d{d:g}"]["best_R"] = best_R
        print(f"[G4 {pk}] done, arms executed={_runs_executed[0]}", flush=True)

    # ---------- 临界值汇总（区间形式；单调性保证见文件头） ----------
    def crit_c(pk):
        """最小的 c 使得 max_R 可耐受闭环 <50%；返回区间
        (上一个仍 >=50% 的 c, 第一个 <50% 的 c)；若 c=0 已 <50% 则为 None（无解）。"""
        prev = None
        for c in C_CRIT_GRID:
            mx = results["G3_c_critical"]["by_profile"][pk][f"c{c:g}"]["max_over_R"]
            if mx < 0.50:
                return {"last_c_still_ge_50": prev, "first_c_below_50": c,
                        "note": "c 超过该区间则任何 R（1/4/10/25，5给2停，d=0.5）都过不了 50%。"
                                if prev is not None else
                                "c=0 时 max_R 已 <50%：即使无载体毒性也过不了 50%（灌注 d=0.5 本身已锁死）。"}
            prev = c
        return {"last_c_still_ge_50": prev, "first_c_below_50": None,
                "note": "扫到 c=0.4 时 max_R 仍 >=50%：本网格内无 c 临界值。"}

    def crit_d(pk):
        """d 从 1.0 向下扫，第一个 max_R <50% 的 d；返回区间
        (上一个仍 >=50% 的 d, 第一个 <50% 的 d)。"""
        prev = None
        for d in D_CRIT_GRID:
            mx = results["G4_d_critical"]["by_profile"][pk][f"d{d:g}"]["max_over_R"]
            if mx < 0.50:
                return {"last_d_still_ge_50": prev, "first_d_below_50": d,
                        "note": "d 跌破该区间则任何 R（1/4/10/25，5给2停，c=0.1）都过不了 50%。"
                                if prev is not None else
                                "d=1.0 时 max_R 已 <50%：即使无灌注限制也过不了 50%（载体毒性 c=0.1 本身已锁死）。"}
            prev = d
        return {"last_d_still_ge_50": prev, "first_d_below_50": None,
                "note": "扫到 d=0.1 时 max_R 仍 >=50%：本网格内无 d 临界值。"}

    results["critical_values"] = {}
    for pk in PROFILES:
        results["critical_values"][pk] = {
            "c_critical_at_d0.5_5on2off": crit_c(pk),
            "d_critical_at_c0.1_5on2off": crit_d(pk),
        }

    # ---------- 验证：中度场景应逐数复现 v15 ----------
    v15_expected = {  # v15 报告表 3.1 / §3.3，5给2停
        ("A", 4): 0.330, ("B", 4): 0.355, ("C", 4): 0.250,
        ("D", 4): 0.335, ("E", 4): 0.180, ("F", 4): 0.320,
        ("A", 25): 0.000, ("B", 25): 0.850, ("C", 25): 0.730,
        ("D", 25): 0.845, ("E", 25): 0.000, ("F", 25): 0.810,
    }
    results["validation_vs_v15"] = {}
    ok = True
    for (pk, R), exp in v15_expected.items():
        got = results["G1_scenarios"][pk]["moderate"][f"R{R}"]["sched3"]["tolerable_closure_90d"]
        match = abs(got - exp) < 1e-9
        ok = ok and match
        results["validation_vs_v15"][f"{pk}_R{R}_moderate_5on2off"] = {
            "v15_expected": exp, "b06_got": got, "exact_match": bool(match)}
        print(f"[validate {pk} R{R}] v15={exp:.3f} b06={got:.3f} "
              f"{'PASS' if match else 'FAIL'}", flush=True)
    results["validation_vs_v15"]["overall"] = "PASS" if ok else "FAIL"
    print("VALIDATION vs v15:", "PASS" if ok else "FAIL", flush=True)

    results["unique_arms_executed"] = int(_runs_executed[0])
    results["total_simulations_b06"] = int(_runs_executed[0] * N_PER_ARM)
    results["counting_note"] = ("总数只计唯一臂 x 200 次/臂；G1/G2/G3/G4 之间的重合臂"
                                "只跑一次、结果复用，不重复计入。")
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print(f"WROTE results.json; unique arms={_runs_executed[0]}, "
          f"TOTAL b06={_runs_executed[0] * N_PER_ARM}", flush=True)
    return results


if __name__ == "__main__":
    main()
