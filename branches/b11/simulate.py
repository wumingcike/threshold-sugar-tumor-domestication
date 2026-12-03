"""
分支 b11：v15 载体改进后的 R 恢复程度
======================================
定位：本文件是“假说 + 计算建模”研究的分支模拟，不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

父分支：b06（v15 的载体毒性与灌注组合）；父版本：v15；基线版本：v09。
b06 已做（本分支不再重复，只作对照验证）：
  - 三档压力场景轻/中/重；载体改进 c 0.1->0.05/0.02（d=0.5 固定，
    R=4/25），结论是恢复阶梯状：E 在 c=0.05 即 +69.5pp，A 必须到
    c=0.02 才 +73.5pp；B/C/D/F 在 R=4 下回升仅 0-1.5pp。
  - c 与 d 各自的临界值（d=0.5 / c=0.1 固定，单轴扫描）。

b11 问三个 b06 没回答的问题（全部沿用 v15 模型，逐字复用其代码与
采样框，不改任何机制，只扫新的参数组合）：
  Q1 交叉扫描：c 从 0.1 降到 0.05、0.02、0.01，d 从 0.5 升到 0.7、0.9，
     两者交叉组合（4x3=12 格），在 R=4、10、25 三档下分六画像报告
     可耐受闭环 / 逃逸 / 毒性（5给2停为主口径，持续给药为对照）。
     新增点：c=0.01（比 b06 的 0.02 再降一倍）、d 轴（b06 只固定
     d=0.5 扫 c，从未扫过 d 的改进）、R=10 档（b06 的改进扫描没有
     R=10，只有临界扫描里有 R=10 的单点）。
  Q2 恢复拐点：每画像、每 R 档，c 单轴改进（d=0.5 固定）与 d 单轴
     改进（c=0.1 固定）各在何处让可耐受闭环回到“轻度场景”的 80%
     以上。轻度场景定义：沿用 b06 的轻度档 (c=0.02, d=0.9)，同一
     画像、同一 R、同一给药方式下的可耐受闭环为参照值；拐点 = 该
     单轴上第一个达到参照值 80% 的格点（若单轴终点仍未达到，记
     “未达到”；若中度基线 (c=0.1, d=0.5) 已达到，记“基线已达”）。
     另设无压力上限对照 (c=0, d=1.0)，即 v09 原模型。
  Q3 性价比：c 与 d 哪个改进的性价比更高。诚实说明：没有任何
     c/d 改进的真实成本数据（无实测），本分支无法做“元/百分点”
     的成本核算；此处“性价比”严格定义为“同一步改进换回的可耐受
     闭环百分点数”：第一步 c 0.1->0.05 对比第一步 d 0.5->0.7；
     第二步 c 0.05->0.02 对比第二步 d 0.7->0.9；全程 c 0.1->0.01
     对比全程 d 0.5->0.9。步数对等是人为设定的比较口径，不是
     真实成本相等——报告中必须明说这一点，不许把“一步”读成
     “等价投入”。

参数来源（诚实标注）：
- c、d 全部是假设，没有针对本假说分子的实测数据（沿用 v15 §2.2 /
  b06 §2.5）：c=0.1 轻度约为第二药毒性系数的一半量级，c=0.3 重度
  与糖药低 K 时毒性量级相当；d 取值覆盖 v3 灌注系数 g=0.1/0.2/0.4
  的量级并向乐观方向延伸。新增的 c=0.01 与 d=0.7 是假设网格点，
  只用于定位拐点与交叉效应，不代表实测值。
- beta_car = c*log2(R)/2 为对数缩放假设（沿用 v15）：线性缩放会让
  高 R 档毒性更大，本分支的高 R 恢复数字应读作乐观上限。
- 其余参数（画像定义、采样框 K~loguniform(0.05,1.0)、n~U(2,8)、
  eff_auto=eff_fao=0.6、f_core=0.5）逐字沿用 v15/v09/v4，每臂 n=200，
  同 v15 种子，可直接对照。

扫描设计（去重后唯一臂）：
- G1 交叉网格：6 画像 x R{4,10,25} x c{0.1,0.05,0.02,0.01}
  x d{0.5,0.7,0.9} x 给药{持续,5给2停} = 432 臂。
- G0 无压力上限对照：6 画像 x R{4,10,25} x (c=0,d=1.0)
  x 给药{持续,5给2停} = 36 臂。
- 合计唯一臂 468 个 x 200 次 = 93,600 次模拟。
  （中度基线 (0.1,0.5) 与轻度参照 (0.02,0.9) 均在 G1 网格内，
  不另跑臂；b06 的 c=0.02/0.05、d=0.5 臂与本网格重合，可逐数验证。）

验证：中度场景 R=4/R=25 的 5给2停臂应逐数复现 v15（R=4：A 33.0 /
B 35.5 / C 25.0 / D 33.5 / E 18.0 / F 32.0；R=25：A 0.0 / B 85.0 /
C 73.0 / D 84.5 / E 0.0 / F 81.0）；轻度场景 (0.02,0.9) 应逐数
复现 b06 G1；c=0.05/0.02、d=0.5、R=25 的 5给2停臂应逐数复现
b06 G2（A c=0.05: 0.0 / c=0.02: 73.5；E c=0.05: 69.5 / c=0.02: 74.5）。
程序末尾自动核对并打印 PASS/FAIL。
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

C_GRID = [0.1, 0.05, 0.02, 0.01]   # 载体改进：0.1 -> 0.05 -> 0.02 -> 0.01
D_GRID = [0.5, 0.7, 0.9]           # 灌注改进：0.5 -> 0.7 -> 0.9
R_GRID = [4, 10, 25]
MILD = {"c": 0.02, "d": 0.9}       # 轻度场景，沿用 b06 定义
MODERATE = {"c": 0.1, "d": 0.5}    # 中度场景，即 v15 基准
NOPRESS = {"c": 0.0, "d": 1.0}     # 无压力上限对照，即 v09 原模型

_cache = {}
_runs_executed = [0]


def run_cached(pk, R, c, d, sched):
    key = (pk, R, round(float(c), 6), round(float(d), 6), int(sched))
    if key in _cache:
        return _cache[key]
    base_P = v15.build_profile_random(pk, n=N_PER_ARM)
    bp = v15.profile_bp(pk)
    s, _ = v15.run_arm(base_P, bp, R, c, d, sched)
    _runs_executed[0] += 1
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


def tol(grid, pk, R, c, d, sched):
    return grid[pk][f"R{R}"][f"c{c:g}"][f"d{d:g}"][f"sched{sched}"]["tolerable_closure_90d"]


def main():
    results = {
        "branch": "b11",
        "parent_branch": "b06",
        "parent_version": "v15",
        "idea": "v15 载体改进后的 R 恢复程度：c 0.1->0.05/0.02/0.01 与 "
                "d 0.5->0.7/0.9 交叉组合，在 R=4/10/25 三档下分六画像报告"
                "可耐受闭环/逃逸/毒性；找每画像恢复到轻度场景 80% 的拐点；"
                "比较 c 与 d 同一步改进换回的百分点数。",
        "model": "逐字复用 v15 simulate.py（v4 三药 + v09 递送 + V15-1 载体毒性 "
                 "beta_car=c*log2(R)/2 + V15-2 核心/边缘两室 E_T_core=E_T*d，"
                 "f_core=0.5）；采样框与种子逐字沿用 v09/v4，每臂 n=200。",
        "grids": {"c_grid": C_GRID, "d_grid": D_GRID, "R_grid": R_GRID},
        "mild_scenario": {"c": MILD["c"], "d": MILD["d"],
                          "definition": "沿用 b06 轻度档 (c=0.02, d=0.9)；"
                          "拐点参照值 = 同一画像、同一 R、同一给药方式下"
                          "该轻度场景的可耐受闭环；拐点阈值 = 参照值的 80%。"},
        "moderate_scenario": {"c": MODERATE["c"], "d": MODERATE["d"],
                              "definition": "v15 基准场景 (c=0.1, d=0.5)"},
        "no_pressure_reference": {"c": 0.0, "d": 1.0,
                                  "definition": "无压力上限对照，即 v09 原模型"},
        "cost_effectiveness_definition": "无真实成本数据，不做元/百分点核算；"
            "性价比严格定义为同一步改进换回的可耐受闭环百分点数："
            "第一步 c 0.1->0.05 对比 d 0.5->0.7；第二步 c 0.05->0.02 对比 "
            "d 0.7->0.9；全程 c 0.1->0.01 对比 d 0.5->0.9。步数对等是人为"
            "比较口径，不是真实成本相等。",
        "parameter_sources": {
            "c_grid": "假设，无针对本假说分子的实测数据（沿用 v15 §2.2；"
                      "c=0.1 轻度约为第二药毒性系数的一半量级）。新增 c=0.01 "
                      "为比 b06 的 0.02 再降一倍的假设网格点，只用于定位拐点。",
            "d_grid": "假设，取值覆盖 v3 灌注系数 g=0.1/0.2/0.4 的量级并向乐观"
                      "方向延伸（沿用 v15 §2.2）。新增 d=0.7 为假设网格点。",
            "R_values": "R=4 (E_T=2, E_N=0.5)、R=10 (E_T=5, E_N=0.5)、"
                        "R=25 (E_T=5, E_N=0.2)，与 v09 D2/D3/D4 逐一对应。",
        },
        "profiles": PROFILE_LABELS,
        "n_per_arm": N_PER_ARM,
    }

    # ---------- G1 交叉网格 ----------
    results["G1_cross"] = {}
    for pk in PROFILES:
        results["G1_cross"][pk] = {}
        for R in R_GRID:
            results["G1_cross"][pk][f"R{R}"] = {}
            for c in C_GRID:
                results["G1_cross"][pk][f"R{R}"][f"c{c:g}"] = {}
                for d in D_GRID:
                    results["G1_cross"][pk][f"R{R}"][f"c{c:g}"][f"d{d:g}"] = {}
                    for sched in (2, 3):
                        results["G1_cross"][pk][f"R{R}"][f"c{c:g}"][f"d{d:g}"][f"sched{sched}"] = \
                            run_cached(pk, R, c, d, sched)
        print(f"[G1 {pk}] done, arms executed={_runs_executed[0]}", flush=True)

    # ---------- G0 无压力上限对照 (c=0, d=1.0) ----------
    results["G0_no_pressure"] = {}
    for pk in PROFILES:
        results["G0_no_pressure"][pk] = {}
        for R in R_GRID:
            results["G0_no_pressure"][pk][f"R{R}"] = {}
            for sched in (2, 3):
                results["G0_no_pressure"][pk][f"R{R}"][f"sched{sched}"] = \
                    run_cached(pk, R, NOPRESS["c"], NOPRESS["d"], sched)
        print(f"[G0 {pk}] done, arms executed={_runs_executed[0]}", flush=True)

    G = results["G1_cross"]

    # ---------- Q2 恢复拐点（主口径：5给2停 sched=3；持续给药 sched=2 作对照） ----------
    # c 单轴：d=0.5 固定，c 沿 0.1 -> 0.05 -> 0.02 -> 0.01
    # d 单轴：c=0.1 固定，d 沿 0.5 -> 0.7 -> 0.9
    # 组合拐点：交叉网格中第一个（按 c 降序、d 升序的“改进步数”最小）达到
    #   阈值的格点——此处用“先 c 后 d”的字典序报告最小步组合，并在
    #   results 中同时给出全部达到阈值的格点清单，不只报一个。
    results["recovery_inflection"] = {}
    for pk in PROFILES:
        results["recovery_inflection"][pk] = {}
        for R in R_GRID:
            for sched in (2, 3):
                mild_ref = tol(G, pk, R, MILD["c"], MILD["d"], sched)
                thresh = 0.8 * mild_ref
                base = tol(G, pk, R, MODERATE["c"], MODERATE["d"], sched)
                # c 单轴
                c_steps = []  # (c, value)
                c_hit = None
                for c in C_GRID:
                    v = tol(G, pk, R, c, 0.5, sched)
                    c_steps.append({"c": c, "tolerable": v,
                                    "pct_of_mild": round(v / mild_ref * 100, 1) if mild_ref > 0 else None})
                    if c_hit is None and v >= thresh:
                        c_hit = c
                # d 单轴
                d_steps = []
                d_hit = None
                for d in D_GRID:
                    v = tol(G, pk, R, 0.1, d, sched)
                    d_steps.append({"d": d, "tolerable": v,
                                    "pct_of_mild": round(v / mild_ref * 100, 1) if mild_ref > 0 else None})
                    if d_hit is None and v >= thresh:
                        d_hit = d
                # 组合：全部达到阈值的格点
                combo_hits = []
                for c in C_GRID:
                    for d in D_GRID:
                        v = tol(G, pk, R, c, d, sched)
                        if v >= thresh:
                            combo_hits.append({"c": c, "d": d, "tolerable": v})
                key = f"R{R}_sched{sched}"
                results["recovery_inflection"][pk][key] = {
                    "mild_reference_tolerable": mild_ref,
                    "threshold_80pct_of_mild": round(thresh, 4),
                    "moderate_baseline_tolerable": base,
                    "moderate_pct_of_mild": round(base / mild_ref * 100, 1) if mild_ref > 0 else None,
                    "c_only_path_d_fixed_0.5": c_steps,
                    "c_inflection": (c_hit if c_hit is not None else
                                     ("baseline_already" if base >= thresh else "not_reached_by_c0.01")),
                    "d_only_path_c_fixed_0.1": d_steps,
                    "d_inflection": (d_hit if d_hit is not None else
                                     ("baseline_already" if base >= thresh else "not_reached_by_d0.9")),
                    "combo_hits_at_or_above_threshold": combo_hits,
                    "no_pressure_tolerable": results["G0_no_pressure"][pk][f"R{R}"][f"sched{sched}"]["tolerable_closure_90d"],
                }
        print(f"[inflection {pk}] done", flush=True)

    # ---------- Q3 性价比：同一步改进换回的百分点数（主口径 5给2停；持续作对照） ----------
    results["cost_effectiveness"] = {}
    for pk in PROFILES:
        results["cost_effectiveness"][pk] = {}
        for R in R_GRID:
            for sched in (2, 3):
                def T(c, d):
                    return tol(G, pk, R, c, d, sched)
                # c 第一步：0.1->0.05（d=0.5）；d 第一步：0.5->0.7（c=0.1）
                c_step1 = (T(0.05, 0.5) - T(0.1, 0.5)) * 100
                d_step1 = (T(0.1, 0.7) - T(0.1, 0.5)) * 100
                # c 第二步：0.05->0.02（d=0.5）；d 第二步：0.7->0.9（c=0.1）
                c_step2 = (T(0.02, 0.5) - T(0.05, 0.5)) * 100
                d_step2 = (T(0.1, 0.9) - T(0.1, 0.7)) * 100
                # c 第三步：0.02->0.01（d=0.5）；d 无第三步
                c_step3 = (T(0.01, 0.5) - T(0.02, 0.5)) * 100
                # 全程：c 0.1->0.01（d=0.5） vs d 0.5->0.9（c=0.1）
                c_total = (T(0.01, 0.5) - T(0.1, 0.5)) * 100
                d_total = (T(0.1, 0.9) - T(0.1, 0.5)) * 100
                # 交叉全程：两者都做到最好 (0.01, 0.9) 相对中度基线
                both_total = (T(0.01, 0.9) - T(0.1, 0.5)) * 100
                # 交互项：两者都做 - c 单做 - d 单做（正值=超加，负值=次加）
                interaction = both_total - c_total - d_total
                results["cost_effectiveness"][pk][f"R{R}_sched{sched}"] = {
                    "c_step1_pp_0.1_to_0.05_at_d0.5": round(c_step1, 1),
                    "d_step1_pp_0.5_to_0.7_at_c0.1": round(d_step1, 1),
                    "step1_winner": ("c" if c_step1 > d_step1 + 0.05 else
                                     "d" if d_step1 > c_step1 + 0.05 else "tie"),
                    "c_step2_pp_0.05_to_0.02_at_d0.5": round(c_step2, 1),
                    "d_step2_pp_0.7_to_0.9_at_c0.1": round(d_step2, 1),
                    "step2_winner": ("c" if c_step2 > d_step2 + 0.05 else
                                     "d" if d_step2 > c_step2 + 0.05 else "tie"),
                    "c_step3_pp_0.02_to_0.01_at_d0.5": round(c_step3, 1),
                    "c_total_pp_0.1_to_0.01_at_d0.5": round(c_total, 1),
                    "d_total_pp_0.5_to_0.9_at_c0.1": round(d_total, 1),
                    "total_winner": ("c" if c_total > d_total + 0.05 else
                                     "d" if d_total > c_total + 0.05 else "tie"),
                    "both_best_pp_0.01_0.9_vs_moderate": round(both_total, 1),
                    "interaction_pp_both_minus_c_minus_d": round(interaction, 1),
                }

    # ---------- 验证：复现 v15 中度、b06 轻度、b06 G2 ----------
    results["validation"] = {}
    ok_all = True
    # v15 中度 5给2停
    v15_exp = {("A", 4): 0.330, ("B", 4): 0.355, ("C", 4): 0.250,
               ("D", 4): 0.335, ("E", 4): 0.180, ("F", 4): 0.320,
               ("A", 25): 0.000, ("B", 25): 0.850, ("C", 25): 0.730,
               ("D", 25): 0.845, ("E", 25): 0.000, ("F", 25): 0.810}
    for (pk, R), exp in v15_exp.items():
        got = tol(G, pk, R, 0.1, 0.5, 3)
        m = abs(got - exp) < 1e-9
        ok_all = ok_all and m
        results["validation"][f"v15_moderate_{pk}_R{R}_5on2off"] = {
            "expected": exp, "got": got, "exact_match": bool(m)}
        print(f"[validate v15 {pk} R{R}] exp={exp:.3f} got={got:.3f} {'PASS' if m else 'FAIL'}", flush=True)
    # b06 轻度 (0.02, 0.9) 5给2停
    b06_mild_exp = {("A", 4): 0.490, ("B", 4): 0.535, ("C", 4): 0.415,
                    ("D", 4): 0.540, ("E", 4): 0.375, ("F", 4): 0.565,
                    ("A", 25): 0.735, ("B", 25): 0.945, ("C", 25): 0.885,
                    ("D", 25): 0.900, ("E", 25): 0.830, ("F", 25): 0.930}
    for (pk, R), exp in b06_mild_exp.items():
        got = tol(G, pk, R, 0.02, 0.9, 3)
        m = abs(got - exp) < 1e-9
        ok_all = ok_all and m
        results["validation"][f"b06_mild_{pk}_R{R}_5on2off"] = {
            "expected": exp, "got": got, "exact_match": bool(m)}
        print(f"[validate b06-mild {pk} R{R}] exp={exp:.3f} got={got:.3f} {'PASS' if m else 'FAIL'}", flush=True)
    # b06 G2：c=0.05/0.02、d=0.5、R=25、5给2停（A、E 两画像）
    b06_g2_exp = {("A", 0.05): 0.000, ("A", 0.02): 0.735,
                  ("E", 0.05): 0.695, ("E", 0.02): 0.745}
    for (pk, c), exp in b06_g2_exp.items():
        got = tol(G, pk, 25, c, 0.5, 3)
        m = abs(got - exp) < 1e-9
        ok_all = ok_all and m
        results["validation"][f"b06_G2_{pk}_R25_c{c}_d0.5_5on2off"] = {
            "expected": exp, "got": got, "exact_match": bool(m)}
        print(f"[validate b06-G2 {pk} c={c}] exp={exp:.3f} got={got:.3f} {'PASS' if m else 'FAIL'}", flush=True)
    results["validation"]["overall"] = "PASS" if ok_all else "FAIL"
    print("VALIDATION:", "PASS" if ok_all else "FAIL", flush=True)

    results["unique_arms_executed"] = int(_runs_executed[0])
    results["total_simulations_b11"] = int(_runs_executed[0] * N_PER_ARM)
    results["counting_note"] = ("总数 = 唯一臂 x 200 次/臂；G1 432 臂 + G0 36 臂 = 468 臂；"
                                "无重合臂重复计入。")
    with open(os.path.join(OUTDIR, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print(f"WROTE results.json; unique arms={_runs_executed[0]}, "
          f"TOTAL b11={_runs_executed[0] * N_PER_ARM}", flush=True)
    return results


if __name__ == "__main__":
    main()
