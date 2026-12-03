"""
分支 b02 下一轮深化：E_N 第一变量（b02_next）
================================================================================
定位：本文件是“假说 + 计算建模”研究的深化分支（b02 的下一轮），不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

父分支 b02 的结论（见 branches/b02/branch_report.md）：
- 同一 R=10 三种拆分相差 6.3–26.3pp——R 本身解释不了结果，真正的第一变量
  是 E_N（正常组织暴露）；现实可及范围（E_N≥0.2，即 R≤25）内没有拐点。
- b02 的下一步指令：不要再沿 R 轴加密；以 E_N 为第一横轴，C 画像单独立项保 E_T。

本支问四个问题（预先登记，跑之前定死）：
  1. E_N 全图：E_N 从 0.05 到 1.0，每个画像一条可耐受闭环曲线；每画像过 50% /
     过 80% 的 E_N 阈值是多少；E_N 降到 0.2 以下之后还有没有收益，还是到顶了。
  2. E_N 与 R 的定量比较：固定 R 只变 E_N，和固定 E_N 只变 R，两边各扫一遍；
     每 0.1 的 E_N 下降值多少个百分点、每 1 个 R 上升值多少个百分点，哪个更划算。
  3. 三种降 E_N 办法的现实 E_N 区间标在全图上：转运体选择性（v09 机制 a：
     E_T 1–2、E_N 0.5–1.0、R 1–4）、前药（v09 机制 b：E_T 2–5、E_N 0.2–0.5、
     R 4–25）、靶向递送（v09 机制 c：E_T 2–10、E_N 0.1–0.5、R 4–100）——
     每种办法能把哪几个画像推过 50%/80% 的线。
  4. C 画像单独立项：C 画像（转移快生长）保 E_T 的专项——E_T 要多高才能在
     E_N 不动的情况下保住 C 画像，E_T 上限是多少（扫到 E_T=15，超出 v09
     上限 10，看收益是否到顶）。

方法——与 v09/b02 逐字同一模型：
- 直接 import v09 的 simulate.py，使用其 simulate_v09_batch /
  build_profile_random / profile_bp / metrics_v09 / summarise_v09，模型、
  画像定义（A–F）、采样框（K ~ loguniform(0.05, 1.0)、n ~ U(2, 8)、
  u_L ~ U(0.10, 0.60)、u_N ~ U(0.05, 0.60)、alt ~ U(0, 0.80)）、
  三药药效（eff_auto = eff_fao = 0.6）、终点定义（90 天闭环：H<0.15 且
  <0.3×对照、L 未接管；毒性按画像阈值；可耐受闭环 = 闭环且非毒性）
  全部与 v09/b02 相同，不改任何一行模型代码。
- 每臂 n=300（与 b02 同分母）；同一画像同一 seed 抽样，各臂共用同一批
  抽样（配对比较，臂间差异不含抽样噪声——与 b02 的做法一致）。
- 臂去重：所有实验共用一个臂缓存 (画像, E_T, E_N, 给药)，重叠的臂只跑一次、
  只计一次模拟次数。

扫描设计（唯一臂集合）：
- Part 1 E_N 全图：E_T=5 固定，E_N ∈ {0.05,0.1,0.15,0.2,0.3,0.4,0.5,0.65,0.8,1.0}，
  6 画像 × 2 给药 = 120 臂。
- Part 2a 固定 R=10 变 E_N：(E_T,E_N) ∈ {(2,0.2),(3.162,0.316),(5,0.5)}；
  其中 (5,0.5) 与 Part 1 重叠，新增 24 臂。
- Part 2b 固定 E_N 变 R：E_N=0.2 时 E_T ∈ {1,2,3,5,10}（R 5→50）；
  E_N=0.5 时 E_T ∈ {1,2,5}（R 2→10）；新增 60 臂。
- Part 3 方法角：转运体最差 E_N 端 (1,1.0)、(2,1.0)；靶向最好角 (10,0.1)；
  其余角（(2,0.5)、(5,0.2) 等）已被 Part 1/2 覆盖；新增 36 臂。
- Part 4 C 画像保 E_T：仅 C 画像，E_N ∈ {0.5,0.2}，E_T ∈ {1,2,3,5,7,10,15}；
  新增 12 臂（其余已被 Part 1/2 覆盖）。
- 合计唯一臂 252 臂 × 300 = 75,600 次模拟。
- 校验（不计入总数）：v09 原协议 n=200 重跑 D0/D2/D4 三档 × 6 画像 × 2 给药
  （36 臂，7,200 次），与 v09 results.json 逐值比对，最大偏差须为 0。

预先登记的定义：
- E_N 阈值（过 50% / 过 80%）：在 E_T=5 的 E_N 全图曲线上，用线性插值求
  可耐受闭环（90 天）首次达到阈值时对应的 E_N（从 E_N=1.0 往下找）；
  若在 E_N=0.05 仍未达到，记为“<0.05（全图内未过线）”；若在 E_N=1.0
  已过线，记为“>1.0（基线已过线）”。插值只在相邻两实测点之间做，不外推。
- 到顶判定：E_N 从 0.2 降到 0.05 的总增益 < 5pp 记为“0.2 以下基本到顶”；
  另报 0.2→0.1 与 0.1→0.05 两段分增益。
- 降 E_N 的单位收益：固定 R=10 时 (tol(2,0.2) − tol(5,0.5)) / 3，即每 0.1
  E_N 下降的百分点（E_N 从 0.5 降到 0.2 共 0.3）。
- 升 R 的单位收益：固定 E_N=0.2 时 (tol(E_T=10) − tol(E_T=1)) / 45，即每 1 个
  R 上升的百分点（R 从 5 升到 50 共 45）；E_N=0.5 时分母为 8（R 从 2 升到 10）。
- 换算率：1 个“0.1 E_N 下降”相当于多少个 R 点 = （每 0.1 E_N 收益）/（每 1 R 收益）。
- C 画像保 E_T：固定 E_N 时，在 E_T 网格上插值求过 50%/80% 所需 E_T；上限
  判定：E_T 从 10 升到 15 的增益 < 2pp 记为“E_T=10 已到顶”，否则记为
  “E_T=15 仍未到顶（超出 v09 上限仍有收益）”。
- 给药方式：持续（sched 2）与 5给2停（sched 3）分开报告；主读数取 5给2停。

参数来源（文献 / 假设）：
- 与 v09/b02 完全相同，不新增任何参数假设：FDG-PET 肿瘤/肝 SUV 比约 2–5 倍
  （paper_full.md §2.11，文献范围）支撑 R=4 档的量级；纳米粒肿瘤蓄积相对
  游离药约 2–3 倍（EPR 效应有限，文献综述量级）；E_T=2–10、E_N=0.5–0.1
  全部是假设，没有针对本假说分子的实测数据。
- 三种办法的 E_N 区间取自 v09 机制 (a)(b)(c) 的假设范围，不是实测：
  转运体 E_N 0.5–1.0、前药 E_N 0.2–0.5、靶向 E_N 0.1–0.5。
- E_T=15（Part 4）超出 v09 上限 10，是为测“上限”而设的探针档，不是可及承诺。

诚实性声明：
1. 本支数字是 v09 口径（未计 v15 的两道关：递送载体自身毒性与肿瘤核心灌注
   受限）；按 v15 中度组合压力折算后数字会系统性下调，引用时必须注明口径。
2. E_N=0.5 本身未经证实（v09 报告 §4 第 1 条）；E_N<0.2 的档（0.05–0.15）
   是“非常乐观、无先例”的探针档，只用于画全图找拐点，不作可及承诺。
3. n=300 时 50% 附近标准误约 2.9pp；同一画像各臂共用抽样，臂间差值的噪声
   小于独立样本，但 50%±3pp 内的档仍标注“线内 / 统计上不稳”。
4. 本报告所有结论只在模型假设下成立，不是临床证据；没有任何实验数据被编造。

作者：计算生物学研究员（b02 下一轮深化）；日期：2026-12-03
"""

import importlib.util
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(HERE, exist_ok=True)
V09_SIM = os.path.abspath(os.path.join(
    HERE, "..", "..", "..", "versions", "v09", "simulate.py"))

spec = importlib.util.spec_from_file_location("v09sim", V09_SIM)
v09sim = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v09sim)

N_PER_ARM = 300
PROFILES = ["A", "B", "C", "D", "E", "F"]
SCHEDS = (2, 3)  # 2=持续，3=5给2停

# ---------------- 扫描设计（唯一臂集合） ----------------
EN_GRID = [0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.65, 0.80, 1.00]
ET_FIXED = 5.0  # Part 1 全图固定 E_T

# (E_T, E_N) 组合集合：先收集全部实验需要的组合，再去重
COMBOS = set()
# Part 1：E_T=5，E_N 全图
for en in EN_GRID:
    COMBOS.add((ET_FIXED, en))
# Part 2a：固定 R=10 变 E_N
for et, en in [(2.0, 0.20), (3.1622776601683795, 0.31622776601683794), (5.0, 0.50)]:
    COMBOS.add((et, en))
# Part 2b：固定 E_N 变 R
for et in [1.0, 2.0, 3.0, 5.0, 10.0]:
    COMBOS.add((et, 0.20))
for et in [1.0, 2.0, 5.0]:
    COMBOS.add((et, 0.50))
# Part 3：方法角
COMBOS.add((1.0, 1.00))
COMBOS.add((2.0, 1.00))
COMBOS.add((10.0, 0.10))
# Part 4：C 画像保 E_T（E_T 探针到 15；只在 C 画像上跑，见 main）
C_ET_GRID = [1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0]
for et in C_ET_GRID:
    COMBOS.add((et, 0.50))
    COMBOS.add((et, 0.20))
# (7,0.5),(10,0.5),(15,0.5),(7,0.2),(15,0.2) 是 Part 4 新增；
# 其余组合已被 Part 1/2 覆盖。注意 (7,0.5) 等组合只在 C 画像上跑，
# 不进入六画像全集——main 里按需取臂。

# 六画像全集跑的组合（Part 1/2/3）
FULL_COMBOS = sorted(
    c for c in COMBOS
    if not (c[0] in (7.0, 15.0))  # 7/15 只在 C 画像 Part 4 跑
    and not (c == (10.0, 0.50))  # (10,0.5) 只在 C 画像 Part 4 跑
)
# C 画像专属组合
C_ONLY_COMBOS = sorted(
    c for c in COMBOS if c not in FULL_COMBOS)


def run_arm(base_P, bp, E_T, E_N, sched):
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), E_T)
    P["E_N"] = np.full(len(base_P["K"]), E_N)
    res = v09sim.simulate_v09_batch(P, bp)
    return v09sim.summarise_v09(f"E_T{E_T:g}_E_N{E_N:g}_sched{sched}", res, bp), res


def validate_against_v09():
    """校验（不计入正式总数）：v09 原协议 n=200 重跑 D0/D2/D4 × 6 画像 × 2 给药，
    与 v09 results.json 逐值比对，最大偏差须为 0。"""
    with open(os.path.join(HERE, "..", "..", "..", "versions", "v09",
                           "results.json"), encoding="utf-8") as f:
        v09 = json.load(f)
    check = {"n_check_arms": 0, "max_abs_diff": 0.0, "mismatches": []}
    v09_key = {1: "D0_baseline", 4: "D2_selective", 25: "D4_prodrug_hi"}
    v09_del = {"D0_baseline": (1.0, 1.0), "D2_selective": (2.0, 0.5),
               "D4_prodrug_hi": (5.0, 0.2)}
    for pk in PROFILES:
        base_P = v09sim.build_profile_random(pk, n=200)
        bp = v09sim.profile_bp(pk)
        for dk in v09_key.values():
            et, en = v09_del[dk]
            for sched in SCHEDS:
                s, _ = run_arm(base_P, bp, et, en, sched)
                ref = v09["G2_profiles"][pk][dk][f"sched{sched}"]["tolerable_closure_90d"]
                diff = abs(s["tolerable_closure_90d"] - ref)
                check["n_check_arms"] += 1
                check["max_abs_diff"] = max(check["max_abs_diff"], diff)
                if diff > 1e-9:
                    check["mismatches"].append(
                        {"profile": pk, "delivery": dk, "sched": sched,
                         "b02next_n200": s["tolerable_closure_90d"], "v09": ref})
    check["passed"] = len(check["mismatches"]) == 0
    print(f"[validate] {check['n_check_arms']} arms, max|diff|={check['max_abs_diff']:.6f}, "
          f"passed={check['passed']}")
    return check


def interp_threshold_down(xs, ys, threshold):
    """xs 从大到小（E_N 从 1.0 往下），ys 为对应可耐受闭环。
    返回首次达到 threshold 时的 x（相邻两点线性插值）；若 xs[0] 已过线返回
    '>max'，若 xs[-1] 仍未过线返回 '<min'。"""
    if ys[0] >= threshold:
        return ">1.0"
    for i in range(len(xs) - 1):
        if ys[i] < threshold <= ys[i + 1]:
            x0, x1 = xs[i], xs[i + 1]
            y0, y1 = ys[i], ys[i + 1]
            return x0 + (threshold - y0) * (x1 - x0) / (y1 - y0)
    return "<0.05"


def interp_threshold_up(xs, ys, threshold):
    """xs 从小到大（E_T 从 1 往上），ys 为对应可耐受闭环。
    返回首次达到 threshold 时的 x（线性插值）；若 xs[0] 已过线返回 '<min'，
    若 xs[-1] 仍未过线返回 '>max'。"""
    if ys[0] >= threshold:
        return "<1.0"
    for i in range(len(xs) - 1):
        if ys[i] < threshold <= ys[i + 1]:
            x0, x1 = xs[i], xs[i + 1]
            y0, y1 = ys[i], ys[i + 1]
            return x0 + (threshold - y0) * (x1 - x0) / (y1 - y0)
    return ">15.0"


def arm_key(et, en, sched):
    return f"ET{et:g}_EN{en:g}_s{sched}"


def main():
    results = {
        "branch": "b02_next",
        "parent_branch": "b02",
        "parent_version": "v09",
        "n_per_arm": N_PER_ARM,
        "design": {
            "EN_grid_ET5": EN_GRID,
            "ET_fixed_part1": ET_FIXED,
            "part2a_fixed_R10": [[2.0, 0.2], [3.1622776601683795, 0.31622776601683794], [5.0, 0.5]],
            "part2b_fixed_EN0.2_ET": [1.0, 2.0, 3.0, 5.0, 10.0],
            "part2b_fixed_EN0.5_ET": [1.0, 2.0, 5.0],
            "part4_C_ET_grid": C_ET_GRID,
            "part4_C_EN": [0.5, 0.2],
            "methods_EN_ranges_v09": {
                "transporter_GLUT_selectivity": {"E_T": [1, 2], "E_N": [0.5, 1.0], "R": [1, 4],
                                                 "source": "v09 机制 (a) 假设范围"},
                "prodrug": {"E_T": [2, 5], "E_N": [0.2, 0.5], "R": [4, 25],
                            "source": "v09 机制 (b) 假设范围"},
                "targeted_delivery": {"E_T": [2, 10], "E_N": [0.1, 0.5], "R": [4, 100],
                                      "source": "v09 机制 (c) 假设范围"},
            },
        },
        "definitions": {
            "EN_threshold": "E_T=5 全图曲线上可耐受闭环首次达阈值时的 E_N（从 E_N=1.0 往下找，"
                            "相邻两点线性插值，不外推）；'>1.0'=基线已过线，'<0.05'=全图内未过线",
            "saturation_below_0.2": "E_N 0.2→0.05 的总增益 < 5pp 记为 0.2 以下基本到顶",
            "gain_per_0.1_EN_drop_fixed_R10": "(tol(2,0.2)-tol(5,0.5))/3，E_N 0.5→0.2",
            "gain_per_1_R_fixed_EN0.2": "(tol(ET=10)-tol(ET=1))/45，R 5→50",
            "gain_per_1_R_fixed_EN0.5": "(tol(ET=5)-tol(ET=1))/8，R 2→10",
            "C_ET_ceiling": "E_T 10→15 增益 < 2pp 记为 E_T=10 已到顶",
        },
    }
    total = 0

    # ---------- 校验（不计入正式总数） ----------
    results["validation_vs_v09_first200"] = validate_against_v09()
    assert results["validation_vs_v09_first200"]["passed"], "v09 复现校验失败，停跑"

    # ---------- 主扫描：六画像全集 + C 画像专属 ----------
    results["arms"] = {}
    for pk in PROFILES:
        base_P = v09sim.build_profile_random(pk, n=N_PER_ARM)
        bp = v09sim.profile_bp(pk)
        results["arms"][pk] = {}
        combos = FULL_COMBOS + (C_ONLY_COMBOS if pk == "C" else [])
        for (et, en) in combos:
            for sched in SCHEDS:
                s, _ = run_arm(base_P, bp, et, en, sched)
                results["arms"][pk][arm_key(et, en, sched)] = s
                total += s["n"]
                print(f"[{pk} E_T={et:g} E_N={en:g} R={et/en:g} s{sched}] "
                      f"closure90={s['closure_90d']:.3f} tol90={s['tolerable_closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                      f"tol180={s['tolerable_closure_180d']:.3f}")

    def tol(pk, et, en, sched):
        return results["arms"][pk][arm_key(et, en, sched)]["tolerable_closure_90d"]

    def get(pk, et, en, sched):
        return results["arms"][pk][arm_key(et, en, sched)]

    # ---------- Part 1：E_N 全图 + 阈值 + 到顶 ----------
    results["part1_EN_map"] = {}
    for pk in PROFILES:
        results["part1_EN_map"][pk] = {}
        for sched in SCHEDS:
            xs_desc = sorted(EN_GRID, reverse=True)  # 1.0 -> 0.05
            ys = [tol(pk, ET_FIXED, en, sched) for en in xs_desc]
            t50 = interp_threshold_down(xs_desc, ys, 0.50)
            t80 = interp_threshold_down(xs_desc, ys, 0.80)
            tol_02 = tol(pk, ET_FIXED, 0.20, sched)
            tol_01 = tol(pk, ET_FIXED, 0.10, sched)
            tol_005 = tol(pk, ET_FIXED, 0.05, sched)
            gain_02_01 = (tol_01 - tol_02) * 100
            gain_01_005 = (tol_005 - tol_01) * 100
            gain_02_005 = (tol_005 - tol_02) * 100
            results["part1_EN_map"][pk][f"sched{sched}"] = {
                "EN_grid_desc": xs_desc,
                "tolerable_closure_90d_by_EN": {str(en): round(tol(pk, ET_FIXED, en, sched), 4)
                                                for en in EN_GRID},
                "closure_90d_by_EN": {str(en): round(get(pk, ET_FIXED, en, sched)["closure_90d"], 4)
                                      for en in EN_GRID},
                "escape_90d_by_EN": {str(en): round(get(pk, ET_FIXED, en, sched)["escape_90d"], 4)
                                     for en in EN_GRID},
                "N_toxic_frac_by_EN": {str(en): round(get(pk, ET_FIXED, en, sched)["N_toxic_frac"], 4)
                                       for en in EN_GRID},
                "tolerable_closure_180d_by_EN": {str(en): round(get(pk, ET_FIXED, en, sched)["tolerable_closure_180d"], 4)
                                                 for en in EN_GRID},
                "EN_threshold_tol50": t50 if isinstance(t50, str) else round(t50, 3),
                "EN_threshold_tol80": t80 if isinstance(t80, str) else round(t80, 3),
                "tol_EN0.2": round(tol_02, 4),
                "tol_EN0.1": round(tol_01, 4),
                "tol_EN0.05": round(tol_005, 4),
                "gain_EN0.2_to_0.1_pp": round(gain_02_01, 2),
                "gain_EN0.1_to_0.05_pp": round(gain_01_005, 2),
                "gain_EN0.2_to_0.05_pp": round(gain_02_005, 2),
                "saturated_below_0.2": bool(gain_02_005 < 5.0),
            }
            print(f"[P1 {pk} s{sched}] EN50={t50} EN80={t80} "
                  f"tol@0.2={tol_02:.3f} @0.1={tol_01:.3f} @0.05={tol_005:.3f} "
                  f"gain0.2->0.05={gain_02_005:.1f}pp saturated={gain_02_005 < 5.0}")

    # ---------- Part 2：E_N vs R 定量比较 ----------
    results["part2_EN_vs_R"] = {}
    for pk in PROFILES:
        results["part2_EN_vs_R"][pk] = {}
        for sched in SCHEDS:
            # 固定 R=10 变 E_N：(5,0.5) -> (3.16,0.316) -> (2,0.2)
            t_hi = tol(pk, 5.0, 0.50, sched)
            t_mid = tol(pk, 3.1622776601683795, 0.31622776601683794, sched)
            t_lo = tol(pk, 2.0, 0.20, sched)
            gain_per_01_en = (t_lo - t_hi) / 3.0 * 100  # E_N 0.5->0.2 共 0.3
            # 固定 E_N=0.2 变 R：E_T 1->10，R 5->50
            r_lo = tol(pk, 1.0, 0.20, sched)
            r_hi = tol(pk, 10.0, 0.20, sched)
            gain_per_1_R_en02 = (r_hi - r_lo) / 45.0 * 100
            # 固定 E_N=0.5 变 R：E_T 1->5，R 2->10
            r5_lo = tol(pk, 1.0, 0.50, sched)
            r5_hi = tol(pk, 5.0, 0.50, sched)
            gain_per_1_R_en05 = (r5_hi - r5_lo) / 8.0 * 100
            # 换算：1 个 0.1 E_N 下降 = 多少个 R 点
            xr02 = (gain_per_01_en / gain_per_1_R_en02) if gain_per_1_R_en02 > 0 else None
            xr05 = (gain_per_01_en / gain_per_1_R_en05) if gain_per_1_R_en05 > 0 else None
            results["part2_EN_vs_R"][pk][f"sched{sched}"] = {
                "fixed_R10_tol_ET5_EN0.5": round(t_hi, 4),
                "fixed_R10_tol_ET3.16_EN0.316": round(t_mid, 4),
                "fixed_R10_tol_ET2_EN0.2": round(t_lo, 4),
                "gain_per_0.1_EN_drop_pp_fixed_R10": round(gain_per_01_en, 2),
                "fixed_EN0.2_tol_R5_ET1": round(r_lo, 4),
                "fixed_EN0.2_tol_R10_ET2": round(tol(pk, 2.0, 0.20, sched), 4),
                "fixed_EN0.2_tol_R15_ET3": round(tol(pk, 3.0, 0.20, sched), 4),
                "fixed_EN0.2_tol_R25_ET5": round(tol(pk, 5.0, 0.20, sched), 4),
                "fixed_EN0.2_tol_R50_ET10": round(r_hi, 4),
                "gain_per_1_R_pp_fixed_EN0.2": round(gain_per_1_R_en02, 2),
                "fixed_EN0.5_tol_R2_ET1": round(r5_lo, 4),
                "fixed_EN0.5_tol_R4_ET2": round(tol(pk, 2.0, 0.50, sched), 4),
                "fixed_EN0.5_tol_R10_ET5": round(r5_hi, 4),
                "gain_per_1_R_pp_fixed_EN0.5": round(gain_per_1_R_en05, 2),
                "R_points_per_0.1_EN_drop_vs_EN0.2": (round(xr02, 1) if xr02 is not None else None),
                "R_points_per_0.1_EN_drop_vs_EN0.5": (round(xr05, 1) if xr05 is not None else None),
            }
            print(f"[P2 {pk} s{sched}] per0.1EN={gain_per_01_en:.2f}pp "
                  f"per1R@EN0.2={gain_per_1_R_en02:.2f}pp per1R@EN0.5={gain_per_1_R_en05:.2f}pp "
                  f"exchangeR={xr02}")

    # ---------- Part 3：三种办法的现实角 ----------
    # 每个办法：最差角（最小 E_T、最大 E_N）、最好角（最大 E_T、最小 E_N）、中间角
    METHODS = {
        "transporter": {
            "worst": (1.0, 1.00), "mid": (2.0, 1.00), "best": (2.0, 0.50),
            "EN_range": [0.5, 1.0], "R_range": [1, 4]},
        "prodrug": {
            "worst": (2.0, 0.50), "mid": (5.0, 0.50), "best": (5.0, 0.20),
            "EN_range": [0.2, 0.5], "R_range": [4, 25]},
        "targeted": {
            "worst": (2.0, 0.50), "mid": (5.0, 0.10), "best": (10.0, 0.10),
            "EN_range": [0.1, 0.5], "R_range": [4, 100]},
    }
    results["part3_methods"] = {}
    for mname, corners in METHODS.items():
        results["part3_methods"][mname] = {
            "EN_range": corners["EN_range"], "R_range": corners["R_range"]}
        for cname in ("worst", "mid", "best"):
            et, en = corners[cname]
            for sched in SCHEDS:
                tols = {pk: round(tol(pk, et, en, sched), 4) for pk in PROFILES}
                n50 = sum(1 for v in tols.values() if v >= 0.50)
                n80 = sum(1 for v in tols.values() if v >= 0.80)
                results["part3_methods"][mname][f"{cname}_ET{et:g}_EN{en:g}_sched{sched}"] = {
                    "tolerable_closure_90d": tols,
                    "n_profiles_over_50pct": n50,
                    "n_profiles_over_80pct": n80,
                    "profiles_over_50pct": [pk for pk in PROFILES if tols[pk] >= 0.50],
                    "profiles_over_80pct": [pk for pk in PROFILES if tols[pk] >= 0.80],
                }
                print(f"[P3 {mname} {cname} ET{et:g} EN{en:g} s{sched}] "
                      f"over50={n50}/6 over80={n80}/6 {tols}")

    # ---------- Part 4：C 画像保 E_T ----------
    results["part4_C_rescue_ET"] = {}
    for en in (0.50, 0.20):
        results["part4_C_rescue_ET"][f"EN{en:g}"] = {}
        for sched in SCHEDS:
            xs = C_ET_GRID
            ys = [tol("C", et, en, sched) for et in xs]
            esc = [round(get("C", et, en, sched)["escape_90d"], 4) for et in xs]
            tox = [round(get("C", et, en, sched)["N_toxic_frac"], 4) for et in xs]
            clo = [round(get("C", et, en, sched)["closure_90d"], 4) for et in xs]
            et50 = interp_threshold_up(xs, ys, 0.50)
            et80 = interp_threshold_up(xs, ys, 0.80)
            gain_10_15 = (ys[-1] - ys[-2]) * 100  # E_T 10 -> 15
            gain_5_10 = (ys[-2] - ys[3]) * 100    # E_T 5 -> 10
            gain_1_5 = (ys[3] - ys[0]) * 100      # E_T 1 -> 5
            results["part4_C_rescue_ET"][f"EN{en:g}"][f"sched{sched}"] = {
                "ET_grid": xs,
                "tolerable_closure_90d_by_ET": {str(et): round(y, 4) for et, y in zip(xs, ys)},
                "closure_90d_by_ET": {str(et): c for et, c in zip(xs, clo)},
                "escape_90d_by_ET": {str(et): e for et, e in zip(xs, esc)},
                "N_toxic_frac_by_ET": {str(et): t for et, t in zip(xs, tox)},
                "ET_needed_tol50": et50 if isinstance(et50, str) else round(et50, 2),
                "ET_needed_tol80": et80 if isinstance(et80, str) else round(et80, 2),
                "gain_ET1_to_5_pp": round(gain_1_5, 2),
                "gain_ET5_to_10_pp": round(gain_5_10, 2),
                "gain_ET10_to_15_pp": round(gain_10_15, 2),
                "ET10_saturated": bool(gain_10_15 < 2.0),
            }
            print(f"[P4 C EN={en:g} s{sched}] ET50={et50} ET80={et80} "
                  f"gain1-5={gain_1_5:.1f}pp 5-10={gain_5_10:.1f}pp 10-15={gain_10_15:.1f}pp")

    results["total_simulations_b02_next"] = int(total)
    with open(os.path.join(HERE, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b02_next =", total)
    return results


if __name__ == "__main__":
    main()
