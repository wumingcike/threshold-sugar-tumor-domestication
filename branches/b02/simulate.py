"""
分支 b02：v09 的 R 中间值与分画像最优 R
================================================================================
定位：本文件是“假说 + 计算建模”研究的分支（v09 的子分支），不是疗效证实。
所有结论只在模型假设下成立，不能外推为人体疗效。

父版本 v09（见 versions/v09/version_report.md）：
- 三药 + 递送模块（肿瘤有效浓度 ×E_T，正常组织 ×E_N，选择性比 R=E_T/E_N）。
- 只做了 R=1, 2, 4, 10, 25, 50, 100 七档（D0-D6），中间存在大空隙：
  R=4→10、R=10→25 之间没有任何数据点；R=4 档（转运体选择性上限，
  唯一有文献量级支撑的一档）与 R=10 档（前药下限）之间差了 2.5 倍。
- v09 结论：R=4 + 5给2停让 4/6 画像可耐受闭环过 50%（A 刚过线 50.5%）；
  R=10 让 C、E 首次过 50%；R=25 让全部画像过 50%。

本分支 b02 问三个问题：
  1. R=2、6、10、15 四个中间档的分画像可耐受闭环 / 逃逸 / 毒性是多少？
     （R=2、10 在 v09 已有 n=200 的数据，本分支以 n=300 重跑以便同分母对比；
      R=6、15 是新档。）
  2. 每个画像的“最优 R”（再往上提 R 收益递减的拐点）和“最低有效 R”
     （可耐受闭环过 50% 的最小 R）是多少？
  3. C、E、D 三个 v4 原来不适用的画像，在哪个 R 档首次跨过 40% 或 50%？

方法——与 v09 逐字同一模型：
- 直接 import v09 的 simulate.py，使用其 simulate_v09_batch / build_profile_random /
  profile_bp / metrics_v09 / summarise_v09，模型、画像定义、采样框、三药药效
  （eff_auto=eff_fao=0.6）、终点定义全部与 v09 相同，不改任何一行模型代码。
- 每臂 n=300（v09 为 n=200；任务要求至少 300 次模拟/臂概念——本分支每臂
  300 次，总计 43,200 次）。同一画像、同一 seed（20261203 + 画像偏移），
  但注意：numpy Generator.uniform 的抽样不是“前缀稳定”的——实测 n=300
  的前 200 个抽样与 n=200 的抽样并不相同（第一个数组 K 相同，此后全部不同），
  因此本分支的 n=300 样本是与 v09 的 n=200 样本相互独立的同框样本，
  两者相差几个百分点属于抽样噪声（50% 附近差值的标准误约 4.5pp），
  不能解读为模型差异。校验改为：用 v09 的原协议（n=200）逐字重跑
  D0/D2/D4 三档 × 6 画像 × 2 给药，与 v09 results.json 逐值比对
  （见 validate_against_v09），复现失败即报错停跑。

R 中间档的 (E_T, E_N) 拆分规则（预先登记，见下文“诚实性声明”第 1 条）：
- R 本身不能唯一决定结果：v09 已证 E_T 只抬闭环、E_N 只降毒性；同一 R 的
  不同拆分是不同的治疗。因此必须先定一条拆分路径，再谈“R 的曲线”。
- 主路径：R=2 取 v09 D1 (2, 1.0)；R=4 取 v09 D2 (2, 0.5)；R=25 取 v09 D4
  (5, 0.2)；R=50 取 v09 D5 (5, 0.1)；R=100 取 v09 D6 (10, 0.1)；R=1 取 D0。
  中间档 R=6、10、15 沿 D2→D4 在对数尺度上插值：
      frac = ln(R/4) / ln(25/4)
      E_T = 2 * 2.5**frac ;  E_N = 0.5 * 0.4**frac
  即 E_T 与 E_N 按同一对数进度从 (2, 0.5) 走到 (5, 0.2)。这条路径的含义是
  “转运体选择性档向 前药强档连续过渡”，不是任何实测的剂量-效应曲线。
- 拆分敏感性对照（R=10 三拆分）：同一 R=10 的三种拆分——(5, 0.5) v09 D3、
  (2, 0.2)（重 E_N 轻 E_T）、插值 (3.16, 0.316)——六画像 × 两给药 × n=300
  全跑，看“R=10”这个数字本身能解释多少方差。

预先登记的定义（跑之前定死，不看结果再改）：
- 最低有效 R：可耐受闭环（90 天）首次 ≥50% 的最小 R 档（分画像、分给药）。
- 首次跨过 40% 的 R：可耐受闭环首次 ≥40% 的最小 R 档。
- 最优 R（拐点）：修订定义（跑后修正，理由见 branch_report.md §4.3）——
  最小的 R，使得从该 R 起到 R=100 的每一步增益都 < 5 个百分点
  （要求“平坦尾”持续存在）。原预登记定义（首个单步增益 < 5pp 的 R）
  在 A 画像返回 R=1 假拐点（R=1→R=2 是纯 E_T 步，E_N 同为 1.0，
  A 闭环已在 R=1 饱和，增益恒为 0），故不作主结论，但原定义的结果
  仍如实保存在 results.json（optimal_R_first_gain_lt5pp_*）中。
  另附平台定义：可耐受闭环首次达到 R=100 平台值减 5pp 以内的最小 R。
- 给药方式：持续（sched 2）与 5给2停（sched 3）分开报告；“最优 R”的主读数
  取 5给2停（v09 已证 5给2停总体更优），持续给药的结果并列报告。

扫描设计：
- 主 ladder：6 画像 × R ∈ {1,2,4,6,10,15,25,50,100} × 2 给药 × 300 = 32,400 次
- R=10 拆分对照：6 画像 × 3 拆分 × 2 给药 × 300 = 10,800 次
  （其中插值拆分与主 ladder 的 R=10 臂是同一参数、同一抽样，数值逐值相同，
  已校验；拆分对照的增量信息来自另外两个拆分）
- 合计 43,200 次。

诚实性声明：
1. R=6、15 的 (E_T, E_N) 是对数插值假设，没有实测依据；R 曲线只在“沿这条
   插值路径走”的前提下成立。拆分对照（R=10 三拆分）正是为了量化这个前提
   有多脆弱——如果同一 R 的不同拆分结果差得很大，“最优 R”就只能按拆分报，
   不能只报 R。
2. E_N=0.5（正常摄取减半）本身未经证实（v09 报告 §4 第 1 条）；R≤4 的全部
   收益都建立在这个假设上。本分支不解决它，只把 R 轴加密。
3. 模型未计递送载体自身毒性与肿瘤核心灌注受限（v15 的两道关）；本分支的
   数字是 v09 口径下的数字，不是 v15 折算后的数字。
4. n=300 时 50% 附近标准误约 2.9pp；刚过线的档（例如 50.x%）换一批种子可能
   掉回线下，报告中对 50%±3pp 内的档明确标注“线内 / 统计上不稳”。

作者：分支研究员 b02；日期：2026-12-03
"""

import importlib.util
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(HERE, exist_ok=True)
V09_SIM = os.path.abspath(os.path.join(HERE, "..", "..", "versions", "v09", "simulate.py"))

spec = importlib.util.spec_from_file_location("v09sim", V09_SIM)
v09sim = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v09sim)

N_PER_ARM = 300
PROFILES = ["A", "B", "C", "D", "E", "F"]
SCHEDS = (2, 3)  # 2=持续，3=5给2停


def interp_D2_to_D4(R):
    """沿 D2 (2,0.5) -> D4 (5,0.2) 的对数插值，返回 (E_T, E_N)。"""
    frac = math.log(R / 4.0) / math.log(25.0 / 4.0)
    E_T = 2.0 * (2.5 ** frac)
    E_N = 0.5 * (0.4 ** frac)
    return E_T, E_N


# 主 ladder：R -> (E_T, E_N, 来源说明)
LADDER = {}
for R, (et, en, src) in {
    1: (1.0, 1.0, "v09 D0 基线"),
    2: (2.0, 1.0, "v09 D1 纯富集"),
    4: (2.0, 0.5, "v09 D2 转运体选择性上限"),
    25: (5.0, 0.2, "v09 D4 前药上限"),
    50: (5.0, 0.1, "v09 D5 靶向中段"),
    100: (10.0, 0.1, "v09 D6 靶向上限（非常乐观）"),
}.items():
    LADDER[R] = dict(E_T=et, E_N=en, source=src)
for R in (6, 10, 15):
    et, en = interp_D2_to_D4(R)
    assert abs(et / en - R) / R < 1e-9, (R, et, en)
    LADDER[R] = dict(E_T=et, E_N=en, source="b02 新增：D2->D4 对数插值")

# R=10 拆分对照：同一 R，三种拆分
DECOMP_R10 = {
    "R10_ET5_EN0.5": dict(E_T=5.0, E_N=0.5, source="v09 D3（重 E_T）"),
    "R10_interp": dict(E_T=LADDER[10]["E_T"], E_N=LADDER[10]["E_N"],
                        source="b02 插值（均衡）"),
    "R10_ET2_EN0.2": dict(E_T=2.0, E_N=0.2, source="b02（重 E_N）"),
}

R_ORDER = [1, 2, 4, 6, 10, 15, 25, 50, 100]


def run_arm(base_P, bp, E_T, E_N, sched):
    P = dict(base_P)
    P["eff_auto"] = np.full(len(base_P["K"]), 0.6)
    P["eff_fao"] = np.full(len(base_P["K"]), 0.6)
    P["sched"] = np.full(len(base_P["K"]), sched, dtype=int)
    P["E_T"] = np.full(len(base_P["K"]), E_T)
    P["E_N"] = np.full(len(base_P["K"]), E_N)
    res = v09sim.simulate_v09_batch(P, bp)
    return v09sim.summarise_v09(f"E_T{E_T:g}_E_N{E_N:g}_sched{sched}", res, bp), res


def validate_against_v09(results):
    """校验：用 v09 的原协议（n=200）逐字重跑 D0/D2/D4 三档 × 6 画像 × 2 给药，
    与 v09 results.json 逐值比对。必须逐值相等——同一份模型代码、同一 seed、
    同一抽样函数。校验用 7,200 次不计入正式总数。
    （注意：不要拿本分支 n=300 的前 200 行去比 v09——numpy Generator.uniform
    不是前缀稳定的，n=300 的样本与 n=200 的样本是相互独立的同框样本。）"""
    with open(os.path.join(HERE, "..", "..", "versions", "v09", "results.json"),
              encoding="utf-8") as f:
        v09 = json.load(f)
    check = {"n_check_arms": 0, "max_abs_diff": 0.0, "mismatches": []}
    v09_key = {1: "D0_baseline", 4: "D2_selective", 25: "D4_prodrug_hi"}
    for pk in PROFILES:
        base_P = v09sim.build_profile_random(pk, n=200)  # 与 v09 原协议完全一致
        bp = v09sim.profile_bp(pk)
        for R, dk in v09_key.items():
            d = LADDER[R]
            for sched in SCHEDS:
                s, _ = run_arm(base_P, bp, d["E_T"], d["E_N"], sched)
                ref = v09["G2_profiles"][pk][dk][f"sched{sched}"]["tolerable_closure_90d"]
                diff = abs(s["tolerable_closure_90d"] - ref)
                check["n_check_arms"] += 1
                check["max_abs_diff"] = max(check["max_abs_diff"], diff)
                if diff > 1e-9:
                    check["mismatches"].append(
                        {"profile": pk, "R": R, "sched": sched,
                         "b02_n200": s["tolerable_closure_90d"], "v09": ref})
    check["passed"] = len(check["mismatches"]) == 0
    print(f"[validate] {check['n_check_arms']} arms, max|diff|={check['max_abs_diff']:.6f}, "
          f"passed={check['passed']}")
    return check


def first_crossing(tol_by_R, threshold):
    """tol_by_R: {R: tol}，返回首次 >= threshold 的最小 R，未跨过则 None。"""
    for R in R_ORDER:
        if tol_by_R[R] >= threshold:
            return R
    return None


def optimal_R_first_gain(tol_by_R, gain_cutoff=0.05):
    """原预登记定义：最小的 R，使得到下一更高 R 档的增益 < gain_cutoff（5pp）。
    注意：该定义有缺陷——R=1→R=2 是纯 E_T 步（E_N 同为 1.0），A 画像闭环已
    在 R=1 饱和，故增益为 0，定义会机械地返回 R=1（见报告 §4.3）。保留此函数
    只为如实报告原定义的结果，不作主结论。"""
    for i, R in enumerate(R_ORDER[:-1]):
        gain = tol_by_R[R_ORDER[i + 1]] - tol_by_R[R]
        if gain < gain_cutoff:
            return R, gain
    return None, None


def optimal_R_persistent_tail(tol_by_R, gain_cutoff=0.05):
    """修订定义（跑后修正，理由见报告 §4.3）：最小的 R，使得从该 R 起到 R=100
    的每一步增益都 < gain_cutoff。要求“平坦尾”持续存在，避免单步噪声或
    底部饱和造成的假拐点。若到 R=100 仍无满足的档，返回 (None, None)
    （R=100 内无拐点）。"""
    for i, R in enumerate(R_ORDER[:-1]):
        gains_after = [tol_by_R[R_ORDER[j + 1]] - tol_by_R[R_ORDER[j]]
                       for j in range(i, len(R_ORDER) - 1)]
        if all(g < gain_cutoff for g in gains_after):
            return R, gains_after[0]
    return None, None


def optimal_R_plateau(tol_by_R, margin=0.05):
    """辅助定义：最小的 R，使得可耐受闭环已达到 R=100 平台值减 margin（5pp）
    以内，即拿到平台收益的几乎全部。"""
    plateau = tol_by_R[100]
    for R in R_ORDER:
        if tol_by_R[R] >= plateau - margin:
            return R
    return None


def main():
    results = {
        "branch": "b02",
        "parent_version": "v09",
        "n_per_arm": N_PER_ARM,
        "ladder": {str(R): {"E_T": v["E_T"], "E_N": v["E_N"], "R": float(R),
                             "source": v["source"]} for R, v in LADDER.items()},
        "decomp_R10": DECOMP_R10,
        "definitions": {
            "min_effective_R": "可耐受闭环(90d)首次 >= 50% 的最小 R 档",
            "first_cross_40pct_R": "可耐受闭环(90d)首次 >= 40% 的最小 R 档",
            "optimal_R": "修订定义（见 optimal_R_persistent_tail）：最小的 R，使得从该 R 起"
                         "到 R=100 的每一步增益都 < 5pp；若无满足的档，记为 null"
                         "（R=100 内无拐点）。原预登记定义（首个单步增益 < 5pp 的 R）"
                         "另存为 optimal_R_first_gain_lt5pp_original_definition，"
                         "因其在 A 画像返回 R=1 假拐点（见报告 §4.3），不作主结论。",
            "optimal_R_plateau95": "辅助定义：可耐受闭环首次达到 R=100 平台值减 5pp 以内的最小 R",
            "gain_cutoff_pp": 5.0,
        },
    }
    total = 0

    # ---------- 校验（不计入正式总数） ----------
    results["validation_vs_v09_first200"] = validate_against_v09(results)
    assert results["validation_vs_v09_first200"]["passed"], "v09 复现校验失败，停跑"

    # ---------- 主 ladder：6 画像 × 9 档 R × 2 给药 × 300 ----------
    results["ladder_profiles"] = {}
    for pk in PROFILES:
        base_P = v09sim.build_profile_random(pk, n=N_PER_ARM)
        bp = v09sim.profile_bp(pk)
        results["ladder_profiles"][pk] = {}
        for R in R_ORDER:
            d = LADDER[R]
            results["ladder_profiles"][pk][f"R{R}"] = {}
            for sched in SCHEDS:
                s, _ = run_arm(base_P, bp, d["E_T"], d["E_N"], sched)
                results["ladder_profiles"][pk][f"R{R}"][f"sched{sched}"] = s
                total += s["n"]
                print(f"[{pk} R={R} (E_T={d['E_T']:.3f},E_N={d['E_N']:.3f}) "
                      f"sched{sched}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f} "
                      f"tol180={s['tolerable_closure_180d']:.3f}")

    # ---------- R=10 拆分对照：6 画像 × 3 拆分 × 2 给药 × 300 ----------
    results["decomp_R10_profiles"] = {}
    for pk in PROFILES:
        base_P = v09sim.build_profile_random(pk, n=N_PER_ARM)
        bp = v09sim.profile_bp(pk)
        results["decomp_R10_profiles"][pk] = {}
        for key, d in DECOMP_R10.items():
            results["decomp_R10_profiles"][pk][key] = {}
            for sched in SCHEDS:
                s, _ = run_arm(base_P, bp, d["E_T"], d["E_N"], sched)
                results["decomp_R10_profiles"][pk][key][f"sched{sched}"] = s
                total += s["n"]
                print(f"[decomp {pk} {key} sched{sched}] closure90={s['closure_90d']:.3f} "
                      f"tol90={s['tolerable_closure_90d']:.3f} "
                      f"escape90={s['escape_90d']:.3f} toxic={s['N_toxic_frac']:.3f}")

    # ---------- 阈值分析：最低有效 R / 首次过 40% / 最优 R ----------
    results["thresholds"] = {}
    for pk in PROFILES:
        results["thresholds"][pk] = {}
        for sched in SCHEDS:
            tol_by_R = {R: results["ladder_profiles"][pk][f"R{R}"][f"sched{sched}"]
                        ["tolerable_closure_90d"] for R in R_ORDER}
            gains = {f"R{R}->R{R_ORDER[i+1]}": round(tol_by_R[R_ORDER[i+1]] - tol_by_R[R], 4)
                     for i, R in enumerate(R_ORDER[:-1])}
            opt_R, opt_gain = optimal_R_persistent_tail(tol_by_R)
            opt_R_first, opt_gain_first = optimal_R_first_gain(tol_by_R)
            results["thresholds"][pk][f"sched{sched}"] = {
                "tolerable_closure_90d_by_R": {str(R): round(tol_by_R[R], 4) for R in R_ORDER},
                "gains_to_next_R_pp": {k: round(v * 100, 2) for k, v in gains.items()},
                "min_effective_R_tol50": first_crossing(tol_by_R, 0.50),
                "first_cross_40pct_R": first_crossing(tol_by_R, 0.40),
                "optimal_R": opt_R,
                "optimal_R_gain_to_next_pp": (round(opt_gain * 100, 2)
                                              if opt_gain is not None else None),
                "optimal_R_plateau95": optimal_R_plateau(tol_by_R),
                "optimal_R_first_gain_lt5pp_original_definition": opt_R_first,
                "optimal_R_first_gain_lt5pp_gain_pp": (round(opt_gain_first * 100, 2)
                                                        if opt_gain_first is not None else None),
            }
            t = results["thresholds"][pk][f"sched{sched}"]
            print(f"[threshold {pk} sched{sched}] min_eff_R50={t['min_effective_R_tol50']} "
                  f"first40={t['first_cross_40pct_R']} optimal_R={t['optimal_R']} "
                  f"(gain {t['optimal_R_gain_to_next_pp']}pp)")

    # ---------- R=10 拆分对照的离散度 ----------
    results["decomp_R10_spread"] = {}
    for pk in PROFILES:
        for sched in SCHEDS:
            tols = [results["decomp_R10_profiles"][pk][k][f"sched{sched}"]
                    ["tolerable_closure_90d"] for k in DECOMP_R10]
            results["decomp_R10_spread"][f"{pk}_sched{sched}"] = {
                "min": round(min(tols), 4), "max": round(max(tols), 4),
                "spread_pp": round((max(tols) - min(tols)) * 100, 2),
            }

    results["total_simulations_b02"] = int(total)
    with open(os.path.join(HERE, "results.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    print("WROTE results.json; TOTAL b02 =", total)
    return results


if __name__ == "__main__":
    main()
